#pragma once

// Route R (docs/evidence/CHEM_INTEGRATOR.md): our own per-cell stiff integrator of the reaction substep, at fixed
// density and internal energy on z = [T, Y_1..Y_K]. RODAS3 (Sandu, Verwer, Blom, Spee, Carmichael and Potra,
// Atmospheric Environment 31 (1997) 3459-3472; coefficients as KPP's Rosenbrock integrator lists them, method Rodas3):
// 4 stages, order 3 with an embedded order-2 estimate, L-stable, stiffly accurate, gamma 1/2 at every stage (one LU per
// step). The core below is a template over a system and uses only fixed arrays in a caller-owned Work: no allocation,
// no library call, so a device kernel can instantiate it over its own rates.
//
// A system provides, for n = size() unknowns:
//   bool rates(const double* z, double* f);                 // f = dz/dt; false if the evaluation failed
//   bool jacobian(const double* z, double* jac, double* f); // column-major jac[j * n + i] = d f_i / d z_j, and f
//   bool energy(const double* z, double& u, double& cv);    // the held internal energy [J/kg] and c_v at z

#include <cmath>
#include <cstddef>

namespace crucible::thermo {

namespace rodas3 {

inline constexpr std::size_t kMaxN = 16;        // T and up to 15 species
inline constexpr std::size_t kMaxElements = 6;

// The coefficients (KPP's Rodas3, CHEM_INTEGRATOR.md section 2).
inline constexpr double kGamma = 0.5;
inline constexpr double kA31 = 2, kA41 = 2, kA43 = 1;                // a21 = a32 = a42 = 0
inline constexpr double kC21 = 4, kC31 = 1, kC32 = -1, kC41 = 1, kC42 = -1, kC43 = -8.0 / 3.0;
inline constexpr double kM1 = 2, kM3 = 1, kM4 = 1;                    // m2 = 0; the estimate is K_4

enum class Refusal : int { None = 0, SubstepCap, StepTooSmall, ZeroPivot, Energy, Rates, NonFinite, Count };
inline constexpr std::size_t kRefusals = static_cast<std::size_t>(Refusal::Count);
inline const char* refusalName(std::size_t r) {
  switch (static_cast<Refusal>(r)) {
    case Refusal::None: return "none";
    case Refusal::SubstepCap: return "sub-step cap";
    case Refusal::StepTooSmall: return "step below h_min";
    case Refusal::ZeroPivot: return "zero pivot";
    case Refusal::Energy: return "energy projection";
    case Refusal::Rates: return "rate evaluation";
    case Refusal::NonFinite: return "non-finite state";
    case Refusal::Count: break;
  }
  return "?";
}

struct Control {
  double rtol = 1e-6, atol = 1e-12;  // species atol; T gets rtol kelvin, as ReactionStep gives CVODES
  int maxAttempts = 500;             // attempted sub-steps per update (guessed bound)
  double hMin = 1e-30;
  bool projectEnergy = true;
  bool projectElements = true;  // off only for diagnosis
  double firstStep = 0;          // > 0: the first h (at most dt), in place of the estimate; for diagnosis
};

struct Result {
  Refusal refusal = Refusal::None;
  int accepted = 0, rejected = 0;
  bool ok() const { return refusal == Refusal::None; }
};

// The element mass-fraction matrix B (ne x ns, row-major: b[m * ns + k] = n_mk W_m / W_k) for the projection
// Y <- Y + W B^T (B W B^T)^-1 (Z0 - B Y) (amendment A1), and the LU of B B^T (its rows' independence, checked once).
// ne = 0: no element projection.
struct Elements {
  std::size_t ne = 0, ns = 0;
  double b[kMaxElements * (kMaxN - 1)] = {};
  double lu[kMaxElements * kMaxElements] = {};
  int piv[kMaxElements] = {};
};

struct Work {
  double f0[kMaxN], f[kMaxN], ys[kMaxN], zn[kMaxN], k[4][kMaxN], sc[kMaxN];
  double jac[kMaxN * kMaxN], m[kMaxN * kMaxN];
  int piv[kMaxN];
  double z0e[kMaxElements], r[kMaxElements];
  double wk[kMaxN], bw[kMaxElements * kMaxElements];  // amendment A1's weights and B W B^T
  int bpiv[kMaxElements];
};

// In-place LU with partial pivoting of the row-major n x n matrix a. False on a zero pivot.
inline bool luFactor(double* a, int* piv, std::size_t n) {
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t p = c;
    double best = std::fabs(a[c * n + c]);
    for (std::size_t r = c + 1; r < n; ++r)
      if (std::fabs(a[r * n + c]) > best) best = std::fabs(a[r * n + c]), p = r;
    piv[c] = static_cast<int>(p);
    if (!(best > 0)) return false;
    if (p != c)
      for (std::size_t j = 0; j < n; ++j) {
        const double t = a[c * n + j];
        a[c * n + j] = a[p * n + j], a[p * n + j] = t;
      }
    const double inv = 1 / a[c * n + c];
    for (std::size_t r = c + 1; r < n; ++r) {
      const double l = a[r * n + c] *= inv;
      if (l != 0)
        for (std::size_t j = c + 1; j < n; ++j) a[r * n + j] -= l * a[c * n + j];
    }
  }
  return true;
}

inline void luSolve(const double* a, const int* piv, std::size_t n, double* x) {
  for (std::size_t c = 0; c < n; ++c) {
    const std::size_t p = static_cast<std::size_t>(piv[c]);
    if (p != c) {
      const double t = x[c];
      x[c] = x[p], x[p] = t;
    }
    for (std::size_t r = c + 1; r < n; ++r) x[r] -= a[r * n + c] * x[c];
  }
  for (std::size_t c = n; c-- > 0;) {
    for (std::size_t j = c + 1; j < n; ++j) x[c] -= a[c * n + j] * x[j];
    x[c] /= a[c * n + c];
  }
}

// Prepares B B^T's LU; false (and ne = 0) if it is singular.
inline bool prepareElements(Elements& e) {
  for (std::size_t i = 0; i < e.ne; ++i)
    for (std::size_t j = 0; j < e.ne; ++j) {
      double s = 0;
      for (std::size_t k = 0; k < e.ns; ++k) s += e.b[i * e.ns + k] * e.b[j * e.ns + k];
      e.lu[i * e.ne + j] = s;
    }
  if (!luFactor(e.lu, e.piv, e.ne)) {
    e.ne = 0;
    return false;
  }
  return true;
}

inline void elementFractions(const Elements& e, const double* y, double* z) {
  for (std::size_t m = 0; m < e.ne; ++m) {
    double s = 0;
    for (std::size_t k = 0; k < e.ns; ++k) s += e.b[m * e.ns + k] * y[k];
    z[m] = s;
  }
}

// One RODAS3 step of h from z, with w.jac and w.f0 already at z. Leaves the new state in w.zn and the error estimate in
// w.k[3]. Returns Refusal::None, ZeroPivot, or Rates (a stage's evaluation failed).
template <class System>
Refusal step(System& sys, std::size_t n, const double* z, double h, Work& w) {
  const double d = 1 / (h * kGamma);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) w.m[i * n + j] = (i == j ? d : 0.0) - w.jac[j * n + i];
  if (!luFactor(w.m, w.piv, n)) return Refusal::ZeroPivot;
  double* k1 = w.k[0];
  double* k2 = w.k[1];
  double* k3 = w.k[2];
  double* k4 = w.k[3];
  for (std::size_t i = 0; i < n; ++i) k1[i] = w.f0[i];
  luSolve(w.m, w.piv, n, k1);
  for (std::size_t i = 0; i < n; ++i) k2[i] = w.f0[i] + (kC21 / h) * k1[i];  // stage 2 reuses f(z)
  luSolve(w.m, w.piv, n, k2);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA31 * k1[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) k3[i] = w.f[i] + (kC31 * k1[i] + kC32 * k2[i]) / h;
  luSolve(w.m, w.piv, n, k3);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA41 * k1[i] + kA43 * k3[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) k4[i] = w.f[i] + (kC41 * k1[i] + kC42 * k2[i] + kC43 * k3[i]) / h;
  luSolve(w.m, w.piv, n, k4);
  for (std::size_t i = 0; i < n; ++i) w.zn[i] = z[i] + kM1 * k1[i] + kM3 * k3[i] + kM4 * k4[i];
  return Refusal::None;
}

// Advance z (n = species + 1) over dt with error control. elements may have ne = 0 (no element projection); the energy
// projection holds u at the start's value when c.projectEnergy. On a refusal z is left at the start state.
template <class System>
Result integrate(System& sys, std::size_t n, double* z, double dt, const Control& c, const Elements& elements, Work& w) {
  Result res;
  if (n > kMaxN || n < 1) {
    res.refusal = Refusal::NonFinite;
    return res;
  }
  double start[kMaxN];
  for (std::size_t i = 0; i < n; ++i) start[i] = z[i];
  auto refuse = [&](Refusal r) {
    for (std::size_t i = 0; i < n; ++i) z[i] = start[i];
    res.refusal = r;
    return res;
  };
  double u0 = 0, cv0 = 0;
  if (c.projectEnergy && !sys.energy(z, u0, cv0)) return refuse(Refusal::Energy);
  if (elements.ne) elementFractions(elements, z + 1, w.z0e);
  auto scale = [&](std::size_t i, double a, double b) {
    return (i == 0 ? c.rtol : c.atol) + c.rtol * std::fmax(std::fabs(a), std::fabs(b));
  };
  if (!sys.jacobian(z, w.jac, w.f0)) return refuse(Refusal::Rates);
  // The first h: 0.01 ||z|| / ||f(z)|| in the error norm (Hairer and Wanner), at most dt.
  double d0 = 0, d1 = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double s = scale(i, z[i], z[i]);
    d0 += (z[i] / s) * (z[i] / s), d1 += (w.f0[i] / s) * (w.f0[i] / s);
  }
  double h = c.firstStep > 0 ? std::fmin(dt, c.firstStep) : d1 > 0 ? std::fmin(dt, 0.01 * std::sqrt(d0 / d1)) : dt;
  double t = 0;
  bool rejectedLast = false;
  int attempts = 0;
  while (t < dt) {
    if (attempts++ >= c.maxAttempts) return refuse(Refusal::SubstepCap);
    if (!(h >= c.hMin)) return refuse(Refusal::StepTooSmall);
    const bool last = t + h >= dt * (1 - 1e-12);
    if (last) h = dt - t;
    const Refusal r = step(sys, n, z, h, w);
    if (r == Refusal::ZeroPivot) return refuse(r);
    double err = 0;
    if (r == Refusal::None) {
      for (std::size_t i = 0; i < n; ++i) {
        const double e = w.k[3][i] / scale(i, z[i], w.zn[i]);
        err += e * e;
      }
      err = std::sqrt(err / static_cast<double>(n));
    }
    if (r != Refusal::None || !std::isfinite(err) || err > 1) {
      ++res.rejected;
      rejectedLast = true;
      h *= (r == Refusal::None && std::isfinite(err)) ? std::fmax(0.2, 0.9 * std::pow(err, -1.0 / 3.0)) : 0.2;
      continue;
    }
    // Accepted: project the elements, then T onto the held energy.
    for (std::size_t i = 0; i < n; ++i) z[i] = w.zn[i];
    if (elements.ne && c.projectElements) {
      // Amendment A1 (CHEM_INTEGRATOR.md): Y <- Y + W B^T (B W B^T)^-1 (Z0 - B Y), W = diag(|Y_k| + atol), so each
      // species takes a share in proportion to its amount (the unweighted form moved trace species by the major ones' drift).
      const std::size_t ne = elements.ne, ns = elements.ns;
      elementFractions(elements, z + 1, w.r);
      for (std::size_t m = 0; m < ne; ++m) w.r[m] = w.z0e[m] - w.r[m];
      for (std::size_t k = 0; k < ns; ++k) w.wk[k] = std::fabs(z[k + 1]) + c.atol;
      for (std::size_t i = 0; i < ne; ++i)
        for (std::size_t j = 0; j < ne; ++j) {
          double s = 0;
          for (std::size_t k = 0; k < ns; ++k) s += elements.b[i * ns + k] * w.wk[k] * elements.b[j * ns + k];
          w.bw[i * ne + j] = s;
        }
      if (!luFactor(w.bw, w.bpiv, ne)) return refuse(Refusal::ZeroPivot);
      luSolve(w.bw, w.bpiv, ne, w.r);
      for (std::size_t k = 0; k < ns; ++k) {
        double s = 0;
        for (std::size_t m = 0; m < ne; ++m) s += elements.b[m * ns + k] * w.r[m];
        z[k + 1] += w.wk[k] * s;
      }
    }
    if (c.projectEnergy) {
      bool converged = false;
      for (int it = 0; it < 20 && !converged; ++it) {
        double u, cv;
        if (!sys.energy(z, u, cv) || !(cv > 0)) return refuse(Refusal::Energy);
        const double gap = u - u0;
        converged = std::fabs(gap) <= 1e-13 * cv0 * start[0];
        if (!converged) z[0] -= gap / cv;
      }
      if (!converged) return refuse(Refusal::Energy);
    }
    for (std::size_t i = 0; i < n; ++i)
      if (!std::isfinite(z[i])) return refuse(Refusal::NonFinite);
    ++res.accepted;
    double fac = std::fmin(6.0, std::fmax(0.2, 0.9 * std::pow(std::fmax(err, 1e-10), -1.0 / 3.0)));
    if (rejectedLast) fac = std::fmin(fac, 1.0);
    rejectedLast = false;
    if (last) break;
    t += h;
    h *= fac;
    if (!sys.jacobian(z, w.jac, w.f0)) return refuse(Refusal::Rates);
  }
  return res;
}

}  // namespace rodas3

class ReactionSource;

// Route R on the CPU: rodas3::integrate over ReactionSource's rates (Cantera's), its analytic Jacobian, and its
// internal energy, with the mechanism's element matrix. One per worker thread (it holds the work arrays).
class StiffIntegrator {
 public:
  StiffIntegrator(ReactionSource& source, double rtol, double atol);
  // Advance z = [T, Y] at fixed rho over dt. On a refusal z is unchanged and the result names why.
  rodas3::Result advance(double rho, double* z, double dt);
  const rodas3::Control& control() const { return control_; }
  rodas3::Control& control() { return control_; }
  const rodas3::Elements& elements() const { return elements_; }

 private:
  ReactionSource* source_;
  std::size_t n_;
  rodas3::Control control_;
  rodas3::Elements elements_;
  rodas3::Work work_;
};

}  // namespace crucible::thermo
