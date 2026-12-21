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

// Amendment A2 (CHEM_INTEGRATOR.md): RODAS4, Hairer and Wanner's RODAS (Solving ODEs II, VI.4; rodas.f coefficient set
// 1), 6 stages, order 4 with an order-3 estimate, stiffly accurate, gamma 1/4. The values are copied from Boost 1.83's
// boost/numeric/odeint/stepper/rosenbrock4.hpp (default_rosenbrock_coefficients), whose step has this K form.
namespace r4 {
inline constexpr double kGamma = 0.25;
inline constexpr double kA21 = 0.1544000000000000e+01, kC21 = -0.5668800000000000e+01;
inline constexpr double kA31 = 0.9466785280815826e+00, kA32 = 0.2557011698983284e+00;
inline constexpr double kC31 = -0.2430093356833875e+01, kC32 = -0.2063599157091915e+00;
inline constexpr double kA41 = 0.3314825187068521e+01, kA42 = 0.2896124015972201e+01, kA43 = 0.9986419139977817e+00;
inline constexpr double kC41 = -0.1073529058151375e+00, kC42 = -0.9594562251023355e+01, kC43 = -0.2047028614809616e+02;
inline constexpr double kA51 = 0.1221224509226641e+01, kA52 = 0.6019134481288629e+01, kA53 = 0.1253708332932087e+02,
                        kA54 = -0.6878860361058950e+00;
inline constexpr double kC51 = 0.7496443313967647e+01, kC52 = -0.1024680431464352e+02, kC53 = -0.3399990352819905e+02,
                        kC54 = 0.1170890893206160e+02;
inline constexpr double kC61 = 0.8083246795921522e+01, kC62 = -0.7981132988064893e+01, kC63 = -0.3152159432874371e+02,
                        kC64 = 0.1631930543123136e+02, kC65 = -0.6058818238834054e+01;
}  // namespace r4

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
  int scheme = 3;                // 3: RODAS3 (as registered); 4: RODAS4 (amendment A2)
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
  double f0[kMaxN], f[kMaxN], ys[kMaxN], zn[kMaxN], k[6][kMaxN], sc[kMaxN], err[kMaxN];  // err: the step's estimate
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
  for (std::size_t i = 0; i < n; ++i) w.zn[i] = z[i] + kM1 * k1[i] + kM3 * k3[i] + kM4 * k4[i], w.err[i] = k4[i];
  return Refusal::None;
}

// One RODAS4 step (amendment A2), as step(): the new state in w.zn, the estimate K_6 in w.err.
template <class System>
Refusal step4(System& sys, std::size_t n, const double* z, double h, Work& w) {
  // Block-scope declarations hide RODAS3's names of the same spelling.
  using r4::kGamma, r4::kA21, r4::kC21, r4::kA31, r4::kA32, r4::kC31, r4::kC32, r4::kA41, r4::kA42, r4::kA43, r4::kC41,
      r4::kC42, r4::kC43, r4::kA51, r4::kA52, r4::kA53, r4::kA54, r4::kC51, r4::kC52, r4::kC53, r4::kC54, r4::kC61,
      r4::kC62, r4::kC63, r4::kC64, r4::kC65;
  const double d = 1 / (h * kGamma);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) w.m[i * n + j] = (i == j ? d : 0.0) - w.jac[j * n + i];
  if (!luFactor(w.m, w.piv, n)) return Refusal::ZeroPivot;
  double *g1 = w.k[0], *g2 = w.k[1], *g3 = w.k[2], *g4 = w.k[3], *g5 = w.k[4], *g6 = w.k[5];
  for (std::size_t i = 0; i < n; ++i) g1[i] = w.f0[i];
  luSolve(w.m, w.piv, n, g1);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA21 * g1[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) g2[i] = w.f[i] + kC21 * g1[i] / h;
  luSolve(w.m, w.piv, n, g2);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA31 * g1[i] + kA32 * g2[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) g3[i] = w.f[i] + (kC31 * g1[i] + kC32 * g2[i]) / h;
  luSolve(w.m, w.piv, n, g3);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA41 * g1[i] + kA42 * g2[i] + kA43 * g3[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) g4[i] = w.f[i] + (kC41 * g1[i] + kC42 * g2[i] + kC43 * g3[i]) / h;
  luSolve(w.m, w.piv, n, g4);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] = z[i] + kA51 * g1[i] + kA52 * g2[i] + kA53 * g3[i] + kA54 * g4[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i) g5[i] = w.f[i] + (kC51 * g1[i] + kC52 * g2[i] + kC53 * g3[i] + kC54 * g4[i]) / h;
  luSolve(w.m, w.piv, n, g5);
  for (std::size_t i = 0; i < n; ++i) w.ys[i] += g5[i];
  if (!sys.rates(w.ys, w.f)) return Refusal::Rates;
  for (std::size_t i = 0; i < n; ++i)
    g6[i] = w.f[i] + (kC61 * g1[i] + kC62 * g2[i] + kC63 * g3[i] + kC64 * g4[i] + kC65 * g5[i]) / h;
  luSolve(w.m, w.piv, n, g6);
  for (std::size_t i = 0; i < n; ++i) w.zn[i] = w.ys[i] + g6[i], w.err[i] = g6[i];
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
  const double exponent = c.scheme == 4 ? 0.25 : 1.0 / 3.0;  // 1 / (the estimate's order + 1)
  while (t < dt) {
    if (attempts++ >= c.maxAttempts) return refuse(Refusal::SubstepCap);
    if (!(h >= c.hMin)) return refuse(Refusal::StepTooSmall);
    const bool last = t + h >= dt * (1 - 1e-12);
    if (last) h = dt - t;
    const Refusal r = c.scheme == 4 ? step4(sys, n, z, h, w) : step(sys, n, z, h, w);
    if (r == Refusal::ZeroPivot) return refuse(r);
    double err = 0;
    if (r == Refusal::None) {
      for (std::size_t i = 0; i < n; ++i) {
        const double e = w.err[i] / scale(i, z[i], w.zn[i]);
        err += e * e;
      }
      err = std::sqrt(err / static_cast<double>(n));
    }
    if (r != Refusal::None || !std::isfinite(err) || err > 1) {
      ++res.rejected;
      rejectedLast = true;
      h *= (r == Refusal::None && std::isfinite(err)) ? std::fmax(0.2, 0.9 * std::pow(err, -exponent)) : 0.2;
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
    double fac = std::fmin(6.0, std::fmax(0.2, 0.9 * std::pow(std::fmax(err, 1e-10), -exponent)));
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
