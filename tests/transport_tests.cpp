// C2 verification of the molecular-transport operator (core/transport.cpp) with h2o2.yaml
// mixture-averaged transport. Criteria stated before the first run (4 October 2026):
//   1. Operator order. On a contoured duct (wall slope up to 0.2) carrying smooth fields that satisfy
//      the no-slip isothermal impermeable wall, the discrete transport divergence of axial momentum, radial
//      momentum, energy and the species, against the exact cell average of the continuum operator
//      (Gauss quadrature of the analytic fluxes over the actual cell faces and of the hoop source
//      over the cell, same transport properties), converges at an observed order of at least 1.8
//      between the two finest grids, in the volume-weighted L1 norm over the cells off the wall row
//      and the two end columns. The wall row is reported, not judged (a two-point wall gradient has
//      an O(1) local truncation there; the solution still converges, see 2).
//   2. Pipe decay. In an axially uniform N2 pipe with a no-slip isothermal wall the profile
//      u_z = U J0(j01 r / R) exp(-nu j01^2 t / R^2) is exact. After one e-fold the volume-weighted
//      L1 error converges at an observed order of at least 1.8 between the two finest grids and
//      is below 1e-3 on the finest. The wall shear enters the momentum budget: balance below 1e-12.
//      Test correction (4 October 2026, after the first runs, criterion unchanged): the first
//      composition varied as s^2 and so carried a species flux through the wall, which the operator
//      forbids. The reference integrated that flux and the wall-row gradient fit assumed none, so
//      the energy and species errors grew toward the wall (observed orders 0.50 and 0.28). The
//      composition now varies as 1 - (1 - s^2)^2. Results of both are in docs/evidence/TRANSPORT_C2.md.
//      Second test correction (6 October 2026, 01:42 CDT, before its run, criterion unchanged): that
//      composition is flat in r at the wall but still varies with z along it (0.02 sin(2 pi z / L) in
//      H2), so where the wall slopes (up to 0.2) it has a wall-normal gradient Y_z n_z and again a
//      species flux through the wall. It went unseen while the wall's gradient neighbour sat on the
//      cell's radial line (that imposes dY/dr = 0, which the field meets); with the neighbour at the
//      foot of the perpendicular (dY/dn = 0, the operator's own condition) it shows. The z-varying
//      parts now carry (1 - s^2)^2, so every gradient of the composition vanishes at the wall.
//   3. Budgets with transport. A Chamber (closed plate, isothermal side wall and plate, ambient
//      exit) started from the field of test 1: mass, energy (with the wall heat) and axial momentum
//      (with the wall shear) budgets below 1e-12 after 200 steps.
//   4. Wall-clustered rings (Definition::radialStretching, stated 4 October 2026 before its first
//      run). With b = 2 (wall ring about 0.16 of the equal height, axis ring about 2.07):
//      (a) on the contoured duct of test 1 at 64 x 16 the cell volumes sum to the exact volume of
//          the duct within 1e-13 relative, and each column's axial-face areas to pi R^2 likewise;
//      (b) test 1 on these rings meets the criterion of test 1 (order at least 1.8 off the wall
//          row and the end columns, two finest grids);
//      (c) test 2 on these rings meets the criteria of test 2.
//   5. Below the fits' floor (stated 29 November 2026, about 22:05 CST, before the fix was built or this check
//      run; docs/evidence/night_2026-11-29/runfail.md). Tier 1's explicit lead stopped at 3.108 ms because the
//      fits, made from 60 K, were evaluated at 5.855 K in the nozzle's cold core, where H2's viscosity polynomial
//      crosses zero (5.853 K): mu was 6.8e-14 Pa s in one cell against 1.6e-10 to 3.1e-10 in its neighbours.
//      The rule tested: below the lowest temperature the fits were made over, the fitted polynomials are held
//      at their value there and only the explicit powers of T continue (mu and lambda as sqrt(T), D as T^1.5 / p:
//      kinetic theory with the collision integrals frozen at the floor). At and above the floor nothing changes.
//      Tier 1's medium (h2o2_highT.yaml, fits from 60 K) at 1e5 Pa, for H2, O2, H2 0.73 with O2 0.27 and H2 0.5
//      with N2 0.5 (moles), on 4,001 temperatures spaced evenly in ln T from 60 K down to 2 K:
//      (a) the viscosity, the conductivity and every diffusion coefficient are finite and positive;
//      (b) none of them rises as T falls;
//      (c) the viscosity and the conductivity, over their values at 60 K, lie between (T / 60)^1.5 and 1
//          (the bounds hold hard spheres' T^0.5 and Sutherland's low-temperature T^1.5);
//      (d) pure H2 and pure O2: the viscosity equals (T^(1/4) P(ln 60))^2 below 60 K and (T^(1/4) P(ln T))^2 at
//          60, 100, 300, 1000 and 3000 K, P the species' own polynomial, to 1e-12.
//      Reported: H2's viscosity at 5.8553 K. Expected: (b), (c) and (d) FAIL before the fix; all pass with it.
//      Test correction (29 November 2026, 22:16 CST, after the first runs; the rule and (b) to (d) unchanged): (a)
//      asked every diffusion coefficient to be positive, but a pure gas's own D_km = (1 - Y_k) / sum is zero by
//      its definition, so (a) failed on all 8,000 points of the two pure gases with the fix and without. (a) now
//      asks a species with Y_k = 1 for a finite coefficient that is not negative. First results, before this
//      correction: unfixed (a) 13,930, (b) 7,068, (c) 13,280 points and (d) 1.0; fixed (a) 8,000, (b) 0, (c) 0,
//      (d) 2.2e-16.
//      With the argument "floor" the program runs check 5 alone.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

#include "adapters/reaction.hpp"
#include "core/flow.hpp"

using namespace crucible;

namespace {
int failures = 0;
void check(bool ok, const char* what, double value, double limit) {
  std::printf("  %-58s %.3e (limit %.1e)  %s\n", what, value, limit, ok ? "ok" : "FAIL");
  if (!ok) ++failures;
}
constexpr double pi = std::numbers::pi;

// The test-1 field: contour R(z), velocity, temperature and composition at (z, r).
struct Field {
  double length = 0.04, r0 = 0.01, bump = 0.25;
  double uz0 = 50, ur0 = 10, tWall = 600, dT = 900, p = 2e5;
  std::size_t iH2, iO2, iH2O, iOH, iN2;
  double radius(double z) const { return r0 * (1 - bump * std::pow(std::sin(pi * z / length), 2)); }
  double uz(double z, double r) const { double s = r / radius(z); return uz0 * (1 - s * s) * (1 + 0.3 * std::sin(2 * pi * z / length)); }
  double ur(double z, double r) const { double s = r / radius(z); return ur0 * s * (1 - s * s) * std::cos(2 * pi * z / length); }
  double t(double z, double r) const { double s = r / radius(z); return tWall + dT * (1 - s * s) * (1 + 0.2 * std::cos(2 * pi * z / length)); }
  void y(double z, double r, std::size_t n, double* out) const {
    // The composition varies through w = (1 - s^2)^2, which is zero with zero slope at the wall, and
    // is uniform along the wall: every gradient vanishes there, so the wall is impermeable (no species
    // flux) at any slope, as the operator imposes.
    double w = std::pow(1 - std::pow(r / radius(z), 2), 2), a = 2 * pi * z / length;
    std::fill(out, out + n, 0.0);
    out[iH2] = 0.03 + 0.02 * w * std::sin(a);
    out[iO2] = 0.2 + 0.05 * w * std::cos(a);
    out[iH2O] = 0.1 + 0.05 * w;
    out[iOH] = 0.005 * (1 + w * std::sin(a));
    out[iN2] = 1 - out[iH2] - out[iO2] - out[iH2O] - out[iOH];
  }
};

// Exact transport flux per unit area through unit normal n at a point: {-(tau.n)_z, -(tau.n)_r,
// -(tau.n).u + q.n} and the species fluxes; also returns tau_thth through hoop.
struct Exact {
  const Field& f;
  const Medium& medium;
  std::size_t n;
  double step = 1e-6;
  mutable std::vector<double> y, x, d, h, work, yp, ym;
  Exact(const Field& field, const Medium& m) : f(field), medium(m), n(m.size()), y(n), x(n), d(n), h(n), yp(n), ym(n) {}
  void moles(double z, double r, double* out) const {
    f.y(z, r, n, out);
    double sum = 0;
    for (std::size_t k = 0; k < n; ++k) sum += out[k] / medium.species()[k].molarMass;
    for (std::size_t k = 0; k < n; ++k) out[k] = out[k] / medium.species()[k].molarMass / sum;
  }
  template <class F> std::array<double, 2> gradient(F g, double z, double r) const {
    return {(g(z + step, r) - g(z - step, r)) / (2 * step), (g(z, r + step) - g(z, r - step)) / (2 * step)};
  }
  std::vector<double> flux(double z, double r, double nz, double nr, double* hoop) const {
    auto uzg = gradient([&](double a, double b) { return f.uz(a, b); }, z, r);
    auto urg = gradient([&](double a, double b) { return f.ur(a, b); }, z, r);
    auto tg = gradient([&](double a, double b) { return f.t(a, b); }, z, r);
    double t = f.t(z, r), uz = f.uz(z, r), ur = f.ur(z, r);
    f.y(z, r, n, y.data());
    auto props = medium.transport(t, f.p, y.data(), d.data(), work);
    double mu = props.viscosity, div = uzg[0] + urg[1] + ur / r;
    double tzz = mu * (2 * uzg[0] - 2.0 / 3 * div), trr = mu * (2 * urg[1] - 2.0 / 3 * div), tzr = mu * (uzg[1] + urg[0]);
    if (hoop) *hoop = mu * (2 * ur / r - 2.0 / 3 * div);
    double fz = tzz * nz + tzr * nr, fr = tzr * nz + trr * nr;
    double heat = -props.conductivity * (tg[0] * nz + tg[1] * nr);
    double rho = f.p / (medium.gasConstant(y.data()) * t), mean = 0;
    for (std::size_t k = 0; k < n; ++k) mean += y[k] / medium.species()[k].molarMass;
    std::vector<double> out(3 + n);
    double sum = 0;
    for (std::size_t k = 0; k < n; ++k) {
      auto xk = [&](double a, double b) { moles(a, b, x.data()); return x[k]; };
      auto g = gradient(xk, z, r);
      out[3 + k] = -rho * medium.species()[k].molarMass * mean * d[k] * (g[0] * nz + g[1] * nr);
      sum += out[3 + k];
    }
    medium.speciesEnthalpies(t, h.data());
    for (std::size_t k = 0; k < n; ++k) { out[3 + k] -= y[k] * sum; heat += h[k] * out[3 + k]; }
    out[0] = -fz; out[1] = -fr; out[2] = -(fz * uz + fr * ur) + heat;
    return out;
  }
};

const double gaussX[5] = {0.04691007703066800, 0.2307653449471585, 0.5, 0.7692346550528415, 0.9530899229693320};
const double gaussW[5] = {0.1184634425280945, 0.2393143352496832, 0.2844444444444444, 0.2393143352496832, 0.1184634425280945};

Definition fieldDefinition(const Field& f, const Medium& medium, const TransportFits& fits, int nz, int nr,
                           double stretching = 0) {
  Definition d;
  d.experiment = Case::UniformDuct;
  d.nz = nz; d.nr = nr; d.radialStretching = stretching;
  d.species = medium.species();
  d.composition.assign(medium.size(), 0.0); d.composition[f.iN2] = 1;
  for (int i = 0; i <= nz; ++i) { double z = f.length * i / nz; d.contour.push_back({z, f.radius(z)}); }
  d.totalPressure = d.backPressure = f.p;
  d.transport = fits;
  d.wallTemperature = f.tWall;
  return d;
}
void setField(Flow& flow, const Field& f) {
  const auto& m = flow.mesh();
  const std::size_t n = flow.medium().size();
  std::vector<Primitive> cells(m.cells.size());
  std::vector<double> y(m.cells.size() * n);
  for (std::size_t q = 0; q < m.cells.size(); ++q) {
    const auto& c = m.cells[q];
    f.y(c.z, c.r, n, y.data() + q * n);
    double t = f.t(c.z, c.r);
    cells[q] = {f.p / (flow.medium().gasConstant(y.data() + q * n) * t), f.uz(c.z, c.r), f.ur(c.z, c.r), f.p};
  }
  flow.setInitialState(cells, y);
}

double besselJ0(double x) {
  double term = 1, sum = 1;
  for (int m = 1; m < 40; ++m) { term *= -(x * x / 4) / (m * m); sum += term; }
  return sum;
}
// Check 5: the transport properties below the fits' floor (the criteria are in the header).
void belowFloor() {
  std::printf("5. Below the fits' floor (tier 1's medium, fits from 60 K)\n");
  const std::string mechanism =
      (std::filesystem::path(__FILE__).parent_path().parent_path() / "tools/mechanisms/h2o2_highT.yaml").string();
  thermo::ReactionSource source(mechanism);
  auto medium = source.medium();
  const double floor = 60;
  const auto fits = thermo::transportFits(mechanism, floor);
  medium.setTransport(fits);
  const std::size_t n = medium.size();
  auto index = [&](const char* name) {
    for (std::size_t k = 0; k < n; ++k) if (medium.species()[k].name == name) return k;
    throw std::runtime_error(std::string("missing species ") + name);
  };
  const double p = 1e5;
  std::vector<double> d(n), d0(n), dPrev(n), work;
  long notPositive = 0, rising = 0, outside = 0;
  for (const char* fill : {"H2:1", "O2:1", "H2:0.73,O2:0.27", "H2:0.5,N2:0.5"}) {
    const auto y = source.massFractions(fill);
    const auto at60 = medium.transport(floor, p, y.data(), d0.data(), work);
    auto prev = at60;
    dPrev = d0;
    for (int i = 1; i <= 4000; ++i) {
      const double t = floor * std::exp(std::log(2.0 / floor) * i / 4000);
      const auto now = medium.transport(t, p, y.data(), d.data(), work);
      bool positive = std::isfinite(now.viscosity) && now.viscosity > 0 && std::isfinite(now.conductivity) && now.conductivity > 0;
      bool rose = now.viscosity > prev.viscosity || now.conductivity > prev.conductivity;
      for (std::size_t k = 0; k < n; ++k) {
        positive = positive && std::isfinite(d[k]) && (y[k] < 1 - 1e-12 ? d[k] > 0 : d[k] >= 0);
        rose = rose || d[k] > dPrev[k];
      }
      const double low = std::pow(t / floor, 1.5), mu = now.viscosity / at60.viscosity, lambda = now.conductivity / at60.conductivity;
      if (!positive) ++notPositive;
      if (rose) ++rising;
      if (!(mu >= low && mu <= 1 && lambda >= low && lambda <= 1)) ++outside;
      prev = now;
      dPrev = d;
    }
  }
  check(notPositive == 0, "5a. finite and positive (points failing, of 16,000)", static_cast<double>(notPositive), 0);
  check(rising == 0, "5b. nothing rises as T falls (points failing)", static_cast<double>(rising), 0);
  check(outside == 0, "5c. mu, lambda / at 60 K within [(T/60)^1.5, 1] (failing)", static_cast<double>(outside), 0);
  double worst = 0;
  for (const char* name : {"H2", "O2"}) {
    const std::size_t k = index(name);
    std::vector<double> y(n, 0.0);
    y[k] = 1;
    const auto& c = fits.viscosity[k];
    auto form = [&](double t, double tPoly) {
      const double l = std::log(tPoly);
      const double root = std::sqrt(std::sqrt(t)) * (c[0] + l * (c[1] + l * (c[2] + l * (c[3] + l * c[4]))));
      return root * root;
    };
    for (double t : {2.0, 5.8553, 10.0, 20.0, 40.0, 59.0, 60.0, 100.0, 300.0, 1000.0, 3000.0}) {
      const double mu = medium.transport(t, p, y.data(), d.data(), work).viscosity, expected = form(t, std::max(t, floor));
      const double error = std::isfinite(mu) ? std::abs(mu / expected - 1) : std::numeric_limits<double>::infinity();
      worst = std::max(worst, error);
      if (t == 5.8553 && k == index("H2"))
        std::printf("  H2 at 5.8553 K: viscosity %.6e Pa s (the rule's %.6e; the polynomial at 5.8553 K gives %.6e)\n", mu, expected, form(t, t));
    }
  }
  check(worst <= 1e-12, "5d. pure H2 and O2 against the rule's form, 11 temperatures", worst, 1e-12);
  // 5e, 5f (added 29 November 2026, about 22:31 CST, after reaction_tests failed against Cantera at 250 K with the default
  // fits, whose phase starts at 300 K): at and above the floor the fix changes nothing, bit for bit, against the
  // same fits with the floor removed (the evaluation before the fix); and fits over the mechanism's own range
  // record no floor, so they are evaluated as before everywhere.
  auto unfixedFits = fits;
  unfixedFits.floor = 0;
  auto unfixed = source.medium();
  unfixed.setTransport(unfixedFits);
  std::vector<double> dOld(n);
  long differing = 0, compared = 0;
  for (const char* fill : {"H2:1", "O2:1", "H2:0.73,O2:0.27", "H2:0.5,N2:0.5", "H2O:1,H2:0.3,O2:0.1,OH:0.01"}) {
    const auto y = source.massFractions(fill);
    for (double pressure : {1e3, 1e5, 3e6})
      for (int i = 0; i <= 500; ++i) {
        const double t = floor * std::exp(std::log(3500.0 / floor) * i / 500);
        const auto a = medium.transport(t, pressure, y.data(), d.data(), work), b = unfixed.transport(t, pressure, y.data(), dOld.data(), work);
        bool same = a.viscosity == b.viscosity && a.conductivity == b.conductivity;
        for (std::size_t k = 0; k < n; ++k) same = same && d[k] == dOld[k];
        ++compared;
        if (!same) ++differing;
      }
  }
  check(differing == 0, "5e. at and above the floor: bit for bit as before (states differing)", static_cast<double>(differing),
        0);
  std::printf("  5e compared %ld states from 60 to 3500 K\n", compared);
  const double defaultFloor = thermo::transportFits("h2o2.yaml").floor;
  check(fits.floor == floor && defaultFloor == 0, "5f. floor recorded: tier 1's 60 K, the default fits' none (the default's)",
        defaultFloor, 0);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc > 1 && std::string(argv[1]) == "floor") {
    belowFloor();
    std::printf("%d failures\n", failures);
    return failures == 0 ? 0 : 1;
  }
  const std::string mechanism = "h2o2.yaml";
  thermo::ReactionSource source(mechanism);
  auto medium = source.medium();
  const auto fits = thermo::transportFits(mechanism);
  medium.setTransport(fits);
  const std::size_t n = medium.size();
  auto index = [&](const char* name) {
    for (std::size_t k = 0; k < n; ++k) if (medium.species()[k].name == name) return k;
    throw std::runtime_error(std::string("missing species ") + name);
  };
  Field field;
  field.iH2 = index("H2"); field.iO2 = index("O2"); field.iH2O = index("H2O"); field.iOH = index("OH"); field.iN2 = index("N2");
  Exact exact(field, medium);

  std::printf("1. transport operator order on a contoured duct (h2o2.yaml, no-slip wall at %.0f K)\n", field.tWall);
  const char* names[4] = {"axial momentum", "radial momentum", "energy", "species"};
  auto operatorOrder = [&](double stretching, const char* tag) {
    std::vector<std::array<double, 4>> errors;
    std::vector<int> grids = {32, 64, 128, 256};
    for (int nz : grids) {
      int nr = nz / 4;
      Flow flow(fieldDefinition(field, medium, fits, nz, nr, stretching));
      setField(flow, field);
      std::vector<Conserved> rate;
      std::vector<double> speciesRate;
      flow.transportDerivative(rate, speciesRate);
      const auto& m = flow.mesh();
      std::array<double, 4> num{}, den{}, wallNum{}, wallDen{};
      for (int i = 1; i < nz - 1; ++i)
        for (int j = 0; j < nr; ++j) {
          auto q = m.index(i, j);
          const auto& c = m.cells[q];
          // Exact cell average: -(1/V) (outward face integrals) + (1/V) integral of -tau_thth / r dV.
          std::vector<double> total(3 + n, 0.0);
          auto face = [&](double z0, double r0, double z1, double r1, double nzOut, double nrOut) {
            double len = std::hypot(z1 - z0, r1 - r0);
            if (!(r0 + r1 > 0)) return;
            for (int g = 0; g < 5; ++g) {
              double z = z0 + gaussX[g] * (z1 - z0), r = r0 + gaussX[g] * (r1 - r0);
              auto fl = exact.flux(z, r, nzOut, nrOut, nullptr);
              for (std::size_t k = 0; k < fl.size(); ++k) total[k] -= gaussW[g] * 2 * pi * r * len * fl[k];
            }
          };
          double a = m.fraction[j], b = m.fraction[j + 1], z0 = i * m.dz, z1 = (i + 1) * m.dz;
          double ra = m.radius[i], rb = m.radius[i + 1], dr = rb - ra;
          face(z0, a * ra, z0, b * ra, -1, 0);
          face(z1, a * rb, z1, b * rb, 1, 0);
          // Radial faces: outward unit normals (a dr, -dz)/L below and (-b dr, dz)/L above.
          face(z0, a * ra, z1, a * rb, a * dr / std::hypot(m.dz, a * dr), -m.dz / std::hypot(m.dz, a * dr));
          face(z0, b * ra, z1, b * rb, -b * dr / std::hypot(m.dz, b * dr), m.dz / std::hypot(m.dz, b * dr));
          for (int g = 0; g < 5; ++g)
            for (int h = 0; h < 5; ++h) {
              double z = z0 + gaussX[g] * m.dz, wallR = ra + gaussX[g] * dr, sigma = a + gaussX[h] * (b - a);
              double hoop = 0;
              exact.flux(z, sigma * wallR, 1, 0, &hoop);
              total[1] -= gaussW[g] * gaussW[h] * m.dz * (b - a) * 2 * pi * wallR * hoop;
            }
          bool wallRow = j == nr - 1;
          auto& en = wallRow ? wallNum : num;
          auto& ed = wallRow ? wallDen : den;
          for (int k = 0; k < 3; ++k) {
            double e = total[k] / c.volume;
            en[k] += c.volume * std::abs(rate[q][k + 1] - e);
            ed[k] += c.volume * std::abs(e);
          }
          for (std::size_t k = 0; k < n; ++k) {
            double e = total[3 + k] / c.volume;
            en[3] += c.volume * std::abs(speciesRate[q * n + k] - e);
            ed[3] += c.volume * std::abs(e);
          }
        }
      std::array<double, 4> e{};
      std::printf("  %4dx%-3d", nz, nr);
      for (int k = 0; k < 4; ++k) { e[k] = num[k] / den[k]; std::printf("  %s %.3e", names[k], e[k]); }
      std::printf("\n           wall row:");
      for (int k = 0; k < 4; ++k) std::printf("  %.3e", wallNum[k] / wallDen[k]);
      std::printf("\n");
      errors.push_back(e);
    }
    for (int k = 0; k < 4; ++k) {
      double order = std::log2(errors[errors.size() - 2][k] / errors.back()[k]);
      char what[128];
      std::snprintf(what, sizeof what, "%s%s: observed order (two finest grids)", tag, names[k]);
      check(order >= 1.8, what, order, 1.8);
    }
  };
  operatorOrder(0, "");

  std::printf("2. pipe decay, u_z = U J0(j01 r/R) exp(-nu j01^2 t/R^2), N2 at 1 kPa, R = 1 mm\n");
  const double j01 = 2.404825557695773, radius = 1e-3, pressure = 1000, temperature = 300, speed = 1;
  auto pipeDecay = [&](double stretching, const char* tag) {
    std::vector<double> decay;
    double momentumWorst = 0;
    for (int nr : {8, 16, 32}) {
      Definition d;
      d.experiment = Case::UniformDuct;
      d.nz = 4; d.nr = nr; d.radialStretching = stretching; d.length = 1e-3; d.inletRadius = d.exitRadius = d.throatRadius = radius;
      d.species = medium.species();
      d.composition.assign(n, 0.0); d.composition[field.iN2] = 1;
      d.totalPressure = d.backPressure = pressure; d.totalTemperature = temperature;
      d.transport = fits; d.wallTemperature = temperature;
      Flow flow(d);
      std::vector<double> diffusion(n), work;
      auto props = medium.transport(temperature, pressure, d.composition.data(), diffusion.data(), work);
      const double rho = pressure / (medium.gasConstant(d.composition.data()) * temperature), nu = props.viscosity / rho;
      const auto& m = flow.mesh();
      std::vector<Primitive> cells(m.cells.size());
      for (std::size_t q = 0; q < cells.size(); ++q) cells[q] = {rho, speed * besselJ0(j01 * m.cells[q].r / radius), 0, pressure};
      flow.setInitialState(cells);
      const double tEnd = radius * radius / (nu * j01 * j01);
      flow.advanceTo(tEnd);
      double num = 0, den = 0, factor = std::exp(-1.0);
      for (std::size_t q = 0; q < cells.size(); ++q) {
        double ex = speed * besselJ0(j01 * m.cells[q].r / radius) * factor;
        num += m.cells[q].volume * std::abs(flow.cellPrimitive(q).uz - ex);
        den += m.cells[q].volume * std::abs(ex);
      }
      auto meas = flow.measurements();
      momentumWorst = std::max(momentumWorst, std::abs(meas.momentumBalanceError));
      std::printf("  nr %-3d  t %.4e s  steps %llu  L1 error %.3e  momentum balance %.2e  energy balance %.2e\n", nr, tEnd,
                  static_cast<unsigned long long>(meas.steps), num / den, meas.momentumBalanceError, meas.energyBalanceError);
      decay.push_back(num / den);
    }
    check(std::log2(decay[1] / decay[2]) >= 1.8, (std::string(tag) + "pipe decay: observed order (nr 16 -> 32)").c_str(), std::log2(decay[1] / decay[2]), 1.8);
    check(decay.back() < 1e-3, (std::string(tag) + "pipe decay: L1 error at nr 32").c_str(), decay.back(), 1e-3);
    check(momentumWorst < 1e-12, (std::string(tag) + "pipe decay: momentum balance (wall shear)").c_str(), momentumWorst, 1e-12);
  };
  pipeDecay(0, "");

  std::printf("3. budgets with transport: closed chamber, isothermal wall and plate, ambient exit\n");
  {
    Definition d = fieldDefinition(field, medium, fits, 32, 8);
    d.experiment = Case::Chamber;
    d.ambientTemperature = field.tWall;
    Flow flow(d);
    setField(flow, field);
    const auto meas0 = flow.measurements();
    for (int s = 0; s < 200; ++s) flow.step();
    auto meas = flow.measurements();
    std::printf("  t %.3e s, wall heat flow %.4g W, wall axial force %.4g N\n", meas.time, meas.wallHeatFlow, meas.wallAxialForce);
    check(std::abs(meas.massBalanceError) < 1e-12, "mass balance", std::abs(meas.massBalanceError), 1e-12);
    check(std::abs(meas.energyBalanceError) < 1e-12, "energy balance (with wall heat)", std::abs(meas.energyBalanceError), 1e-12);
    check(std::abs(meas.momentumBalanceError) < 1e-12, "axial momentum balance (with wall shear)", std::abs(meas.momentumBalanceError), 1e-12);
    // 3b (docs/LEDGER.md, L4c; stated 29 November 2026, about 22:37 CST, before the code): the booked inlet and outlet
    // energy integrals, convective and viscous, with the wall heat's, are the change of the gas's energy over the 200
    // steps, within 1e-10 of the largest of the terms. Here the plate is closed (no inlet), the outlet carries
    // convection, conduction and viscous work, and the walls conduct.
    {
      const auto& a = meas.integrals;
      const auto& b = meas0.integrals;
      const double inlet = a.inletEnergy - b.inletEnergy, outlet = a.outletEnergy - b.outletEnergy, wall = a.wallHeat - b.wallHeat;
      const double change = meas.energy - meas0.energy, scale = std::max({std::abs(inlet), std::abs(outlet), std::abs(wall), std::abs(change)});
      std::printf("  energy over the run: inlet %.6e J, outlet %.6e J, wall heat %.6e J, change of the gas's %.6e J\n", inlet, outlet, wall, change);
      check(std::abs(inlet - outlet + wall - change) <= 1e-10 * scale, "3b. inlet - outlet + wall heat against the gas's energy change",
            std::abs(inlet - outlet + wall - change) / scale, 1e-10);
    }
  }
  std::printf("4. wall-clustered rings, radial stretching b = 2\n");
  {
    const double b = 2;
    Flow flow(fieldDefinition(field, medium, fits, 64, 16, b));
    const auto& m = flow.mesh();
    double volume = 0, exactVolume = 0, areaWorst = 0;
    for (const auto& c : m.cells) volume += c.volume;
    for (int i = 0; i <= m.nz; ++i) {
      double r = field.radius(field.length * i / m.nz), area = 0;
      for (int j = 0; j < m.nr; ++j) area += m.axialArea(i, j);
      areaWorst = std::max(areaWorst, std::abs(area / (pi * r * r) - 1));
      if (i < m.nz) {
        double r1 = field.radius(field.length * (i + 1) / m.nz);
        exactVolume += pi * m.dz / 3 * (r * r + r * r1 + r1 * r1);
      }
    }
    std::printf("  64x16: wall ring %.4f, axis ring %.4f of the equal height\n", (1 - m.fraction[m.nr - 1]) * m.nr, m.fraction[1] * m.nr);
    check(std::abs(volume / exactVolume - 1) < 1e-13, "4a. total cell volume against the duct", std::abs(volume / exactVolume - 1), 1e-13);
    check(areaWorst < 1e-13, "4a. axial-face areas against pi R^2 (worst column)", areaWorst, 1e-13);
    operatorOrder(b, "4b. ");
    pipeDecay(b, "4c. ");
  }
  belowFloor();
  std::printf("%d failures\n", failures);
  return failures == 0 ? 0 : 1;
}
