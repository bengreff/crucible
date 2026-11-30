// Checks of route R, our own stiff integrator (adapters/chem_integrator.hpp; docs/evidence/CHEM_INTEGRATOR.md section 3,
// stated in c97aaed before this code was written):
//   R0'. RODAS3's observed local order on y' = -y^3: z_new 3.7 to 4.3, the estimate K_4 2.7 to 3.3 (last two halvings).
//        (R0, on y' = -y^2, failed in run 1: a gamma 1/2 linearly implicit step integrates it exactly.)
//   R1. Sampled rich mixing-layer and ignition-delay states against CVODES at rtol 1e-10, atol 1e-20: |dT| <= 100 rtol T,
//       |dY_k| <= 100 (rtol |Y_k| + atol) for every species (rtol 1e-6, atol 1e-12). Working CVODES reported beside it.
//   R2. Elements within 1e-14 of the start, |u_end - u_0| <= 1e-12 c_v T_0, on route R's unclipped end state.
//   R3. Sub-steps (median, largest), rejections, refusals by cause; refusals at most 1% of the samples.
//   R4. (with a dump file argument) the same on tier 1's dumped CVODES start states (FALLBACKDUMP), per reason.
//   R6. A duct: rich H2/O2 columns at 1,500 K go to route R (none to CVODES); on against off within 100 (rtol + atol) rho.
// R5 (chemistry_skip and chemistry_pair unchanged) is a diff of their output, run outside this program.
//
// Usage: crucible_chem_integrator_tests [dump.csv ...]
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "adapters/chem_integrator.hpp"
#include "adapters/reacting_flow.hpp"
#include "adapters/reaction.hpp"
#include "core/flow.hpp"

using namespace crucible;
namespace r3 = crucible::thermo::rodas3;

namespace {

int failures = 0;
void check(bool ok, const char* what, double value, double limit) {
  std::printf("  %-84s %.3e (limit %.1e)  %s\n", what, value, limit, ok ? "ok" : "FAIL");
  if (!ok) ++failures;
}

constexpr double kRtol = 1e-6, kAtol = 1e-12, kMultiple = 100;
int gScheme = 3;      // --scheme 4: RODAS4 (amendment A2), with R0' at order 4
int gCap = 500;       // --cap N: route R's attempt cap in R1 to R4 (reported only; 500 as registered)
double gTighten = 1;  // --tighten f: route R at rtol / f, atol / f in R1 to R4 (reported only; the bars stay at kRtol, kAtol)
constexpr double p0 = 101325;

std::size_t index(const Medium& medium, const char* s) {
  for (std::size_t k = 0; k < medium.size(); ++k)
    if (medium.species()[k].name == s) return k;
  throw std::runtime_error(std::string("missing species ") + s);
}

// R0': y' = -y^3 from y(0) = 1, exact (1 + 2t)^(-1/2).
struct Scalar {
  bool rates(const double* z, double* f) { f[0] = -z[0] * z[0] * z[0]; return true; }
  bool jacobian(const double* z, double* j, double* f) { j[0] = -3 * z[0] * z[0]; f[0] = -z[0] * z[0] * z[0]; return true; }
  bool energy(const double*, double& u, double& cv) { u = 0, cv = 1; return true; }
};

void coefficients() {
  std::printf("R0': RODAS%d's observed local order on y' = -y^3\n", gScheme);
  Scalar s;
  r3::Work w;
  const double hs[4] = {0.1, 0.05, 0.025, 0.0125};
  double en[4], ee[4];
  for (int i = 0; i < 4; ++i) {
    double z = 1;
    s.jacobian(&z, w.jac, w.f0);
    const auto r = gScheme == 4 ? r3::step4(s, 1, &z, hs[i], w) : r3::step(s, 1, &z, hs[i], w);
    if (r != r3::Refusal::None) throw std::runtime_error("R0 step failed");
    en[i] = std::abs(w.zn[0] - 1 / std::sqrt(1 + 2 * hs[i]));
    ee[i] = std::abs(w.err[0]);
    std::printf("  RODAS%d, h %.4f: |z_new - exact| %.6e, |estimate| %.6e\n", gScheme, hs[i], en[i], ee[i]);
  }
  const double p = gScheme == 4 ? 4 : 3;  // the scheme's order: local orders p + 1 and p
  for (int i = 1; i < 3; ++i) {
    const double pn = std::log2(en[i] / en[i + 1]), pe = std::log2(ee[i] / ee[i + 1]);
    char what[128];
    std::snprintf(what, sizeof what, "R0' z_new's local order, h %.4f to %.4f (%.1f to %.1f)", hs[i], hs[i + 1], p + 0.7, p + 1.3);
    check(pn >= p + 0.7 && pn <= p + 1.3, what, pn, p + 1.3);
    std::snprintf(what, sizeof what, "R0' the estimate's order, h %.4f to %.4f (%.1f to %.1f)", hs[i], hs[i + 1], p - 0.3, p + 0.3);
    check(pe >= p - 0.3 && pe <= p + 0.3, what, pe, p + 0.3);
  }
}

struct Tally {
  long n = 0, refused = 0, refFailed = 0, accepted = 0, rejected = 0;
  std::vector<int> subs;
  std::vector<double> cvSteps;  // working CVODES's internal steps per update
  std::vector<double> ratioT, ratioY;  // route R's error over the bar's unit (rtol T; rtol |Y| + atol)
  double worstT = 0, worstY = 0, worstE = 0, worstU = 0;
  double cvT = 0, cvY = 0, cvE = 0, cvU = 0;  // working CVODES by the same measures
  std::array<long, r3::kRefusals> causes{};
  std::string worstAt;
};

struct Integrators {
  thermo::ReactionSource& source;
  thermo::StiffIntegrator stiff;
  thermo::ReactionStep ref, work;
  explicit Integrators(thermo::ReactionSource& s)
      : source(s), stiff(s, kRtol / gTighten, kAtol / gTighten), ref(s, 1e-10, 1e-20), work(s, kRtol, kAtol) {
    stiff.control().scheme = gScheme;
    stiff.control().maxAttempts = gCap;
  }
};

void compare(Integrators& in, double rho, const std::vector<double>& z0, double dt, Tally& t, const char* label) {
  auto& source = in.source;
  const std::size_t ns = source.nSpecies();
  ++t.n;
  std::vector<double> zr = z0, zw = z0, zs = z0;
  try {
    in.ref.advance(rho, zr.data(), dt);
    in.work.advance(rho, zw.data(), dt);
    t.cvSteps.push_back(static_cast<double>(in.work.steps()));
  } catch (const std::exception& e) {
    ++t.refFailed;
    std::printf("  reference failed (%s): %s T %.1f rho %.3e dt %.0e\n", e.what(), label, z0[0], rho, dt);
    return;
  }
  const auto res = in.stiff.advance(rho, zs.data(), dt);
  if (!res.ok()) {
    ++t.refused;
    ++t.causes[static_cast<std::size_t>(res.refusal)];
    std::printf("  refused (%s): %s T %.1f rho %.3e dt %.0e\n", r3::refusalName(static_cast<std::size_t>(res.refusal)), label, z0[0], rho, dt);
    return;
  }
  t.accepted += res.accepted, t.rejected += res.rejected;
  t.subs.push_back(res.accepted + res.rejected);
  std::size_t worstK = 0;
  auto errors = [&](const std::vector<double>& z, double& eT, double& eY) {
    eT = std::abs(z[0] - zr[0]) / (kRtol * zr[0]);
    eY = 0;
    for (std::size_t k = 0; k < ns; ++k) {
      const double e = std::abs(z[k + 1] - zr[k + 1]) / (kRtol * std::abs(zr[k + 1]) + kAtol);
      if (e > eY) eY = e, worstK = k;
    }
  };
  auto conservation = [&](const std::vector<double>& z, double& eE, double& eU) {
    const auto a = source.elementMassFractions(z0.data() + 1), b = source.elementMassFractions(z.data() + 1);
    eE = 0;
    for (std::size_t m = 0; m < a.size(); ++m) eE = std::max(eE, std::abs(a[m] - b[m]));
    const double u0 = source.internalEnergy(z0[0], rho, z0.data() + 1), cv0 = source.cv(z0[0], rho, z0.data() + 1);
    eU = std::abs(source.internalEnergy(z[0], rho, z.data() + 1) - u0) / (cv0 * z0[0]);
  };
  double eT, eY, eE, eU;
  errors(zs, eT, eY);
  conservation(zs, eE, eU);
  t.ratioT.push_back(eT), t.ratioY.push_back(eY);
  if (std::max(eT, eY) > std::max(t.worstT, t.worstY)) {
    char at[200];
    std::snprintf(at, sizeof at, "%s T0 %.1f rho %.3e dt %.0e (dT %.3e K; Y_%s ref %.3e, start %.3e, dY %.3e; %d attempts)", label, z0[0], rho,
                  dt, zs[0] - zr[0], source.speciesName(worstK).c_str(), zr[worstK + 1], z0[worstK + 1], zs[worstK + 1] - zr[worstK + 1],
                  res.accepted + res.rejected);
    t.worstAt = at;
  }
  t.worstT = std::max(t.worstT, eT), t.worstY = std::max(t.worstY, eY);
  t.worstE = std::max(t.worstE, eE), t.worstU = std::max(t.worstU, eU);
  errors(zw, eT, eY);
  conservation(zw, eE, eU);
  t.cvT = std::max(t.cvT, eT), t.cvY = std::max(t.cvY, eY), t.cvE = std::max(t.cvE, eE), t.cvU = std::max(t.cvU, eU);
}

double median(std::vector<double> v) {
  if (v.empty()) return 0;
  std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(v.size() / 2), v.end());
  return v[v.size() / 2];
}

void report(const char* name, const Tally& t) {
  std::vector<double> subs(t.subs.begin(), t.subs.end());
  const double maxSubs = subs.empty() ? 0 : *std::max_element(subs.begin(), subs.end());
  std::printf("  %s: %ld samples, %ld integrated by route R, %ld refused, %ld reference failures; sub-steps accepted %ld, "
              "rejected %ld, attempts per update median %.0f, largest %.0f\n",
              name, t.n, static_cast<long>(t.subs.size()), t.refused, t.refFailed, t.accepted, t.rejected, median(subs), maxSubs);
  for (std::size_t r = 1; r < r3::kRefusals; ++r)
    if (t.causes[r]) std::printf("    refused by %s: %ld\n", r3::refusalName(r), t.causes[r]);
  std::vector<double> cvs = t.cvSteps;
  std::printf("  reported: working CVODES internal steps per update, median %.0f, largest %.0f\n", median(cvs),
              cvs.empty() ? 0.0 : *std::max_element(cvs.begin(), cvs.end()));
  std::printf("  reported: route R's error over the bar's unit, median T %.3e, Y %.3e; worst at %s\n", median(t.ratioT),
              median(t.ratioY), t.worstAt.c_str());
  std::printf("  reported: working CVODES (1e-6, 1e-12) by the same measures: T %.3e, Y %.3e (units of rtol T; rtol |Y| + atol); "
              "elements %.3e, energy %.3e\n", t.cvT, t.cvY, t.cvE, t.cvU);
  char what[160];
  std::snprintf(what, sizeof what, "R1 %s: largest |dT| / (rtol T_ref)", name);
  check(t.worstT <= kMultiple, what, t.worstT, kMultiple);
  std::snprintf(what, sizeof what, "R1 %s: largest |dY_k| / (rtol |Y_k,ref| + atol)", name);
  check(t.worstY <= kMultiple, what, t.worstY, kMultiple);
  std::snprintf(what, sizeof what, "R2 %s: largest element mass-fraction change", name);
  check(t.worstE <= 1e-14, what, t.worstE, 1e-14);
  std::snprintf(what, sizeof what, "R2 %s: largest |u_end - u_0| / (c_v T_0)", name);
  check(t.worstU <= 1e-12, what, t.worstU, 1e-12);
  std::snprintf(what, sizeof what, "R3 %s: refused share", name);
  const double share = t.n ? static_cast<double>(t.refused) / static_cast<double>(t.n) : 0;
  check(share <= 0.01, what, share, 0.01);
}

// R1 to R3 on the sampled states (CHEM_INTEGRATOR.md section 3).
void samples(const std::string& name) {
  std::printf("%s, R1 to R3: sampled states\n", name.c_str());
  thermo::ReactionSource source(name);
  const Medium medium = source.medium();
  const std::size_t ns = source.nSpecies(), h2 = index(medium, "H2"), o2 = index(medium, "O2");
  Integrators in(source);
  Tally fresh, burnt, between;
  for (double fH : {0.2, 0.3, 0.5, 0.7, 0.9, 0.99, 0.9998})
    for (double rho : {1.5e-4, 0.03, 0.5, 3.0}) {
      std::vector<double> yf(ns, 0.0);
      yf[h2] = fH, yf[o2] = 1 - fH;
      char label[64];
      std::snprintf(label, sizeof label, "f_H %.4g", fH);
      auto burn = [&](double T) {
        std::vector<double> z(ns + 1);
        z[0] = T;
        std::copy(yf.begin(), yf.end(), z.begin() + 1);
        source.equilibrateTV(rho, z.data());
        z[0] = T;
        return z;
      };
      for (double dt : {1e-7, 1e-6, 1e-5}) {
        for (double T : {300.0, 700.0, 1000.0, 1300.0}) {
          std::vector<double> z(ns + 1);
          z[0] = T;
          std::copy(yf.begin(), yf.end(), z.begin() + 1);
          compare(in, rho, z, dt, fresh, label);
        }
        for (double T : {1500.0, 2500.0, 3400.0}) compare(in, rho, burn(T), dt, burnt, label);
        for (double T : {1000.0, 2000.0}) {
          auto z = burn(T);
          for (std::size_t k = 0; k < ns; ++k) z[k + 1] = 0.5 * (z[k + 1] + yf[k]);
          compare(in, rho, z, dt, between, label);
        }
      }
    }
  report("fresh (ignition delay)", fresh);
  report("burnt (equilibrium)", burnt);
  report("between (half fresh, half burnt)", between);
}

// R4: tier 1's dumped start states (FALLBACKDUMP: reason, time_s, dt_s, rho, e, T, then every Y in the flow's order).
void replay(const std::string& mechanism, const std::vector<std::string>& files) {
  std::printf("%s, R4: the replay on dumped states\n", mechanism.c_str());
  thermo::ReactionSource source(mechanism);
  const std::size_t ns = source.nSpecies();
  Integrators in(source);
  std::array<Tally, thermo::kFallbackReasons> byReason;
  Tally all;
  for (const auto& file : files) {
    std::ifstream f(file);
    if (!f) throw std::runtime_error("cannot read " + file);
    std::string line;
    std::getline(f, line);
    std::vector<std::string> head;
    {
      std::stringstream ss(line);
      std::string c;
      while (std::getline(ss, c, ',')) head.push_back(c);
    }
    if (head.size() != 6 + ns) throw std::runtime_error(file + ": the columns do not match the mechanism's species");
    for (std::size_t k = 0; k < ns; ++k)
      if (head[6 + k] != "Y_" + source.speciesName(k)) throw std::runtime_error(file + ": column " + head[6 + k] + " out of order");
    while (std::getline(f, line)) {
      if (line.empty()) continue;
      std::stringstream ss(line);
      std::string c;
      std::vector<double> v;
      while (std::getline(ss, c, ',')) v.push_back(std::stod(c));
      if (v.size() != 6 + ns) continue;
      const auto reason = static_cast<std::size_t>(v[0]);
      std::vector<double> z(ns + 1);
      z[0] = v[5];
      std::copy(v.begin() + 6, v.end(), z.begin() + 1);
      const std::string label = std::string("dump reason ") + thermo::ReactingFlow::fallbackReasonName(reason);
      Tally one;
      compare(in, v[3], z, v[2], one, label.c_str());
      for (Tally* t : {&byReason[reason], &all}) {
        t->n += one.n, t->refused += one.refused, t->refFailed += one.refFailed;
        t->accepted += one.accepted, t->rejected += one.rejected;
        t->subs.insert(t->subs.end(), one.subs.begin(), one.subs.end());
        t->cvSteps.insert(t->cvSteps.end(), one.cvSteps.begin(), one.cvSteps.end());
        t->ratioT.insert(t->ratioT.end(), one.ratioT.begin(), one.ratioT.end());
        t->ratioY.insert(t->ratioY.end(), one.ratioY.begin(), one.ratioY.end());
        if (std::max(one.worstT, one.worstY) > std::max(t->worstT, t->worstY)) t->worstAt = one.worstAt;
        t->worstT = std::max(t->worstT, one.worstT), t->worstY = std::max(t->worstY, one.worstY);
        t->worstE = std::max(t->worstE, one.worstE), t->worstU = std::max(t->worstU, one.worstU);
        t->cvT = std::max(t->cvT, one.cvT), t->cvY = std::max(t->cvY, one.cvY);
        t->cvE = std::max(t->cvE, one.cvE), t->cvU = std::max(t->cvU, one.cvU);
        for (std::size_t r = 0; r < r3::kRefusals; ++r) t->causes[r] += one.causes[r];
      }
    }
  }
  for (std::size_t r = 0; r < byReason.size(); ++r)
    if (byReason[r].n) report(thermo::ReactingFlow::fallbackReasonName(r), byReason[r]);
  report("all dumped rows", all);
}

// R6: the route in the engine.
void duct(const std::string& name) {
  std::printf("%s, R6: the duct\n", name.c_str());
  thermo::ReactionSource source(name);
  Medium medium = source.medium();
  const auto fits = thermo::transportFits(name);
  medium.setTransport(fits);
  const std::size_t ns = medium.size(), n2 = index(medium, "N2");
  Definition def;
  def.experiment = Case::UniformDuct;
  def.nz = 16; def.nr = 4; def.length = 0.04; def.inletRadius = def.exitRadius = def.throatRadius = 0.005;
  def.species = medium.species();
  def.composition.assign(ns, 0.0);
  def.composition[n2] = 1;
  def.totalPressure = def.backPressure = p0;
  def.transport = fits;
  def.wallSlip = true; def.wallTemperature = 0;
  Mesh mesh(def);
  std::vector<Primitive> cells(mesh.cells.size());
  std::vector<double> ys(mesh.cells.size() * ns);
  for (std::size_t q = 0; q < mesh.cells.size(); ++q) {
    const int c = std::min(15, static_cast<int>(mesh.cells[q].z / (def.length / def.nz)));
    std::vector<double> y(ns, 0.0);
    if (c < 8) y = source.massFractions("H2:0.6, O2:0.2, N2:0.2");
    else y[n2] = 1;
    const double t = c < 8 ? 1500 : 300;
    std::copy(y.begin(), y.end(), ys.begin() + static_cast<std::ptrdiff_t>(q * ns));
    cells[q] = {p0 / (medium.gasConstant(y.data()) * t), 0, 0, p0};
  }
  Flow on(def), off(def);
  for (Flow* f : {&on, &off}) f->setInitialState(cells, ys);
  thermo::ReactingFlow a(on, name, 2, kRtol, kAtol, thermo::Chemistry::FiniteRate);
  thermo::ReactingFlow b(off, name, 2, kRtol, kAtol, thermo::Chemistry::FiniteRate);
  a.setStiffRoute(true, gScheme);
  a.react(1e-6);
  b.react(1e-6);
  const auto& sa = a.stats();
  const auto& sb = b.stats();
  std::printf("%s", a.fallbackReport(0).c_str());
  std::printf("  on: route R %ld (%ld sub-steps, %ld rejected), CVODES %ld, skipped %ld; off: CVODES %ld, skipped %ld\n", sa.routeStiff,
              sa.routeStiffSubsteps, sa.routeStiffRejected, sa.integratedCells, sa.skippedCells, sb.integratedCells, sb.skippedCells);
  const bool counts = sa.routeStiff == 32 && sa.integratedCells == 0 && sb.integratedCells == 32;
  check(counts, "R6 the counts (1 = differ)", counts ? 0 : 1, 0);
  const auto& pa = on.partialDensities();
  const auto& pb = off.partialDensities();
  double gap = 0;
  for (std::size_t q = 0; q < cells.size(); ++q)
    for (std::size_t k = 0; k < ns; ++k) gap = std::max(gap, std::abs(pa[q * ns + k] - pb[q * ns + k]) / on.state()[q][0]);
  check(gap <= kMultiple * (kRtol + kAtol), "R6 on against off: largest partial density gap / rho", gap, kMultiple * (kRtol + kAtol));
}

// Diagnosis (not a registered check): route R's variants on single states, against the reference.
void diagnose(const std::string& name) {
  std::printf("%s, diagnosis: route R's variants on single states\n", name.c_str());
  thermo::ReactionSource source(name);
  const Medium medium = source.medium();
  const std::size_t ns = source.nSpecies(), h2 = index(medium, "H2"), o2 = index(medium, "O2"), ho2 = index(medium, "HO2");
  struct Case { const char* kind; double fH, T, rho, dt; };
  for (const Case& c : {Case{"burnt", 0.7, 3400, 0.5, 1e-6}, Case{"fresh", 0.99, 1300, 0.5, 1e-5}, Case{"burnt", 0.3, 2500, 3.0, 1e-5}}) {
    std::vector<double> z(ns + 1, 0.0);
    z[0] = c.T, z[1 + h2] = c.fH, z[1 + o2] = 1 - c.fH;
    if (std::string(c.kind) == "burnt") {
      source.equilibrateTV(c.rho, z.data());
      z[0] = c.T;
    }
    std::vector<double> f(ns + 1);
    source.rates(c.rho, z.data(), f.data());
    thermo::ReactionStep ref(source, 1e-10, 1e-20);
    auto zr = z;
    ref.advance(c.rho, zr.data(), c.dt);
    std::printf("  %s f_H %.4g T %.0f rho %.3g dt %.0e: start Y_HO2 %.6e (dY_HO2/dt %.3e, dT/dt %.3e), reference %.6e (T %.6f)\n", c.kind,
                c.fH, c.T, c.rho, c.dt, z[1 + ho2], f[1 + ho2], f[0], zr[1 + ho2], zr[0]);
    struct Variant { const char* what; bool energy, elements; double first; };
    for (const Variant& v : {Variant{"as built", true, true, 0}, Variant{"no element projection", true, false, 0},
                             Variant{"no energy projection", false, true, 0}, Variant{"neither", false, false, 0},
                             Variant{"first h 1e-12 s", true, true, 1e-12}}) {
      thermo::StiffIntegrator s(source, kRtol, kAtol);
      s.control().projectEnergy = v.energy, s.control().projectElements = v.elements, s.control().firstStep = v.first;
      auto zs = z;
      const auto res = s.advance(c.rho, zs.data(), c.dt);
      double worst = 0;
      std::size_t wk = 0;
      for (std::size_t k = 0; k < ns; ++k) {
        const double e = std::abs(zs[k + 1] - zr[k + 1]) / (kRtol * std::abs(zr[k + 1]) + kAtol);
        if (e > worst) worst = e, wk = k;
      }
      std::printf("    %-22s %s, %d accepted, %d rejected: Y_HO2 %.6e, T %.6f; worst Y_%s over its unit %.3e\n", v.what,
                  res.ok() ? "ok" : r3::refusalName(static_cast<std::size_t>(res.refusal)), res.accepted, res.rejected, zs[1 + ho2], zs[0],
                  source.speciesName(wk).c_str(), worst);
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc > 1 && std::string(argv[1]) == "--diagnose") {
      diagnose(CRUCIBLE_SOURCE_DIR "/tools/mechanisms/h2o2_highT.yaml");
      return 0;
    }
    if (argc > 2 && std::string(argv[1]) == "--scheme") {
      gScheme = std::stoi(argv[2]);
      if (gScheme != 3 && gScheme != 4) throw std::invalid_argument("--scheme takes 3 or 4");
      std::printf("route R with RODAS%d\n", gScheme);
      argv += 2, argc -= 2;
    }
    if (argc > 2 && std::string(argv[1]) == "--cap") {
      gCap = std::stoi(argv[2]);
      std::printf("route R's attempt cap %d (--cap; reported only)\n", gCap);
      argv += 2, argc -= 2;
    }
    if (argc > 2 && std::string(argv[1]) == "--tighten") {
      gTighten = std::stod(argv[2]);
      std::printf("route R at rtol %.1e, atol %.1e (--tighten %g; reported only)\n", kRtol / gTighten, kAtol / gTighten, gTighten);
      argv += 2, argc -= 2;
    }
    coefficients();
    const std::string tier1 = CRUCIBLE_SOURCE_DIR "/tools/mechanisms/h2o2_highT.yaml";
    for (const std::string name : {tier1, std::string("h2o2.yaml")}) {
      duct(name);
      samples(name);
    }
    if (argc > 1) replay(tier1, std::vector<std::string>(argv + 1, argv + argc));
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
  std::printf("%d failures\n", failures);
  return failures == 0 ? 0 : 1;
}
