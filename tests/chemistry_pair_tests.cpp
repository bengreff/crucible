// Verification of routes I and P (ReactingFlow::setPairRoutes, PairRuntime; docs/evidence/TABLE_ALL.md, sections 2 and
// 3). The gates were stated in TABLE_ALL.md (08d6f32) before this code was written:
//   I1. A duct as in chemistry_skip 4 (both mechanisms): columns 0-3 N2 at 300 K with Y_H2 -1e-15, Y_O2 -1e-15 and
//       Y_H -1e-16; 4-7 N2 at 1500 K with Y_H2 -1e-15; 8-9 X_H2 0.5 and N2 with Y_O2 -1e-15 at 300 K; 10-11 the same
//       at 800 K; 12-15 pure N2 at 300 K. One reaction substep of 1e-6 s with the routes on and one with them off.
//       (a) Routes on: route I 32 (columns 0-7), route P for H2/H 16 (8-11), skipped 16 (12-15), integrated 0; off:
//           skipped 16, integrated 48.
//       (b) Columns 0-7: partial densities and conserved state on against off bit for bit.
//   P1. Each mechanism's pairs: route P on for H2/H with 2 H + M <=> H2 + M and 2 H + H2 <=> 2 H2, and for O2/O with
//       2 O + M <=> O2 + M.
//   P2. Route P against ReactionStep (CVODES, the full mechanism) at rtol 1e-10, atol 1e-20 on sampled states: X = H
//       and O; T 300 to 4000 K (10); rho 1e-3 to 10 kg/m3 (5); N2 mass fraction 0 and 0.5; start Y_X 0, 1e-15, 1e-10,
//       0.01, half Y_X,eq and Y_X,eq + (Y_X,max - Y_X,eq)/2 (equilibrateTV at the start T and rho); dt 1e-7, 1e-5,
//       1e-3 s.
//       (a) |Y_k,route - Y_k,ref| <= 1e-6 max(Y_X,ref, Y_X,start) + 1e-16 for X and X2;
//       (b) |T_route - T_ref| <= 1e-6 T_ref;
//       (c) the inert species' Y unchanged bit for bit, the X atoms conserved to 1e-14 relative;
//       (d) no sample hits the sub-step cap or leaves the temperature range;
//       (e) I1's columns 8-11: every partial density on against off within 1e-14 of the cell's density.
//       Reported, not gated: tier 1's CVODES (rtol 1e-6, atol 1e-12) by the same measures, and the sub-step counts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

#include "adapters/reacting_flow.hpp"
#include "adapters/reaction.hpp"
#include "core/flow.hpp"
#include "core/manifold_runtime.hpp"

using namespace crucible;

namespace {

int failures = 0;
void check(bool ok, const char* what, double value, double limit) {
  std::printf("  %-78s %.3e (limit %.1e)  %s\n", what, value, limit, ok ? "ok" : "FAIL");
  if (!ok) ++failures;
}

constexpr double p0 = 101325;

std::size_t index(const Medium& medium, const char* s) {
  for (std::size_t k = 0; k < medium.size(); ++k)
    if (medium.species()[k].name == s) return k;
  throw std::runtime_error(std::string("missing species ") + s);
}

// C1 and C2 (TABLE_ALL.md, "Cover 2", stated before this code; NOT BUILT when written): route C's construction check,
// and a duct with columns 0-3 X_H2 0.2, X_O2 0.1 and N2 at 300 K, 4-7 the same at 450 K, 8-11 at 600 K, each with
// Y_H 1e-15 and Y_OH 1e-15, and 12-15 pure N2 at 300 K. (a) Routes on: route C 32 (columns 0-7), integrated 16
// (8-11), skipped 16; off: skipped 16, integrated 48. (b) Columns 0-7 within 1e-13 of the density of the off result.
// (c) Columns 8-11 bit for bit.
void coldMix(const std::string& name) {
  std::printf("%s, C1 and C2: route C\n", name.c_str());
  thermo::ReactionSource source(name);
  Medium medium = source.medium();
  const auto fits = thermo::transportFits(name);
  medium.setTransport(fits);
  const std::size_t ns = medium.size();
  const std::size_t h = index(medium, "H"), oh = index(medium, "OH"), n2 = index(medium, "N2");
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
  std::vector<int> column(mesh.cells.size());
  for (std::size_t q = 0; q < mesh.cells.size(); ++q) {
    const int c = std::min(15, static_cast<int>(mesh.cells[q].z / (def.length / def.nz)));
    column[q] = c;
    std::vector<double> y;
    if (c >= 12) {
      y.assign(ns, 0.0);
      y[n2] = 1;
    } else {
      y = source.massFractions("H2:0.2, O2:0.1, N2:0.7");
      y[h] = 1e-15, y[oh] = 1e-15;
      y[n2] -= 2e-15;
    }
    const double t = c < 4 ? 300 : c < 8 ? 450 : c < 12 ? 600 : 300;
    std::copy(y.begin(), y.end(), ys.begin() + static_cast<std::ptrdiff_t>(q * ns));
    cells[q] = {p0 / (medium.gasConstant(y.data()) * t), 0, 0, p0};
  }
  Flow on(def), off(def);
  for (Flow* f : {&on, &off}) f->setInitialState(cells, ys);
  thermo::ReactingFlow a(on, name, 2, 1e-6, 1e-12, thermo::Chemistry::FiniteRate);
  thermo::ReactingFlow b(off, name, 2, 1e-6, 1e-12, thermo::Chemistry::FiniteRate);
  a.setPairRoutes(true);
  std::printf("  %s\n", a.pairNote().c_str());
  check(a.coldMixRoute(), "C1 route C's construction check (1 = on)", a.coldMixRoute() ? 1 : 0, 1);
  a.react(1e-6);
  b.react(1e-6);
  const auto& sa = a.stats();
  const auto& sb = b.stats();
  std::printf("  routes on: route C %ld, inert %ld, pair %ld, skipped %ld, integrated %ld; off: skipped %ld, integrated %ld\n",
              sa.routeColdMix, sa.routeInert, sa.routePair[0] + sa.routePair[1], sa.skippedCells, sa.integratedCells, sb.skippedCells,
              sb.integratedCells);
  const bool counts = sa.routeColdMix == 32 && sa.integratedCells == 16 && sa.skippedCells == 16 && sb.skippedCells == 16 &&
                      sb.integratedCells == 48;
  check(counts, "C2(a) the counts (1 = differ)", counts ? 0 : 1, 0);
  const auto& pa = on.partialDensities();
  const auto& pb = off.partialDensities();
  bool same = true;
  double gap = 0;
  for (std::size_t q = 0; q < cells.size(); ++q) {
    const std::size_t o = q * ns;
    if (column[q] < 8)
      for (std::size_t k = 0; k < ns; ++k) gap = std::max(gap, std::abs(pa[o + k] - pb[o + k]) / on.state()[q][0]);
    if (column[q] >= 8 && column[q] < 12 && std::memcmp(pa.data() + o, pb.data() + o, ns * sizeof(double)) != 0) same = false;
  }
  check(gap <= 1e-13, "C2(b) columns 0-7 on against off: largest partial density gap / rho", gap, 1e-13);
  check(same, "C2(c) columns 8-11 on against off bit for bit (1 = differ)", same ? 0 : 1, 0);
}

// I1: the duct.
void duct(const std::string& name) {
  std::printf("%s, I1 and P2(e): the duct\n", name.c_str());
  thermo::ReactionSource source(name);
  Medium medium = source.medium();
  const auto fits = thermo::transportFits(name);
  medium.setTransport(fits);
  const std::size_t ns = medium.size();
  const std::size_t h2 = index(medium, "H2"), h = index(medium, "H"), o2 = index(medium, "O2"), n2 = index(medium, "N2");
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
  std::vector<int> column(mesh.cells.size());
  for (std::size_t q = 0; q < mesh.cells.size(); ++q) {
    const int c = std::min(15, static_cast<int>(mesh.cells[q].z / (def.length / def.nz)));
    column[q] = c;
    std::vector<double> y;
    if (c < 8 || c >= 12) {
      y.assign(ns, 0.0);
      y[n2] = 1;
      if (c < 4) y[h2] = -1e-15, y[o2] = -1e-15, y[h] = -1e-16, y[n2] = 1 + 2e-15 + 1e-16;
      else if (c < 8) y[h2] = -1e-15, y[n2] = 1 + 1e-15;
    } else {
      y = source.massFractions("H2:0.5, N2:0.5");
      y[o2] = -1e-15;
      y[n2] += 1e-15;
    }
    const double t = c < 4 ? 300 : c < 8 ? 1500 : c < 10 ? 300 : c < 12 ? 800 : 300;
    std::copy(y.begin(), y.end(), ys.begin() + static_cast<std::ptrdiff_t>(q * ns));
    cells[q] = {p0 / (medium.gasConstant(y.data()) * t), 0, 0, p0};
  }
  Flow on(def), off(def);
  for (Flow* f : {&on, &off}) f->setInitialState(cells, ys);
  thermo::ReactingFlow a(on, name, 2, 1e-6, 1e-12, thermo::Chemistry::FiniteRate);
  thermo::ReactingFlow b(off, name, 2, 1e-6, 1e-12, thermo::Chemistry::FiniteRate);
  a.setPairRoutes(true);
  std::printf("  %s\n", a.pairNote().c_str());
  a.react(1e-6);
  b.react(1e-6);
  const auto& sa = a.stats();
  const auto& sb = b.stats();
  std::printf("  routes on: inert %ld, pair H2/H %ld, O2/O %ld, sent on %ld, skipped %ld, integrated %ld; off: skipped %ld, "
              "integrated %ld\n", sa.routeInert, sa.routePair[0], sa.routePair[1], sa.routePairCap, sa.skippedCells,
              sa.integratedCells, sb.skippedCells, sb.integratedCells);
  const bool counts = sa.routeInert == 32 && sa.routePair[0] == 16 && sa.routePair[1] == 0 && sa.routePairCap == 0 &&
                      sa.skippedCells == 16 && sa.integratedCells == 0 && sb.skippedCells == 16 && sb.integratedCells == 48;
  check(counts, "I1(a) the counts (1 = differ)", counts ? 0 : 1, 0);
  const auto& pa = on.partialDensities();
  const auto& pb = off.partialDensities();
  bool same = true;
  double gap = 0;
  for (std::size_t q = 0; q < cells.size(); ++q) {
    const std::size_t o = q * ns;
    if (column[q] < 8 && (std::memcmp(pa.data() + o, pb.data() + o, ns * sizeof(double)) != 0 ||
                          std::memcmp(on.state()[q].data(), off.state()[q].data(), sizeof(on.state()[q])) != 0))
      same = false;
    if (column[q] >= 8 && column[q] < 12)
      for (std::size_t k = 0; k < ns; ++k) gap = std::max(gap, std::abs(pa[o + k] - pb[o + k]) / on.state()[q][0]);
  }
  check(same, "I1(b) columns 0-7 on against off bit for bit (1 = differ)", same ? 0 : 1, 0);
  check(gap <= 1e-14, "P2(e) columns 8-11 on against off: largest partial density gap / rho", gap, 1e-14);
}

// P1 and P2: route P on sampled states.
void samples(const std::string& name) {
  std::printf("%s, P1 and P2: route P against CVODES\n", name.c_str());
  thermo::ReactionSource source(name);
  const Medium medium = source.medium();
  const std::size_t ns = medium.size(), n2 = index(medium, "N2");
  for (const auto& [molecule, atom] : {std::pair{"H2", "H"}, std::pair{"O2", "O"}}) {
    const auto found = source.pairReactions(molecule, atom);
    std::vector<std::string> got;
    for (const auto& r : found.reactions) got.push_back(r.equation);
    std::string list;
    for (const auto& g : got) list += (list.empty() ? "" : ", ") + g;
    std::printf("  %s/%s: %s%s%s\n", molecule, atom, found.ok ? "" : "off: ", found.ok ? list.c_str() : found.why.c_str(),
                found.ok ? "" : "");
    // Cantera prints 2 H + H2 <=> 2 H2 as 2 H + H2 <=> H2 + H2 (run 1, TABLE_ALL.md section 4).
    const std::vector<std::string> want = std::string(atom) == "H" ? std::vector<std::string>{"2 H + M <=> H2 + M", "2 H + H2 <=> H2 + H2"}
                                                                   : std::vector<std::string>{"2 O + M <=> O2 + M"};
    std::vector<std::string> a = got, b = want;
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    char what[96];
    std::snprintf(what, sizeof what, "P1 %s/%s: route on with the expected reactions (1 = differ)", molecule, atom);
    check(found.ok && a == b, what, found.ok && a == b ? 0 : 1, 0);
    if (!found.ok) continue;
    std::vector<PairRuntime::Reaction> reactions;
    for (const auto& r : found.reactions) reactions.push_back({r.a, r.b, r.ea, r.unit, r.efficiency});
    const std::size_t m = index(medium, molecule), x = index(medium, atom);
    const PairRuntime pair(medium, m, x, reactions, found.referencePressure);
    // Reported, not gated (after run 2): route P's rate and equilibrium against Cantera's at a few states.
    for (double t : {800.0, 1600.0, 3000.0}) {
      const double rho = 1;
      std::vector<double> z(ns + 1, 0.0), dz(ns + 1);
      z[0] = t;
      z[1 + m] = 1;
      source.equilibrateTV(rho, z.data());
      const double yEq = z[1 + x];
      std::vector<double> y(ns, 0.0);
      y[x] = 0.5 * yEq;
      y[m] = 1 - y[x];
      const double route = pair.atomRate(rho, t, y.data());
      z[0] = t;
      std::copy(y.begin(), y.end(), z.begin() + 1);
      source.rates(rho, z.data(), dz.data());
      const double cantera = rho * dz[1 + x] / medium.species()[x].molarMass;
      std::printf("  check at %.0f K, rho 1, Y_X half its equilibrium: rate route/Cantera %.9f; Y_X,eq route/Cantera %.9f\n", t,
                  route / cantera, pair.atomEquilibrium(rho, t, y.data()) / yEq);
    }
    thermo::ReactionStep reference(source, 1e-10, 1e-20), tier1(source, 1e-6, 1e-12);
    double worstY = 0, worstT = 0, worstAtoms = 0, tierY = 0, tierT = 0;
    // P2' (amended after run 1, TABLE_ALL.md section 4): X alone, and each against the larger of its bar and tier 1's
    // own CVODES error at the same sample.
    double worstYx = 0, worstYm = 0, amendedY = 0, amendedT = 0, leadY = 0, leadT = 0;
    long samplesRun = 0, notOk = 0, inertMoved = 0, substeps = 0, mostSubsteps = 0;
    long sentDomain = 0, sentCap = 0, violationsF = 0, violationsD = 0;
    char worstAt[160] = "", worstTAt[160] = "", amendedYAt[160] = "", amendedTAt[160] = "";
    std::array<double, 5> worstSample{};  // P2'(a)'s worst: T, rho, N2, start Y_X, dt
    for (double t : {300.0, 500.0, 800.0, 1200.0, 1600.0, 2000.0, 2500.0, 3000.0, 3500.0, 4000.0})
      for (double rho : {1e-3, 1e-2, 0.1, 1.0, 10.0})
        for (double fn2 : {0.0, 0.5}) {
          // The pair's equilibrium at the start T and rho.
          std::vector<double> z(ns + 1, 0.0);
          z[0] = t;
          z[1 + m] = 1 - fn2;
          z[1 + n2] = fn2;
          source.equilibrateTV(rho, z.data());
          const double yEq = z[1 + x], yMax = 1 - fn2;
          for (double ya : {0.0, 1e-15, 1e-10, 0.01, 0.5 * yEq, yEq + 0.5 * (yMax - yEq)})
            for (double dt : {1e-7, 1e-5, 1e-3}) {
              std::vector<double> y(ns, 0.0);
              y[n2] = fn2;
              y[x] = std::min(ya, yMax);
              y[m] = std::max(0.0, 1 - fn2 - y[x]);
              const auto start = y;
              const double e = medium.internalEnergy(t, y.data());
              const auto res = pair.advance(e, rho, t, y.data(), dt);
              ++samplesRun;
              std::vector<double> zr(ns + 1), zt(ns + 1);
              zr[0] = zt[0] = t;
              std::copy(start.begin(), start.end(), zr.begin() + 1);
              std::copy(start.begin(), start.end(), zt.begin() + 1);
              reference.advance(rho, zr.data(), dt);
              if (!res.ok) {
                // P2'' (TABLE_ALL.md, "Route P's domain"): a sample sent on; (f) the reference moves T by over 1e-4 K
                // there; (d) none in the domain (the reference's |dT| at most 1e-3 K) hits the cap or the range.
                const double moved = std::abs(zr[0] - t);
                ++(res.outside ? sentDomain : sentCap);
                if (moved <= 1e-4) ++violationsF;
                if (!res.outside && moved <= PairRuntime::kDomainDeltaT) ++violationsD;
                if (++notOk <= 3 || moved <= 1e-4)
                  std::printf("  sent on (%s): T %.0f K, rho %.0e, N2 %.1f, Y_X %.3g, dt %.0e (%ld sub-steps); the reference moves T "
                              "%.3e K\n", res.outside ? "domain" : "cap or range", t, rho, fn2, ya, dt, res.substeps, zr[0] - t);
                continue;
              }
              substeps += res.substeps;
              mostSubsteps = std::max(mostSubsteps, res.substeps);
              tier1.advance(rho, zt.data(), dt);
              const double scale = 1e-6 * std::max(zr[1 + x], ya) + 1e-16;
              for (std::size_t k : {m, x}) {
                const double ey = std::abs(y[k] - zr[1 + k]) / scale;
                if (ey > worstY) {
                  worstY = ey;
                  std::snprintf(worstAt, sizeof worstAt, "Y_%s at T %.0f K, rho %.0e, N2 %.1f, Y_X %.3g, dt %.0e", medium.species()[k].name.c_str(),
                                t, rho, fn2, ya, dt);
                }
                tierY = std::max(tierY, std::abs(zt[1 + k] - zr[1 + k]) / scale);
                (k == x ? worstYx : worstYm) = std::max(k == x ? worstYx : worstYm, ey);
              }
              char at[160];
              std::snprintf(at, sizeof at, "T %.0f K, rho %.0e, N2 %.1f, Y_X %.3g, dt %.0e", t, rho, fn2, ya, dt);
              const double eT = std::abs(res.t - zr[0]) / (1e-6 * zr[0]);
              if (eT > worstT) worstT = eT, std::snprintf(worstTAt, sizeof worstTAt, "%s", at);
              tierT = std::max(tierT, std::abs(zt[0] - zr[0]) / (1e-6 * zr[0]));
              if (ya <= 1e-10 && t <= 2500) {  // the lead's states (TABLE_ALL.md section 1): reported, not gated
                leadY = std::max(leadY, std::abs(y[x] - zr[1 + x]) / scale);
                leadT = std::max(leadT, eT);
              }
              const double aY = std::abs(y[x] - zr[1 + x]) / std::max(scale, std::abs(zt[1 + x] - zr[1 + x]));
              if (aY > amendedY) {
                amendedY = aY, std::snprintf(amendedYAt, sizeof amendedYAt, "%s", at);
                worstSample = {t, rho, fn2, start[x], dt};
              }
              const double aT = std::abs(res.t - zr[0]) / std::max(1e-6 * zr[0], std::abs(zt[0] - zr[0]));
              if (aT > amendedT) amendedT = aT, std::snprintf(amendedTAt, sizeof amendedTAt, "%s", at);
              for (std::size_t k = 0; k < ns; ++k)
                if (k != m && k != x && std::memcmp(&y[k], &start[k], sizeof(double)) != 0) ++inertMoved;
              const double a0 = start[m] + start[x], a1 = y[m] + y[x];
              worstAtoms = std::max(worstAtoms, std::abs(a1 - a0) / a0);
            }
        }
    std::printf("  %s/%s: %ld samples, %ld sub-steps (most %ld); worst at %s\n", molecule, atom, samplesRun, substeps, mostSubsteps,
                worstAt);
    // Run 6 on (TABLE_ALL.md, "Route P's domain"): P2(a) to (d) as registered over the samples route P keeps (P2''),
    // with (f) for those it sends on. P2 and P2' over all samples are on record from run 5 (FAIL).
    std::printf("  P2'': %ld samples kept, %ld sent on by the domain, %ld by the cap or the range\n", samplesRun - sentDomain - sentCap,
                sentDomain, sentCap);
    std::snprintf(what, sizeof what, "P2''(a) %s/%s: largest |dY| over its bar (kept samples)", molecule, atom);
    check(worstY <= 1, what, worstY, 1);
    std::printf("    at %s\n", worstAt);
    std::snprintf(what, sizeof what, "P2''(b) %s/%s: largest |dT| over 1e-6 T (kept samples)", molecule, atom);
    check(worstT <= 1, what, worstT, 1);
    std::printf("    at %s\n", worstTAt);
    std::snprintf(what, sizeof what, "P2''(c) %s/%s: inert species moved (count)", molecule, atom);
    check(inertMoved == 0, what, static_cast<double>(inertMoved), 0);
    std::snprintf(what, sizeof what, "P2''(c) %s/%s: X atoms, largest relative change", molecule, atom);
    check(worstAtoms <= 1e-14, what, worstAtoms, 1e-14);
    std::snprintf(what, sizeof what, "P2''(d) %s/%s: in the domain, past the cap or the range (count)", molecule, atom);
    check(violationsD == 0, what, static_cast<double>(violationsD), 0);
    std::snprintf(what, sizeof what, "P2''(f) %s/%s: sent on where the reference moves T 1e-4 K or less (count)", molecule, atom);
    check(violationsF == 0, what, static_cast<double>(violationsF), 0);
    std::printf("  reported: P2(a) by species Y_%s %.3e, Y_%s %.3e; the lead-like samples Y_X %.3e, T %.3e; P2' on the kept samples "
                "(a) %.3e, (b) %.3e\n", atom, worstYx, molecule, worstYm, leadY, leadT, amendedY, amendedT);
    std::printf("  reported: tier 1's CVODES (1e-6, 1e-12) against the reference: largest |dY| over the bar %.3e, |dT| over 1e-6 T "
                "%.3e\n", tierY, tierT);
  }
}

}  // namespace

int main() {
  try {
    for (const std::string name : {std::string("h2o2.yaml"), std::string(CRUCIBLE_SOURCE_DIR "/tools/mechanisms/h2o2_highT.yaml")}) {
      duct(name);
      coldMix(name);
      samples(name);
    }
  } catch (const std::exception& e) {
    std::printf("error: %s\n", e.what());
    return 2;
  }
  std::printf("%d failures\n", failures);
  return failures == 0 ? 0 : 1;
}
