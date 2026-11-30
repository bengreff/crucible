#include "adapters/reacting_flow.hpp"
#include "core/spray.hpp"
#include "core/checkpoint.hpp"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "adapters/reaction.hpp"

namespace crucible::thermo {

namespace {
constexpr std::size_t kBlock = 8;  // cells per block of the reaction loops
}

struct ReactingFlow::Worker {
  ReactionSource source;
  ReactionStep step;
  std::vector<double> z, y, out;
  double mismatch = 0, clipped = 0;
  // Table A tallies of one reaction call.
  long table = 0, clamped = 0, fallbacks = 0, audited = 0;
  double auditT = 0, auditY = 0;
  // Table B tallies of one reaction call, and its scratch.
  std::array<long, static_cast<std::size_t>(ManifoldRuntime::Cause::Count)> causes{};
  double snap = 0;
  long partial = 0;
  // The chemistry skip's tallies of one reaction call.
  long skipped = 0, integrated = 0, cold = 0;
  long routeInert = 0, routePairCap = 0, routePairOutside = 0;
  std::array<long, 2> routePair{}, routePairSubsteps{};
  double routePairSeconds = 0;
  long routeColdMix = 0;
  std::unique_ptr<StiffIntegrator> stiff;  // route R (null while off)
  long stiffTaken = 0, stiffSubsteps = 0, stiffRejected = 0;
  std::array<long, rodas3::kRefusals> stiffRefused{};
  std::array<ReactingFlow::Fallback, kFallbackReasons> fallback{};
  std::array<long, ReactingFlow::kHOnlyYBins * ReactingFlow::kHOnlyTBins> hOnly{};
  std::array<long, 5> frozenWeight{};
  std::vector<double> dumpRows;  // FALLBACKDUMP rows of one reaction call: reason, time, dt, rho, e, T, then every Y
  std::vector<long> frozenNode;
  ManifoldRuntime::Work manifold;
  Worker(const std::string& mechanism, double rtol, double atol)
      : source(mechanism), step(source, rtol, atol), z(source.nSpecies() + 1), y(source.nSpecies()),
        out(source.nSpecies()) {}
};

ReactingFlow::ReactingFlow(Flow& flow, const std::string& mechanism, int threads, double rtol,
                           double atol, Chemistry chemistry)
    : flow_(flow), chemistry_(chemistry), rtol_(rtol), atol_(atol) {
  // One worker per thread of the flow's pool, which runs the reaction loops too.
  flow_.setThreads(threads);
  for (int i = 0; i < flow_.threads(); ++i)
    workers_.push_back(std::make_unique<Worker>(mechanism, rtol, atol));
  const auto& mine = flow.medium().species();
  const auto theirs = workers_[0]->source.medium().species();
  if (mine.size() != theirs.size())
    throw std::invalid_argument("Flow medium does not match the mechanism's species.");
  for (std::size_t k = 0; k < mine.size(); ++k)
    if (mine[k].name != theirs[k].name || mine[k].low != theirs[k].low || mine[k].high != theirs[k].high ||
        mine[k].tHigh != theirs[k].tHigh)
      throw std::invalid_argument("Flow medium species " + mine[k].name + " differs from the mechanism.");
  // The chemistry skip's classes. A species is reactive if some reaction changes it (a nonzero net coefficient).
  // Any reaction that changes something consumes some reactive species (mass is conserved), so in a cell with no
  // reactive species every rate is zero. H2 (O2) is skipped alone only if every reaction direction that needs no
  // reactive species but H2 (O2) changes no reactive species but H2 and H (O2 and O): its dissociation. H (O)
  // may then join H2 (O2) at a trace if no direction that needs no reactive species but the two changes another.
  const auto reactions = workers_[0]->source.reactionSpecies();
  skipClass_.assign(mine.size(), 0);
  for (const auto& r : reactions)
    for (auto k : r.changed) skipClass_[k] = kReactive;
  auto find = [&](const char* name) {
    std::size_t k = 0;
    while (k < mine.size() && mine[k].name != name) ++k;
    return k;
  };
  atom_.fill(mine.size());
  hIndex_ = find("H");
  h2Index_ = find("H2"), o2Index_ = find("O2");
  if (const char* stem = std::getenv("FALLBACKDUMP")) {
    static std::atomic<int> instances{0};
    const std::string path = std::string(stem) + "_" + std::to_string(instances++) + ".csv";
    dump_ = std::fopen(path.c_str(), "w");
    if (!dump_) throw std::runtime_error("FALLBACKDUMP: cannot write " + path);
    std::fprintf(dump_, "reason,time_s,dt_s,rho,e,T");
    for (const auto& s : mine) std::fprintf(dump_, ",Y_%s", s.name.c_str());
    std::fprintf(dump_, "\n");
  }
  for (const auto& [molecule, atom, bit, atomBit, slot] :
       {std::tuple{"H2", "H", kFuel, kFuelAtom, 0}, std::tuple{"O2", "O", kOxidizer, kOxidizerAtom, 1}}) {
    const std::size_t m = find(molecule), a = find(atom);
    if (m == mine.size() || !skipClass_[m]) continue;
    auto within = [&](const std::vector<std::size_t>& set, std::size_t x, std::size_t y) {
      return std::all_of(set.begin(), set.end(), [&](std::size_t k) { return k == x || k == y || !skipClass_[k]; });
    };
    bool dissociation = true;
    for (const auto& r : reactions) {
      if (within(r.reactants, m, m) && !within(r.products, m, a)) dissociation = false;
      if (r.reversible && within(r.products, m, m) && !within(r.reactants, m, a)) dissociation = false;
    }
    if (!dissociation) continue;
    skipClass_[m] = bit;
    bool closed = a < mine.size();
    for (const auto& r : reactions) {
      if (within(r.reactants, m, a) && !within(r.products, m, a)) closed = false;
      if (r.reversible && within(r.products, m, a) && !within(r.reactants, m, a)) closed = false;
    }
    if (closed) {
      skipClass_[a] = atomBit;
      atom_[static_cast<std::size_t>(slot)] = a;
    }
  }
  // Route R's switch (CHEM_INTEGRATOR.md): a CRUCIBLE_* variable, so it is in a restart's signature.
  if (const char* stiff = std::getenv("CRUCIBLE_CHEM_STIFF"); stiff && (std::string(stiff) == "1" || std::string(stiff) == "4"))
    setStiffRoute(true, std::string(stiff) == "4" ? 4 : 3);
}

void ReactingFlow::setStiffRoute(bool on, int scheme) {
  stiff_ = on;
  if (on)
    for (auto& w : workers_) {
      if (!w->stiff) w->stiff = std::make_unique<StiffIntegrator>(w->source, rtol_, atol_);
      w->stiff->control().scheme = scheme;
    }
}

ReactingFlow::~ReactingFlow() {
  if (dump_) std::fclose(dump_);
}

void ReactingFlow::checkThreads() const {
  if (static_cast<std::size_t>(flow_.threads()) != workers_.size())
    throw std::logic_error("The flow's thread count changed after the ReactingFlow was made.");
}

void ReactingFlow::setMixingClosure(double cmix, const std::vector<std::string>& species) {
  if (chemistry_ != Chemistry::FiniteRate)
    throw std::invalid_argument("The PaSR closure needs FiniteRate chemistry.");
  if (!flow_.definition().turbulence.enabled) throw std::invalid_argument("The PaSR closure needs turbulence.");
  if (!(cmix > 0) || !std::isfinite(cmix)) throw std::invalid_argument("The PaSR mixing constant must be positive.");
  const auto& mine = flow_.medium().species();
  std::vector<std::size_t> indices;
  for (const auto& name : species) {
    std::size_t k = 0;
    while (k < mine.size() && mine[k].name != name) ++k;
    if (k == mine.size()) throw std::invalid_argument("PaSR species " + name + " is not in the mechanism.");
    indices.push_back(k);
  }
  if (indices.empty()) throw std::invalid_argument("The PaSR closure needs at least one species.");
  if (manifold_) throw std::invalid_argument("Table B under the PaSR closure is not coded yet.");
  closure_ = true;
  cmix_ = cmix;
  closureSpecies_ = std::move(indices);
}

void ReactingFlow::useManifoldTable(const ManifoldTable& table) {
  if (chemistry_ != Chemistry::FiniteRate) throw std::invalid_argument("Table B needs FiniteRate chemistry.");
  if (closure_) throw std::invalid_argument("Table B under the PaSR closure is not coded yet (TABLE_B.md, \"The runtime's step\").");
  ReactionSource& source = workers_[0]->source;
  const std::size_t ns = source.nSpecies(), ne = source.nElements();
  std::size_t eH = ne, eO = ne, eN = ne;
  for (std::size_t m = 0; m < ne; ++m) {
    const auto name = source.elementName(m);
    if (name == "H") eH = m;
    else if (name == "O") eO = m;
    else if (name == "N") eN = m;
  }
  if (eH == ne || eO == ne) throw std::invalid_argument("Table B needs H and O in the mechanism.");
  std::vector<ManifoldRuntime::Elements> elements(ns);
  std::vector<double> unit(ns, 0.0);
  for (std::size_t k = 0; k < ns; ++k) {
    unit[k] = 1;
    const auto z = source.elementMassFractions(unit.data());
    elements[k] = {z[eH], z[eO], eN < ne ? z[eN] : 0.0};
    unit[k] = 0;
  }
  manifold_ = std::make_unique<ManifoldRuntime>(table, flow_.medium(), std::move(elements));
  for (auto& w : workers_) {
    w->manifold = manifold_->work();
    w->frozenNode.assign(table.nodes.size(), 0);
  }
  stats_.manifoldFrozenNode.assign(table.nodes.size(), 0);
}

void ReactingFlow::setPairRoutes(bool on) {
  routes_ = on;
  if (!on || !pairNote_.empty()) return;
  ReactionSource& source = workers_[0]->source;
  const auto& mine = flow_.medium().species();
  for (const auto& [molecule, atom, slot] : {std::tuple{"H2", "H", 0}, std::tuple{"O2", "O", 1}}) {
    auto& note = pairNote_;
    note += std::string(note.empty() ? "" : "; ") + "route P " + molecule + "/" + atom + ": ";
    // The skip's closure check (constructor): every direction startable from the pair and inert species changes
    // only the pair.
    if (atom_[static_cast<std::size_t>(slot)] >= mine.size()) {
      note += "off (the pair is not closed in the mechanism)";
      continue;
    }
    const auto found = source.pairReactions(molecule, atom);
    if (!found.ok) {
      note += "off (" + found.why + ")";
      continue;
    }
    std::vector<PairRuntime::Reaction> reactions;
    for (const auto& r : found.reactions) {
      reactions.push_back({r.a, r.b, r.ea, r.unit, r.efficiency});
      note += (reactions.size() > 1 ? ", " : "") + r.equation;
    }
    std::size_t m = 0;
    while (mine[m].name != molecule) ++m;
    pair_[static_cast<std::size_t>(slot)] =
        std::make_unique<PairRuntime>(flow_.medium(), m, atom_[static_cast<std::size_t>(slot)], std::move(reactions), found.referencePressure);
    char range[96];
    std::snprintf(range, sizeof range, " (%.0f to %.0f K)", pair_[static_cast<std::size_t>(slot)]->lowTemperature(),
                  pair_[static_cast<std::size_t>(slot)]->highTemperature());
    note += range;
  }
  // Route C's construction check (TABLE_ALL.md, "Cover 2", gate C1): CVODES at rtol 1e-10 over kColdMixDt at
  // kColdMixT from H2 and O2 at f_H 0.02 to 0.95, every other reactive species at kColdMixTrace, rho 1e-3 to 80.
  const std::size_t ns = mine.size();
  if (h2Index_ < ns && o2Index_ < ns) {
    ReactionStep check(source, 1e-10, 1e-20);
    double worstY = 0, worstT = 0;
    char worstAt[96] = "";
    for (double rho : {1e-3, 1.0, 80.0})
      for (double fH : {0.02, 0.05, 0.1, 0.1119, 0.2, 0.5, 0.8, 0.95}) {
        std::vector<double> z(ns + 1, 0.0);
        z[0] = kColdMixT;
        double traces = 0;
        for (std::size_t k = 0; k < ns; ++k)
          if (skipClass_[k] && k != h2Index_ && k != o2Index_) z[1 + k] = kColdMixTrace, traces += kColdMixTrace;
        z[1 + h2Index_] = fH * (1 - traces);
        z[1 + o2Index_] = (1 - fH) * (1 - traces);
        const auto start = z;
        check.advance(rho, z.data(), kColdMixDt);
        double dY = 0;
        for (std::size_t k = 0; k < ns; ++k) dY = std::max(dY, std::abs(z[1 + k] - start[1 + k]));
        const double dT = std::abs(z[0] - start[0]);
        if (dY > worstY || dT > worstT) std::snprintf(worstAt, sizeof worstAt, "rho %.0e, f_H %.4g", rho, fH);
        worstY = std::max(worstY, dY), worstT = std::max(worstT, dT);
      }
    coldMix_ = worstY <= kColdMixY && worstT <= kColdMixDT;
    // TABLES_NO_ROUTE_C=1 (outside a checkpoint's CRUCIBLE_* signature) keeps route C off, for H0's count of the classes
    // before cover 2 (TABLE_ALL.md section 5).
    if (std::getenv("TABLES_NO_ROUTE_C")) coldMix_ = false;
    char text[512];
    std::snprintf(text, sizeof text, "; route C (cold premixed, at most %.0f K): %s, its check's largest |dY| %.3e (bound %.0e) and |dT| %.3e K "
                  "(bound %.0e) over %.0e s at %.0f K (worst at %s)", kColdMixT, coldMix_ ? "on" : "OFF", worstY, kColdMixY, worstT,
                  kColdMixDT, kColdMixDt, kColdMixT, worstAt);
    pairNote_ += text;
  }
}

void ReactingFlow::useEquilibriumTable(const EquilibriumTable& table, long audit) {
  if (chemistry_ != Chemistry::LocalEquilibrium)
    throw std::invalid_argument("An equilibrium table needs LocalEquilibrium chemistry.");
  const auto& mine = flow_.medium().species();
  if (table.species.size() != mine.size()) throw std::invalid_argument("The table's species differ from the flow's.");
  for (std::size_t k = 0; k < mine.size(); ++k)
    if (table.species[k] != mine[k].name)
      throw std::invalid_argument("Table species " + table.species[k] + " differs from the flow's " + mine[k].name + ".");
  if (audit < 0) throw std::invalid_argument("The audit interval must not be negative.");
  table_ = &table;
  audit_ = audit;
}

// The same relaxation as react() with LocalEquilibrium, from the table: the cell's mass fractions
// (clipped and normalised as Flow::massFractions does) and its e and rho give the equilibrium Y,
// set at fixed density and total energy.
void ReactingFlow::reactTable() {
  const bool audit = audit_ > 0 && tableCalls_ % audit_ == 0;
  ++tableCalls_;
  const std::size_t cells = flow_.state().size();
  const std::size_t ns = flow_.medium().size(), nt = flow_.turbulence().size() / cells;
  checkThreads();
  for (const auto& w : workers_) {
    w->mismatch = w->clipped = w->auditT = w->auditY = 0;
    w->table = w->clamped = w->fallbacks = w->audited = 0;
  }
  const auto* list = flow_.stepCells();
  flow_.pool().blocks(list ? list->size() : cells, kBlock, [&](std::size_t begin, std::size_t end, int w) {
    Worker& worker = *workers_[w];
    for (std::size_t n = begin; n < end; ++n) {
      const std::size_t q = list ? (*list)[n] : n;
      const auto& u = flow_.state()[q];
      const double rho = u[0];
      const double* partial = flow_.partialDensities().data() + q * ns;
      double sum = 0;
      for (std::size_t k = 0; k < ns; ++k) sum += worker.y[k] = std::max(partial[k], 0.0);
      for (double& v : worker.y) v /= sum;
      const double e = (u[3] - (u[1] * u[1] + u[2] * u[2]) / (2 * rho)) / rho - (nt ? flow_.turbulence()[q * nt] / rho : 0.0);
      double t = 0;
      const auto result = table_->lookup(worker.y.data(), e, rho, worker.out.data(), t);
      const bool inside = result != EquilibriumTable::Result::Outside;
      if (!inside || audit) {
        worker.z[0] = flow_.temperature(q);
        std::copy(worker.y.begin(), worker.y.end(), worker.z.begin() + 1);
        worker.source.equilibrateUV(rho, worker.z.data());
        double total = 0;
        for (std::size_t k = 0; k < ns; ++k) {
          worker.clipped = std::max(worker.clipped, -worker.z[k + 1]);
          total += worker.z[k + 1] = std::max(worker.z[k + 1], 0.0);
        }
        for (std::size_t k = 0; k < ns; ++k) worker.z[k + 1] /= total;
      }
      if (!inside) {
        ++worker.fallbacks;
        flow_.setMassFractions(q, worker.z.data() + 1);
        worker.mismatch = std::max(worker.mismatch, std::abs(flow_.temperature(q) - worker.z[0]));
        continue;
      }
      ++worker.table;
      if (result == EquilibriumTable::Result::Clamped) ++worker.clamped;
      flow_.setMassFractions(q, worker.out.data());
      if (audit) {
        ++worker.audited;
        worker.auditT = std::max(worker.auditT, std::abs(flow_.temperature(q) - worker.z[0]));
        for (std::size_t k = 0; k < ns; ++k) worker.auditY = std::max(worker.auditY, std::abs(worker.out[k] - worker.z[k + 1]));
      }
    }
  });
  for (const auto& w : workers_) {
    stats_.maxTemperatureMismatch = std::max(stats_.maxTemperatureMismatch, w->mismatch);
    stats_.maxClippedFraction = std::max(stats_.maxClippedFraction, w->clipped);
    stats_.tableCells += w->table;
    stats_.tableClamped += w->clamped;
    stats_.tableFallbacks += w->fallbacks;
    stats_.auditedCells += w->audited;
    stats_.auditTemperature = std::max(stats_.auditTemperature, w->auditT);
    stats_.auditMassFraction = std::max(stats_.auditMassFraction, w->auditY);
  }
}

void ReactingFlow::react(double dt) {
  if (chemistry_ == Chemistry::Frozen) return;
  const auto clock0 = std::chrono::steady_clock::now();
  struct Timer {
    double& total;
    std::chrono::steady_clock::time_point start;
    ~Timer() { total += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(); }
  } timer{stats_.reactWall, clock0};
  if (table_) {
    reactTable();
    return;
  }
  const bool equilibrium = chemistry_ == Chemistry::LocalEquilibrium;
  const std::size_t cells = flow_.state().size();
  const std::size_t ns = flow_.medium().size();
  checkThreads();
  if (closure_) flow_.mixingInputs(cmix_, closureSpecies_, mixingTime_, segregation_);
  // Workers take small blocks of cells from a shared counter, so the hot cells of a flame or a
  // light-off do not all fall to one worker. Each cell's result is independent of which worker
  // takes it (the integrator is reinitialised per cell).
  for (const auto& w : workers_) {
    w->mismatch = w->clipped = w->snap = 0;
    w->partial = w->skipped = w->integrated = w->cold = 0;
    w->causes.fill(0);
    w->frozenWeight.fill(0);
    w->fallback.fill(Fallback{});
    w->hOnly.fill(0);
    w->routeInert = w->routePairCap = w->routePairOutside = 0;
    w->routePair.fill(0), w->routePairSubsteps.fill(0);
    w->routePairSeconds = 0;
    w->routeColdMix = 0;
    w->stiffTaken = w->stiffSubsteps = w->stiffRejected = 0;
    w->stiffRefused.fill(0);
    std::fill(w->frozenNode.begin(), w->frozenNode.end(), 0);
  }
  const std::size_t nt = manifold_ ? flow_.turbulence().size() / cells : 0;
  constexpr std::size_t kCauses = static_cast<std::size_t>(ManifoldRuntime::Cause::Count);
  if (manifold_ && stats_.manifoldCellCauses.size() != cells * kCauses) stats_.manifoldCellCauses.assign(cells * kCauses, 0);
  // Under AMR step B2 the cells a level steps (Flow::stepCells), else every cell.
  const auto* list = flow_.stepCells();
  flow_.pool().blocks(list ? list->size() : cells, kBlock, [&](std::size_t begin, std::size_t end, int w) {
    Worker& worker = *workers_[w];
    for (std::size_t n = begin; n < end; ++n) {
      const std::size_t q = list ? (*list)[n] : n;
      const double rho = flow_.state()[q][0];
      auto y = flow_.massFractions(q);
      auto cause = ManifoldRuntime::Cause::Count;  // Table B's, for the fallback tally
      double e = 0;
      if (manifold_) {
        // Table B first; CVODES below for a cell it does not handle. e as reactTable takes it.
        const auto& u = flow_.state()[q];
        e = (u[3] - (u[1] * u[1] + u[2] * u[2]) / (2 * rho)) / rho - (nt ? flow_.turbulence()[q * nt] / rho : 0.0);
        const auto placed = manifold_->advance(e, rho, flow_.temperature(q), y.data(), dt, worker.manifold);
        cause = placed.cause;
        ++worker.causes[static_cast<std::size_t>(placed.cause)];
        ++stats_.manifoldCellCauses[q * kCauses + static_cast<std::size_t>(placed.cause)];  // one worker per cell
        if (placed.cause == ManifoldRuntime::Cause::FrozenCorner) {
          const double fw = placed.frozenW;
          ++worker.frozenWeight[fw < 1e-30 ? 0 : fw < 1e-12 ? 1 : fw < 1e-6 ? 2 : fw < 1e-2 ? 3 : 4];
          ++worker.frozenNode[placed.frozenNode];
        }
        if (placed.cause == ManifoldRuntime::Cause::Table) {
          worker.snap = std::max(worker.snap, placed.dY);
          if (placed.w < 1) ++worker.partial;
          double sum = 0;
          for (double v : y) sum += v;
          for (double& v : y) v /= sum;
          flow_.setMassFractions(q, y.data());
          continue;
        }
      }
      if (skip_ && !equilibrium) {
        // The chemistry skip (setChemistrySkip): a negative partial density counts as present, so the integrator's
        // path still clips it. Read from the partial densities, since massFractions has already clipped it to 0.
        const double* partial = flow_.partialDensities().data() + q * ns;
        unsigned mask = 0;
        for (std::size_t k = 0; k < ns; ++k)
          if (partial[k] != 0) mask |= skipClass_[k];
        // The molecule, with at most a positive trace of its atom.
        auto alone = [&](unsigned molecule, unsigned atom, std::size_t a) {
          return (mask & (molecule | atom)) && !(mask & ~(molecule | atom)) &&
                 (!(mask & atom) || (partial[a] > 0 && y[a] <= kAtomTrace));
        };
        if (mask == 0 || ((alone(kFuel, kFuelAtom, atom_[0]) || alone(kOxidizer, kOxidizerAtom, atom_[1])) &&
                          flow_.temperature(q) <= kSkipTemperature)) {
          ++worker.skipped;
          continue;
        }
        if (flow_.temperature(q) < coldLimit_) {
          ++worker.skipped, ++worker.cold;
          continue;
        }
      }
      if (routes_ && !equilibrium && !closure_) {
        // Routes I and P (setPairRoutes; TABLE_ALL.md) on the clipped composition the CVODES path would take. The
        // write-back is the CVODES path's: clipped at 0 and normalised.
        auto writeBack = [&] {
          double sum = 0;
          for (std::size_t k = 0; k < ns; ++k) sum += y[k] = std::max(y[k], 0.0);
          for (double& v : y) v /= sum;
          flow_.setMassFractions(q, y.data());
        };
        bool reactive = false;
        std::array<bool, 2> only{pair_[0] != nullptr, pair_[1] != nullptr};
        for (std::size_t k = 0; k < ns; ++k) {
          if (!(y[k] > 0) || !skipClass_[k]) continue;
          reactive = true;
          for (std::size_t p = 0; p < 2; ++p)
            if (only[p] && k != pair_[p]->molecule() && k != pair_[p]->atom()) only[p] = false;
        }
        if (!reactive) {
          ++worker.routeInert;
          writeBack();
          continue;
        }
        bool taken = false;
        for (std::size_t p = 0; p < 2 && !taken; ++p) {
          if (!only[p]) continue;
          const auto& u = flow_.state()[q];
          const double eCell =
              (u[3] - (u[1] * u[1] + u[2] * u[2]) / (2 * rho)) / rho - (flow_.turbulence().size() ? flow_.turbulence()[q * (flow_.turbulence().size() / cells)] / rho : 0.0);
          const auto clock2 = std::chrono::steady_clock::now();
          const auto res = pair_[p]->advance(eCell, rho, flow_.temperature(q), y.data(), dt);
          worker.routePairSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - clock2).count();
          if (!res.ok) {
            ++worker.routePairCap, worker.routePairOutside += res.outside;
            break;
          }
          ++worker.routePair[p];
          worker.routePairSubsteps[p] += res.substeps;
          writeBack();
          worker.mismatch = std::max(worker.mismatch, std::abs(flow_.temperature(q) - res.t));
          taken = true;
        }
        if (taken) continue;
        // Route C (TABLE_ALL.md, "Cover 2"): cold premixed H2 and O2 with inert species and at most traces, left at
        // its clipped composition within the construction check's bound.
        if (coldMix_ && dt <= kColdMixDt && y[h2Index_] > kColdMixTrace && y[o2Index_] > kColdMixTrace &&
            flow_.temperature(q) <= kColdMixT) {
          bool premixed = true;
          for (std::size_t k = 0; k < ns && premixed; ++k)
            if (skipClass_[k] && k != h2Index_ && k != o2Index_ && y[k] > kColdMixTrace) premixed = false;
          if (premixed) {
            ++worker.routeColdMix;
            writeBack();
            continue;
          }
        }
      }
      if (stiff_ && !equilibrium && !closure_) {
        // Route R (setStiffRoute; CHEM_INTEGRATOR.md): the CVODES path's start and write-back, our own integrator.
        worker.z[0] = flow_.temperature(q);
        std::copy(y.begin(), y.end(), worker.z.begin() + 1);
        const auto res = worker.stiff->advance(rho, worker.z.data(), dt);
        if (res.ok()) {
          ++worker.stiffTaken;
          worker.stiffSubsteps += res.accepted, worker.stiffRejected += res.rejected;
          double sum = 0;
          for (std::size_t k = 0; k < ns; ++k) {
            worker.clipped = std::max(worker.clipped, -worker.z[k + 1]);
            y[k] = std::max(worker.z[k + 1], 0.0);
            sum += y[k];
          }
          for (double& v : y) v /= sum;
          flow_.setMassFractions(q, y.data());
          worker.mismatch = std::max(worker.mismatch, std::abs(flow_.temperature(q) - worker.z[0]));
          continue;
        }
        ++worker.stiffRefused[static_cast<std::size_t>(res.refusal)];
      }
      if (!equilibrium) ++worker.integrated;
      worker.z[0] = flow_.temperature(q);
      std::copy(y.begin(), y.end(), worker.z.begin() + 1);
      const bool tally = manifold_ && cause != ManifoldRuntime::Cause::Count;
      const auto clock1 = tally ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
      try {
        if (equilibrium) worker.source.equilibrateUV(rho, worker.z.data());
        else if (closure_) worker.step.advance(rho, worker.z.data(), dt, {mixingTime_[q], segregation_[q]}, closureSpecies_);
        else worker.step.advance(rho, worker.z.data(), dt);
        if (tally) {
          // The fallback's reason and the refused state (docs/evidence/TABLE_ALL.md, step 1).
          const auto co = manifold_->coordinates(e, y.data(), worker.manifold);
          const auto& tb = manifold_->table();
          std::size_t reason = static_cast<std::size_t>(cause);
          if (cause == ManifoldRuntime::Cause::OutsideAxes) {
            FallbackReason f = FallbackReason::RhoOutside;
            if (co.fH == 1) f = FallbackReason::HOnly;
            else if (co.fH == 0) f = FallbackReason::OOnly;
            else if (co.fH < tb.fH.front()) f = FallbackReason::FHBelow;
            else if (co.fH > tb.fH.back()) f = FallbackReason::FHAbove;
            else if (co.zN < tb.zN.front() || co.zN > tb.zN.back()) f = FallbackReason::ZNOutside;
            else if (co.eta < 0) f = FallbackReason::EtaBelow;
            else if (co.eta > 1) f = FallbackReason::EtaAbove;
            reason = static_cast<std::size_t>(f);
          }
          const double T = flow_.temperature(q);
          const double yH = hIndex_ < ns ? y[hIndex_] : 0.0;
          Fallback& fb = worker.fallback[reason];
          ++fb.count;
          if (dump_ && (fb.count <= 100 || fb.count % 1000 == 0)) {
            for (const double v : {static_cast<double>(reason), flow_.time(), dt, rho, e, T}) worker.dumpRows.push_back(v);
            worker.dumpRows.insert(worker.dumpRows.end(), y.begin(), y.end());
          }
          fb.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - clock1).count();
          fb.tMin = std::min(fb.tMin, T), fb.tMax = std::max(fb.tMax, T);
          fb.rhoMin = std::min(fb.rhoMin, rho), fb.rhoMax = std::max(fb.rhoMax, rho);
          fb.fhMin = std::min(fb.fhMin, co.fH), fb.fhMax = std::max(fb.fhMax, co.fH);
          fb.etaMin = std::min(fb.etaMin, co.eta), fb.etaMax = std::max(fb.etaMax, co.eta);
          fb.yHMin = std::min(fb.yHMin, yH), fb.yHMax = std::max(fb.yHMax, yH);
          if (reason == static_cast<std::size_t>(FallbackReason::HOnly)) {
            const std::size_t yb = yH <= 1e-14 ? 0 : yH <= 1e-12 ? 1 : yH <= 1e-10 ? 2 : yH <= 1e-8 ? 3 : yH <= 1e-6 ? 4 : 5;
            const std::size_t tbin = T < 200 ? 0 : T <= 500 ? 1 : T <= 1000 ? 2 : T <= 2000 ? 3 : 4;
            ++worker.hOnly[yb * kHOnlyTBins + tbin];
          }
        }
      } catch (const std::runtime_error& e) {
        // The cell it failed at, for the record (SPEED_PLAN.md 7.3).
        char text[256];
        std::snprintf(text, sizeof text, " (cell %zu: T %.6e K, rho %.6e kg/m3, dt %.3e s)", q, flow_.temperature(q), rho, dt);
        throw std::runtime_error(e.what() + std::string(text));
      }
      double sum = 0;
      for (std::size_t k = 0; k < ns; ++k) {
        worker.clipped = std::max(worker.clipped, -worker.z[k + 1]);
        y[k] = std::max(worker.z[k + 1], 0.0);
        sum += y[k];
      }
      for (double& v : y) v /= sum;
      flow_.setMassFractions(q, y.data());
      worker.mismatch = std::max(worker.mismatch, std::abs(flow_.temperature(q) - worker.z[0]));
    }
  });
  for (const auto& w : workers_) {
    stats_.maxTemperatureMismatch = std::max(stats_.maxTemperatureMismatch, w->mismatch);
    stats_.maxClippedFraction = std::max(stats_.maxClippedFraction, w->clipped);
    for (std::size_t c = 0; c < w->causes.size(); ++c) stats_.manifoldCauses[c] += w->causes[c];
    stats_.manifoldMaxSnap = std::max(stats_.manifoldMaxSnap, w->snap);
    stats_.manifoldPartial += w->partial;
    for (std::size_t c = 0; c < w->frozenWeight.size(); ++c) stats_.manifoldFrozenWeight[c] += w->frozenWeight[c];
    for (std::size_t n = 0; n < w->frozenNode.size(); ++n) stats_.manifoldFrozenNode[n] += w->frozenNode[n];
    stats_.skippedCells += w->skipped;
    stats_.coldCells += w->cold;
    stats_.integratedCells += w->integrated;
    stats_.routeInert += w->routeInert;
    stats_.routePairCap += w->routePairCap, stats_.routePairOutside += w->routePairOutside;
    for (std::size_t p = 0; p < 2; ++p) stats_.routePair[p] += w->routePair[p], stats_.routePairSubsteps[p] += w->routePairSubsteps[p];
    stats_.routePairSeconds += w->routePairSeconds;
    stats_.routeColdMix += w->routeColdMix;
    stats_.routeStiff += w->stiffTaken;
    stats_.routeStiffSubsteps += w->stiffSubsteps, stats_.routeStiffRejected += w->stiffRejected;
    for (std::size_t r = 0; r < rodas3::kRefusals; ++r) stats_.routeStiffRefused[r] += w->stiffRefused[r];
    for (std::size_t r = 0; r < kFallbackReasons; ++r) stats_.fallback[r].add(w->fallback[r]);
    for (std::size_t b = 0; b < w->hOnly.size(); ++b) stats_.hOnly[b] += w->hOnly[b];
    if (dump_) {
      const std::size_t width = 6 + ns;
      for (std::size_t r = 0; r + width <= w->dumpRows.size(); r += width) {
        std::fprintf(dump_, "%d", static_cast<int>(w->dumpRows[r]));
        for (std::size_t c = 1; c < width; ++c) std::fprintf(dump_, ",%.17g", w->dumpRows[r + c]);
        std::fprintf(dump_, "\n");
      }
      w->dumpRows.clear();
      std::fflush(dump_);
    }
  }
}

void ReactingFlow::Fallback::add(const Fallback& o) {
  if (o.count == 0) return;
  count += o.count;
  seconds += o.seconds;
  tMin = std::min(tMin, o.tMin), tMax = std::max(tMax, o.tMax);
  rhoMin = std::min(rhoMin, o.rhoMin), rhoMax = std::max(rhoMax, o.rhoMax);
  fhMin = std::min(fhMin, o.fhMin), fhMax = std::max(fhMax, o.fhMax);
  etaMin = std::min(etaMin, o.etaMin), etaMax = std::max(etaMax, o.etaMax);
  yHMin = std::min(yHMin, o.yHMin), yHMax = std::max(yHMax, o.yHMax);
}

const char* ReactingFlow::fallbackReasonName(std::size_t reason) {
  if (reason < static_cast<std::size_t>(ManifoldRuntime::Cause::Count))
    return ManifoldRuntime::causeName(static_cast<ManifoldRuntime::Cause>(reason));
  switch (static_cast<FallbackReason>(reason)) {
    case FallbackReason::HOnly: return "f_H 1 (no O: H2, H and inerts)";
    case FallbackReason::OOnly: return "f_H 0 (no H)";
    case FallbackReason::FHBelow: return "f_H below the axis";
    case FallbackReason::FHAbove: return "f_H above the axis (O present)";
    case FallbackReason::ZNOutside: return "Z_N outside the axis";
    case FallbackReason::EtaBelow: return "eta below 0";
    case FallbackReason::EtaAbove: return "eta above 1";
    case FallbackReason::RhoOutside: return "rho outside the axis";
    case FallbackReason::Count: break;
  }
  return "?";
}

std::string ReactingFlow::fallbackReport(int level, const char* indent) const {
  std::string out;
  char line[512];
  const auto& st = stats_;
  long total = 0;
  double seconds = 0;
  for (const auto& f : st.fallback) total += f.count, seconds += f.seconds;
  std::snprintf(line, sizeof line, "%sfallback level %d: %ld CVODES updates, %.3f thread-s in CVODES; react() wall %.3f s\n", indent,
                level, total, seconds, st.reactWall);
  out += line;
  if (routes_) {
    std::snprintf(line, sizeof line,
                  "%s  routes (TABLE_ALL.md): inert %ld; pair H2/H %ld (%ld sub-steps), O2/O %ld (%ld sub-steps), %.3f thread-s; "
                  "pair sent to CVODES %ld (%ld by the domain); cold premixed (route C) %ld\n",
                  indent, st.routeInert, st.routePair[0], st.routePairSubsteps[0], st.routePair[1], st.routePairSubsteps[1],
                  st.routePairSeconds, st.routePairCap, st.routePairOutside, st.routeColdMix);
    out += line;
  }
  if (stiff_) {
    long refused = 0;
    std::string causes;
    for (std::size_t r = 1; r < rodas3::kRefusals; ++r)
      if (st.routeStiffRefused[r]) {
        refused += st.routeStiffRefused[r];
        causes += std::string(causes.empty() ? "" : ", ") + rodas3::refusalName(r) + " " + std::to_string(st.routeStiffRefused[r]);
      }
    std::snprintf(line, sizeof line, "%s  route R (CHEM_INTEGRATOR.md): %ld updates, %ld sub-steps, %ld rejected; %ld refused to CVODES%s%s%s\n",
                  indent, st.routeStiff, st.routeStiffSubsteps, st.routeStiffRejected, refused, causes.empty() ? "" : " (",
                  causes.c_str(), causes.empty() ? "" : ")");
    out += line;
  }
  for (std::size_t r = 0; r < kFallbackReasons; ++r) {
    const auto& f = st.fallback[r];
    if (f.count == 0) continue;
    std::snprintf(line, sizeof line,
                  "%s  %-34s %ld (%.3f thread-s): T %.4g to %.4g K, rho %.4g to %.4g, f_H %.6g to %.6g, eta %.4g to %.4g, Y_H %.3g to %.3g\n",
                  indent, fallbackReasonName(r), f.count, f.seconds, f.tMin, f.tMax, f.rhoMin, f.rhoMax, f.fhMin, f.fhMax, f.etaMin,
                  f.etaMax, f.yHMin, f.yHMax);
    out += line;
  }
  if (st.fallback[static_cast<std::size_t>(FallbackReason::HOnly)].count > 0) {
    out += indent;
    out += "  f_H 1 by Y_H (rows: <=1e-14, to 1e-12, 1e-10, 1e-8, 1e-6, above) and T (columns: <200, to 500, 1000, 2000 K, above):";
    for (std::size_t yb = 0; yb < kHOnlyYBins; ++yb) {
      out += yb ? " |" : " ";
      for (std::size_t tb = 0; tb < kHOnlyTBins; ++tb) out += " " + std::to_string(st.hOnly[yb * kHOnlyTBins + tb]);
    }
    out += "\n";
  }
  return out;
}

double ReactingFlow::step(double maxDt) {
  // The first half reaction step heats the gas, which can lower the flow's CFL limit below the
  // planned step. Re-plan from the saved composition until the flow takes the full step, so both
  // reaction halves span exactly half the flow step.
  // Steps end on the flow's schedule events (valves, igniter) so both halves stay symmetric.
  double planned = std::min({flow_.stableDt(), maxDt, flow_.nextEvent(flow_.time()) - flow_.time()});
  if (spray_) planned = std::min(planned, spray_->nextEvent(flow_.time()) - flow_.time());
  if (chemistry_ != Chemistry::FiniteRate) {
    // Equilibrium is reached after every flow step, so a split is not needed: flow, then relax.
    const double taken = flow_.step(planned);
    if (spray_) spray_->advance(taken);
    react(taken);
    ++stats_.steps;
    return taken;
  }
  saved_ = flow_.partialDensities();
  for (int attempt = 0;; ++attempt) {
    react(0.5 * planned);
    const double limit = flow_.stableDt();
    if (limit >= planned) break;
    if (attempt == 20) throw std::runtime_error("Reaction step keeps lowering the flow time step.");
    ++stats_.replans;
    flow_.setPartialDensities(saved_);
    planned = limit;
  }
  const double taken = flow_.step(planned);
  if (taken < planned) ++stats_.asymmetricSteps;  // admissibility rejection inside the flow step
  if (spray_) spray_->advance(taken);
  react(0.5 * taken);
  ++stats_.steps;
  return taken;
}

double ReactingFlow::implicitStep(double dt, const Flow::ImplicitControl& control, bool inside, bool again) {
  if (chemistry_ == Chemistry::FiniteRate || spray_)
    throw std::runtime_error("The implicit prototype takes equilibrium or frozen chemistry and no spray.");
  if (inside && !table_) throw std::runtime_error("The projection inside the implicit step needs Table A.");
  Flow::ImplicitControl c = control;
  // The projection's own failures (Cantera's, at a non-finite iterate) reach the step as std::runtime_error,
  // which it takes as a failed attempt and halves the step.
  if (inside)
    c.project = [this] {
      try {
        react(0);
      } catch (const std::runtime_error&) {
        throw;
      } catch (const std::exception& e) {
        throw std::runtime_error(std::string("The projection failed: ") + e.what());
      }
    };
  if (!again && !inside) throw std::invalid_argument("The projection after the step is skipped only with it inside.");
  const double taken = flow_.implicitStep(dt, c);
  if (again) react(taken);
  ++stats_.steps;
  return taken;
}

void ReactingFlow::advanceTo(double target) {
  if (!std::isfinite(target) || target < flow_.time()) throw std::invalid_argument("Invalid target time.");
  while (flow_.time() < target) step(target - flow_.time());
}

// The checkpoint's fields (docs/evidence/RESTART.md); the wall time is not kept.
template <class Self, class Io> void ReactingFlow::checkpoint(Self& self, Io& io) {
  io.mark("reacting");
  io.same(static_cast<int>(self.chemistry_), "the chemistry");
  auto& st = self.stats_;
  io.field(st.steps), io.field(st.asymmetricSteps), io.field(st.replans), io.field(st.maxTemperatureMismatch);
  io.field(st.maxClippedFraction), io.field(st.tableCells), io.field(st.tableClamped), io.field(st.tableFallbacks);
  io.field(st.auditedCells), io.field(st.auditTemperature), io.field(st.auditMassFraction);
  io.field(st.manifoldCauses), io.field(st.manifoldMaxSnap), io.field(st.manifoldPartial), io.field(st.manifoldCellCauses);
  io.field(st.manifoldFrozenWeight), io.field(st.manifoldFrozenNode);
  io.field(st.skippedCells), io.field(st.integratedCells);
  io.field(self.tableCalls_);
}
void ReactingFlow::writeCheckpoint(CheckpointWriter& out) const { checkpoint(*this, out); }
void ReactingFlow::readCheckpoint(CheckpointReader& in) { checkpoint(*this, in); }

}  // namespace crucible::thermo
