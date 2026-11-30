#pragma once

#include <array>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "core/equilibrium_table.hpp"
#include "core/flow.hpp"
#include "core/manifold_runtime.hpp"
#include "adapters/chem_integrator.hpp"

namespace crucible { class Spray; }

namespace crucible::thermo {

// Reacting flow by symmetric (Strang) splitting: half reaction step, one flow step, half reaction
// step. Reaction acts per cell at fixed density and total energy (closed adiabatic constant-volume
// parcel, CVODES BDF over Cantera rates). The flow's medium must be the mechanism's species in the
// mechanism's order (ReactionSource::medium()). Each worker thread owns its Cantera context.
//
// Chemistry selects the reaction model applied in every cell alike:
// FiniteRate integrates the mechanism's kinetics (the physical model).
// LocalEquilibrium relaxes each cell to constant-(u, v) equilibrium after every flow step: the
// infinitely fast limit, used to verify against CEA. It burns any cold premixed gas at once, so an
// igniter has no role in it.
// Frozen leaves composition unchanged.
enum class Chemistry { FiniteRate, LocalEquilibrium, Frozen };

// The CVODES fallback's reasons (ReactingFlow::fallbackReasonName; docs/evidence/TABLE_ALL.md): Table B's causes
// (ManifoldRuntime::Cause, whose OutsideAxes is never used here), then OutsideAxes split by its axis.
enum class FallbackReason : int {
  HOnly = static_cast<int>(ManifoldRuntime::Cause::Count),  // f_H 1: no O present (H2, H and inerts)
  OOnly,       // f_H 0: no H present
  FHBelow,     // H and O present, f_H below the axis
  FHAbove,     // H and O present, f_H above the axis
  ZNOutside,
  EtaBelow,
  EtaAbove,
  RhoOutside,
  Count
};
inline constexpr std::size_t kFallbackReasons = static_cast<std::size_t>(FallbackReason::Count);

class ReactingFlow {
 public:
  // One fallback reason's tally: CVODES updates, their thread time [s], and the refused states' ranges.
  struct Fallback {
    long count = 0;
    double seconds = 0;
    double tMin = std::numeric_limits<double>::infinity(), tMax = -std::numeric_limits<double>::infinity();
    double rhoMin = std::numeric_limits<double>::infinity(), rhoMax = -std::numeric_limits<double>::infinity();
    double fhMin = std::numeric_limits<double>::infinity(), fhMax = -std::numeric_limits<double>::infinity();
    double etaMin = std::numeric_limits<double>::infinity(), etaMax = -std::numeric_limits<double>::infinity();
    double yHMin = std::numeric_limits<double>::infinity(), yHMax = -std::numeric_limits<double>::infinity();
    void add(const Fallback& o);
  };
  // The H-only fallback's bins: Y_H by decade (0: at most 1e-14, then to 1e-12, 1e-10, 1e-8, 1e-6, above) and T
  // (0: below 200 K, then to 500, 1000, 2000 K, above).
  static constexpr std::size_t kHOnlyYBins = 6, kHOnlyTBins = 5;
  struct Stats {
    long steps = 0;
    long asymmetricSteps = 0;  // flow step came back shorter than planned (step rejection)
    long replans = 0;          // first half reaction redone because it lowered the CFL step
    double maxTemperatureMismatch = 0;  // |T_chemistry - T_core| after reaction substeps [K]
    double maxClippedFraction = 0;      // largest -Y_k set to zero after a reaction substep
    // Equilibrium table (useEquilibriumTable): cells taken from it, those clamped to its low-energy
    // edge, and those outside it that took the direct call. The audit's cells, and its largest
    // |T_core(table Y) - T_Cantera| [K] and |Y_table - Y_Cantera| over those inside the table.
    long tableCells = 0, tableClamped = 0, tableFallbacks = 0, auditedCells = 0;
    double auditTemperature = 0, auditMassFraction = 0;
    double reactWall = 0;  // wall time inside react() [s]
    // Table B (useManifoldTable): cell updates by cause (ManifoldRuntime::Cause; Table is the table's own,
    // every other cause took CVODES), the largest max|dY| of a placed point the table stepped, and the table's
    // updates placed at w < 1 (in part by s).
    std::array<long, static_cast<std::size_t>(ManifoldRuntime::Cause::Count)> manifoldCauses{};
    double manifoldMaxSnap = 0;
    long manifoldPartial = 0;
    // The same counts per cell: [q * Cause::Count + cause], q the flow's cell index (zeroed if the cell count changes).
    std::vector<long> manifoldCellCauses;
    // FrozenCorner updates by the weight of the heaviest refusing corner, by decade: below 1e-30, to 1e-12, to
    // 1e-6, to 1e-2, and above; and by that corner's table node (sized to the table's nodes).
    std::array<long, 5> manifoldFrozenWeight{};
    std::vector<long> manifoldFrozenNode;
    // FiniteRate cell updates the chemistry skip left unchanged (setChemistrySkip), and those CVODES integrated.
    long skippedCells = 0, integratedCells = 0;
    // Of the skipped, those left frozen below the cold limit (not checkpointed: counted since this process started).
    long coldCells = 0;
    // With Table B, the integrated (CVODES) updates by FallbackReason, and the H-only ones binned by Y_H and T
    // ([y * kHOnlyTBins + t]). Not checkpointed: counted since this process started.
    std::array<Fallback, kFallbackReasons> fallback{};
    std::array<long, kHOnlyYBins * kHOnlyTBins> hOnly{};
    // setPairRoutes (TABLE_ALL.md): updates taken by route I, by route P for H2/H and O2/O with their sub-steps and
    // thread time [s], and route P's cells sent on to CVODES (its sub-step cap or temperature range). Not
    // checkpointed: counted since this process started.
    long routeInert = 0, routePairCap = 0, routePairOutside = 0;
    std::array<long, 2> routePair{}, routePairSubsteps{};
    double routePairSeconds = 0;
    long routeColdMix = 0;  // route C (TABLE_ALL.md, "Cover 2"), not checkpointed
    // Route R (setStiffRoute; CHEM_INTEGRATOR.md): updates it took, their accepted and rejected sub-steps, and its
    // refusals (sent on to CVODES) by rodas3::Refusal. Not checkpointed.
    long routeStiff = 0, routeStiffSubsteps = 0, routeStiffRejected = 0;
    std::array<long, rodas3::kRefusals> routeStiffRefused{};
  };
  static const char* fallbackReasonName(std::size_t reason);
  // The fallback tally as text lines, each starting with indent; level names the AMR level.
  std::string fallbackReport(int level, const char* indent = "  ") const;
  // Sets the flow's thread count (Flow::setThreads), whose pool then runs the reaction loops too;
  // it must not change while this object lives.
  ReactingFlow(Flow& flow, const std::string& mechanism, int threads, double rtol = 1e-8,
               double atol = 1e-14, Chemistry chemistry = Chemistry::FiniteRate);
  ~ReactingFlow();
  ReactingFlow(const ReactingFlow&) = delete;
  ReactingFlow& operator=(const ReactingFlow&) = delete;

  // The PaSR turbulence-chemistry closure (TECHNICAL_PLAN step 7, "PaSR") in every cell alike: each
  // reaction substep integrates dz/dt = kappa_eff(z) f(z) with the cell's mixing time and
  // segregation frozen at the substep's start (Flow::mixingInputs, mixing constant cmix) and the
  // chemical time over the named species. Needs FiniteRate chemistry and a flow with turbulence.
  void setMixingClosure(double cmix, const std::vector<std::string>& species);
  // The closure's inputs of the last reaction substep, per cell (empty without the closure).
  const std::vector<double>& mixingTimes() const { return mixingTime_; }
  const std::vector<double>& segregations() const { return segregation_; }
  double step(double maxDt = std::numeric_limits<double>::infinity());
  void advanceTo(double time);
  // The implicit prototype (docs/evidence/IMPLICIT_PROTOTYPE.md): one Flow::implicitStep of dt, then the equilibrium
  // projection (react) as after an explicit step, so the BDF2 history is the projected state. Equilibrium or frozen
  // chemistry only, no spray. Returns the step taken. inside (Table A only): the projection also before each inner
  // residual, so the step's iterates carry the equilibrium composition and the split after it moves only the transported
  // composition of the final update. again (false only with inside): no projection after the step, whose result the
  // step itself projected (the m25 trace, IMPLICIT_PROTOTYPE.md).
  double implicitStep(double dt, const Flow::ImplicitControl& control, bool inside = false, bool again = true);
  // Table A (TECHNICAL_PLAN, *Lightweight engine*; docs/evidence/TABLE_A.md): with LocalEquilibrium,
  // each cell's equilibrium comes from the table, and cells outside it take the direct Cantera call.
  // Every audit-th reaction call (0: never) also makes the direct call in every cell and records the
  // difference in the stats; the table's result is kept. The table must list the mechanism's species
  // in order and outlive this object.
  void useEquilibriumTable(const EquilibriumTable& table, long audit = 0);
  // Table B (TECHNICAL_PLAN, *Lightweight engine*; docs/evidence/TABLE_B.md, "The runtime's step on the placed
  // point"): with FiniteRate and no PaSR closure, each cell is placed on the table's blended curve and advanced
  // along it; a cell the table does not handle (counted by cause in the stats) is integrated by CVODES as
  // without the table. The table must be built with the specific entropy from the same mechanism, and outlive
  // this object.
  void useManifoldTable(const ManifoldTable& table);
  void react(double dt);  // one reaction substep over every cell (equilibrium: dt is unused)
  // The chemistry skip (docs/evidence/SPEED.md, "The chemistry skip"), on unless set off: with FiniteRate, a
  // cell whose species include no reactive one (one some reaction changes) is left unchanged, since every rate
  // is zero there; so is a cell at or below kSkipTemperature whose one reactive species is H2, or O2 (no
  // oxidizer, or no fuel). The one reaction such a cell can start is the molecule's dissociation into its atoms
  // (checked on the mechanism at construction; if it fails, that molecule is not skipped), whose equilibrium
  // bounds the change at any step length (tests/chemistry_skip_tests.cpp). A partial density that is not exactly
  // zero, negative included, counts as present. The atom may be present too, at 0 < Y <= kAtomTrace, if the mechanism
  // has no reaction direction that needs no reactive species but the molecule and the atom and changes another
  // (dissociation and recombination only): the cell then moves only toward the dissociation equilibrium, so its
  // change at any step length is at most the larger of Y_atom and the atom's equilibrium fraction. The atoms
  // come from CVODES itself, which leaves the H2 it integrates with a positive trace of H.
  // With setColdLimit(t), every cell below t is left unchanged too, whatever its species: not exact but a model,
  // frozen chemistry below the mechanisms' fits (kColdLimit, their 200 K floor). Off by default (0); RL10 tier 1 sets
  // it, where past t_L the LOX's O2 reaches the cold H2 expanding in the nozzle and CVODES failed there at 2.4 K
  // (flag -4, h 1.4e-31 s; SPEED_PLAN.md 7.5). Inferred, not computed: below 200 K the rates with an activation
  // barrier are nil, and the barrierless recombinations have only the radicals' traces to act on.
  static constexpr double kSkipTemperature = 500, kAtomTrace = 1e-14, kColdLimit = 200;
  void setChemistrySkip(bool on) { skip_ = on; }
  // Routes I and P (docs/evidence/TABLE_ALL.md, section 2), off unless set: with FiniteRate and no PaSR closure, a
  // cell the skip and the cold limit leave to CVODES is first taken by route I if its clipped composition holds no
  // reactive species (set to that composition, exactly what CVODES gives back there), else by route P if it holds
  // only H2 and H, or only O2 and O, besides inert species, within PairRuntime's temperatures: 2X + M <=> X2 + M
  // integrated in closed form from the mechanism's own rates (ReactionSource::pairReactions). A pair whose reactions
  // do not fit the form keeps CVODES; pairNote() says which and why.
  void setPairRoutes(bool on);
  const std::string& pairNote() const { return pairNote_; }
  bool coldMixRoute() const { return coldMix_; }  // route C passed its construction check
  // Route R (docs/evidence/CHEM_INTEGRATOR.md), off unless set or CRUCIBLE_CHEM_STIFF=1 at construction: with FiniteRate
  // and no PaSR closure, a cell left to CVODES by the skip, the cold limit and routes I, P and C is first advanced by
  // our own RODAS3 integrator (StiffIntegrator) at this object's rtol and atol, written back as the CVODES path writes
  // back; a refusal goes on to CVODES. Throws if the mechanism has more species than rodas3::kMaxN holds.
  // scheme 3: RODAS3 (CRUCIBLE_CHEM_STIFF=1); 4: RODAS4 (amendment A2, CRUCIBLE_CHEM_STIFF=4).
  void setStiffRoute(bool on, int scheme = 3);
  bool stiffRoute() const { return stiff_; }
  void setColdLimit(double t) { coldLimit_ = t; }
  // A liquid spray (core/spray.hpp) inside the shared step: it moves after the flow step with the
  // same dt, before the second reaction half (docs/evidence/SPRAY.md, Coupling). Null: none.
  void setSpray(crucible::Spray* spray) { spray_ = spray; }
  Chemistry chemistry() const { return chemistry_; }
  const Stats& stats() const { return stats_; }
  // A restart checkpoint (core/checkpoint.hpp, docs/evidence/RESTART.md): the stats and the audit's call
  // count. Each reaction call starts every cell afresh, so nothing else carries from one step to the next.
  void writeCheckpoint(CheckpointWriter& out) const;
  void readCheckpoint(CheckpointReader& in);

 private:
  struct Worker;
  void checkThreads() const;
  Flow& flow_;
  crucible::Spray* spray_ = nullptr;
  std::vector<std::unique_ptr<Worker>> workers_;
  Stats stats_;
  Chemistry chemistry_;
  std::vector<double> saved_;
  bool closure_ = false;
  double cmix_ = 1;
  std::vector<std::size_t> closureSpecies_;
  std::vector<double> mixingTime_, segregation_;
  const EquilibriumTable* table_ = nullptr;
  std::unique_ptr<ManifoldRuntime> manifold_;
  long audit_ = 0, tableCalls_ = 0;
  // The chemistry skip's species classes, bits of a cell's mask: 0 a species no reaction has, then H2 and O2
  // where the mechanism's check passed, then every other reactive species, then H and O where the closure check
  // passed (their indices in atom_, else the species count).
  enum : unsigned char { kFuel = 1, kOxidizer = 2, kReactive = 4, kFuelAtom = 8, kOxidizerAtom = 16 };
  std::vector<unsigned char> skipClass_;
  std::array<std::size_t, 2> atom_{};
  bool skip_ = true;
  double coldLimit_ = 0;
  std::size_t hIndex_ = 0;  // the H atom's medium index (the species count if none), for the fallback tally
  bool routes_ = false;
  bool stiff_ = false;  // route R
  double rtol_ = 0, atol_ = 0;
  // Route C (TABLE_ALL.md, "Cover 2"): on with the routes if its construction check passed.
  bool coldMix_ = false;
  std::size_t h2Index_ = 0, o2Index_ = 0;
  static constexpr double kColdMixT = 500, kColdMixDt = 1e-5, kColdMixTrace = 1e-14, kColdMixY = 1e-12, kColdMixDT = 1e-8;
  std::array<std::unique_ptr<PairRuntime>, 2> pair_;  // route P: H2/H, O2/O (null: CVODES)
  std::string pairNote_;
  // FALLBACKDUMP=<stem> (print-only, outside a checkpoint's CRUCIBLE_* signature; TABLE_ALL.md section 5): a sample of
  // the CVODES updates' start states, per ReactingFlow in construction order, to <stem>_<n>.csv, for checking a cover
  // offline. Per worker and reason, the first 100 refusals and every 1000th after.
  std::FILE* dump_ = nullptr;
  void reactTable();
  template <class Self, class Io> static void checkpoint(Self& self, Io& io);
};

}  // namespace crucible::thermo
