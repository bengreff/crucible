#pragma once
#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "core/ledger.hpp"

// The evaluation at the end of a run (docs/evidence/EVALUATION.md): the shared ledger over the judged window, the
// engine's F_vac, Isp, c* and eta, and a ledger::Band on each by source. One code path for a single Flow and for the
// AMR composite: the caller gathers each sample's exit rings (exitRings, per level with its ownership test) and
// running totals; evaluate() does the rest.
namespace crucible {
class Flow;
class Medium;
struct Measurements;
namespace evaluation {

// One exit ring at one sample, its enthalpies on the medium's own zero [J/kg]; the dead-state split is made over the
// window, once the supply's dead state is known.
struct Ring {
    double massFlow{}, axialVelocity{}, transverseSpeed{}, pressureForce{};
    double deadEnthalpy{};       // h(0, Y_dead) of the ring's own elements
    double zeroEnthalpy{};       // h(0, Y)
    double enthalpy{};           // h(T, Y)
    double turbulentEnthalpy{};  // 5/3 k
};
// The exit column of one Flow as rings at its exit face (LEDGER.md, check L4b's extrapolation: 1.5 times the last
// cell less 0.5 times the one before, mass fractions floored at 0 and renormalised, rho k floored at 0), for the
// cells `owned` accepts. The cell before is used only where `inner` accepts it; otherwise the ring keeps its cell's
// values and `*unextrapolated` (if given) is incremented. A single Flow passes predicates that accept every cell.
std::vector<Ring> exitRings(const Flow& flow, const std::function<bool(std::size_t)>& owned,
                            const std::function<bool(std::size_t)>& inner, bool atFace=true, int* unextrapolated=nullptr);

// Running totals at one sample [s, kg, J, kg m/s]: a window's mean rate is the change over the window over its length.
struct Totals {
    double time{};
    // The gas: the composite's (or one Flow's) booked integrals and energy content, and level 0's igniter energy
    // (Amr::measurements leaves igniterEnergy at zero).
    double outletMass{}, inletEnergy{}, outletEnergy{}, wallHeat{}, gasEnergy{}, igniterEnergy{};
    // Booked beside the energy rate (EVALUATION.md, check E6), summed over the levels: the turbulence correction's
    // energy (in the gas's energy budget), the clipped and the prescribed rho k (at fixed total energy, printed only),
    // the gas's exchanged energy (the spray's exchange as the gas booked it), and level 0's igniter energy alone.
    double correctionEnergy{}, clippedTurbulentEnergy{}, prescribedTurbulentEnergy{}, exchangedEnergy{}, baseIgniterEnergy{};
    // The liquid (Spray::ledger(); its energy is enthalpy plus kinetic energy on the gas's enthalpy zero), and the
    // liquid held now (Spray::liquidEnergy()). wallLoss: kinetic energy lost at wall impacts.
    double injectedMass{}, injectedEnergy{}, outflowMass{}, outflowEnergy{}, outflowMomentum{}, liquidEnergy{}, wallLoss{};
    double liquidExchangedEnergy{};  // the spray's exchange as the liquid booked it (Spray::ledger().exchangedEnergy)
};
// The gas's part of the totals from a Measurements (one Flow's; for the composite, the fields Amr::measurements leaves
// at zero are summed over the levels by the caller: igniterEnergy, correctionEnergy, the rho k sources, exchangedEnergy).
Totals gasTotals(const Measurements& m);

struct Record {
    Totals totals;
    std::vector<Ring> rings;
    double thrust{}, cstar{};  // the driver's series at the sample: F_vac [N] and c* [m/s]
    int unextrapolated{};
};

// A gas supply over the window: its mass flow at its opening [kg/s], h(T_0, Y) [J/kg] and composition.
struct GasSupply {
    double massFlow{}, enthalpy{};
    std::vector<double> composition;
};
// The gas supplies of a Flow's Definition at their opening at the Flow's time (as ledger::ofChamber takes them).
std::vector<GasSupply> gasSupplies(const Flow& flow);

// The settle judge on one series sampled at the window's spacing (tests/rl10_tier1.cpp, settle()): its batch-means
// standard error as a fraction of the series' mean, the batch length, and whether the batches are shorter than 10 tau.
// se not finite: not judged (a window too short for its batches).
struct Judged {
    double se{}, batch{};
    bool shortBatches{false};
};
using Judge=std::function<Judged(const std::vector<double>&)>;

struct Setup {
    const Medium* medium{};
    std::vector<GasSupply> supplies;
    std::vector<double> liquidComposition;  // the liquid's mass fractions in the medium's species (pure O2)
    double chamberFlow{}, inletFlow{};      // the two Isp denominators [kg/s]
    Judge judge;
    std::string label;
    bool judged{false};   // the judged window (t_s's), or a development window
    bool settled{false};  // the settle judge's verdict on that window
};

// One reported quantity: its band (central value and the filled contributions) and its named empty slots.
struct Quantity {
    std::string name, unit;
    ledger::Band band;
    std::vector<std::pair<ledger::Source, std::string>> slots;
    Judged settling;
};

struct Result {
    std::string label;
    bool judged{false}, settled{false};
    double start{}, end{};
    std::size_t samples{};
    int unextrapolated{};  // the most rings at one sample kept at their cell's values
    ledger::Inputs inputs;
    ledger::Ledger ledger;
    // The liquid line's two parts [W]: as unmixed gas of its composition at 0 K, and the rest (phase, its own heat,
    // its transverse and non-uniform kinetic energy).
    double liquidAsGas{}, liquidRest{};
    // Reported beside the ledger, not judged [kg/s, N, W].
    double gasMassFlow{}, bookedOutletMassFlow{}, liquidMassFlow{};
    double elementThrust{}, bookedThrust{};
    double efflux{}, bookedEfflux{};
    double powerIn{}, bookedPowerIn{};
    // inlet + igniter + liquid in + wall heat into the gas + turbulence correction - outlet - liquid out - wall loss
    // - storage, over P_av (check E6)
    double bookedClosure{};
    // The booked sources as mean powers over the window [W] (check E6).
    double correctionPower{}, clippedPower{}, prescribedPower{}, gasExchangedPower{}, liquidExchangedPower{};
    double igniterPower{}, baseIgniterPower{};
    std::vector<Quantity> quantities;
};

// The settling contribution of a series: minus and plus the judge's relative SE times |central|. *judged (if given)
// gets the judge's verdict. Returns false (and no contribution) when the judge's SE is not finite.
bool settling(const std::vector<double>& series, double central, const Judge& judge, ledger::Contribution& out,
              Judged* judged=nullptr);

// The evaluation over (start.time, window.back().totals.time]: `window` holds the samples after `start`, in order.
Result evaluate(const Totals& start, const std::vector<Record>& window, const Setup& setup);
// The protocol's band of a quantity (EVALUATION.md, section 4): discretization, model and input, and settling only if
// the window is unsettled; no closure.
ledger::Band protocolBand(const Quantity& quantity, bool settled);
// For the log.
std::string report(const Result& result);
// <out>_evaluation.tsv (EVALUATION.md, section 5). Throws if the file cannot be written.
void write(const Result& result, const std::string& path);
const char* sourceName(ledger::Source source);
} // namespace evaluation
} // namespace crucible
