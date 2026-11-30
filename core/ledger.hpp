#pragma once
#include "core/flow.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

// The shared performance ledger (docs/LEDGER.md): what every regime reports, by the same arithmetic. It reads only
// what crosses the device's boundary, as efflux elements, so it never asks whether an element is a gas ring, a
// plasma ring, a drop or a particle.
namespace crucible {
class Flow;
class Medium;
struct Measurements;
namespace ledger {
inline constexpr double kStandardGravity=9.80665;  // m/s^2, for Isp

// One element of the efflux: a mass flow [kg/s] with its axial velocity and transverse speed [m/s], the pressure
// force it adds on the exit station [N], and its specific enthalpy above the supply's dead state, split in three
// [J/kg] (LEDGER.md, section 3), each never negative.
struct Element {
    double massFlow{}, axialVelocity{}, transverseSpeed{}, pressureForce{};
    double unmixedEnthalpy{}, boundEnthalpy{}, thermalEnthalpy{};
    // 5/3 k [J/kg], the turbulent part of the engine's total enthalpy h + u^2 / 2 + 5/3 k (LEDGER.md, check L4c);
    // zero where the flow carries no modelled turbulence. Not used by the relativistic elements.
    double turbulentEnthalpy{};
    // A liquid element (docs/evidence/EVALUATION.md, section 2): its energy above the supply's dead state less its
    // axial kinetic energy [J/kg], on the line `liquid`; its three gas enthalpies are then zero. Unevaporated liquid
    // is neither thermal nor bound gas energy. Not used by the relativistic elements.
    double liquidEnthalpy{};
};
// availablePower: the power in less the supplied mass flow times the supply's dead-state enthalpy [W].
// wallHeat: net heat leaving the medium through walls [W]. storage: dE/dt of the medium inside [W].
struct Inputs {
    std::vector<Element> elements;
    double availablePower{}, wallHeat{}, storage{};
    // Relativistic elements (LEDGER.md, Relativistic elements; check L6): when set, each element's axialVelocity and
    // transverseSpeed are its momentum per rest mass, gamma v, its massFlow its rest-mass flow, and every kinetic line
    // uses (gamma - 1) c^2. radiated: the energy flow leaving in massless products [W], radiatedMomentum their axial
    // momentum flow [N], added to the thrust; both only with `relativistic`.
    bool relativistic{false};
    double radiated{}, radiatedMomentum{};
    // The supply's dead-state enthalpy on the medium's own zero [J/kg] (ofChamber sets it): the elements' three
    // enthalpies are above it, so totalEnergyFlow can be compared with an engine's booked outlet energy flow.
    double enthalpyZero{};
};
struct Ledger {
    double massFlow{}, momentumFlow{}, pressureForce{}, thrust{};
    double exhaustSpeed{}, specificImpulse{}, limitSpeed{};
    double availablePower{}, jetPower{}, kineticPower{}, efficiency{};
    // The loss lines [W]; pressureCredit subtracts from them. residual closes the sum.
    double unmixed{}, bound{}, thermal{}, transverse{}, nonUniform{}, wallHeat{}, storage{}, pressureCredit{}, residual{};
    // Added with the relativistic extension, in every regime: sum dm |u| [N], momentumFlow over it, the thrust over
    // that of the ideal collimated beam with the same energy flow and mass flow (sqrt(eta) at low speed), the
    // radiated line [W], and whether the elements were relativistic.
    double scalarMomentumFlow{}, axialFraction{}, thrustRatio{}, radiated{};
    bool relativistic{false};
    // The turbulent kinetic energy's loss line [W], the sum of dm times 5/3 k (check L4c); in the residual.
    double turbulent{};
    // The liquid leaving unevaporated [W], the sum of dm times liquidEnthalpy (EVALUATION.md); in the residual.
    double liquid{};
};
Ledger evaluate(const Inputs& inputs);
// evaluate() in its two steps (docs/evidence/PULSE.md, section 1): the element sums every line is formed from, and
// the lines formed from the sums and the inputs' powers (fromSums does not read inputs.elements).
struct Sums {
    double mass{}, momentum{}, pressure{}, unmixed{}, bound{}, thermal{}, transverse{}, axialKinetic{}, scalarMomentum{};
    double turbulent{};  // the sum of dm times 5/3 k (check L4c); not formed for relativistic elements
    double liquid{};     // the sum of dm times liquidEnthalpy (EVALUATION.md); not formed for relativistic elements
};
Sums sums(const std::vector<Element>& elements,bool relativistic);
Ledger fromSums(const Sums& sums,const Inputs& inputs);

// The ledger over a pulse (PULSE.md): each step's rates added times dt, the lines formed from the totals by
// fromSums, so masses are in kg, impulses in N s and every power line an energy in J. eta = I^2 / (2 m E).
class PulseAccumulator {
public:
    // One step: `rates` holds the efflux elements and the wall heat flow (and radiated lines) as rates (its
    // availablePower and storage are not read); coilPower is the coil's power into the medium and field [W],
    // negative when the coil takes energy back.
    void add(const Inputs& rates,double dt,double coilPower=0);
    struct Result {
        Ledger ledger;  // the totals; availablePower is E = pulseEnergy + coilIn - coilOut [J]
        double pulseEnergy{}, coilIn{}, coilOut{}, duration{};
        double coupling{};  // I^2 / (2 m pulseEnergy), against the pulse's own energy alone
        double backgroundGain{};  // the energy handed to a declared background [J], a loss line (MHD.md section 29)
    };
    // pulseEnergy: the supplied pulse's energy above its dead state [J]; storage: the energy inside at the window's
    // end less at its start [J]; frozenBound: bound energy carried out that the elements do not hold [J] (PULSE.md,
    // section 3).
    // backgroundGain: the energy the pulse hands a declared background [J] (MHD.md section 29), booked as its own line
    // and taken out of the residual; 0 leaves every line as before.
    [[nodiscard]] Result result(double pulseEnergy,double storage,double frozenBound=0,double backgroundGain=0) const;
    [[nodiscard]] const Sums& totals() const { return totals_; }
private:
    Sums totals_;
    double wallHeat_{}, radiated_{}, radiatedImpulse_{}, coilIn_{}, coilOut_{}, duration_{};
    bool relativistic_{false};
    long steps_{};
};

// A declared supplied pulse (PULSE.md, section 3): a uniform sphere of `mass` [kg] and `radius` [m] centred on the
// axis at z = centre, of the calorically perfect `gas`, with thermal, directed (self-similar expansion u = U s / a)
// and ionization energies [J], in a declared background (density [kg/m^3], pressure [Pa]). label: "synthetic"
// unless it names its published source.
struct Pulse {
    std::string label{"synthetic"};
    double mass{}, radius{}, centre{};
    double thermal{}, directed{}, ionization{};
    Gas gas{};
    double backgroundDensity{}, backgroundPressure{};
    // What Mhd::setInitialState takes (cells, swirl, toroidal; no induced flux), with what the mesh holds.
    struct State {
        std::vector<Primitive> cells;
        std::vector<double> swirl, toroidal;
        // The tracer (PULSE.md section 5, amended): cell-major mass fractions of "pulse" and "background".
        std::vector<double> massFractions;
        double expansionSpeed{}, pulseMass{}, directedEnergy{}, thermalEnergy{}, axialMomentum{};
        double backgroundMass{}, backgroundEnergy{};
    };
    // Each cell's fraction inside the sphere from subdivisions^2 sub-cells weighted by r; the pulse density so the
    // mesh holds `mass` exactly; U and the pulse pressure so the mesh holds `directed` and `thermal` exactly.
    [[nodiscard]] State initialState(const Mesh& mesh,int subdivisions=8) const;
    [[nodiscard]] double energy() const { return thermal+directed+ionization; }
    // The frozen ionization carried out by an expelled mass (min(1, expelled / mass) of it).
    [[nodiscard]] double frozenIonization(double expelled) const { return ionization*std::fmin(1.0,expelled/mass); }
};
// The efflux's total energy flow on the medium's enthalpy zero [W]: the sum over the elements of
// dm (enthalpyZero + unmixed + bound + thermal + turbulent + liquid + (u_a^2 + u_t^2) / 2). Not for relativistic
// elements.
double totalEnergyFlow(const Inputs& inputs);
// The lines as fractions of the available power, one per row, for a log.
std::string table(const Ledger& ledger);

// Uncertainty by source (LEDGER.md, section 5). The classes are the same in every regime.
enum class Source { Discretization, Settling, Model, Input, Closure };
// One source's bracket: the quantity's signed deviations from its central value at the bracket's two ends.
struct Contribution {
    Source source{Source::Model};
    std::string name;
    double first{}, second{};
    [[nodiscard]] double fall() const;  // the larger fall of the two ends, never negative
    [[nodiscard]] double rise() const;  // the larger rise, never negative
};
// The judged band: the central value less the sum of the falls and plus the sum of the rises (an envelope of
// one-at-a-time intervals, as docs/validation/RL10A33A_PROTOCOL.md); the quadrature sums are carried beside it.
struct Band {
    double central{};
    std::vector<Contribution> contributions;
    [[nodiscard]] double lower() const;
    [[nodiscard]] double upper() const;
    [[nodiscard]] double quadratureBelow() const;
    [[nodiscard]] double quadratureAbove() const;
    // One class's subtotal of falls (below) or rises.
    [[nodiscard]] double below(Source source) const;
    [[nodiscard]] double above(Source source) const;
};

// H/O gas. The lowest-enthalpy composition the mass fractions y can form at T = 0 as a gas: every O in H2O while
// H lasts, then O2; the left-over H as H2. Species made of anything but H and O keep their mass fraction. The
// medium must hold H2, O2 and H2O by those names when y holds both elements.
std::vector<double> deadStateHO(const Medium& medium, const double* y);
// h(0, y): the enthalpy as T -> 0 at fixed composition [J/kg].
double zeroEnthalpy(const Medium& medium, const double* y);

// The chemical engine's inputs from a Chamber flow at its present state: the exit column's cells as elements, and
// the available power from the supplies at their present opening plus the igniter. `mean` supplies the wall heat
// (its period mean); `storage` is dE/dt of the gas [W], zero for a settled run. With `atFace` each ring's state is
// extrapolated linearly from the last two columns' cells to the exit face (LEDGER.md, check L4b); without it the
// last column's cell values are used as they are.
Inputs ofChamber(const Flow& flow, const Measurements& mean, double storage, bool atFace=true);
} // namespace ledger
} // namespace crucible
