#pragma once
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
};
Ledger evaluate(const Inputs& inputs);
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
