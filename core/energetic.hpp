#pragma once
#include "core/coil.hpp"
#include "core/ledger.hpp"

#include <cstdint>
#include <vector>

namespace crucible { class Flow; }

// Energetic charged products as a relativistic particle population in an applied field (docs/evidence/ANTIMATTER.md,
// section 2). The population's form follows the spray's parcels (core/spray.hpp): a weight (real particles per
// macro-particle), its own random stream, and running totals of what it exchanges with the device. Escaping
// particles become efflux elements of the shared ledger (core/ledger.hpp), with the relativistic extension.
namespace crucible::energetic {
inline constexpr double kLightSpeed=299792458.0;        // m/s
inline constexpr double kElementaryCharge=1.602176634e-19;  // C
inline constexpr double kMeV=1.78266192e-30;            // kg per MeV/c^2
inline constexpr double kPionMass=139.57039*kMeV;       // PDG
inline constexpr double kMuonMass=105.6583755*kMeV;     // PDG
inline constexpr double kPionLifetime=26.033e-9;        // s, proper mean lifetime of the charged pion

enum class Species : int { PionPlus, PionMinus, MuonPlus, MuonMinus, Other };

// One macro-particle: Cartesian position [m] and momentum per rest mass u = gamma v [m/s], rest mass and charge
// of one real particle [kg, C], weight (real particles it stands for), proper-time age and the proper age at
// which it decays [s] (infinity if it does not).
struct Particle {
    double x{}, y{}, z{}, ux{}, uy{}, uz{};
    double mass{}, charge{}, weight{1};
    double age{}, decayAge{};
    Species species{Species::Other};
    std::uint64_t random{};
    double born{};  // lab time of birth [s]
    double path{};  // distance travelled since birth [m] (the spray parcel's `distance`)
    [[nodiscard]] double gamma() const;
    [[nodiscard]] double r() const;
};
// A pion of the given sign, at the origin, with momentum per rest mass u.
Particle pion(int sign,double ux,double uy,double uz,double weight=1);

// The control volume zMin <= z <= zMax, r <= radius; each face open (escape: an efflux element) or absorbing
// (the particle's momentum and energy go to the device's structure).
struct Boundary {
    enum class Face { Open, Absorbing };
    double zMin{-1e30}, zMax{1e30}, radius{1e30};
    Face back{Face::Open}, exit{Face::Open}, side{Face::Open};
};

// Energy loss in a medium (ANTIMATTER.md, section 8): the Bethe mean rate, no density effect or shell corrections.
// zOverA [mol/kg] and excitation, the mean excitation energy I [J], are taken from the medium's species when zero.
struct Stopping {
    bool on{false};
    double zOverA{0}, excitation{0};
    double floorBetaGamma{0.1};  // below it the particle is stopped where it is
    double coarseFraction{0.05}; // steps losing more than this fraction of the kinetic energy are counted
};
// The Bethe mean mass stopping power [J m^2/kg] of a particle of rest mass `mass` [kg], charge [C] and momentum per
// rest mass u [m/s] in a material of zOverA [mol/kg] and mean excitation energy [J]: -dE/dx = it times the density.
double betheStopping(double mass,double charge,double u,double zOverA,double excitation);

struct Settings {
    Boundary boundary;
    Stopping stopping;
    bool decay{false};      // charged pions decay to muons (pi -> mu nu), the muons stable (ANTIMATTER.md)
    bool dilation{true};    // the proper age advances by dt / gamma (false: by dt)
    std::uint64_t seed{1};
};

// Running totals since construction, of real particles [kg, J, kg m/s]. Energies are kinetic, (gamma - 1) m c^2,
// except `radiated` (the massless products' whole energy). Axial momentum along +z (the exhaust direction).
struct Tally {
    double bornCount{}, bornMass{}, bornEnergy{}, bornMomentum{}, bornScalarMomentum{};
    double escapedCount{}, escapedMass{}, escapedEnergy{}, escapedMomentum{}, escapedScalarMomentum{};
    double absorbedCount{}, absorbedEnergy{}, absorbedMomentum{};
    double fieldImpulse{};      // the axial momentum the field gave the particles (minus the coils' impulse)
    double decays{}, decayReleased{};  // decays, and the kinetic energy they released (rest-mass difference) [J]
    double radiatedEnergy{}, radiatedMomentum{};  // the neutrinos' energy and axial momentum
    // Into the medium (Flow::exchange): kinetic energy lost, its axial momentum, the magnitude of the azimuthal
    // momentum the swirl-free gas cannot take (its energy is still deposited), particles stopped in the medium.
    double depositedEnergy{}, depositedMomentum{}, droppedSwirl{}, stoppedCount{};
    long coarseLosses{};
    long steps{};               // particle steps taken
};

// One escaped macro-particle as it crossed the boundary.
struct Escape {
    double x{}, y{}, z{}, ux{}, uy{}, uz{}, mass{}, charge{}, weight{}, time{};
    Species species{Species::Other};
    int face{};  // 0 back, 1 exit, 2 side
};

class Population {
public:
    Population(const field::Field& field,Settings settings);
    // With a medium: with settings.stopping.on, each step's energy loss inside the medium's mesh goes to its cells
    // through Flow::exchange at the end of advance(), as the spray's exchange.
    Population(const field::Field& field,Settings settings,Flow& medium);
    // A particle born now (its lab birth time is the population's time); draws its decay age if it decays.
    void add(Particle particle);
    // Moves every live particle across dt: drift dt/2, the Boris rotation in the field there, drift dt/2; then
    // decay and the boundary.
    void advance(double dt);
    // Advances by dt until no particle is left or maxTime has passed.
    void run(double dt,double maxTime);
    [[nodiscard]] double time() const { return time_; }
    [[nodiscard]] const std::vector<Particle>& particles() const { return live_; }
    [[nodiscard]] const std::vector<Escape>& escaped() const { return escaped_; }
    [[nodiscard]] const Tally& tally() const { return tally_; }
    // Kinetic energy and axial momentum still in flight [J, kg m/s].
    [[nodiscard]] double inFlightEnergy() const;
    [[nodiscard]] double inFlightMomentum() const;
    // The device's thrust impulse from the particles [N s], from the device side: the source's reaction (the
    // born momentum), the coils' (the field's impulse to the particles) and the walls' (less the absorbed momentum).
    [[nodiscard]] double deviceImpulse() const;
    // The ledger's inputs for the efflux over a period [s] (rates are the totals divided by it): each escape one
    // relativistic element; available power the born kinetic energy plus the decays' release; wall heat the
    // absorbed kinetic energy; storage what is still in flight plus what was deposited in the medium; radiated the
    // neutrinos. A combined ledger with the medium's own elements must not add the deposition again.
    [[nodiscard]] ledger::Inputs efflux(double period) const;
    // The last advance()'s deposits per cell of the medium, Flow::exchange's input (ns + 3 per cell, no mass).
    [[nodiscard]] const std::vector<double>& exchanged() const { return amounts_; }

    // The step alone, for tests: one drift-kick-drift of a particle across dt; returns the axial impulse per rest
    // mass the field gave it [m/s].
    static double push(Particle& particle,const field::Field& field,double dt);
    // The two-body decay pi -> mu nu, isotropic in the pion's rest frame, for the muon's direction (cosTheta, phi)
    // there: the muon (same position) and the neutrino's lab energy [J] and momentum [kg m/s].
    struct Decay { Particle muon; double muonEnergy{}, neutrinoEnergy{}, nx{}, ny{}, nz{}; };  // lab energies [J]
    static Decay decay(const Particle& pion,double cosTheta,double phi);

private:
    const field::Field& field_;
    Settings settings_;
    std::vector<Particle> live_;
    std::vector<Escape> escaped_;
    Tally tally_;
    double time_{};
    std::uint64_t nextId_{};
    Flow* medium_{};
    std::size_t speciesCount_{};
    std::vector<double> amounts_, zOverA_, zLnI_;  // per cell deposits; per species Z/A [mol/kg] and Z ln(I) / A
    // The cell of the medium's mesh holding (z, r), or -1 outside it.
    [[nodiscard]] int locate(double z,double r) const;
    // The step's loss in the medium; false if the particle stopped (it is then removed).
    bool deposit(Particle& particle,double dt);
    // Which face (0 back, 1 exit, 2 side) the step from (z0, r0) to (z1, r1) crossed first, or -1.
    [[nodiscard]] int crossed(double z0,double r0,double z1,double r1) const;
};

// splitmix64, the spray's stream: the next uniform in (0, 1).
double uniform(std::uint64_t& state);
} // namespace crucible::energetic
