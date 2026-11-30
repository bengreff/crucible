#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include "core/coil.hpp"
#include "core/flow.hpp"
#include "core/ledger.hpp"
#include "core/medium.hpp"

// The MHD step (docs/evidence/MHD.md): resistive MHD on the engine's mesh and medium, beside Flow. The gas state is
// Flow's Conserved (rho, rho u_z, rho u_r, E) with rho u_theta and b_theta added per cell and the induced field's flux
// function psi1 = r A1_theta at the mesh nodes (constrained transport). The applied (coil) field b0 is steady and
// curl-free in the domain and is not evolved (Tanaka's split form); E holds the induced field's energy only.
// Internally the field is b = B / sqrt(mu0); the interface speaks tesla.
namespace crucible {
namespace mhd {
inline constexpr double kMu0=field::kMu0;  // the coil module's (CODATA 2018), so the two regimes share one constant
}
// The applied field: flux(z, r) = r A_theta [T m^2] and field(z, r) = (B_z, B_r) [T], curl-free and divergence-free in
// the domain. core/coil supplies these for current loops; tests use analytic fields.
struct AppliedField {
    std::function<double(double, double)> flux;
    std::function<std::array<double, 2>(double, double)> field;
    [[nodiscard]] bool present() const { return static_cast<bool>(field); }
};
// The applied field of a core/coil field (loops, solenoids, the paraxial nozzle field); `coils` must outlive it.
AppliedField appliedField(const field::Field& coils);
// Scalar resistivity, a declared closure. Constant: magneticDiffusivity eta_m = eta / mu0 [m^2/s], a stated parameter.
// Spitzer (a candidate): transverse Spitzer at full ionization, charge ionCharge, n_e = Z rho / ionMass, T_e = T.
enum class Resistivity { Ideal, Constant, Spitzer };
// The node EMF of the constrained transport (MHD.md section 17): Mean, the plain mean of the four adjacent face EMFs;
// Upwind, Gardiner and Stone's (JCP 205, 2005) E^contact at interior nodes (the axis, wall and end nodes keep the mean).
enum class EmfAverage { Mean, Upwind };
struct MhdDefinition {
    // Mesh, gas (or species and composition), CFL and order. Case::ShockTube and UniformDuct have transmissive ends;
    // any other case's mesh is used with transmissive ends too unless inflow is enabled.
    Definition gas;
    AppliedField applied;
    Resistivity resistivity{Resistivity::Ideal};
    double magneticDiffusivity{};
    double ionCharge{1}, ionMass{1.67262192e-27};
    // A fixed supersonic inflow state at z = 0 carrying no induced poloidal field (an unmagnetized source; the applied
    // field threads it). The exit is transmissive (supersonic outflow).
    struct Inflow { bool enabled{false}; double rho{}, uz{}, ur{}, ut{}, p{}, bTheta{}; } inflow;
    // The working medium's enthalpy at 0 K above its dead state [J/kg] (MHD.md section 11): the ionization (and
    // dissociation) energy a medium of ion-electron pairs does not carry in its own h. Frozen composition: the
    // shared ledger's bound line is then mdot times this. Fully ionized hydrogen against H2: 1.516e9 (derived).
    double boundEnthalpy{0};
    // Test only (MHD.md, check D2): central axial slopes at interior columns without the limiter. Not a supported scheme.
    bool unlimitedAxialSlopes{false};
    EmfAverage emf{EmfAverage::Mean};
    // Dual energy (MHD.md section 20): rho s, s = p / rho^gamma, carried beside E; where E's thermal part is at most
    // dualThreshold of E the pressure comes from it, and after each step E is reset from it there with the change booked
    // as Field::syncEnergy (in the energy balance). Needs every species constant-cp with one gamma.
    bool dualEnergy{false};
    double dualThreshold{1e-3};
    // MHD.md section 29: the face at z = 0 an impermeable, perfectly conducting end plate (the side wall's treatment):
    // no mass, Poynting or E_r through it, psi1 frozen at its nodes, its cross stress booked as the wall's. Its normal
    // stress stays in the inlet momentum flux line. Not with an inflow.
    bool closedUpstream{false};
};
// Coulomb logarithm and transverse Spitzer resistivity [ohm m] (NRL Plasma Formulary 2019, p. 34), n_e in m^-3, T_e in eV.
double coulombLogarithm(double electronDensity, double electronTemperature, double charge);
double spitzerResistivity(double electronDensity, double electronTemperature, double charge);
namespace mhd {
// Applicability (MHD.md section 23): the dimensionless numbers the resistive single-fluid closure rests on, NRL Plasma
// Formulary 2019. n_e [m^-3], T_e [eV], B [T], speed [m/s], scale L [m], eta_m [m^2/s] (0: ideal), p [Pa], ion mass [kg].
struct PlasmaNumbers {
    double coulombLog{}, collisionTime{}, meanFreePath{}, knudsen{};  // lnLambda, tau_e [s], lambda_e [m], lambda_e / L
    double hallParameter{};                                          // omega_ce tau_e
    double inertialLength{}, hallScale{};                            // d_i [m], d_i / L
    double magneticReynolds{}, beta{};                               // |u| L / eta_m, 2 mu0 p / B^2
    bool coulombFloor{false};                                        // lnLambda at its floor of 2 (strongly coupled)
};
PlasmaNumbers plasmaNumbers(double electronDensity, double electronTemperature, double fieldTesla, double speed, double scale,
                            double magneticDiffusivity, double pressure, double charge, double ionMass);
// Outside: Kn_e > 0.3 or d_i / L > 1. Marginal: Kn_e > 0.03, d_i / L > 0.1, omega_ce tau_e > 1 or lnLambda at its floor.
// Otherwise inside (VALIDITY_MONITOR.md's thresholds). Rm and beta are reported, not judged.
enum class Verdict { Inside, Marginal, Outside };
Verdict verdict(const PlasmaNumbers& numbers);
const char* verdictText(Verdict verdict);
}

// One face's HLLD flux (Miyoshi and Kusano 2005) in the face frame, b units: normal velocity un, tangential ut1 (in the
// meridional plane) and ut2 (theta), normal field bn (the same on both sides), tangential bt1, bt2. The Thermal of each
// side supplies e, the sound speed and the energy floor. Returns (mass, normal momentum, t1 momentum, t2 momentum,
// total energy, t1 field, t2 field) fluxes; fallback is set when the HLL flux was used.
struct FaceMhd { double rho{}, un{}, ut1{}, ut2{}, p{}, bt1{}, bt2{}; };
std::array<double, 7> hlld(const FaceMhd& left, const Thermal& tl, const FaceMhd& right, const Thermal& tr, double bn,
                           bool& fallback, bool forceHll=false);

class Mhd {
public:
    // Per cell: rho, rho u_z, rho u_r, E (the gas Conserved), then rho u_theta and b_theta (b units).
    using State=std::array<double, 6>;
    explicit Mhd(MhdDefinition definition);
    // Gas primitives per cell (rho, u_z, u_r, p), the swirl u_theta [m/s] and b_theta [T] per cell, and the induced
    // field's flux function r A1_theta [T m^2] at (z, r) (empty: none). Resets the budgets.
    void setInitialState(const std::vector<Primitive>& cells, const std::vector<double>& swirl,
                         const std::vector<double>& toroidal, const std::function<double(double, double)>& inducedFlux);
    // The same with per-cell mass fractions, cell-major (cells.size() x species), as Flow::setInitialState's.
    void setInitialState(const std::vector<Primitive>& cells, const std::vector<double>& swirl,
                         const std::vector<double>& toroidal, const std::function<double(double, double)>& inducedFlux,
                         const std::vector<double>& massFractions);
    double step(double maxDt=std::numeric_limits<double>::infinity());
    void advanceTo(double time);
    double stableDt();
    // Recompute the cell primitives from the current state: cell(), field() and measurements() read them, and a step
    // leaves its second stage's (as Flow's do, so the temperature guesses follow the gas step's sequence).
    void refreshCells() { refresh(state_,psi_,partial_,entropy_); }
    // The thrust ledger and budgets in Measurements' definitions; bodyAxialForce is the coil's line, the integral of
    // (J1 x b0)_z, and its reaction enters deviceThrust.
    [[nodiscard]] Measurements measurements() const;
    struct Field {
        double magneticEnergy{};     // integral of b1^2 / 2 dV [J]
        double interactionEnergy{};  // integral of b0 . b1 dV [J], the coil's
        double jouleHeat{};          // integral over time of eta_m J^2 dV [J] (diagnostic; booked inside E)
        double maxDivergence{};      // largest |sum of CT face fluxes| / (|B|max face area) over cells, this state
        double maxInduced{}, maxApplied{}, maxSpeed{}, maxAlfven{}, minBeta{};
        // The coil's axial force [N] from the induced currents, plasma and conducting wall together: minus the cross
        // stress through the open ends, -(bodyAxial - the wall faces' share), the last step's (MHD.md section 11).
        double coilForce{};
        double syncEnergy{};            // the dual energy's synchronisation, summed [J] (in the energy balance)
        std::uint64_t entropyCells{};   // cells whose pressure came from rho s in the last refresh
        std::uint64_t fallbacks{};
    };
    [[nodiscard]] Field field() const;
    // The shared ledger's inputs from the exit column (LEDGER.md): elements of the exit face rings (cell values),
    // the available power as the inflow's total enthalpy flow less its dead-state part (no bound or unmixed part:
    // one working gas, no ionization model yet), no wall heat.
    // With a species index (MHD.md sections 21 and 22): each element's mass flow and pressure force times the exit
    // cell's fraction of that species, the available power times the inflow's; -1, the mixture (unchanged).
    [[nodiscard]] ledger::Inputs ledgerInputs(double storage, int species=-1) const;
    // Applicability per region (MHD.md section 23), from the current cell values (refreshCells first): the domain,
    // the exit column and, with plumeSpecies >= 0, the plume (that species' fraction at least plumeThreshold) and the
    // background. Mass shares of outside and marginal cells; the region's verdict by the 1% and 10% rule on mass.
    struct Region {
        std::string name;
        std::size_t cells{};
        double mass{};
        double maxKnudsen{}, maxHallParameter{}, maxHallScale{};
        double minReynolds{std::numeric_limits<double>::infinity()}, maxReynolds{};
        double minBeta{std::numeric_limits<double>::infinity()}, maxBeta{};
        double outsideShare{}, marginalShare{};
        std::size_t floorCells{};  // cells with lnLambda at its floor
        mhd::Verdict verdict{mhd::Verdict::Inside};
    };
    [[nodiscard]] std::vector<Region> applicability(int plumeSpecies=-1, double plumeThreshold=0.01) const;
    [[nodiscard]] static std::string applicabilityReport(const std::vector<Region>& regions);
    [[nodiscard]] const Mesh& mesh() const { return mesh_; }
    [[nodiscard]] const Medium& medium() const { return medium_; }
    [[nodiscard]] const std::vector<State>& state() const { return state_; }
    [[nodiscard]] const std::vector<double>& flux() const { return psi_; }  // psi1 at nodes, b units
    // Partial densities rho Y_k, cell-major (MHD.md section 13), as Flow::partialDensities.
    [[nodiscard]] const std::vector<double>& partialDensities() const { return partial_; }
    [[nodiscard]] double time() const { return time_; }
    [[nodiscard]] std::size_t node(int i, int j) const { return static_cast<std::size_t>(i)*(mesh_.nr+1)+j; }
    [[nodiscard]] double nodeRadius(int i, int j) const { return mesh_.radius[i]*mesh_.fraction[j]; }
    // Cell primitives (rho, u_z, u_r, p) and u_theta, b_theta, b1_z, b1_r (b units).
    struct Cell { double rho{}, uz{}, ur{}, p{}, ut{}, bt{}, bz{}, br{}; };
    [[nodiscard]] Cell cell(std::size_t q) const;
    // The cell's induced poloidal field as the exact volume average of curl(psi / r theta) [b units].
    [[nodiscard]] std::array<double, 2> cellField(const std::vector<double>& psi, int i, int j) const;
    [[nodiscard]] double resistivityAt(const Cell& w, double temperature) const;  // eta_m [m^2/s]
private:
    struct Rates {
        double mass{}, energy{}, inlet{}, outlet{}, inletMomentum{}, outletMomentum{}, wallAxial{}, bodyAxial{}, joule{};
        double wallCross{};  // the side wall faces' share of bodyAxial (MHD.md section 11)
    };
    MhdDefinition definition_;
    Mesh mesh_;
    Medium medium_;
    std::vector<double> y_;  // the definition's composition: the inflow's (and the z = 0 face's, as Flow's inlet)
    double gasR_{};
    // Species (MHD.md section 13): partial densities (state, stages, derivative), cell mass fractions and their face
    // values, cell-major with stride ns_.
    std::size_t ns_{};
    std::vector<double> partial_, partialStage_, partialNext_, partialRhs_;
    std::vector<double> fractions_, yAxialLow_, yAxialHigh_, yRadialLow_, yRadialHigh_;
    // Dual energy: rho s per cell (state, stages, derivative), the medium's one gamma, the synchronisation's sum.
    std::vector<double> entropy_, entropyStage_, entropyNext_, entropyRhs_;
    double gamma_{}, sync_{};
    std::uint64_t entropyCells_{};
    void synchronise(std::vector<State>& s, const std::vector<double>& psi, const std::vector<double>& partial, std::vector<double>& entropy);
    std::vector<State> state_, stage_, next_, rhs_;
    std::vector<double> psi_, psiStage_, psiNext_, psiRhs_;
    std::vector<Cell> cells_, axialLow_, axialHigh_, radialLow_, radialHigh_;
    std::vector<double> temperature_, sound_, pressureSource_;
    std::vector<std::array<double, 2>> b0Cell_, b0Axial_, b0Radial_, cross_;
    std::vector<double> axialEmf_, radialEmf_;
    std::vector<double> nodeK_, nodeM_, nodeJ_, nodeE_, etaCell_;
    std::vector<double> axialArea_, radialArea_;
    double time_{}, dt_{};
    std::uint64_t steps_{}, rejected_{}, fallbacks_{};
    double initialMass_{}, initialEnergy_{}, initialMomentum_{};
    double massFlux_{}, energyFlux_{}, momentumSource_{}, momentumGross_{}, joule_{};
    Rates last_{}, integrated_{};
    bool firstOrder_{false};
    void refresh(const std::vector<State>& s, const std::vector<double>& psi, const std::vector<double>& partial, const std::vector<double>& entropy);
    void reconstruct();
    void resistive(const std::vector<double>& psi);
    Rates rhs(const std::vector<State>& s, const std::vector<double>& psi, const std::vector<double>& partial,
              const std::vector<double>& entropy, std::vector<State>& d, std::vector<double>& dpsi, std::vector<double>& dpartial,
              std::vector<double>& dentropy);
    [[nodiscard]] bool admissible(const std::vector<State>& s, const std::vector<double>& psi, const std::vector<double>& partial,
                                  const std::vector<double>& entropy) const;
    [[nodiscard]] std::array<double, 2> applied(double z, double r) const;
};
} // namespace crucible
