#pragma once
// The one-level explicit gas step on a CUDA device (docs/evidence/GPU_PORT.md). This header holds plain
// arrays only, so the .cu file needs no core header; gpu/device_flow.cpp fills a Setup from a crucible::Flow.
// FP64 throughout, structure of arrays on the device: component c of cell q at c * cells + q.
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace crucible::gpu {
// A thermally perfect species as core/medium.hpp's Species, with Medium's derived constants: the
// specific gas constant R / W and the divided enthalpy coefficients a0, a1/2, a2/3, a3/4, a4/5, a5.
struct SpeciesData {
    double tMid{}, tHigh{}, tLow{}, specificR{};
    double low[7]{}, high[7]{}, lowest[7]{};
    double lowH[6]{}, highH[6]{}, lowestH[6]{};
};
struct SupplyData {
    double massFlow{}, totalTemperature{}, opens{}, ramp{}, area{}, turbulenceIntensity{}, viscosityRatio{};
    std::vector<double> composition;
};
struct Setup {
    int nz{}, nr{}, ns{};
    std::vector<SpeciesData> species;
    // Per cell: volume, centroid radius, the integral of dV / r, the r^2 moment.
    std::vector<double> volume, cellR, pressureMeasure, secondMoment;
    // Axial faces (nz + 1) x nr: area. Radial faces nz x (nr + 1): area vector (z, r), its length, the
    // reference radius and the r^2 moment.
    std::vector<double> axialArea;
    std::vector<double> radialAz, radialAr, radialArea, radialRadius, radialSecond;
    double cfl{}, backPressure{}, ambientTemperature{}, outletRelaxation{}, span{}, dz{};
    bool secondOrder{true};
    // Per injector ring the supply it carries (-1: plate), the supplies, and the ambient composition (then, with
    // turbulence, the ambient k and omega).
    std::vector<int> faceSupply;
    std::vector<SupplyData> supplies;
    std::vector<double> ambient;
    // The state, structure of arrays: rho, rho u_z, rho u_r, E (4 x cells), partial densities (ns x cells),
    // the temperature guesses (cells), and the time.
    std::vector<double> state, partial, temperature;
    double time{};
    // Molecular transport (core/medium.cpp, core/transport.cpp), when `transport`: the fits per species (5
    // coefficients each; diffusion per pair k <= j in row order), Medium's Wilke factors (ns x ns) and molar masses,
    // the walls, and the geometry the stencil and the faces read: per cell its z, its four neighbours (side s of
    // cell q at s * cells + q: kind 0 cell, 1 axis, 2 wall, 3 open, 4 supply; the neighbour cell; the displacement
    // (dz, dr); a wall's unit normal; whether it is the plate) and the inverse least-squares matrix (3 x cells);
    // per axial face the ring middle, per radial face its middle radius.
    bool transport{false};
    double transportFloor{0};  // TransportFits::floor: the polynomials are held below it
    std::vector<double> viscosityFits, conductivityFits, diffusionFits, wilkeMass, wilkeInverseRoot, molarMass;
    bool wallSlip{false};
    double wallTemperature{}, plateTemperature{};
    std::vector<double> cellZ, ringMiddle, radialMiddle;
    // Each face's std::hypot(dz, dr) between its two centroids, or from the centroid to a wall's point (0 elsewhere).
    std::vector<double> axialLength, radialLength;
    std::vector<int> neighbourKind, neighbourCell, neighbourPlate;
    std::vector<double> neighbourDz, neighbourDr, neighbourNz, neighbourNr, leastSquares;
    // SST-2003 (Definition::Turbulence), when nt = 2: rho k and rho omega (2 x cells), each centroid's wall distance,
    // whether a cell is next to a no-slip wall (Flow's wallCells_), and the model's Prandtl, Schmidt and wall-omega
    // factor.
    int nt{0};
    std::vector<double> turbulence, wallDistance;
    std::vector<int> wallCell;
    double prandtl{}, schmidt{}, wallOmegaFactor{};
    // The igniter (Definition::Igniter; energy 0: none): its schedule, and per cell whether it is inside and its volume
    // there, with the total (Flow's igniterCell_, igniterCellVolume_ and igniterVolume_).
    double igniterEnergy{}, igniterStart{}, igniterDuration{}, igniterVolume{};
    std::vector<int> igniterCell;
    std::vector<double> igniterCellVolume;
    // Wall functions (Turbulence::wallFunctions): the no-slip wall faces as Flow's wallFaces_ (the side wall by column,
    // then the plate rings): each face's cell, whether it is on the plate, its unit normal out of the gas and the
    // centroid's normal distance; per ring its plate face (-1: none); per cell the face that governs its prescribed k
    // and omega (-1: not a wall-function cell); the law's kappa and B.
    bool wallFunctions{false};
    double wallKappa{}, wallB{};
    std::vector<int> wallFaceCell, wallFacePlate, plateWallFace, cellWallFace;
    std::vector<double> wallFaceNz, wallFaceNr, wallFaceDistance;
};
// Table A (core/equilibrium_table.hpp's EquilibriumTable) as plain arrays: per species its H and O mass fractions
// (ns x 2), the inert species, the f nodes, the T and ln rho_r axes, the inert energies per T node and the node values
// (per (f, T, rho_r) node, rho_r fastest: e, Y_1..Y_ns).
struct TableData {
    std::vector<double> elements;
    std::vector<int> inert;
    std::vector<double> f;
    int nT{}, nRho{};
    double tMin{}, tMax{}, lnRhoMin{}, lnRhoMax{};
    std::vector<double> inertEnergy, values;
};
// One projection's cells: from the table, of which clamped, and outside it (left unchanged on the device; the CPU
// takes Cantera's equilibrateUV there, which the device has not).
struct ProjectionCounts { std::uint64_t table{}, clamped{}, outside{}; };
// Flow's BoundaryRates and the budgets Flow::accept books from them, kept on the host from the device's boundary face
// fluxes in the CPU's order (docs/evidence/GPU_PORT.md, G6).
struct Rates {
    double mass{}, energy{}, inlet{}, outlet{}, inletMomentum{}, outletMomentum{}, wallAxial{}, bodyAxial{}, heat{}, wallHeat{};
    double correction{}, plateHeat{};
};
struct Accounting {
    double time{}, dt{};
    std::uint64_t steps{}, rejected{};
    Rates last, integrated;  // the last step's rates, and their time integrals since the start
    double initialMass{}, initialEnergy{}, initialMomentum{};
    double integratedMassFlux{}, integratedEnergyFlux{}, integratedMomentumSource{}, integratedMomentumGross{};
    double integratedHeat{}, heatCompensation{}, integratedCorrection{};
    double massCompensation{}, energyCompensation{}, correctionCompensation{}, momentumCompensation{};
};
// The host's traffic with the device (docs/evidence/GPU_PORT.md, G8), counted: device-to-host copies (and of them those
// into pageable memory, each of which blocks the host until the stream drains), host-to-device copies, explicit
// synchronisations, and host loops over face or cell data.
struct Traffic { std::uint64_t deviceToHost{}, pageable{}, hostToDevice{}, synchronisations{}, hostLoops{}; };
class Solver {
public:
    explicit Solver(const Setup& setup);
    ~Solver();
    Solver(const Solver&) = delete;
    Solver& operator=(const Solver&) = delete;
    // Flow::step for the supported subset: the stable step, the two stages with their admissibility
    // checks, up to 14 halvings, landing on the supplies' schedule events. Returns the step taken.
    double step(double maxDt);
    void download(std::vector<double>& state, std::vector<double>& partial) const;
    void downloadTurbulence(std::vector<double>& turbulence) const;  // rho k, rho omega (2 x cells); empty without
    // Table A on the device: ReactingFlow::reactTable's table path (LocalEquilibrium) on the current state, each cell's
    // composition replaced by the table's equilibrium at its elements, e and rho (density and total energy fixed).
    void useEquilibriumTable(const TableData& table);
    ProjectionCounts project();
    // The cells the last projection left outside the table.
    [[nodiscard]] std::vector<int> outsideCells() const;
    // The budgets as Flow books them, and the temperature guesses of the last refresh (Flow's temperature_).
    [[nodiscard]] const Accounting& accounting() const;
    void downloadTemperature(std::vector<double>& temperature) const;
    [[nodiscard]] double time() const;
    [[nodiscard]] std::uint64_t steps() const;
    [[nodiscard]] std::uint64_t rejected() const;
    [[nodiscard]] std::size_t deviceBytes() const;
    // The traffic inside step() and project(), and that of the downloads and queries outside them, since construction.
    [[nodiscard]] Traffic stepTraffic() const;
    [[nodiscard]] Traffic otherTraffic() const;
    // Test hooks (G8c): the serial stages of G8 instead of G8b's deferred pair, and a forced non-admissible first stage at
    // attempt 0 of the step with this index (steps taken before it; ~0: none).
    void setTestHooks(bool serialStages, std::uint64_t rejectFirstStageAt);
    // Per-kernel device time [ms] summed since the last reset (only when profiling is on: it
    // synchronises after each kernel group).
    void setProfiling(bool on);
    [[nodiscard]] std::string profile() const;
    static std::string deviceName();
private:
    struct Impl;
    Impl* impl_;
};
}  // namespace crucible::gpu
