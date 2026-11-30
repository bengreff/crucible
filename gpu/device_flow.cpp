#include "gpu/device_flow.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace crucible::gpu {
namespace {
// core/transport.cpp's neighbours() (file-local there, so copied here; keep them equal): the least-squares stencil
// of cell (i, j), each neighbour a cell's centroid or a boundary face's point, its displacement from the centroid,
// and a wall's unit normal.
struct Neighbour {
    enum Kind { Cell, Axis, Wall, Open, Supply } kind;
    std::size_t cell;
    double dz, dr, nz, nr;
    bool plate{false};
};
std::array<Neighbour, 4> neighbours(const Mesh& m, bool chamber, const std::vector<int>& faceSupply, int i, int j) {
    const auto& c = m.cells[m.index(i, j)];
    std::array<Neighbour, 4> out{};
    auto cell = [&](int a, int b) { auto q = m.index(a, b); return Neighbour{Neighbour::Cell, q, m.cells[q].z - c.z, m.cells[q].r - c.r, 0, 0}; };
    auto axial = [&](int face) {
        auto kind = face == 0 && chamber ? (faceSupply[j] < 0 ? Neighbour::Wall : Neighbour::Supply) : Neighbour::Open;
        return Neighbour{kind, 0, face * m.dz - c.z, kind == Neighbour::Wall ? m.ringMiddle(face, j) - c.r : 0.0, -1, 0, kind == Neighbour::Wall};
    };
    out[0] = i > 0 ? cell(i - 1, j) : axial(0);
    out[1] = i < m.nz - 1 ? cell(i + 1, j) : axial(m.nz);
    out[2] = j > 0 ? cell(i, j - 1) : Neighbour{Neighbour::Axis, 0, 0, -2 * c.r, 0, 0};
    if(j < m.nr - 1) out[3] = cell(i, j + 1);
    else {
        auto ar = m.radialAreaVector(i, m.nr); double area = std::hypot(ar[0], ar[1]);
        double wall = m.wallRadiusAt(i, c.z);
        out[3] = {Neighbour::Wall, 0, 0, wall - c.r, ar[0] / area, ar[1] / area};
    }
    return out;
}
// The transport part of the Setup (Medium::setTransport's Wilke factors, Flow::prepareTransport's stencil).
void transportSetup(const Flow& flow, Setup& s) {
    const Definition& d = flow.definition();
    const Mesh& m = flow.mesh();
    const auto& species = flow.medium().species();
    const std::size_t n = species.size(), N = m.cells.size();
    const auto& fits = d.transport;
    s.transport = true;
    s.transportFloor = fits.floor;
    for(std::size_t k = 0; k < n; ++k) for(int c = 0; c < 5; ++c) { s.viscosityFits.push_back(fits.viscosity[k][c]); s.conductivityFits.push_back(fits.conductivity[k][c]); }
    for(const auto& f : fits.diffusion) for(int c = 0; c < 5; ++c) s.diffusionFits.push_back(f[c]);
    s.wilkeMass.resize(n * n); s.wilkeInverseRoot.resize(n * n);
    for(std::size_t k = 0; k < n; ++k) for(std::size_t j = 0; j < n; ++j) {
        double wk = species[k].molarMass, wj = species[j].molarMass;
        s.wilkeMass[k * n + j] = std::sqrt(std::sqrt(wj / wk));
        s.wilkeInverseRoot[k * n + j] = 1 / (std::sqrt(8.0) * std::sqrt(1 + wk / wj));
    }
    for(const auto& sp : species) s.molarMass.push_back(sp.molarMass);
    s.wallSlip = d.wallSlip; s.wallTemperature = d.wallTemperature; s.plateTemperature = d.plateTemperature.value_or(d.wallTemperature);
    s.cellZ.resize(N);
    for(std::size_t q = 0; q < N; ++q) s.cellZ[q] = m.cells[q].z;
    s.ringMiddle.resize(static_cast<std::size_t>(m.nz + 1) * m.nr);
    for(int i = 0; i <= m.nz; ++i) for(int j = 0; j < m.nr; ++j) s.ringMiddle[static_cast<std::size_t>(i) * m.nr + j] = m.ringMiddle(i, j);
    s.radialMiddle.resize(static_cast<std::size_t>(m.nz) * (m.nr + 1));
    for(int i = 0; i < m.nz; ++i) for(int j = 0; j <= m.nr; ++j) s.radialMiddle[static_cast<std::size_t>(i) * (m.nr + 1) + j] = m.radialFaceMiddle(i, j);
    for(auto* v : {&s.neighbourKind, &s.neighbourCell, &s.neighbourPlate}) v->assign(4 * N, 0);
    for(auto* v : {&s.neighbourDz, &s.neighbourDr, &s.neighbourNz, &s.neighbourNr}) v->assign(4 * N, 0.0);
    s.leastSquares.assign(3 * N, 0.0);
    const bool chamber = d.experiment == Case::Chamber;
    for(int i = 0; i < m.nz; ++i) for(int j = 0; j < m.nr; ++j) {
        const std::size_t q = m.index(i, j);
        const auto stencil = neighbours(m, chamber, s.faceSupply, i, j);
        double a = 0, b = 0, c = 0;
        for(int side = 0; side < 4; ++side) {
            const auto& nb = stencil[side];
            const std::size_t e = side * N + q;
            s.neighbourKind[e] = static_cast<int>(nb.kind); s.neighbourCell[e] = static_cast<int>(nb.cell); s.neighbourPlate[e] = nb.plate;
            s.neighbourDz[e] = nb.dz; s.neighbourDr[e] = nb.dr; s.neighbourNz[e] = nb.nz; s.neighbourNr[e] = nb.nr;
            double w = 1 / (nb.dz * nb.dz + nb.dr * nb.dr);
            a += w * nb.dz * nb.dz; b += w * nb.dz * nb.dr; c += w * nb.dr * nb.dr;
        }
        double det = a * c - b * b;
        if(!(det > 0)) throw std::runtime_error("Degenerate least-squares gradient stencil.");
        s.leastSquares[q] = c / det; s.leastSquares[N + q] = -b / det; s.leastSquares[2 * N + q] = a / det;
    }
    // transportFluxes' faceFlux lengths: between the centroids, or to a wall's point.
    s.axialLength.assign(static_cast<std::size_t>(m.nz + 1) * m.nr, 0.0);
    s.radialLength.assign(static_cast<std::size_t>(m.nz) * (m.nr + 1), 0.0);
    for(int i = 0; i <= m.nz; ++i) for(int j = 0; j < m.nr; ++j) {
        const std::size_t f = static_cast<std::size_t>(i) * m.nr + j;
        if(i > 0 && i < m.nz) {
            const auto &ca = m.cells[m.index(i - 1, j)], &cb = m.cells[m.index(i, j)];
            s.axialLength[f] = std::hypot(cb.z - ca.z, cb.r - ca.r);
        } else {
            const auto nb = neighbours(m, chamber, s.faceSupply, i == 0 ? 0 : m.nz - 1, j)[i == 0 ? 0 : 1];
            if(nb.kind == Neighbour::Wall) s.axialLength[f] = std::hypot(nb.dz, nb.dr);
        }
    }
    for(int i = 0; i < m.nz; ++i) for(int j = 1; j <= m.nr; ++j) {
        const std::size_t f = static_cast<std::size_t>(i) * (m.nr + 1) + j;
        if(j < m.nr) {
            const auto &ca = m.cells[m.index(i, j - 1)], &cb = m.cells[m.index(i, j)];
            s.radialLength[f] = std::hypot(cb.z - ca.z, cb.r - ca.r);
        } else {
            const auto nb = neighbours(m, chamber, s.faceSupply, i, j - 1)[3];
            s.radialLength[f] = std::hypot(nb.dz, nb.dr);
        }
    }
}
}  // namespace

TableData tableFrom(const EquilibriumTable& table, const Flow& flow) {
    const auto& mine = flow.medium().species();
    if(table.species.size() != mine.size()) throw std::invalid_argument("The table's species differ from the flow's.");
    for(std::size_t k = 0; k < mine.size(); ++k)
        if(table.species[k] != mine[k].name) throw std::invalid_argument("Table species " + table.species[k] + " differs from the flow's.");
    TableData t;
    for(const auto& e : table.elements) { t.elements.push_back(e[0]); t.elements.push_back(e[1]); }
    for(std::size_t q : table.inert) t.inert.push_back(static_cast<int>(q));
    t.f = table.f; t.nT = table.nT; t.nRho = table.nRho;
    t.tMin = table.tMin; t.tMax = table.tMax; t.lnRhoMin = table.lnRhoMin; t.lnRhoMax = table.lnRhoMax;
    t.inertEnergy = table.inertEnergy; t.values = table.values;
    return t;
}

namespace {
// The device's state in Flow's layout, and Flow::cellPrimitive's arithmetic on it.
struct HostState {
    std::vector<double> u, p, k, t;
    std::size_t N{}, ns{}, nt{};
};
HostState hostState(const Flow& like, const Solver& device) {
    HostState h;
    device.download(h.u, h.p);
    device.downloadTurbulence(h.k);
    device.downloadTemperature(h.t);
    h.N = like.mesh().cells.size(); h.ns = like.medium().size(); h.nt = h.k.empty() ? 0 : 2;
    return h;
}
Primitive cellPrimitive(const Medium& medium, const HostState& h, std::size_t q, std::vector<double>& y) {
    const std::size_t N = h.N;
    double sum = 0;
    for(std::size_t k = 0; k < h.ns; ++k) { y[k] = std::max(h.p[k * N + q], 0.0); sum += y[k]; }
    if(!(sum > 0)) throw std::runtime_error("Non-admissible gas state: no species mass in a cell.");
    for(std::size_t k = 0; k < h.ns; ++k) y[k] /= sum;
    const double u0 = h.u[q], u1 = h.u[N + q], u2 = h.u[2 * N + q], u3 = h.u[3 * N + q];
    const double k = h.nt ? h.k[q] / u0 : 0.0;
    const double t = medium.temperature((u3 - (u1 * u1 + u2 * u2) / (2 * u0)) / u0 - k, y.data(), h.t[q]);
    const double floorE = medium.energyFloor(y.data()) + k;
    if(!std::isfinite(t) || !(u0 > 0) || !(u3 - (u1 * u1 + u2 * u2) / (2 * u0) > floorE * u0))
        throw std::runtime_error("Non-admissible gas state: density or internal energy is not positive.");
    return {u0, u1 / u0, u2 / u0, u0 * medium.gasConstant(y.data()) * t};
}
}  // namespace

void primitivesOf(const Flow& like, const Solver& device, std::vector<Primitive>& cells, std::vector<double>& fractions) {
    const auto h = hostState(like, device);
    const Medium& medium = like.medium();
    std::vector<double> y(h.ns);
    cells.resize(h.N); fractions.resize(h.N * h.ns);
    for(std::size_t q = 0; q < h.N; ++q) {
        cells[q] = cellPrimitive(medium, h, q, y);
        std::copy(y.begin(), y.end(), fractions.begin() + static_cast<std::ptrdiff_t>(q * h.ns));
    }
}

Measurements measurementsOf(const Flow& like, const Solver& device) {
    const auto h = hostState(like, device);
    const Definition& d = like.definition();
    const Mesh& mesh = like.mesh();
    const Medium& medium = like.medium();
    const Accounting& a = device.accounting();
    const std::size_t N = h.N;
    Measurements result{};
    result.time = a.time; result.dt = a.dt; result.steps = a.steps; result.rejectedSteps = a.rejected;
    const auto& l = a.last;
    result.inletMassFlow = l.inlet; result.outletMassFlow = l.outlet;
    result.inletMomentumFlux = l.inletMomentum; result.outletMomentumFlux = l.outletMomentum;
    result.wallAxialForce = l.wallAxial; result.bodyAxialForce = l.bodyAxial; result.wallHeatFlow = l.wallHeat; result.plateHeatFlow = l.plateHeat;
    { const auto& r = a.integrated;
      result.integrals = {r.inlet, r.outlet, r.inletMomentum, r.outletMomentum, r.wallAxial, r.bodyAxial, r.wallHeat, r.plateHeat}; }
    result.minPressure = std::numeric_limits<double>::infinity();
    double exitArea = 0;
    std::vector<double> y(h.ns);
    for(int i = 0; i < mesh.nz; ++i) for(int j = 0; j < mesh.nr; ++j) {
        const auto q = mesh.index(i, j);
        const auto w = cellPrimitive(medium, h, q, y);
        const double mach = std::hypot(w.uz, w.ur) / medium.soundSpeed(w.p / (w.rho * medium.gasConstant(y.data())), y.data());
        const double v = mesh.cells[q].volume;
        result.mass += h.u[q] * v;
        result.energy += h.u[3 * N + q] * v;
        result.axialMomentum += h.u[N + q] * v;
        result.minPressure = std::min(result.minPressure, w.p); result.maxPressure = std::max(result.maxPressure, w.p);
        result.maxMach = std::max(result.maxMach, mach);
        if(i == mesh.nz - 1) { double ar = mesh.axialArea(mesh.nz, j); exitArea += ar; result.exitMach += ar * mach; }
    }
    result.exitMach /= exitArea;
    if(d.experiment == Case::Chamber) {
        for(const auto& s : d.supplies) result.supplyMassFlow += s.massFlow * s.opening(a.time);
        result.igniterPower = l.heat; result.igniterEnergy = a.integratedHeat + a.heatCompensation;
        double area = 0;
        for(int j = 0; j < mesh.nr; ++j) {
            const double ar = mesh.axialArea(0, j);
            area += ar; result.injectorPressure += ar * cellPrimitive(medium, h, mesh.index(0, j), y).p;
        }
        result.injectorPressure /= area;
    }
    result.ambientAxialForce = d.backPressure * exitArea;
    if(a.steps > 0) {
        result.exitPlaneThrust = result.outletMomentumFlux - result.ambientAxialForce;
        result.deviceThrust = result.inletMomentumFlux + result.wallAxialForce + result.bodyAxialForce - result.ambientAxialForce;
    }
    result.momentumBalanceScale = std::max(std::abs(a.initialMomentum) + a.integratedMomentumGross, std::numeric_limits<double>::min());
    result.momentumBalanceError = (result.axialMomentum - a.initialMomentum - a.integratedMomentumSource) / result.momentumBalanceScale;
    result.massBalanceError = (result.mass - a.initialMass - a.integratedMassFlux) / a.initialMass;
    result.energyBalanceError = (result.energy - a.initialEnergy - a.integratedEnergyFlux - a.integratedCorrection) / a.initialEnergy;
    result.compensatedMomentumBalanceError =
        (result.axialMomentum - a.initialMomentum - (a.integratedMomentumSource + a.momentumCompensation)) / result.momentumBalanceScale;
    result.compensatedMassBalanceError = (result.mass - a.initialMass - (a.integratedMassFlux + a.massCompensation)) / a.initialMass;
    result.compensatedEnergyBalanceError =
        (result.energy - a.initialEnergy - (a.integratedEnergyFlux + a.energyCompensation) - (a.integratedCorrection + a.correctionCompensation)) / a.initialEnergy;
    result.correctionEnergy = a.integratedCorrection;
    return result;
}

std::string unsupported(const Definition& d) {
    if(d.experiment != Case::Chamber) return "only a Chamber";
    if(d.turbulence.enabled && (d.turbulence.propertyCorrections || d.turbulence.consistentFlux))
        return "SST without property corrections or the consistent flux";
    if(d.turbulence.enabled && d.turbulence.wallFunctions && d.turbulence.printedDerivative) return "wall functions with the corrected derivative only";
    if(d.turbulence.enabled && d.wallSlip) return "SST with no-slip walls only";
    if(d.unityLewis) return "no unity-Lewis discriminator";
    if(d.lowMach != LowMach::None) return "no low-Mach correction";
    if(d.temperatureReconstruction || d.boundedFaceEnthalpy || d.extremumBoundedEnthalpy) return "the default reconstruction only";
    if(d.openAreaSupplies) return "supplies on face rings only (not open-area)";
    if(d.nz < 3 || d.nr < 3) return "nz and nr of at least 3";
    const std::size_t ns = d.species.empty() ? 1 : d.species.size();
    if(ns != 1 && ns != 10) return "1 or 10 species (the kernels are built for these counts)";
    return {};
}

Setup setupFrom(const Flow& flow, const std::vector<double>& temperature) {
    const Definition& d = flow.definition();
    if(auto why = unsupported(d); !why.empty()) throw std::invalid_argument("device step: " + why);
    const Mesh& m = flow.mesh();
    Setup s;
    s.nz = m.nz; s.nr = m.nr;
    const std::size_t N = static_cast<std::size_t>(m.nz) * m.nr;
    const std::size_t NA = static_cast<std::size_t>(m.nz + 1) * m.nr, NR = static_cast<std::size_t>(m.nz) * (m.nr + 1);
    const auto& species = flow.medium().species();
    s.ns = static_cast<int>(species.size());
    for(const auto& sp : species) {
        SpeciesData x;
        x.tMid = sp.tMid; x.tHigh = sp.tHigh; x.tLow = sp.tLow;
        x.specificR = Medium::universalGasConstant / sp.molarMass;  // Medium's constructor
        for(int k = 0; k < 7; ++k) { x.low[k] = sp.low[k]; x.high[k] = sp.high[k]; x.lowest[k] = sp.lowest[k]; }
        auto divided = [](const std::array<double, 7>& a, double* b) {  // core/medium.cpp enthalpyCoefficients
            b[0] = a[0]; b[1] = a[1] / 2; b[2] = a[2] / 3; b[3] = a[3] / 4; b[4] = a[4] / 5; b[5] = a[5];
        };
        divided(sp.low, x.lowH); divided(sp.high, x.highH); divided(sp.lowest, x.lowestH);
        s.species.push_back(x);
    }
    s.volume.resize(N); s.cellR.resize(N); s.pressureMeasure.resize(N); s.secondMoment.resize(N);
    for(std::size_t q = 0; q < N; ++q) {
        const auto& c = m.cells[q];
        s.volume[q] = c.volume; s.cellR[q] = c.r; s.pressureMeasure[q] = c.radialPressureMeasure; s.secondMoment[q] = c.radialSecondMoment;
    }
    s.axialArea.resize(NA);
    for(int i = 0; i <= m.nz; ++i) for(int j = 0; j < m.nr; ++j) s.axialArea[static_cast<std::size_t>(i) * m.nr + j] = m.axialArea(i, j);
    s.radialAz.resize(NR); s.radialAr.resize(NR); s.radialArea.resize(NR); s.radialRadius.resize(NR); s.radialSecond.resize(NR);
    for(int i = 0; i < m.nz; ++i) for(int j = 0; j <= m.nr; ++j) {
        const std::size_t f = static_cast<std::size_t>(i) * (m.nr + 1) + j;
        const auto ar = m.radialAreaVector(i, j);
        s.radialAz[f] = ar[0]; s.radialAr[f] = ar[1]; s.radialArea[f] = std::hypot(ar[0], ar[1]);  // Flow's radialArea_ and stableDt
        s.radialRadius[f] = m.radialFaceRadius(i, j); s.radialSecond[f] = m.radialFaceSecondMoment(i, j);
    }
    s.cfl = d.cfl; s.backPressure = d.backPressure; s.ambientTemperature = d.ambientTemperature;
    s.outletRelaxation = d.outletRelaxation; s.span = d.span(); s.dz = m.dz; s.secondOrder = d.secondOrder;
    // Flow's constructor: each ring carries the supply holding its centre radius.
    s.faceSupply.assign(m.nr, -1);
    for(int j = 0; j < m.nr; ++j) {
        const double centre = m.ringMiddle(0, j);
        for(std::size_t n = 0; n < d.supplies.size(); ++n)
            if(centre >= d.supplies[n].innerRadius && centre < d.supplies[n].outerRadius) s.faceSupply[j] = static_cast<int>(n);
    }
    for(std::size_t n = 0; n < d.supplies.size(); ++n) {
        const auto& u = d.supplies[n];
        SupplyData x;
        x.massFlow = u.massFlow; x.totalTemperature = u.totalTemperature; x.opens = u.opens; x.ramp = u.ramp;
        x.area = flow.supplyAreas()[n]; x.composition = u.composition;
        x.turbulenceIntensity = u.turbulenceIntensity; x.viscosityRatio = u.viscosityRatio;
        s.supplies.push_back(x);
    }
    s.ambient = d.massFractions();
    s.state.resize(4 * N); s.partial.resize(static_cast<std::size_t>(s.ns) * N);
    const auto& u = flow.state();
    const auto& p = flow.partialDensities();
    for(std::size_t q = 0; q < N; ++q) {
        for(int k = 0; k < 4; ++k) s.state[k * N + q] = u[q][k];
        for(int k = 0; k < s.ns; ++k) s.partial[k * N + q] = p[q * s.ns + k];
    }
    if(temperature.size() != N) throw std::invalid_argument("device step: one temperature guess per cell.");
    s.temperature = temperature;
    s.time = flow.time();
    // Flow's constructor: the igniter's cells (centroid inside the box), their volumes and the total, in cell order.
    const auto& g = d.igniter;
    s.igniterEnergy = g.energy; s.igniterStart = g.start; s.igniterDuration = g.duration;
    s.igniterCell.assign(N, 0); s.igniterCellVolume.assign(N, 0.0);
    if(g.energy > 0 && d.experiment == Case::Chamber)
        for(std::size_t q = 0; q < N; ++q) {
            const auto& c = m.cells[q];
            if(c.z >= g.zMin && c.z <= g.zMax && c.r <= g.rMax) { s.igniterCell[q] = 1; s.igniterCellVolume[q] = c.volume; s.igniterVolume += c.volume; }
        }
    if(!d.transport.viscosity.empty()) transportSetup(flow, s);
    if(d.turbulence.enabled) {
        // Flow's constructor and prepareTransport: the ambient k and omega after the composition, the wall distance,
        // and the cells next to a no-slip wall (the side wall's, then the plate's).
        s.nt = 2;
        s.ambient.push_back(d.turbulence.ambientK); s.ambient.push_back(d.turbulence.ambientOmega);
        s.prandtl = d.turbulence.prandtl; s.schmidt = d.turbulence.schmidt; s.wallOmegaFactor = d.turbulence.wallOmegaFactor;
        const auto& t = flow.turbulence();
        s.turbulence.resize(2 * N);
        for(std::size_t q = 0; q < N; ++q) { s.turbulence[q] = t[2 * q]; s.turbulence[N + q] = t[2 * q + 1]; }
        s.wallDistance = flow.wallDistances();
        s.wallCell.assign(N, 0);
        for(int i = 0; i < m.nz; ++i) s.wallCell[m.index(i, m.nr - 1)] = 1;
        for(int j = 0; j < m.nr; ++j) if(s.faceSupply[j] < 0) s.wallCell[m.index(0, j)] = 1;
        if(d.turbulence.wallFunctions) {
            // Flow::prepareTransport's wall faces, and the face that governs each wall cell (the nearer, the side wall
            // on a tie, at the corner).
            s.wallFunctions = true; s.wallKappa = d.turbulence.wallKappa; s.wallB = d.turbulence.wallB;
            const bool chamber = d.experiment == Case::Chamber;
            auto face = [&](int i, int j, int side, bool plate) {
                const auto n = neighbours(m, chamber, s.faceSupply, i, j)[side];
                const double nz = plate ? -1.0 : n.nz, nr = plate ? 0.0 : n.nr;
                s.wallFaceCell.push_back(static_cast<int>(m.index(i, j))); s.wallFacePlate.push_back(plate);
                s.wallFaceNz.push_back(nz); s.wallFaceNr.push_back(nr); s.wallFaceDistance.push_back(n.dz * nz + n.dr * nr);
            };
            s.plateWallFace.assign(m.nr, -1);
            for(int i = 0; i < m.nz; ++i) face(i, m.nr - 1, 3, false);
            for(int j = 0; j < m.nr; ++j)
                if(s.faceSupply[j] < 0) { s.plateWallFace[j] = static_cast<int>(s.wallFaceCell.size()); face(0, j, 0, true); }
            for(double distance : s.wallFaceDistance)
                if(!(distance > 0)) throw std::runtime_error("A wall face's normal distance is not positive.");
            s.cellWallFace.assign(N, -1);
            std::vector<std::size_t> cells;
            for(int i = 0; i < m.nz; ++i) cells.push_back(m.index(i, m.nr - 1));
            for(int j = 0; j < m.nr; ++j) if(s.faceSupply[j] < 0 && j != m.nr - 1) cells.push_back(m.index(0, j));
            for(std::size_t q : cells) {
                const int i = static_cast<int>(q / m.nr), j = static_cast<int>(q % m.nr);
                int f = j == m.nr - 1 ? i : s.plateWallFace[j];
                if(j == m.nr - 1 && i == 0 && s.faceSupply[j] < 0 && s.plateWallFace[j] >= 0 &&
                   s.wallFaceDistance[s.plateWallFace[j]] < s.wallFaceDistance[f])
                    f = s.plateWallFace[j];
                s.cellWallFace[q] = f;
            }
        }
    }
    return s;
}
}  // namespace crucible::gpu
