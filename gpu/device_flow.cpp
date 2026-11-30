#include "gpu/device_flow.hpp"

#include <cmath>
#include <stdexcept>

namespace crucible::gpu {
std::string unsupported(const Definition& d) {
    if(d.experiment != Case::Chamber) return "only a Chamber";
    if(!d.transport.viscosity.empty()) return "no molecular transport yet";
    if(d.turbulence.enabled) return "no turbulence yet";
    if(d.lowMach != LowMach::None) return "no low-Mach correction";
    if(d.temperatureReconstruction || d.boundedFaceEnthalpy || d.extremumBoundedEnthalpy) return "the default reconstruction only";
    if(d.openAreaSupplies) return "supplies on face rings only (not open-area)";
    if(d.igniter.energy > 0) return "no igniter";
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
    return s;
}
}  // namespace crucible::gpu
