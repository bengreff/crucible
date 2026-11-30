// The one-level explicit gas step on a CUDA device (docs/evidence/GPU_PORT.md). Each device function below is
// a port of the core function named in its comment, with the same operations in the same order, so that a
// build with -fmad=false reproduces the CPU's arithmetic except where a library function (pow, log, tanh) differs.
// Supported: a Chamber; inviscid, or with molecular transport, or with SST-2003 (wall-resolved: no wall functions,
// property corrections or consistent flux; no-slip walls); no low-Mach correction, the default reconstruction (no
// temperature reconstruction, no bounded face enthalpy), supplies on face rings (not open-area), no igniter, body
// force or heating, one level (no AMR regions). gpu/device_flow.cpp refuses anything else.
// Kernels are templated on the species count NS and the turbulence count NT (0, or 2 for rho k and rho omega);
// NW = NS + NT is the stride of the transported fractions (mass fractions, then specific k and omega), as Flow's nw_.
#include "gpu/device_solver.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace crucible::gpu {
namespace {
constexpr int kMaxSpecies = 16;
constexpr int kMaxSupplies = 8;
constexpr int kBlock = 128;
// Status bits: 1 a stage left a cell non-admissible (the step is halved); the others are the CPU's throws.
enum : int {
    kInadmissible = 1, kNoSpecies = 2, kRefreshInadmissible = 4, kTemperature = 8, kSupplyRecedes = 16,
    kSupplyBracket = 32, kOutletPressure = 64, kOutletBackflow = 128, kWallLaw = 256
};
// SST-2003 constants (core/transport.cpp).
constexpr double sigmaK1 = 0.85, sigmaK2 = 1.0, sigmaW1 = 0.5, sigmaW2 = 0.856, beta1 = 0.075, beta2 = 0.0828;
constexpr double gamma1 = 5.0 / 9, gamma2 = 0.44, betaStar = 0.09, a1 = 0.31;

void check(cudaError_t e, const char* what) {
    if(e != cudaSuccess) throw std::runtime_error(std::string("CUDA: ") + what + ": " + cudaGetErrorString(e));
}

// SpeciesData without its default member initialisers (a __constant__ variable takes no dynamic initialisation).
struct DevSpecies {
    double tMid, tHigh, tLow, specificR;
    double low[7], high[7], lowest[7];
    double lowH[6], highH[6], lowestH[6];
};
static_assert(sizeof(DevSpecies) == sizeof(SpeciesData), "DevSpecies mirrors SpeciesData");
struct Constants {
    int nz, nr, ns, nsupply, cells;
    double cfl, backPressure, ambientTemperature, outletRelaxation, span, dz;
    int secondOrder;
    double tLowTop;
    DevSpecies species[kMaxSpecies];
    double supplyMassFlow[kMaxSupplies], supplyT0[kMaxSupplies], supplyOpens[kMaxSupplies], supplyRamp[kMaxSupplies];
    double supplyArea[kMaxSupplies], supplyIntensity[kMaxSupplies], supplyViscosityRatio[kMaxSupplies];
    double supplyY[kMaxSupplies][kMaxSpecies];
    double ambient[kMaxSpecies + 2];  // the ambient composition, then (with turbulence) its k and omega
    double prandtl, schmidt, wallOmegaFactor;
    double wallKappa, wallB;
    double igniterVolume;
};
__constant__ Constants C;
// Molecular transport: Medium's fits and Wilke factors (row k of the ns x ns factors at k * ns), and the walls.
constexpr int kMaxPairs = kMaxSpecies * (kMaxSpecies + 1) / 2;
struct TransportConstants {
    int wallSlip;
    double wallTemperature, plateTemperature, floor;
    double viscosity[kMaxSpecies][5], conductivity[kMaxSpecies][5], diffusion[kMaxPairs][5];
    double wilkeMass[kMaxSpecies * kMaxSpecies], wilkeInverseRoot[kMaxSpecies * kMaxSpecies];
    double molarMass[kMaxSpecies], inverseMass[kMaxSpecies];
};
__constant__ TransportConstants TC;
enum : int { kCell = 0, kAxis = 1, kWall = 2, kOpen = 3, kSupply = 4 };  // core/transport.cpp's Neighbour::Kind

// Pointers the kernels read and write; structure of arrays, component c of item n at c * count + n.
struct Fields {
    int N, NA, NR;  // cells, axial faces (nz + 1) nr, radial faces nz (nr + 1)
    const double *volume, *cellR, *pmeasure, *second;
    const double *axialArea, *raz, *rar, *rarea, *rradius, *rsecond;
    const int* faceSupply;
    double *prim, *T, *a, *frac;         // refresh: (rho, uz, ur, p), T, sound speed, mass fractions then k, omega (NW)
    double *slopes, *fslopes;            // axial slopes
    double *rlow, *rhigh, *flo, *fhi;    // radial face states
    double *psource;                     // the integral of p / r dV
    double *aflux, *atrans, *rflux, *rtrans;
    int* status;
    unsigned long long* dtbits;
    // Molecular transport (null without): viscosity, conductivity, D_km and mole fractions per cell; the gradients'
    // z and r components of the 3 + ns + nt fields (u_z, u_r, T, the mole fractions, k, omega); the viscous face
    // fluxes per unit area (bulk, then the species, then k and omega); the stencil (side s of cell q at s N + q) and
    // the inverse matrices.
    int transport;
    double *visc, *cond, *diff, *moles, *gz, *gr, *avis, *avisT, *rvis, *rvisT;
    const double *cellZ, *ringMiddle, *radialMiddle, *nbDz, *nbDr, *nbNz, *nbNr, *ls, *alen, *rlen;
    const int *nbKind, *nbCell, *nbPlate;
    // SST (null without): mu_t, cp mu_t / Pr_t, the k and omega eddy diffusivities (2 x cells), the wall distance,
    // the wall-face omega of the no-slip wall cells, and which cells those are.
    double *eddy, *eddyCond, *eddyDiff, *wallOmega;
    const double* wallDist;
    const int* wallCell;
    // Wall functions (wallFunctions 0 without): the wall faces (cell, plate, normal, distance), each ring's plate face,
    // each cell's governing face (-1: not prescribed), and the law's solution per face (tz, tr, q_w, mu_t, omega).
    int wallFunctions, nWall;
    const int *wfCell, *wfPlate, *plateWallFace, *cellWallFace;
    const double *wfNz, *wfNr, *wfDist;
    double* ws;
    // The igniter: per cell whether it is inside, and its volume there (null without an igniter).
    const int* igniterCell;
    const double* igniterCellVolume;
};
// Flow's prescribedCell_: a wall-function cell, whose k and omega are prescribed and not solved.
__device__ __forceinline__ bool prescribed(const Fields& F, int q) { return F.wallFunctions && F.cellWallFace[q] >= 0; }

// std::min, std::max and std::clamp as the standard library defines them (NaN handling included).
__device__ __forceinline__ double dmin(double a, double b) { return (b < a) ? b : a; }
__device__ __forceinline__ double dmax(double a, double b) { return (a < b) ? b : a; }
__device__ __forceinline__ double dclamp(double v, double lo, double hi) { return (v < lo) ? lo : (hi < v) ? hi : v; }
__device__ __forceinline__ double sq(double x) { return x * x; }
// core/flow.cpp minmod.
__device__ __forceinline__ double minmod(double a, double b) {
    return a * b <= 0 ? 0 : copysign(dmin(fabs(a), fabs(b)), a);
}

// ---- core/medium.cpp ----
__device__ __forceinline__ const double* range(const DevSpecies& s, double t, bool lowest) {
    return lowest && t < s.tLow ? s.lowest : t < s.tMid ? s.low : s.high;
}
__device__ __forceinline__ double cpOverR(const double* a, double t) { return a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4]))); }
__device__ __forceinline__ double hOverR(const double* b, double t) { return t * (b[0] + t * (b[1] + t * (b[2] + t * (b[3] + t * b[4])))) + b[5]; }
__device__ __forceinline__ double speciesCpR(const DevSpecies& s, double t, bool lowest) {
    const double c = dmin(t, s.tHigh);
    return cpOverR(range(s, c, lowest), c);
}
__device__ __forceinline__ double speciesHR(const DevSpecies& s, double t, bool lowest) {
    if(!(t > s.tHigh)) return hOverR(lowest && t < s.tLow ? s.lowestH : t < s.tMid ? s.lowH : s.highH, t);
    const double c = s.tHigh;
    return hOverR(c < s.tMid ? s.lowH : s.highH, c) + cpOverR(range(s, c, true), c) * (t - c);
}
struct Props { double r, e, cv; };
template <int NS> __device__ Props properties(double t, const double* y, bool lowest) {
    Props out{0, 0, 0};
#pragma unroll
    for(int k = 0; k < NS; ++k) {
        const DevSpecies& s = C.species[k];
        double w = y[k] * s.specificR;
        out.r += w; out.e += w * (speciesHR(s, t, lowest) - t);
        out.cv += w * (speciesCpR(s, t, lowest) - 1);
    }
    return out;
}
template <int NS> __device__ double gasConstant(const double* y) {
    double r = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) r += y[k] * C.species[k].specificR;
    return r;
}
template <int NS> __device__ double enthalpy(double t, const double* y) {
    double h = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) h += y[k] * C.species[k].specificR * speciesHR(C.species[k], t, true);
    return h;
}
template <int NS> __device__ double internalEnergy(double t, const double* y) { return enthalpy<NS>(t, y) - gasConstant<NS>(y) * t; }
template <int NS> __device__ double cvOf(double t, const double* y) {
    double c = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) c += y[k] * C.species[k].specificR * (speciesCpR(C.species[k], t, true) - 1);
    return c;
}
template <int NS> __device__ double soundSpeed(double t, const double* y) {
    double c = cvOf<NS>(t, y), r = gasConstant<NS>(y);
    return sqrt((c + r) / c * r * t);
}
template <int NS> __device__ double energyFloor(const double* y) {
    double e = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) {
        const DevSpecies& s = C.species[k];
        e += y[k] * s.specificR * (s.tLow > 0 ? s.lowest[5] : s.low[5]);
    }
    return e;
}
template <int NS> __device__ double energyFloorOfClipped(const double* w) {
    double e = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) {
        const DevSpecies& s = C.species[k];
        e += dmax(w[k], 0.0) * s.specificR * (s.tLow > 0 ? s.lowest[5] : s.low[5]);
    }
    return e;
}
// Medium::temperature; a failure to converge sets kTemperature (the CPU throws) and returns NaN.
template <int NS> __device__ double temperature(double e, const double* y, double guess, int* status) {
    const double nan = __longlong_as_double(0x7ff8000000000000ULL);
    if(!(e > energyFloor<NS>(y)) || !isfinite(e)) return nan;
    double lo = 0, hi = __longlong_as_double(0x7ff0000000000000ULL);
    double t = guess > 0 && isfinite(guess) ? guess : 300;
    int above = -1;
    for(int n = 0; n < 100; ++n) {
        bool lowest = true;
        if(t < C.tLowTop) {
            if(above < 0) above = e >= internalEnergy<NS>(C.tLowTop, y);
            lowest = !above;
        }
        Props q = properties<NS>(t, y, lowest);
        double f = q.e - e;
        double next = t - f / q.cv;
        if(fabs(next - t) <= 1e-13 * t) return next;
        if(f > 0) hi = t; else lo = t;
        if(!(next > lo && next < hi)) next = isfinite(hi) ? 0.5 * (lo + hi) : 2 * t;
        t = next;
    }
    atomicOr(status, kTemperature);
    return nan;
}
// Medium::transport (mixture-averaged, as Cantera's).
template <int NS> __device__ void mixtureTransport(double t, double p, const double* y, double* diffusion, double& viscosity, double& conductivity) {
    double x[NS], mu[NS], root[NS], inverseRoot[NS], lambda[NS], inverseBinary[NS * NS];
    // The polynomials are held below the fits' floor (TransportFits::floor); T's explicit powers continue.
    const double logt = log(dmax(t, TC.floor)), sqrtT = sqrt(t), t14 = sqrt(sqrtT), t15 = t * sqrtT;
    auto poly = [&](const double* c) { return c[0] + logt * (c[1] + logt * (c[2] + logt * (c[3] + logt * c[4]))); };
    double moles = 0;
    for(int k = 0; k < NS; ++k) moles += y[k] * TC.inverseMass[k];
    const double meanMass = 1 / moles;
    for(int k = 0; k < NS; ++k) {
        x[k] = dmax(1e-20, y[k] * TC.inverseMass[k] * meanMass);
        root[k] = t14 * poly(TC.viscosity[k]); mu[k] = root[k] * root[k]; inverseRoot[k] = 1 / root[k];
        lambda[k] = sqrtT * poly(TC.conductivity[k]);
    }
    viscosity = 0;
    double series = 0, parallel = 0;
    for(int k = 0; k < NS; ++k) {
        double weight = 0;
        const double* m = &TC.wilkeMass[k * NS];
        const double* c = &TC.wilkeInverseRoot[k * NS];
        for(int j = 0; j < NS; ++j) {
            double f = 1 + root[k] * inverseRoot[j] * m[j];
            weight += f * f * c[j] * x[j];
        }
        viscosity += x[k] * mu[k] / weight;
        series += x[k] * lambda[k]; parallel += x[k] / lambda[k];
    }
    conductivity = 0.5 * (series + 1 / parallel);
    for(int k = 0, c = 0; k < NS; ++k) for(int j = k; j < NS; ++j, ++c)
        inverseBinary[k * NS + j] = inverseBinary[j * NS + k] = 1 / (t15 * poly(TC.diffusion[c]));
    if(NS == 1) { diffusion[0] = 1 / (inverseBinary[0] * p); return; }
    for(int k = 0; k < NS; ++k) {
        double sum = 0, others = 0;
        const double* b = &inverseBinary[k * NS];
        for(int j = 0; j < NS; ++j) if(j != k) { sum += x[j] * b[j]; others += dmax(y[j], 0.0); }
        diffusion[k] = sum <= 0 ? 1 / (b[k] * p) : others / (p * sum);
    }
}

// ---- core/flow.cpp ----
struct Prim { double rho, uz, ur, p; };
struct Therm { double e, a, floor; };
struct Cons { double v[4]; };
__device__ __forceinline__ bool admissibleBulk(const double* u, double floor) {
    if(!(u[0] > 0)) return false;
    for(int k = 0; k < 4; ++k) if(!isfinite(u[k])) return false;
    return u[3] - (sq(u[1]) + sq(u[2])) / (2 * u[0]) > floor * u[0];
}
// normalise (the first NS entries); sets kNoSpecies (the CPU throws) when no species mass is left.
template <int NS> __device__ __forceinline__ void normalise(double* y, int* status) {
    double sum = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) { y[k] = dmax(y[k], 0.0); sum += y[k]; }
    if(!(sum > 0)) atomicOr(status, kNoSpecies);
#pragma unroll
    for(int k = 0; k < NS; ++k) y[k] /= sum;
}
__device__ __forceinline__ Cons conservative(const Prim& w, double e) {
    return {{w.rho, w.rho * w.uz, w.rho * w.ur, w.rho * e + 0.5 * w.rho * (sq(w.uz) + sq(w.ur))}};
}
__device__ __forceinline__ Cons physicalFlux(const Prim& w, double e, double nz, double nr) {
    Cons u = conservative(w, e);
    double un = w.uz * nz + w.ur * nr;
    return {{w.rho * un, u.v[1] * un + w.p * nz, u.v[2] * un + w.p * nr, (u.v[3] + w.p) * un}};
}
__device__ __forceinline__ Prim reflect(Prim w, double nz, double nr) {
    double un = w.uz * nz + w.ur * nr;
    w.uz -= 2 * un * nz; w.ur -= 2 * un * nr;
    return w;
}
__device__ Cons hllc(const Prim& l, const Therm& tl, const Prim& r, const Therm& tr, double nz, double nr) {
    const Cons ul = conservative(l, tl.e), ur = conservative(r, tr.e);
    const Cons fl = physicalFlux(l, tl.e, nz, nr), fr = physicalFlux(r, tr.e, nz, nr);
    double vl = l.uz * nz + l.ur * nr, vr = r.uz * nz + r.ur * nr;
    double al = tl.a, ar = tr.a;
    double sl = dmin(vl - al, vr - ar), sr = dmax(vl + al, vr + ar);
    if(sl >= 0) return fl;
    if(sr <= 0) return fr;
    auto hlle = [&] {
        Cons f;
        for(int k = 0; k < 4; ++k) f.v[k] = (sr * fl.v[k] - sl * fr.v[k] + sl * sr * (ur.v[k] - ul.v[k])) / (sr - sl);
        return f;
    };
    double denom = l.rho * (sl - vl) - r.rho * (sr - vr);
    if(fabs(denom) < 1e-30) return hlle();
    double sm = (r.p - l.p + l.rho * vl * (sl - vl) - r.rho * vr * (sr - vr)) / denom;
    const Prim& w = sm >= 0 ? l : r;
    const Cons& u = sm >= 0 ? ul : ur;
    const Cons& f = sm >= 0 ? fl : fr;
    double s = sm >= 0 ? sl : sr, v = sm >= 0 ? vl : vr, floor = sm >= 0 ? tl.floor : tr.floor;
    double pstar = w.p + w.rho * (s - v) * (sm - v);
    if(!(pstar > 0) || fabs(s - sm) < 1e-20) return hlle();
    double density = w.rho * (s - v) / (s - sm);
    Cons star{{density, density * (w.uz + (sm - v) * nz), density * (w.ur + (sm - v) * nr),
               ((s - v) * u.v[3] - w.p * v + pstar * sm) / (s - sm)}};
    if(!admissibleBulk(star.v, floor)) return hlle();
    Cons result;
    for(int k = 0; k < 4; ++k) result.v[k] = f.v[k] + s * (star.v[k] - u.v[k]);
    return result;
}
// Flow::faceThermal: y's mass fractions normalised in place; with turbulence the energy and the floor include k.
template <int NS, int NT> __device__ Therm faceThermal(const Prim& w, double* y, int* status) {
    normalise<NS>(y, status);
    double t = w.p / (w.rho * gasConstant<NS>(y));
    Props props = properties<NS>(t, y, true);
    if constexpr(NT > 0) {
        const double k = y[NS];
        return {props.e + k, sqrt((props.cv + props.r) / props.cv * props.r * t), energyFloor<NS>(y) + k};
    }
    return {props.e, sqrt((props.cv + props.r) / props.cv * props.r * t), energyFloor<NS>(y)};
}
// Flow::admissible.
template <int NS, int NT> __device__ bool admissible(const double* u, const double* partial, const double* turbulence) {
    double sum = 0;
#pragma unroll
    for(int k = 0; k < NS; ++k) { if(!isfinite(partial[k])) return false; sum += dmax(partial[k], 0.0); }
    if(!(sum > 0)) return false;
    if(NT) {
        if(!(u[0] > 0) || !(turbulence[0] >= 0) || !(turbulence[1] > 0) || !isfinite(turbulence[0]) || !isfinite(turbulence[1])) return false;
        const double k = turbulence[0] / u[0];
        return admissibleBulk(u, energyFloorOfClipped<NS>(partial) / sum + k);
    }
    return admissibleBulk(u, energyFloorOfClipped<NS>(partial) / sum);
}

// Flow::refresh over every cell.
template <int NS, int NT> __global__ void refreshKernel(const double* __restrict__ U, const double* __restrict__ P, const double* __restrict__ K, Fields F) {
    constexpr int NW = NS + NT;
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    double u[4] = {U[q], U[N + q], U[2 * N + q], U[3 * N + q]};
    double y[NW];
#pragma unroll
    for(int k = 0; k < NS; ++k) y[k] = P[k * N + q];
    normalise<NS>(y, F.status);
    double k = 0;
    if constexpr(NT > 0) { k = y[NS] = K[q] / u[0]; y[NS + 1] = K[N + q] / u[0]; }
    if(!admissibleBulk(u, NT ? energyFloor<NS>(y) + k : energyFloor<NS>(y))) { atomicOr(F.status, kRefreshInadmissible); return; }
    const double e = (u[3] - (sq(u[1]) + sq(u[2])) / (2 * u[0])) / u[0];
    double t = temperature<NS>(NT ? e - k : e, y, F.T[q], F.status);
    Props props = properties<NS>(t, y, true);
    F.T[q] = t; F.a[q] = sqrt((props.cv + props.r) / props.cv * props.r * t);
    F.prim[q] = u[0]; F.prim[N + q] = u[1] / u[0]; F.prim[2 * N + q] = u[2] / u[0]; F.prim[3 * N + q] = u[0] * props.r * t;
#pragma unroll
    for(int c = 0; c < NW; ++c) F.frac[c * N + q] = y[c];
}

// Flow::transportProperties: properties and mole fractions per cell; with SST the wall-face omega of the no-slip wall
// cells, 6 nu_w / (beta1 d1^2) times the factor, nu_w at the wall temperature (the cell's if adiabatic).
template <int NS, int NT> __global__ void transportPropertiesKernel(Fields F) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    double y[NS], d[NS];
#pragma unroll
    for(int k = 0; k < NS; ++k) y[k] = F.frac[k * N + q];
    double mu, lambda;
    mixtureTransport<NS>(F.T[q], F.prim[3 * N + q], y, d, mu, lambda);
    F.visc[q] = mu; F.cond[q] = lambda;
    double moles = 0;
    for(int k = 0; k < NS; ++k) moles += y[k] / TC.molarMass[k];
    for(int k = 0; k < NS; ++k) { F.diff[k * N + q] = d[k]; F.moles[k * N + q] = y[k] / TC.molarMass[k] / moles; }
    if(NT && F.wallCell[q] && !F.wallFunctions) {
        double nu = mu / F.prim[q];
        const double tw = q % C.nr == C.nr - 1 ? TC.wallTemperature : TC.plateTemperature;
        if(tw > 0) {
            double dw[NS], muw, lw;
            mixtureTransport<NS>(tw, F.prim[3 * N + q], y, dw, muw, lw);
            nu = muw * gasConstant<NS>(y) * tw / F.prim[3 * N + q];
        }
        F.wallOmega[q] = C.wallOmegaFactor * 6 * nu / (beta1 * sq(F.wallDist[q]));
    }
}
// Flow::transportValue and Flow::wallValue (no corrections, no wall functions): u_z, u_r, T, X_k, then k and omega.
template <int NS, int NT> __device__ __forceinline__ double fieldValue(const Fields& F, int q, int f) {
    const int N = F.N;
    return f == 0 ? F.prim[N + q] : f == 1 ? F.prim[2 * N + q] : f == 2 ? F.T[q] : f < 3 + NS ? F.moles[(f - 3) * N + q] : F.frac[(f - 3) * N + q];
}
template <int NS, int NT> __device__ __forceinline__ double wallValue(const Fields& F, int q, int f, double nz, double nr, bool plate) {
    if(f < 2) {
        if(!TC.wallSlip) return 0.0;
        const double uz = F.prim[F.N + q], ur = F.prim[2 * F.N + q];
        double un = uz * nz + ur * nr;
        return f == 0 ? uz - un * nz : ur - un * nr;
    }
    const double tw = plate ? TC.plateTemperature : TC.wallTemperature;
    if(f == 2 && tw > 0) return tw;
    if(NT && f >= 3 + NS && !TC.wallSlip && !F.wallFunctions) return f == 3 + NS ? 0.0 : F.wallOmega[q];
    return fieldValue<NS, NT>(F, q, f);
}
// Flow::transportGradients: least-squares gradients over the four-neighbour stencil.
template <int NS, int NT> __global__ void gradientKernel(Fields F) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    constexpr int nf = 3 + NS + NT;
    double v[nf], sz[nf], sr[nf], delta[nf];
    for(int f = 0; f < nf; ++f) { v[f] = fieldValue<NS, NT>(F, q, f); sz[f] = 0; sr[f] = 0; }
    for(int side = 0; side < 4; ++side) {
        const int e = side * N + q, kind = F.nbKind[e];
        const double dz = F.nbDz[e], dr = F.nbDr[e];
        if(kind == kCell) { const int c = F.nbCell[e]; for(int f = 0; f < nf; ++f) delta[f] = fieldValue<NS, NT>(F, c, f) - v[f]; }
        else if(kind == kAxis) { for(int f = 0; f < nf; ++f) delta[f] = f == 1 ? -2 * v[f] : 0; }
        else if(kind == kWall) { for(int f = 0; f < nf; ++f) delta[f] = wallValue<NS, NT>(F, q, f, F.nbNz[e], F.nbNr[e], F.nbPlate[e] != 0) - v[f]; }
        else { for(int f = 0; f < nf; ++f) delta[f] = 0.0; }
        const double d2 = dz * dz + dr * dr;
        for(int f = 0; f < nf; ++f) { double w = delta[f] / d2; sz[f] += w * dz; sr[f] += w * dr; }
    }
    const double i0 = F.ls[q], i1 = F.ls[N + q], i2 = F.ls[2 * N + q];
    for(int f = 0; f < nf; ++f) { F.gz[f * N + q] = i0 * sz[f] + i1 * sr[f]; F.gr[f * N + q] = i1 * sz[f] + i2 * sr[f]; }
}
// core/transport.cpp blending: F1 and F2.
struct Blending { double f1, f2; };
__device__ Blending blending(double k, double omega, double rho, double nu, double inverseDistance, double cross) {
    const double root = sqrt(k), d2 = sq(inverseDistance);
    const double cd = dmax(2 * rho * sigmaW2 / omega * cross, 1e-10);
    const double viscous = 500 * nu * d2 / omega;
    const double arg1 = dmin(dmax(root / (betaStar * omega) * inverseDistance, viscous), 4 * rho * sigmaW2 * k * d2 / cd);
    const double arg2 = dmax(2 * root / (betaStar * omega) * inverseDistance, viscous);
    return {tanh(sq(sq(arg1))), tanh(sq(arg2))};
}
// Flow::eddyViscosity (no corrections, no wall functions): mu_t, the eddy conductivity and diffusivities; with
// sources the frozen source coefficients (S^2, S, grad k . grad omega, nu, 1 / d) into S (5 x cells).
template <int NS, int NT> __global__ void eddyKernel(Fields F, double* __restrict__ S) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    const double rho = F.prim[q], ur = F.prim[2 * N + q];
    const double g0 = F.gz[q], g1 = F.gr[q], g2 = F.gz[N + q], g3 = F.gr[N + q];
    const double k = F.frac[NS * N + q], omega = F.frac[(NS + 1) * N + q], hoop = ur / F.cellR[q];
    const double strain2 = 2 * (sq(g0) + sq(g3) + sq(hoop)) + sq(g1 + g2), strain = sqrt(strain2);
    const double cross = F.gz[(3 + NS) * N + q] * F.gz[(4 + NS) * N + q] + F.gr[(3 + NS) * N + q] * F.gr[(4 + NS) * N + q];
    const double nu = F.visc[q] / rho, inverse = 1 / F.wallDist[q];
    const Blending b = blending(k, omega, rho, nu, inverse, cross);
    const double mut = prescribed(F, q) ? rho * k / omega : rho * a1 * k / dmax(a1 * omega, strain * b.f2);
    double y[NS];
#pragma unroll
    for(int c = 0; c < NS; ++c) y[c] = F.frac[c * N + q];
    const Props props = properties<NS>(F.T[q], y, true);
    F.eddy[q] = mut; F.eddyCond[q] = (props.cv + props.r) * mut / C.prandtl;
    F.eddyDiff[q] = (b.f1 * sigmaK1 + (1 - b.f1) * sigmaK2) * mut;
    F.eddyDiff[N + q] = (b.f1 * sigmaW1 + (1 - b.f1) * sigmaW2) * mut;
    if(S) { S[q] = strain2; S[N + q] = strain; S[2 * N + q] = cross; S[3 * N + q] = nu; S[4 * N + q] = inverse; }
}
// Flow::turbulenceSource: rho k and rho omega over tau under the SST sources at fixed rho and E, MPRK22.
__global__ void sourceKernel(const double* __restrict__ U, double* __restrict__ K, const double* __restrict__ S, double tau, int N,
                             const int* __restrict__ cellWallFace) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    if(q >= N) return;
    if(cellWallFace && cellWallFace[q] >= 0) return;  // a wall-function cell: prescribed, not solved
    const double rho = U[q];
    const double strain2 = S[q], strain = S[N + q], crossGradient = S[2 * N + q], nu = S[3 * N + q], inverseDistance = S[4 * N + q];
    auto rates = [&](double k, double omega, double& pk, double& dk, double& pw, double& dw) {
        const Blending b = blending(k, omega, rho, nu, inverseDistance, crossGradient);
        const double m = dmax(a1 * omega, strain * b.f2);
        const double damping = 1.0;
        const double rate = dmin(damping * a1 * strain2 / m, 10 * betaStar * omega);
        const double gamma = b.f1 * gamma1 + (1 - b.f1) * gamma2, beta = b.f1 * beta1 + (1 - b.f1) * beta2;
        const double production = gamma * dmin(strain2, 10 * betaStar * omega * m / (a1 * damping));
        const double cross = 2 * (1 - b.f1) * sigmaW2 * crossGradient;
        pk = k * rate; dk = betaStar * omega;
        pw = production + dmax(cross, 0.0) / omega;
        dw = beta * omega + dmax(-cross, 0.0) / sq(omega);
    };
    const double k0 = K[q] / rho, w0 = K[N + q] / rho;
    double pk0, dk0, pw0, dw0, pk1, dk1, pw1, dw1;
    rates(k0, w0, pk0, dk0, pw0, dw0);
    const double k1 = (k0 + tau * pk0) / (1 + tau * dk0), w1 = (w0 + tau * pw0) / (1 + tau * dw0);
    rates(k1, w1, pk1, dk1, pw1, dw1);
    const double k = (k0 + 0.5 * tau * (pk0 + pk1)) / (1 + 0.5 * tau * (k1 > 0 ? (dk0 * k0 + dk1 * k1) / k1 : dk1));
    const double w = (w0 + 0.5 * tau * (pw0 + pw1)) / (1 + 0.5 * tau * (dw0 * w0 + dw1 * w1) / w1);
    K[q] = rho * k; K[N + q] = rho * w;
}
// The admissibility of every cell of a state (Flow's allOf over admissible after a half source).
template <int NS, int NT> __global__ void admissibleKernel(const double* __restrict__ U, const double* __restrict__ P, const double* __restrict__ K, Fields F) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    double u[4] = {U[q], U[N + q], U[2 * N + q], U[3 * N + q]}, p[NS], t[2] = {0, 0};
#pragma unroll
    for(int k = 0; k < NS; ++k) p[k] = P[k * N + q];
    if(NT) { t[0] = K[q]; t[1] = K[N + q]; }
    if(!admissible<NS, NT>(u, p, t)) atomicOr(F.status, kInadmissible);
}

// ---- core/walls.cpp wallLaw (Nichols and Nelson's compressible, heated law), copied for the device ----
namespace law {
__device__ double expTail(double x, int n) {
    if(x > 2) {
        double poly = 0, term = 1;
        for(int k = 0; k < n; ++k) { poly += term; term *= x / (k + 1); }
        return exp(x) - poly;
    }
    double term = 1, sum = 0;
    for(int k = 1; k <= n; ++k) term *= x / k;
    for(int k = n; term > 1e-18 * sum || k == n; ++k) { sum += term; term *= x / (k + 1); }
    return sum;
}
__device__ double atanOverT(double t) { return fabs(t) < 1e-4 ? 1 - t * t / 3 + t * t * t * t / 5 : atan(t) / t; }
__device__ double excess(double x, double e, int n) {
    const double a1 = exp(x) * expm1(e - x), a2 = expTail(x, n);
    if(e >= x) return a1 + a2;
    double poly = 0, term = 1;
    for(int k = 0; k < n; ++k) { poly += term; term *= x / (k + 1); }
    const double b1 = exp(e);
    return fabs(a1) + a2 <= b1 + poly ? a1 + a2 : b1 - poly;
}
__device__ double equivalentVelocity(double u, double gamma, double beta) {
    if(gamma == 0 && beta == 0) return u;
    const double d = sqrt(1 + beta * u - gamma * u * u);
    const double n = gamma * (2 + 2 * d - beta * u) + beta * beta, cosine = gamma * (4 * d - 2 * beta * u) + beta * beta;
    if(cosine > 0) { const double g = 2 * u * (n / cosine) / (1 + d); return g * atanOverT(sqrt(gamma) * g); }
    return atan2(2 * sqrt(gamma) * u * n / (1 + d), cosine) / sqrt(gamma);
}
__device__ double derivativeExcess(double u, double gamma, double beta, double kappa, double b) {
    const double x = kappa * u, ue = equivalentVelocity(u, gamma, beta);
    return kappa * exp(-kappa * b) * excess(x, kappa * ue - 0.5 * log1p(beta * u - gamma * u * u), 3);
}
__device__ double eddyRatio(double u, double gamma, double beta, double viscosityRatio, double kappa, double b) {
    return (1 - viscosityRatio) + derivativeExcess(u, gamma, beta, kappa, b);
}
struct Solution { double uTau, uPlus, yPlus, gamma, beta, shear, heat; };
// wallLaw::solveIsothermal; its throws set kWallLaw.
__device__ Solution solveIsothermal(double u1, double y1, double t1, double tw, double rhoW, double muW, double kW, double cp, double recovery,
                                    double kappa, double bConstant, int* status) {
    if(!(u1 >= 0 && y1 > 0 && t1 > 0 && tw > 0 && rhoW > 0 && muW > 0 && kW > 0 && cp > 0 && recovery > 0)) {
        atomicOr(status, kWallLaw); return Solution{0, 0, 0, 0, 0, 0, 0};
    }
    const double g = recovery * u1 * u1 / (2 * cp * tw), theta = t1 / tw - 1 + g;
    const double reynolds = rhoW * u1 * y1 / muW, scale = exp(-kappa * bConstant);
    if(reynolds == 0) return Solution{0, 0, 0, 0, 0, 0, theta * tw * kW / y1};
    const double ratio = equivalentVelocity(1, g, theta);
    const double logRatio = log(ratio);
    auto evaluate = [&](double u, double& y, double& dy) {
        const double x = kappa * u;
        y = u + scale * excess(x, x * ratio, 4);
        dy = 1 + kappa * scale * excess(x, x * ratio + logRatio, 3);
    };
    double lo = 0, hi = 1, y, dy;
    for(evaluate(hi, y, dy); hi * y < reynolds; evaluate(hi, y, dy)) {
        lo = hi; hi *= 2;
        if(hi > 1e4) { atomicOr(status, kWallLaw); return Solution{0, 0, 0, 0, 0, 0, 0}; }
    }
    double u = hi;
    int it = 0;
    for(; it < 200; ++it) {
        evaluate(u, y, dy);
        const double h = u * y - reynolds, dh = y + u * dy;
        if(h == 0) break;
        if(h < 0) lo = u; else hi = u;
        double next = u - h / dh;
        if(dh > 0 && fabs(next - u) <= 1e-13 * u) { u = next; break; }
        if(!(next > lo && next < hi) || !(dh > 0)) next = 0.5 * (lo + hi);
        u = next;
        if(hi - lo <= 1e-15 * hi) break;
    }
    if(it == 200) atomicOr(status, kWallLaw);
    evaluate(u, y, dy);
    const double over = y / u;
    return Solution{u1 / u, u, y, g / (u * u), theta / u, muW * u1 * over / y1, theta * tw * kW * over / y1};
}
}  // namespace law
// Flow::wallSolve: the law at wall face n for the cell state (w, t1, mass fractions y, molecular viscosity mu1); writes
// the face's traction (tz, tr), q_w, mu_t and omega into out[0..4].
template <int NS> __device__ void wallSolve(const Fields& F, int n, const Prim& w, double t1, const double* y, double mu1, double* out, int* status) {
    const bool plate = F.wfPlate[n] != 0;
    const double fnz = F.wfNz[n], fnr = F.wfNr[n], distance = F.wfDist[n];
    const double fixed = plate ? TC.plateTemperature : TC.wallTemperature;
    const double normal = w.uz * fnz + w.ur * fnr, uz = w.uz - normal * fnz, ur = w.ur - normal * fnr, u1 = hypot(uz, ur);
    double muW = 0, kW = 0, cpW = 0, rhoW = 0, cp = 0;
    auto layer = [&](double tw) {
        double d[NS];
        mixtureTransport<NS>(tw, w.p, y, d, muW, kW);
        const Props atWall = properties<NS>(tw, y, true);
        cpW = atWall.cv + atWall.r; rhoW = w.p / (atWall.r * tw);
        if(fabs(t1 - tw) > 1e-3 * tw) cp = (enthalpy<NS>(t1, y) - enthalpy<NS>(tw, y)) / (t1 - tw);
        else { const Props m = properties<NS>(0.5 * (t1 + tw), y, true); cp = m.cv + m.r; }
    };
    double tw = fixed;
    if(!(fixed > 0)) {
        tw = t1;
        for(int k = 0;; ++k) {
            layer(tw);
            const double next = t1 + cbrt(cpW * muW / kW) * u1 * u1 / (2 * cp);
            const bool done = fabs(next - tw) <= 1e-13 * next;
            tw = next;
            if(done) break;
            if(k == 50) { atomicOr(status, kWallLaw); break; }
        }
    }
    if(t1 > 11 * tw) atomicOr(status, kWallLaw);
    layer(tw);
    const double kappa = C.wallKappa, b = C.wallB;
    const law::Solution s = law::solveIsothermal(u1, distance, t1, tw, rhoW, muW, kW, cp, cbrt(cpW * muW / kW), kappa, b, status);
    double tz = 0, tr = 0;
    if(u1 > 0) { const double scale = s.shear / u1; tz = -scale * uz; tr = -scale * ur; }
    const double ratio = mu1 / muW;
    const double eddy = law::eddyRatio(s.uPlus, s.gamma, s.beta, ratio, kappa, b);
    const double inner = 6 * muW / (beta1 * rhoW * sq(distance)), outer = s.uTau / (sqrt(betaStar) * kappa * distance);
    out[0] = tz; out[1] = tr; out[2] = s.heat; out[3] = muW * dmax(eddy, 0.0); out[4] = hypot(inner, outer);
}
// transportFluxes' law at each wall face, from the stage's refreshed cell state.
template <int NS, int NT> __global__ void wallLawKernel(Fields F) {
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    if(n >= F.nWall) return;
    const int N = F.N, q = F.wfCell[n];
    const Prim w{F.prim[q], F.prim[N + q], F.prim[2 * N + q], F.prim[3 * N + q]};
    double y[NS], out[5];
    for(int k = 0; k < NS; ++k) y[k] = F.frac[k * N + q];
    wallSolve<NS>(F, n, w, F.T[q], y, F.visc[q], out, F.status);
    for(int c = 0; c < 5; ++c) F.ws[c * F.nWall + n] = out[c];
}
// transportFluxes' lawFlux: the traction and q_w of wall face n along its normal (out of the gas at the side wall,
// into it along +z at the plate).
__device__ __forceinline__ Cons lawFlux(const Fields& F, int n) {
    const int W = F.nWall;
    const double sign = F.wfPlate[n] ? -1 : 1;
    return Cons{{0, -sign * F.ws[n], -sign * F.ws[W + n], sign * F.ws[2 * W + n]}};
}
// Flow::prescribeCell for every wall-function cell of a state: its k and omega from the law at its own state (total
// energy fixed), with the admissibility checks.
template <int NS, int NT> __global__ void prescribeKernel(const double* __restrict__ U, const double* __restrict__ P, double* __restrict__ K, Fields F) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N || !prescribed(F, q)) return;
    double u[4] = {U[q], U[N + q], U[2 * N + q], U[3 * N + q]}, y[NS], p[NS];
    for(int k = 0; k < NS; ++k) { p[k] = P[k * N + q]; y[k] = p[k]; }
    normalise<NS>(y, F.status);
    const double k = K[q] / u[0];
    if(!admissibleBulk(u, energyFloor<NS>(y) + k)) { atomicOr(F.status, kInadmissible); return; }
    const double t = temperature<NS>((u[3] - (sq(u[1]) + sq(u[2])) / (2 * u[0])) / u[0] - k, y, F.T[q], F.status);
    const Prim w{u[0], u[1] / u[0], u[2] / u[0], u[0] * gasConstant<NS>(y) * t};
    double d[NS], mu1, lambda;
    mixtureTransport<NS>(t, w.p, y, d, mu1, lambda);
    double out[5];
    wallSolve<NS>(F, F.cellWallFace[q], w, t, y, mu1, out, F.status);
    const double rhoK = out[4] * out[3];  // rho k = omega mu_t
    const double turbulence[2] = {rhoK, u[0] * out[4]};
    K[q] = turbulence[0]; K[N + q] = turbulence[1];
    if(!admissible<NS, NT>(u, p, turbulence)) atomicOr(F.status, kInadmissible);
}
struct WallRef { double dz, dr, nz, nr; bool plate; };
// transportFluxes' faceFlux (no corrections, no consistent flux, no budget probe): the viscous flux per unit area
// through a face with unit normal (nz, nr) from cell a to cell b, or out of cell a through a wall; species to jn,
// k and omega to tn.
template <int NS, int NT> __device__ Cons viscousFlux(const Fields& F, int a, int b, const WallRef* wall, double nz, double nr, double rf, bool axis,
                                                     double len, double* jn, double* tn) {
    const int N = F.N;
    const bool boundary = wall != nullptr;
    double dz = boundary ? wall->dz : F.cellZ[b] - F.cellZ[a], dr = boundary ? wall->dr : F.cellR[b] - F.cellR[a];
    double ez = dz / len, er = dr / len;  // len: std::hypot(dz, dr), from the host (gpu/device_flow.cpp)
    auto value = [&](int q, int f) { return fieldValue<NS, NT>(F, q, f); };
    auto other = [&](int f) { return boundary ? wallValue<NS, NT>(F, a, f, wall->nz, wall->nr, wall->plate) : value(b, f); };
    auto gradient = [&](int f, double& gz, double& gr) {
        gz = F.gz[f * N + a]; gr = F.gr[f * N + a];
        if(!boundary) { gz = 0.5 * (gz + F.gz[f * N + b]); gr = 0.5 * (gr + F.gr[f * N + b]); }
        double along = (other(f) - value(a, f)) / len;
        if(axis && f != 1) along = 2 * rf * (value(b, f) - value(a, f)) / (F.second[b] - F.second[a]) * er;
        double c = along - (gz * ez + gr * er);
        gz += c * ez; gr += c * er;
    };
    auto mean = [&](double x, double y) { return boundary ? x : 0.5 * (x + y); };
    auto rhoK = [&](int q) { return F.prim[q] * F.frac[NS * N + q]; };
    double uzz, uzr, urz, urr, tz, tr;
    gradient(0, uzz, uzr); gradient(1, urz, urr); gradient(2, tz, tr);
    double uz = boundary ? other(0) : 0.5 * (value(a, 0) + value(b, 0)), ur = boundary ? other(1) : 0.5 * (value(a, 1) + value(b, 1));
    double urOverR = boundary ? ur / rf : 0.5 * (value(a, 1) / F.cellR[a] + value(b, 1) / F.cellR[b]);
    double mu = mean(F.visc[a], boundary ? 0 : F.visc[b]), lambda = mean(F.cond[a], boundary ? 0 : F.cond[b]);
    double div = uzz + urr + urOverR;
    double tzz = mu * (2 * uzz - 2.0 / 3 * div), trr = mu * (2 * urr - 2.0 / 3 * div), tzr = mu * (uzr + urz);
    double normalGradientT = tz * nz + tr * nr, muT = 0;
    for(int t = 0; t < NT; ++t) tn[t] = 0;
    if(NT) {
        // A no-slip wall face takes the wall's mu_t = 0 and k = 0.
        const bool noSlip = boundary && !TC.wallSlip;
        muT = noSlip ? 0 : mean(F.eddy[a], boundary ? 0 : F.eddy[b]);
        double rk = noSlip ? 0 : mean(rhoK(a), boundary ? 0 : rhoK(b));
        tzz += muT * (2 * uzz - 2.0 / 3 * div) - 2.0 / 3 * rk; trr += muT * (2 * urr - 2.0 / 3 * div) - 2.0 / 3 * rk; tzr += muT * (uzr + urz);
        double eddyLambda = noSlip ? 0 : mean(F.eddyCond[a], boundary ? 0 : F.eddyCond[b]);
        lambda += eddyLambda;
        if(!(boundary && TC.wallSlip)) for(int t = 0; t < NT; ++t) {
            double gz, gr; gradient(3 + NS + t, gz, gr);
            double diffusivity = mu + (noSlip ? 0 : mean(F.eddyDiff[t * N + a], boundary ? 0 : F.eddyDiff[t * N + b]));
            tn[t] = -diffusivity * (gz * nz + gr * nr);
        }
    }
    double fz = tzz * nz + tzr * nr, fr = tzr * nz + trr * nr, heat = -lambda * normalGradientT;
    for(int k = 0; k < NS; ++k) jn[k] = 0.0;
    if(boundary) {
        if(TC.wallSlip) { double normal = fz * nz + fr * nr; fz = normal * nz; fr = normal * nr; }
        if(!((wall->plate ? TC.plateTemperature : TC.wallTemperature) > 0)) heat = 0;
    } else {
        if(NT) heat += tn[0];  // k is part of E
        if(NS > 1) {
            double yFace[NS], h[NS];
            double rho = 0.5 * (F.prim[a] + F.prim[b]), moles = 0, sum = 0;
            for(int k = 0; k < NS; ++k) { yFace[k] = 0.5 * (F.frac[k * N + a] + F.frac[k * N + b]); moles += yFace[k] / TC.molarMass[k]; }
            for(int k = 0; k < NS; ++k) {
                double gz, gr; gradient(3 + k, gz, gr);
                jn[k] = -rho * TC.molarMass[k] * moles * 0.5 * (F.diff[k * N + a] + F.diff[k * N + b]) * (gz * nz + gr * nr);
                if(NT) jn[k] -= TC.molarMass[k] * moles * muT / C.schmidt * (gz * nz + gr * nr);
                sum += jn[k];
            }
            const double tf = 0.5 * (F.T[a] + F.T[b]);
            for(int k = 0; k < NS; ++k) h[k] = C.species[k].specificR * speciesHR(C.species[k], tf, true);  // Medium::speciesEnthalpies
            for(int k = 0; k < NS; ++k) { jn[k] -= yFace[k] * sum; heat += h[k] * jn[k]; }
        }
    }
    return Cons{{0, -fz, -fr, -(fz * uz + fr * ur) + heat}};
}
// transportFluxes' axial faces i = 0..nz: interior, the plate (a wall), a supply ring (none), the outlet (zero normal gradient).
template <int NS, int NT> __global__ void viscousAxialKernel(Fields F) {
    constexpr int NV = NS + NT;
    const int f = blockIdx.x * blockDim.x + threadIdx.x;
    if(f >= F.NA) return;
    const int N = F.N, nz = C.nz, nr = C.nr, i = f / nr, j = f % nr;
    double jn[NV];
    for(int k = 0; k < NV; ++k) jn[k] = 0.0;
    const double rf = F.ringMiddle[f];
    Cons flux{{0, 0, 0, 0}};
    if(i > 0 && i < nz) flux = viscousFlux<NS, NT>(F, (i - 1) * nr + j, i * nr + j, nullptr, 1, 0, rf, false, F.alen[f], jn, jn + NS);
    else {
        const int q = (i == 0 ? 0 : nz - 1) * nr + j, e = (i == 0 ? 0 : 1) * N + q, kind = F.nbKind[e];
        if(kind == kWall && F.wallFunctions) flux = lawFlux(F, F.plateWallFace[j]);
        else if(kind == kWall) {
            const WallRef w{F.nbDz[e], F.nbDr[e], F.nbNz[e], F.nbNr[e], F.nbPlate[e] != 0};
            flux = viscousFlux<NS, NT>(F, q, 0, &w, 1, 0, rf, false, F.alen[f], jn, jn + NS);
        } else if(kind != kSupply) {
            double mu = F.visc[q];
            const double ur = F.prim[2 * N + q];
            if(NT) mu += F.eddy[q];
            double tzz = -2.0 / 3 * mu * (F.gr[1 * N + q] + ur / F.cellR[q]), tzr = mu * F.gr[q];
            if(NT) tzz -= 2.0 / 3 * (F.prim[q] * F.frac[NS * N + q]);
            flux = Cons{{0, -tzz, -tzr, -(tzz * F.prim[N + q] + tzr * ur)}};
        }
    }
    for(int k = 0; k < 4; ++k) F.avis[k * F.NA + f] = flux.v[k];
    for(int k = 0; k < NV; ++k) F.avisT[k * F.NA + f] = jn[k];
}
// transportFluxes' radial faces j = 1..nr of every column: interior, the first off the axis, the side wall.
template <int NS, int NT> __global__ void viscousRadialKernel(Fields F) {
    constexpr int NV = NS + NT;
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N, nr = C.nr;
    if(n >= C.nz * nr) return;
    const int i = n / nr, j = n % nr + 1, f = i * (nr + 1) + j;
    const double area = F.rarea[f];  // std::hypot of the area vector, from the host
    const double nzv = F.raz[f] / area, nrv = F.rar[f] / area, rf = F.radialMiddle[f];
    const int a = i * nr + (j - 1);
    double jn[NV];
    Cons flux;
    if(j < nr) flux = viscousFlux<NS, NT>(F, a, i * nr + j, nullptr, nzv, nrv, rf, j == 1, F.rlen[f], jn, jn + NS);
    else if(F.wallFunctions) { for(int k = 0; k < NV; ++k) jn[k] = 0.0; flux = lawFlux(F, i); }
    else {
        const int e = 3 * N + a;
        const WallRef w{F.nbDz[e], F.nbDr[e], F.nbNz[e], F.nbNr[e], F.nbPlate[e] != 0};
        flux = viscousFlux<NS, NT>(F, a, 0, &w, nzv, nrv, rf, false, F.rlen[f], jn, jn + NS);
    }
    for(int k = 0; k < 4; ++k) F.rvis[k * F.NR + f] = flux.v[k];
    for(int k = 0; k < NV; ++k) F.rvisT[k * F.NR + f] = jn[k];
}

// Flow::stableDt: the smallest cfl V / rate over the cells (with transport, the diffusive rate 2 nu sum(A^2) / V
// added, with SST its eddy parts), by atomicMin on the bits of the positive doubles (whose order the unsigned bit
// patterns share).
template <int NS, int NT> __global__ void stableDtKernel(Fields F) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    const int nr = C.nr, i = q / nr, j = q % nr;
    const double uz = F.prim[N + q], ur = F.prim[2 * N + q];
    double a = F.a[q], volume = F.volume[q];
    double sumArea2 = sq(F.axialArea[i * nr + j]) + sq(F.axialArea[(i + 1) * nr + j]);
    double rate = (F.axialArea[i * nr + j] + F.axialArea[(i + 1) * nr + j]) * (fabs(uz) + a);
    for(int f = j; f <= j + 1; ++f) {
        const int k = i * (nr + 1) + f;
        rate += fabs(uz * F.raz[k] + ur * F.rar[k]) + a * F.rarea[k];
        sumArea2 += sq(F.raz[k]) + sq(F.rar[k]);
    }
    if(F.transport) {
        double y[NS];
        for(int k = 0; k < NS; ++k) y[k] = F.frac[k * N + q];
        const double rho = F.prim[q];
        double nu = dmax(4.0 / 3 * F.visc[q], F.cond[q] / cvOf<NS>(F.T[q], y)) / rho;
        for(int k = 0; k < NS; ++k) nu = dmax(nu, F.diff[k * N + q]);
        if(NT) {
            nu = dmax(dmax(nu, 4.0 / 3 * (F.visc[q] + F.eddy[q]) / rho), (F.cond[q] + F.eddyCond[q]) / (cvOf<NS>(F.T[q], y) * rho));
            for(int k = 0; k < NS; ++k) nu = dmax(nu, F.diff[k * N + q] + F.eddy[q] / (rho * C.schmidt));
        }
        rate += 2 * nu * sumArea2 / volume;
    }
    const double cell = C.cfl * volume / rate;
    if(cell < __longlong_as_double(0x7ff0000000000000ULL) && cell > 0)
        atomicMin(F.dtbits, static_cast<unsigned long long>(__double_as_longlong(cell)));
}

// Flow::axialSlopes and Flow::radialProfiles for one cell (the transported fractions NW of them).
template <int NS, int NT> __global__ void slopesKernel(Fields F) {
    constexpr int NW = NS + NT;
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    const int nz = C.nz, nr = C.nr, i = q / nr, j = q % nr;
    const bool second = C.secondOrder != 0;
    auto P = [&](int c, int k) { return F.prim[k * N + c]; };
    auto Y = [&](int c, int k) { return F.frac[k * N + c]; };
    auto index = [&](int a, int b) { return a * nr + b; };
    // Axial slopes.
    if(!second) {
        for(int k = 0; k < 4; ++k) F.slopes[k * N + q] = 0;
        for(int k = 0; k < NW; ++k) F.fslopes[k * N + q] = 0;
    } else if(i == 0 || i == nz - 1) {
        const int n1 = i == 0 ? index(1, j) : index(nz - 2, j), n2 = i == 0 ? index(2, j) : index(nz - 3, j);
        const double sign = i == 0 ? -1 : 1;
        for(int k = 0; k < 4; ++k) {
            double c = P(q, k), a = P(n1, k), b = P(n2, k);
            double s = sign * minmod(c - a, a - b);
            if(k == 0 || k == 3) s = dclamp(s, -c, c);
            F.slopes[k * N + q] = s;
        }
#pragma unroll
        for(int k = 0; k < NW; ++k) {
            double yc = Y(q, k);
            F.fslopes[k * N + q] = dclamp(sign * minmod(yc - Y(n1, k), Y(n1, k) - Y(n2, k)), -yc, yc);
        }
    } else {
        const int ql = index(i - 1, j), qr = index(i + 1, j);
        for(int k = 0; k < 4; ++k) F.slopes[k * N + q] = minmod(P(q, k) - P(ql, k), P(qr, k) - P(q, k));
#pragma unroll
        for(int k = 0; k < NW; ++k) F.fslopes[k * N + q] = minmod(Y(q, k) - Y(ql, k), Y(qr, k) - Y(q, k));
    }
    // Radial profiles: the bulk.
    const double cellR = F.cellR[q], volume = F.volume[q], measure = F.pmeasure[q], moment0 = F.second[q];
    const double low = F.rradius[i * (nr + 1) + j] - cellR, high = F.rradius[i * (nr + 1) + j + 1] - cellR;
    auto centroidSlope = [&](int a, int b, int k) {
        return (P(index(i, b), k) - P(index(i, a), k)) / (F.cellR[index(i, b)] - F.cellR[index(i, a)]);
    };
    double c[4] = {P(q, 0), P(q, 1), P(q, 2), P(q, 3)};
    double slope[4] = {0, 0, 0, 0};
    if(second && j == 0) {
        double curvature[4] = {0, 0, 0, 0};
        auto moment = [&](int b) { return F.second[index(i, b)]; };
        if(nr >= 3) {
            const int q1 = index(i, 1), q2 = index(i, 2);
            for(int k = 0; k < 4; ++k) {
                if(k == 2) continue;
                curvature[k] = minmod((P(q1, k) - c[k]) / (moment(1) - moment(0)), (P(q2, k) - P(q1, k)) / (moment(2) - moment(1)));
            }
        }
        if(nr >= 2) slope[2] = minmod(c[2] / cellR, centroidSlope(0, 1, 2));
        double top[4] = {c[0], c[1], c[2], c[3]};
        double face = F.rsecond[i * (nr + 1) + 1] - moment0;
        top[0] += curvature[0] * face; top[1] += curvature[1] * face; top[2] += slope[2] * high; top[3] += curvature[3] * face;
        for(int k = 0; k < 4; ++k) { F.rlow[k * N + q] = c[k]; F.rhigh[k * N + q] = top[k]; }
        F.psource[q] = c[3] * measure + curvature[3] * (cellR * volume - moment0 * measure);
    } else {
        if(second && j < nr - 1)
            for(int k = 0; k < 4; ++k) slope[k] = minmod(centroidSlope(j - 1, j, k), centroidSlope(j, j + 1, k));
        if(second && j == nr - 1 && nr >= 3) {
            double reach = dmax(-low, high);
            for(int k = 0; k < 4; ++k) slope[k] = minmod(centroidSlope(j - 1, j, k), centroidSlope(j - 2, j - 1, k));
            for(int k = 0; k < 4; k += 3) slope[k] = dclamp(slope[k], -0.5 * c[k] / reach, 0.5 * c[k] / reach);
        }
        for(int k = 0; k < 4; ++k) { F.rlow[k * N + q] = c[k] + slope[k] * low; F.rhigh[k * N + q] = c[k] + slope[k] * high; }
        F.psource[q] = c[3] * measure + slope[3] * (volume - cellR * measure);
    }
    // Radial profiles: the transported fractions.
    auto ycs = [&](int a, int b, int k) { return (Y(index(i, b), k) - Y(index(i, a), k)) / (F.cellR[index(i, b)] - F.cellR[index(i, a)]); };
#pragma unroll
    for(int k = 0; k < NW; ++k) {
        double cy = Y(q, k), lowValue = cy, highValue = cy;
        if(second && j == 0) {
            if(nr >= 3) {
                auto moment = [&](int b) { return F.second[index(i, b)]; };
                double curvature = minmod((Y(index(i, 1), k) - cy) / (moment(1) - moment(0)), (Y(index(i, 2), k) - Y(index(i, 1), k)) / (moment(2) - moment(1)));
                const double reach = dmax(F.rsecond[i * (nr + 1) + 1] - moment0, moment0);
                curvature = dclamp(curvature, -0.5 * cy / reach, 0.5 * cy / reach);
                highValue += curvature * (F.rsecond[i * (nr + 1) + 1] - moment0);
            }
        } else if(second) {
            double s = 0;
            if(j < nr - 1) s = minmod(ycs(j - 1, j, k), ycs(j, j + 1, k));
            else if(nr >= 3) {
                double reach = dmax(-low, high);
                s = dclamp(minmod(ycs(j - 1, j, k), ycs(j - 2, j - 1, k)), -0.5 * cy / reach, 0.5 * cy / reach);
            }
            lowValue += s * low; highValue += s * high;
        }
        F.flo[k * N + q] = lowValue; F.fhi[k * N + q] = highValue;
    }
}

// Flow::radialFace for faces j = 1..nr of every column.
template <int NS, int NT> __global__ void radialFaceKernel(Fields F) {
    constexpr int NW = NS + NT;
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    const int nr = C.nr, N = F.N;
    if(n >= C.nz * nr) return;
    const int i = n / nr, j = n % nr + 1;
    const int f = i * (nr + 1) + j;
    const int il = i * nr + (j - 1), ir = i * nr + (j < nr - 1 ? j : nr - 1);
    const double area = F.rarea[f];
    const double nzv = F.raz[f] / area, nrv = F.rar[f] / area;
    Prim l{F.rhigh[il], F.rhigh[N + il], F.rhigh[2 * N + il], F.rhigh[3 * N + il]};
    double yl[NW], yr[NW];
#pragma unroll
    for(int k = 0; k < NW; ++k) yl[k] = F.fhi[k * N + il];
    Prim r;
    if(j == nr) {
        r = reflect(l, nzv, nrv);
#pragma unroll
        for(int k = 0; k < NW; ++k) yr[k] = yl[k];
    } else {
        r = Prim{F.rlow[ir], F.rlow[N + ir], F.rlow[2 * N + ir], F.rlow[3 * N + ir]};
#pragma unroll
        for(int k = 0; k < NW; ++k) yr[k] = F.flo[k * N + ir];
    }
    Therm tl = faceThermal<NS, NT>(l, yl, F.status), tr = faceThermal<NS, NT>(r, yr, F.status);
    Cons flux = hllc(l, tl, r, tr, nzv, nrv);
    if(j == nr) { flux.v[0] = 0; flux.v[3] = 0; }
    for(int k = 0; k < 4; ++k) F.rflux[k * F.NR + f] = flux.v[k];
    const double* y = flux.v[0] >= 0 ? yl : yr;
#pragma unroll
    for(int k = 0; k < NW; ++k) F.rtrans[k * F.NR + f] = area * flux.v[0] * y[k];
}

// Flow::axialFace's reconstruction of cell q toward a face (direction +1 or -1).
template <int NW> __device__ __forceinline__ Prim reconstructed(const Fields& F, int q, double direction, double* y) {
    const int N = F.N;
    double w[4];
    for(int k = 0; k < 4; ++k) w[k] = F.prim[k * N + q] + direction * 0.5 * F.slopes[k * N + q];
#pragma unroll
    for(int k = 0; k < NW; ++k) y[k] = F.frac[k * N + q] + direction * 0.5 * F.fslopes[k * N + q];
    return Prim{w[0], w[1], w[2], w[3]};
}
__device__ __forceinline__ double opening(int s, double time) {
    if(time < C.supplyOpens[s]) return 0;
    return C.supplyRamp[s] > 0 ? dmin(1.0, (time - C.supplyOpens[s]) / C.supplyRamp[s]) : 1.0;
}
// Flow::outlet for a Chamber.
template <int NS> __device__ Prim outlet(const Prim& w, const double* y, const Prim& cell, bool& ambientInflow, int* status) {
    ambientInflow = false;
    double t = w.p / (w.rho * gasConstant<NS>(y)), a = soundSpeed<NS>(t, y), g = a * a * w.rho / w.p;
    auto ambient = [&](double u) {
        ambientInflow = true; double p = C.backPressure;
        return Prim{p / (gasConstant<NS>(C.ambient) * C.ambientTemperature), u, 0, p};
    };
    if(w.uz >= a) return w;
    if(C.outletRelaxation > 0) {
        double mach = w.uz / a, beta = dmin(1.0, 0.25 * C.outletRelaxation * (1 - mach * mach) * C.dz / C.span);
        double impedance = w.rho * a, outgoing = w.p + impedance * w.uz, incoming = cell.p - impedance * cell.uz;
        incoming += beta * (2 * C.backPressure - outgoing - incoming);
        double p = 0.5 * (outgoing + incoming), u = 0.5 * (outgoing - incoming) / impedance;
        if(!(p > 0)) atomicOr(status, kOutletPressure);
        if(u < -1e-10 * a) {
            ambientInflow = true;
            return Prim{p / (gasConstant<NS>(C.ambient) * C.ambientTemperature), dmax(u, -a), 0, p};
        }
        return Prim{w.rho * pow(p / w.p, 1 / g), u, w.ur, p};
    }
    if(w.uz < -1e-10 * a) return ambient(dmax(w.uz, -a));
    double p = C.backPressure, rho = w.rho * pow(p / w.p, 1 / g);
    double u = w.uz + 2 * (a - sqrt(g * p / rho)) / (g - 1);
    if(u < -1e-10 * a) return ambient(dmax(u, -a));
    return Prim{rho, u, w.ur, p};
}
// Flow::supplyFace: the face's bulk flux per unit area, and with turbulence the rho k and rho omega fluxes.
template <int NS, int NT> __device__ Cons supplyFace(int s, double g, const Prim& in, const double* yIn, double* turbulenceFlux, int* status) {
    const double* y = C.supplyY[s];
    const double t0 = C.supplyT0[s];
    const double gasR = gasConstant<NS>(y), h0 = enthalpy<NS>(t0, y);
    const double tIn = in.p / (in.rho * gasConstant<NS>(yIn)), aIn = soundSpeed<NS>(tIn, yIn), gIn = aIn * aIn * in.rho / in.p;
    const double i2 = NT ? sq(C.supplyIntensity[s]) : 0.0, c = 0.5 * (1 + 5 * i2);
    for(int t = 0; t < NT; ++t) turbulenceFlux[t] = 0;
    auto characteristic = [&](double u) {
        double base = 1 + (gIn - 1) / (2 * aIn) * (u - in.uz);
        if(!(base > 0)) atomicOr(status, kSupplyRecedes);
        return in.p * pow(base, 2 * gIn / (gIn - 1));
    };
    if(!(g > 0)) { double p = characteristic(0); return Cons{{0, p, 0, 0}}; }
    auto staticTemperature = [&](double p) {
        double t = t0;
        for(int n = 0; n < 60; ++n) {
            double u = g * gasR * t / p, f = enthalpy<NS>(t, y) + c * u * u - h0;
            double step = f / (cvOf<NS>(t, y) + gasR + 2 * c * u * u / t);
            t = dmax(0.5 * t, t - step);
            if(fabs(step) < 1e-13 * t) break;
        }
        return t;
    };
    double tSonic = t0;
    for(int n = 0; n < 60; ++n) {
        double cv = cvOf<NS>(tSonic, y), gamma = (cv + gasR) / cv;
        double f = enthalpy<NS>(tSonic, y) + c * gamma * gasR * tSonic - h0;
        double step = f / (cv + gasR + c * gamma * gasR);
        tSonic = dmax(0.5 * tSonic, tSonic - step);
        if(fabs(step) < 1e-13 * tSonic) break;
    }
    const double aSonic = soundSpeed<NS>(tSonic, y), pSonic = g * gasR * tSonic / aSonic;
    auto residual = [&](double p) { double t = staticTemperature(p); return p - characteristic(g * gasR * t / p); };
    double p = pSonic, t = tSonic, u = aSonic;
    const bool choked = !(residual(pSonic) < 0);
    if(!choked) {
        double lo = pSonic, hi = 2 * dmax(pSonic, in.p);
        for(int n = 0; residual(hi) < 0; ++n) {
            if(n == 60) { atomicOr(status, kSupplyBracket); break; }
            lo = hi; hi *= 2;
        }
        for(int n = 0; n < 200 && hi - lo > 1e-14 * hi; ++n) {
            double mid = 0.5 * (lo + hi);
            if(residual(mid) < 0) lo = mid; else hi = mid;
        }
        p = 0.5 * (lo + hi); t = staticTemperature(p); u = g * gasR * t / p;
    }
    if(NT) {
        const double k = 1.5 * i2 * u * u;
        double d[NS], mu, lambda;
        mixtureTransport<NS>(t, p, y, d, mu, lambda);
        const double omega = p / (gasR * t) * k / (C.supplyViscosityRatio[s] * mu);
        turbulenceFlux[0] = g * k; turbulenceFlux[1] = g * omega;
    }
    return Cons{{g, g * u * (1 + i2) + p, 0, g * h0}};
}
// Flow::axialFace at the injector face (i = 0) of a Chamber: a supply ring or the plate.
template <int NS, int NT> __global__ void injectorFaceKernel(Fields F, double time) {
    constexpr int NW = NS + NT;
    const int j = blockIdx.x * blockDim.x + threadIdx.x;
    if(j >= C.nr) return;
    double yr[NW];
    Prim r = reconstructed<NW>(F, j, -1, yr);  // cell (0, j) is index j
    Cons stored;
    const int s = F.faceSupply[j];
    if(s >= 0) {
        double g = C.supplyMassFlow[s] * opening(s, time) / C.supplyArea[s];
        double turbulenceFlux[2] = {0, 0};
        stored = supplyFace<NS, NT>(s, g, r, yr, turbulenceFlux, F.status);
        for(int t = 0; t < NT; ++t) F.atrans[(NS + t) * F.NA + j] = turbulenceFlux[t];
    } else {
        Therm t = faceThermal<NS, NT>(r, yr, F.status);
        stored = hllc(reflect(r, 1, 0), t, r, t, 1, 0);
        stored.v[0] = 0; stored.v[3] = 0;
    }
    for(int k = 0; k < 4; ++k) F.aflux[k * F.NA + j] = stored.v[k];
}
// Flow::axialFace for i = 1..nz (interior faces and the outlet).
template <int NS, int NT> __global__ void axialFaceKernel(Fields F) {
    constexpr int NW = NS + NT;
    const int f = C.nr + blockIdx.x * blockDim.x + threadIdx.x;
    if(f >= F.NA) return;
    const int nz = C.nz, nr = C.nr, i = f / nr, j = f % nr;
    const int il = (i - 1) * nr + j, ir = (i < nz - 1 ? i : nz - 1) * nr + j;
    double yl[NW], yr[NW];
    Prim l = reconstructed<NW>(F, il, 1, yl), r = reconstructed<NW>(F, ir, -1, yr);
    const double area = F.axialArea[f];
    Therm tl = faceThermal<NS, NT>(l, yl, F.status);
    if(i == nz) {
        bool ambientInflow = false;
        const int N = F.N;
        Prim cell{F.prim[il], F.prim[N + il], F.prim[2 * N + il], F.prim[3 * N + il]};
        r = outlet<NS>(l, yl, cell, ambientInflow, F.status);
#pragma unroll
        for(int k = 0; k < NW; ++k) yr[k] = ambientInflow ? C.ambient[k] : yl[k];
    }
    Therm tr = faceThermal<NS, NT>(r, yr, F.status);
    Cons stored = hllc(l, tl, r, tr, 1, 0);
    for(int k = 0; k < 4; ++k) F.aflux[k * F.NA + f] = stored.v[k];
    const double* y = stored.v[0] >= 0 ? yl : yr;
#pragma unroll
    for(int k = 0; k < NW; ++k) F.atrans[k * F.NA + f] = area * stored.v[0] * y[k];
}
// Flow::gather, transportFluxes' cell sums, rhs's finish and the stage update of firstStage (second false) or
// secondStage (true), with the clip of negative rho k and the admissibility check of the updated cell.
template <int NS, int NT> __global__ void updateKernel(Fields F, const double* __restrict__ U0, const double* __restrict__ P0, const double* __restrict__ K0,
                                                       const double* __restrict__ U1, const double* __restrict__ P1, const double* __restrict__ K1,
                                                       double* __restrict__ Uout, double* __restrict__ Pout, double* __restrict__ Kout, double dt, bool second,
                                                       double igniterPower) {
    constexpr int NW = NS + NT;
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    const int nr = C.nr, j = q % nr, i = q / nr;
    const int a0 = q, a1 = q + nr, r0 = i * (nr + 1) + j, r1 = r0 + 1;
    const bool injector = i == 0;
    const int supply = injector ? F.faceSupply[j] : -1;
    double u[4] = {0, 0, 0, 0};
    if(igniterPower > 0 && F.igniterCell[q]) u[3] += igniterPower * F.igniterCellVolume[q] / C.igniterVolume;  // Flow::gather
    for(int k = 0; k < 4; ++k) u[k] += F.axialArea[a0] * F.aflux[k * F.NA + a0];
    for(int k = 0; k < 4; ++k) u[k] -= F.axialArea[a1] * F.aflux[k * F.NA + a1];
    if(j > 0) for(int k = 0; k < 4; ++k) u[k] += F.rarea[r0] * F.rflux[k * F.NR + r0];
    for(int k = 0; k < 4; ++k) u[k] -= F.rarea[r1] * F.rflux[k * F.NR + r1];
    double sp[NW];  // the species' derivatives, then rho k's and rho omega's
#pragma unroll
    for(int k = 0; k < NW; ++k) {
        double s = 0;
        if(supply >= 0) {
            const double area = F.axialArea[a0], g = F.aflux[a0];
            if(k < NS) s += area * g * C.supplyY[supply][k];
            else s += area * F.atrans[k * F.NA + a0];
        } else if(!injector) s += F.atrans[k * F.NA + a0];
        s -= F.atrans[k * F.NA + a1];
        if(j > 0) s += F.rtrans[k * F.NR + r0];
        s -= F.rtrans[k * F.NR + r1];
        sp[k] = s;
    }
    if(F.transport) {
        // transportFluxes' cell sums: the + side of an interior face gains area times the flux, the - side loses it;
        // an end face enters with sign +1 at i = 0 and -1 at i = nz (none at a supply ring, k and omega at a wall);
        // the side wall passes no species; then the hoop stress.
        auto endFace = [&](int face, int f) {
            const int kind = F.nbKind[(face == 0 ? 0 : 1) * N + q];
            if(kind == kSupply) return;
            const double sign = face == 0 ? 1 : -1, area = F.axialArea[f];
            for(int k = 1; k < 4; ++k) u[k] += sign * area * F.avis[k * F.NA + f];
            if(kind == kWall) for(int t = 0; t < NT; ++t) sp[NS + t] += sign * area * F.avisT[(NS + t) * F.NA + f];
        };
        if(i > 0) {
            for(int k = 1; k < 4; ++k) u[k] += F.axialArea[a0] * F.avis[k * F.NA + a0];
            for(int k = 0; k < NW; ++k) sp[k] += F.axialArea[a0] * F.avisT[k * F.NA + a0];
        } else endFace(0, a0);
        if(i < C.nz - 1) {
            for(int k = 1; k < 4; ++k) u[k] -= F.axialArea[a1] * F.avis[k * F.NA + a1];
            for(int k = 0; k < NW; ++k) sp[k] -= F.axialArea[a1] * F.avisT[k * F.NA + a1];
        } else endFace(C.nz, a1);
        if(j > 0) {
            for(int k = 1; k < 4; ++k) u[k] += F.rarea[r0] * F.rvis[k * F.NR + r0];
            for(int k = 0; k < NW; ++k) sp[k] += F.rarea[r0] * F.rvisT[k * F.NR + r0];
        }
        if(j < nr - 1) {
            for(int k = 1; k < 4; ++k) u[k] -= F.rarea[r1] * F.rvis[k * F.NR + r1];
            for(int k = 0; k < NW; ++k) sp[k] -= F.rarea[r1] * F.rvisT[k * F.NR + r1];
        } else {
            for(int k = 1; k < 4; ++k) u[k] -= F.rarea[r1] * F.rvis[k * F.NR + r1];
            for(int t = 0; t < NT; ++t) sp[NS + t] -= F.rarea[r1] * F.rvisT[(NS + t) * F.NR + r1];
        }
        const double r = F.cellR[q], ur = F.prim[2 * N + q];
        double div = F.gz[q] + F.gr[1 * N + q] + ur / r;
        double hoop = F.visc[q] * (2 * ur / r - 2.0 / 3 * div);
        if(NT) hoop += F.eddy[q] * (2 * ur / r - 2.0 / 3 * div) - 2.0 / 3 * (F.prim[q] * F.frac[NS * N + q]);
        u[2] -= hoop * F.pmeasure[q];
    }
    u[2] += F.psource[q];
    const double volume = F.volume[q];
    for(int k = 0; k < 4; ++k) u[k] /= volume;
#pragma unroll
    for(int k = 0; k < NW; ++k) sp[k] /= volume;
    if(NT && prescribed(F, q)) for(int t = 0; t < NT; ++t) sp[NS + t] = 0.0;  // rhs's finish
    double out[4], partial[NS], turbulence[2] = {0, 0};
    if(!second) {
        for(int k = 0; k < 4; ++k) out[k] = U0[k * N + q] + dt * u[k];
#pragma unroll
        for(int k = 0; k < NS; ++k) partial[k] = P0[k * N + q] + dt * sp[k];
        for(int t = 0; t < NT; ++t) turbulence[t] = K0[t * N + q] + dt * sp[NS + t];
    } else {
        for(int k = 0; k < 4; ++k) out[k] = 0.5 * (U0[k * N + q] + U1[k * N + q] + dt * u[k]);
#pragma unroll
        for(int k = 0; k < NS; ++k) partial[k] = 0.5 * (P0[k * N + q] + P1[k * N + q] + dt * sp[k]);
        for(int t = 0; t < NT; ++t) turbulence[t] = 0.5 * (K0[t * N + q] + K1[t * N + q] + dt * sp[NS + t]);
    }
    if(NT && turbulence[0] < 0) turbulence[0] = 0;  // Flow::clipTurbulence
    for(int k = 0; k < 4; ++k) Uout[k * N + q] = out[k];
#pragma unroll
    for(int k = 0; k < NS; ++k) Pout[k * N + q] = partial[k];
    for(int t = 0; t < NT; ++t) Kout[t * N + q] = turbulence[t];
    if(!admissible<NS, NT>(out, partial, turbulence)) atomicOr(F.status, kInadmissible);
}

// ---- core/equilibrium_table.cpp EquilibriumTable::lookup (Table A), and ReactingFlow::reactTable's table path ----
struct DeviceTable {
    const double *elements, *f, *inertEnergy, *values;
    const int* inert;
    int nf, nInert, nT, nRho;
    double tMin, tMax, lnRhoMin, lnRhoMax;
};
enum : int { kTable = 0, kClamped = 1, kOutside = 2 };
// The interval [x_i, x_i+1] holding v (clamped to the axis) and the weight of x_i+1 (std::upper_bound's index).
__device__ int interval(const double* x, int n, double v, double& w) {
    v = dclamp(v, x[0], x[n - 1]);
    int lo = 0, hi = n;  // the first index with x > v
    while(lo < hi) { const int mid = (lo + hi) / 2; if(v < x[mid]) hi = mid; else lo = mid + 1; }
    int i = lo < 1 ? 1 : lo > n - 1 ? n - 1 : lo;
    i -= 1;
    w = (v - x[i]) / (x[i + 1] - x[i]);
    return i;
}
template <int NS> __device__ int tableLookup(const DeviceTable& T, const double* y, double e, double rho, double* out, double& t) {
    const int nv = NS + 1, stride = T.nRho;
    double zh = 0, zo = 0;
    for(int k = 0; k < NS; ++k) { zh += y[k] * T.elements[2 * k]; zo += y[k] * T.elements[2 * k + 1]; }
    const double reacting = zh + zo;
    double wf;
    const int i = interval(T.f, T.nf, reacting > 0 ? zh / reacting : 0.5, wf);
    double lr = log(rho * reacting);
    if(lr > T.lnRhoMax || !(rho > 0)) return kOutside;
    bool clamped = false;
    if(!(lr >= T.lnRhoMin)) { lr = T.lnRhoMin; clamped = true; }
    const double sr = (lr - T.lnRhoMin) / (T.lnRhoMax - T.lnRhoMin) * (T.nRho - 1);
    const long long ls = static_cast<long long>(sr);
    const int l = static_cast<int>(ls < T.nRho - 2 ? ls : T.nRho - 2);
    const double wr = sr - static_cast<double>(l);
    long long base[4];
    double weight[4];
    for(int c = 0; c < 4; ++c) {
        base[c] = (static_cast<long long>(i + (c & 1)) * T.nT + 0) * T.nRho + (l + (c >> 1));
        weight[c] = reacting * ((c & 1) ? wf : 1 - wf) * ((c & 2) ? wr : 1 - wr);
    }
    auto energy = [&](int k) {
        double v = 0;
        for(int c = 0; c < 4; ++c) v += weight[c] * T.values[(base[c] + static_cast<long long>(k) * stride) * nv];
        for(int q = 0; q < T.nInert; ++q) v += y[T.inert[q]] * T.inertEnergy[q * T.nT + k];
        return v;
    };
    int lo = 0, hi = T.nT - 1;
    const double eLo = energy(lo), eHi = energy(hi);
    if(!(e <= eHi)) return kOutside;
    double wt = 0;
    if(e < eLo) clamped = true;
    else {
        double a = eLo, b = eHi;
        while(hi - lo > 1) {
            const int mid = (lo + hi) / 2;
            const double m = energy(mid);
            if(m <= e) { lo = mid; a = m; } else { hi = mid; b = m; }
        }
        wt = (e - a) / (b - a);
    }
    auto temperatureAt = [&](int k) { return T.tMin + (T.tMax - T.tMin) * static_cast<double>(k) / (T.nT - 1); };
    t = temperatureAt(lo) + wt * (temperatureAt(lo + 1) - temperatureAt(lo));
    for(int k = 0; k < NS; ++k) out[k] = 0.0;
    for(int c = 0; c < 4; ++c)
        for(int d = 0; d < 2; ++d) {
            const double w = weight[c] * (d ? wt : 1 - wt);
            if(w == 0) continue;
            const double* p = T.values + (base[c] + static_cast<long long>(lo + d) * stride) * nv + 1;
            for(int k = 0; k < NS; ++k) out[k] += w * p[k];
        }
    for(int q = 0; q < T.nInert; ++q) out[T.inert[q]] = y[T.inert[q]];
    return clamped ? kClamped : kTable;
}
// ReactingFlow::reactTable's table path per cell: Y from the clipped, normalised partial densities, e without k, the
// lookup, then Flow::setMassFractions (density and total energy fixed; not admissible throws on the CPU).
template <int NS, int NT> __global__ void projectKernel(const double* __restrict__ U, double* __restrict__ P, const double* __restrict__ K,
                                                       DeviceTable table, Fields F, unsigned long long* counts, int* outside) {
    const int q = blockIdx.x * blockDim.x + threadIdx.x;
    const int N = F.N;
    if(q >= N) return;
    const double u[4] = {U[q], U[N + q], U[2 * N + q], U[3 * N + q]};
    const double rho = u[0];
    double y[NS], out[NS], sum = 0;
    for(int k = 0; k < NS; ++k) sum += y[k] = dmax(P[k * N + q], 0.0);
    for(int k = 0; k < NS; ++k) y[k] /= sum;
    const double e = (u[3] - (u[1] * u[1] + u[2] * u[2]) / (2 * rho)) / rho - (NT ? K[q] / rho : 0.0);
    double t = 0;
    const int result = tableLookup<NS>(table, y, e, rho, out, t);
    outside[q] = result == kOutside;
    if(result == kOutside) { atomicAdd(&counts[2], 1ULL); return; }
    atomicAdd(&counts[0], 1ULL);
    if(result == kClamped) atomicAdd(&counts[1], 1ULL);
    double partial[NS], turbulence[2] = {0, 0};
    for(int k = 0; k < NS; ++k) partial[k] = u[0] * out[k];
    if(NT) { turbulence[0] = K[q]; turbulence[1] = K[N + q]; }
    if(!admissible<NS, NT>(u, partial, turbulence)) { atomicOr(F.status, kRefreshInadmissible); return; }
    for(int k = 0; k < NS; ++k) P[k * N + q] = partial[k];
}

// G8: the report block's slots (8 bytes each): the status bits, the stable step's bits, the table projection's three
// counts, then the 12 rates of a stage (Rates' order); G8b: the second stage's status and rates, when it is launched
// behind the first without a synchronisation. One copy brings it back at each synchronisation.
constexpr int kReportStatus = 0, kReportDt = 1, kReportCounts = 2, kReportRates = 5, kReportStatus2 = 17, kReportRates2 = 18,
              kReportSlots = 30;
__global__ void setBitsKernel(unsigned long long* to, unsigned long long bits) { *to = bits; }
__global__ void orStatusKernel(int* status, int bits) { atomicOr(status, bits); }  // G8c's forced rejection
// Flow::rhs's boundary rates (one level, no body force or heating), then transportFluxes', from the boundary faces'
// fluxes in the CPU's order: the host's sums of before G8 line by line, one thread, with __dmul_rn, __dadd_rn and
// __dsub_rn so that neither build contracts them into FMAs (the host build has none). out: Rates' 12 doubles.
static_assert(sizeof(Rates) == 12 * sizeof(double), "Rates is the report's 12 rate slots");
__global__ void ratesKernel(Fields F, double igniterPower, double* __restrict__ out) {
    if(blockIdx.x * blockDim.x + threadIdx.x != 0) return;
    const int nz = C.nz, nr = C.nr, NA = F.NA, NR = F.NR;
    double mass = 0, energy = 0, inlet = 0, outlet = 0, inletMomentum = 0, outletMomentum = 0, wallAxial = 0, heat = 0, wallHeat = 0,
           plateHeat = 0;
    energy = __dadd_rn(energy, igniterPower); heat = __dadd_rn(heat, igniterPower);
    for(int j = 0; j < nr; ++j) {
        const double area = F.axialArea[j], f0 = F.aflux[j], f1 = F.aflux[NA + j], f3 = F.aflux[3 * NA + j];
        if(F.faceSupply[j] < 0) { wallAxial = __dadd_rn(wallAxial, __dmul_rn(area, f1)); continue; }
        mass = __dadd_rn(mass, __dmul_rn(area, f0)); energy = __dadd_rn(energy, __dmul_rn(area, f3));
        inlet = __dadd_rn(inlet, __dmul_rn(area, f0)); inletMomentum = __dadd_rn(inletMomentum, __dmul_rn(area, f1));
    }
    for(int j = 0; j < nr; ++j) {
        const int f = nz * nr + j;
        const double area = F.axialArea[f], f0 = F.aflux[f], f1 = F.aflux[NA + f], f3 = F.aflux[3 * NA + f];
        mass = __dsub_rn(mass, __dmul_rn(area, f0)); energy = __dsub_rn(energy, __dmul_rn(area, f3));
        outlet = __dadd_rn(outlet, __dmul_rn(area, f0)); outletMomentum = __dadd_rn(outletMomentum, __dmul_rn(area, f1));
    }
    for(int i = 0; i < nz; ++i) wallAxial = __dsub_rn(wallAxial, __dmul_rn(F.rarea[i * (nr + 1) + nr], F.rflux[NR + i * (nr + 1) + nr]));
    if(F.transport) {
        for(int side = 0; side < 2; ++side) {
            const int i = side == 0 ? 0 : nz;
            for(int j = 0; j < nr; ++j) {
                const bool wallFace = i == 0 && F.faceSupply[j] < 0, supplyFace = i == 0 && F.faceSupply[j] >= 0;
                if(supplyFace) continue;
                const int f = i * nr + j;
                const double sign = i == 0 ? 1 : -1, area = F.axialArea[f], f1 = F.avis[NA + f], f3 = F.avis[3 * NA + f];
                energy = __dadd_rn(energy, __dmul_rn(__dmul_rn(sign, area), f3));
                if(wallFace) {
                    wallAxial = __dadd_rn(wallAxial, __dmul_rn(area, f1)); wallHeat = __dadd_rn(wallHeat, __dmul_rn(area, f3));
                    if(i == 0) plateHeat = __dadd_rn(plateHeat, __dmul_rn(area, f3));
                } else if(i == 0) inletMomentum = __dadd_rn(inletMomentum, __dmul_rn(area, f1));
                else outletMomentum = __dadd_rn(outletMomentum, __dmul_rn(area, f1));
            }
        }
        for(int i = 0; i < nz; ++i) {
            const int f = i * (nr + 1) + nr;
            const double area = F.rarea[f];
            wallAxial = __dsub_rn(wallAxial, __dmul_rn(area, F.rvis[NR + f])); energy = __dsub_rn(energy, __dmul_rn(area, F.rvis[3 * NR + f]));
            wallHeat = __dsub_rn(wallHeat, __dmul_rn(area, F.rvis[3 * NR + f]));
        }
    }
    // Rates: mass, energy, inlet, outlet, inletMomentum, outletMomentum, wallAxial, bodyAxial, heat, wallHeat, correction, plateHeat.
    out[0] = mass; out[1] = energy; out[2] = inlet; out[3] = outlet; out[4] = inletMomentum; out[5] = outletMomentum;
    out[6] = wallAxial; out[7] = 0; out[8] = heat; out[9] = wallHeat; out[10] = 0; out[11] = plateHeat;
}
std::string statusText(int s) {
    std::string out;
    auto add = [&](int bit, const char* text) { if(s & bit) out += std::string(out.empty() ? "" : "; ") + text; };
    add(kNoSpecies, "Non-admissible gas state: no species mass in a cell");
    add(kRefreshInadmissible, "Non-admissible gas state: density or internal energy is not positive");
    add(kTemperature, "Temperature iteration did not converge");
    add(kSupplyRecedes, "Supply face: the interior gas recedes faster than the supply can follow");
    add(kSupplyBracket, "Supply face pressure not bracketed");
    add(kOutletPressure, "Non-reflecting outlet produced a non-positive pressure");
    add(kWallLaw, "Wall function: the law failed (no bracket, no convergence, T_1 / T_w above 11, or an invalid layer)");
    return out;
}
}  // namespace

struct Solver::Impl {
    int nz, nr, ns, nt, N, NA, NR;
    std::vector<SupplyData> supplies;
    double time{};
    std::uint64_t steps{}, rejected{};
    std::size_t bytes{};
    double* base{};
    double* transportBase{};
    double* turbulenceBase{};
    double* wallBase{};
    double* igniterBase{};
    double* tableBase{};
    // Budgets (Flow::rhs's boundary rates and Flow::accept's sums): the igniter's schedule and this attempt's power, and
    // each stage's rates, summed on the device by ratesKernel and brought back in the report (G8).
    double igniterEnergy{}, igniterStart{}, igniterDuration{}, igniterPower{};
    Rates stageRates[2];
    Accounting acc;
    Traffic traffic, other;  // G8: inside step() and project(), and outside them
    // Flow::accept's budgets.
    void book(double dt) {
        const Rates& a = stageRates[0];
        const Rates& b = stageRates[1];
        auto mean = [](double x, double y) { return 0.5 * (x + y); };
        Rates& l = acc.last;
        l = Rates{mean(a.mass, b.mass), mean(a.energy, b.energy), mean(a.inlet, b.inlet), mean(a.outlet, b.outlet),
                  mean(a.inletMomentum, b.inletMomentum), mean(a.outletMomentum, b.outletMomentum), mean(a.wallAxial, b.wallAxial),
                  mean(a.bodyAxial, b.bodyAxial), mean(a.heat, b.heat), mean(a.wallHeat, b.wallHeat), mean(a.correction, b.correction),
                  mean(a.plateHeat, b.plateHeat)};
        auto add = [](double& plain, double& compensation, double term) {
            const double sum = plain + term;
            compensation += std::abs(plain) >= std::abs(term) ? (plain - sum) + term : (term - sum) + plain;
            plain = sum;
        };
        add(acc.integratedHeat, acc.heatCompensation, dt * l.heat);
        add(acc.integratedMassFlux, acc.massCompensation, dt * l.mass);
        add(acc.integratedEnergyFlux, acc.energyCompensation, dt * l.energy);
        add(acc.integratedCorrection, acc.correctionCompensation, dt * l.correction);
        add(acc.integratedMomentumSource, acc.momentumCompensation, dt * (l.inletMomentum - l.outletMomentum + l.wallAxial + l.bodyAxial));
        acc.integratedMomentumGross += dt * (std::abs(l.inletMomentum) + std::abs(l.outletMomentum) + std::abs(l.wallAxial) + std::abs(l.bodyAxial));
        Rates& r = acc.integrated;
        r.mass += dt * l.mass; r.energy += dt * l.energy; r.inlet += dt * l.inlet; r.outlet += dt * l.outlet; r.inletMomentum += dt * l.inletMomentum;
        r.outletMomentum += dt * l.outletMomentum; r.wallAxial += dt * l.wallAxial; r.bodyAxial += dt * l.bodyAxial; r.heat += dt * l.heat;
        r.wallHeat += dt * l.wallHeat; r.correction += dt * l.correction; r.plateHeat += dt * l.plateHeat;
    }
    DeviceTable table{};
    unsigned long long* counts{};
    int* outside{};
    double *U[3]{}, *P[3]{}, *K[3]{};  // state, stage, next (K: rho k and rho omega, with turbulence)
    double *Kstart{}, *S{}, *Sstart{};  // Flow's turbulenceStart_, sources_ and sourcesStart_
    double* Tsave{};  // G8b: the temperature guesses before the second stage
    bool serialStages{false};                                 // G8c's test hooks
    std::uint64_t forceReject{~static_cast<std::uint64_t>(0)};
    Fields F{};
    unsigned long long* report{};      // the device's report block (kReportSlots slots)
    unsigned long long* hostReport{};  // its pinned mirror
    cudaStream_t main{}, side{};
    cudaEvent_t slopesDone{}, injectorDone{};
    bool profiling{false};
    std::map<std::string, std::pair<double, long>> profile;
    cudaEvent_t t0{}, t1{};

    int blocks(int n) const { return (n + kBlock - 1) / kBlock; }
    template <class Launch> void timed(const char* name, Launch launch) {
        if(!profiling) { launch(); return; }
        check(cudaEventRecord(t0, main), "event");
        launch();
        check(cudaEventRecord(t1, main), "event");
        check(cudaEventSynchronize(t1), "sync");
        ++traffic.synchronisations;
        float ms = 0;
        check(cudaEventElapsedTime(&ms, t0, t1), "elapsed");
        auto& e = profile[name];
        e.first += ms; e.second += 1;
    }
    // Brings back the report's first `slots` slots in one copy, waits for the stream and returns the status bits; the
    // CPU's throws are thrown here.
    int status(int slots = 1) {
        check(cudaGetLastError(), "launch");
        check(cudaMemcpyAsync(hostReport, report, slots * sizeof(unsigned long long), cudaMemcpyDeviceToHost, main), "report");
        check(cudaStreamSynchronize(main), "sync");
        ++traffic.deviceToHost; ++traffic.synchronisations;
        int s;
        std::memcpy(&s, hostReport + kReportStatus, sizeof s);
        if(s & ~kInadmissible) throw std::runtime_error("device step: " + statusText(s));
        return s;
    }
    void resetStatus() { check(cudaMemsetAsync(F.status, 0, sizeof(int), main), "status reset"); }
    template <int NS, int NT> void refresh(const double* u, const double* p, const double* k) {
        timed("refresh", [&] { refreshKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(u, p, k, F); });
    }
    template <int NS, int NT> void properties() {
        timed("transport properties", [&] { transportPropertiesKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F); });
    }
    template <int NS, int NT> void gradients() {
        timed("gradients", [&] { gradientKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F); });
    }
    template <int NS, int NT> void eddy(double* sources) {
        timed("eddy viscosity", [&] { eddyKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F, sources); });
    }
    // Flow::prescribe: the wall functions' prescription of a state's first cells; true if all stay admissible.
    template <int NS, int NT> bool prescribe(const double* u, const double* p, double* k) {
        if(!(NT && F.wallFunctions)) return true;
        resetStatus();
        timed("prescription", [&] { prescribeKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(u, p, k, F); });
        return status() == 0;
    }
    void source(const double* u, double* k, const double* s, double tau) {
        timed("sources", [&] { sourceKernel<<<blocks(N), kBlock, 0, main>>>(u, k, s, tau, N, F.wallFunctions ? F.cellWallFace : nullptr); });
    }
    template <int NS, int NT> double stableDt() {
        resetStatus();
        refresh<NS, NT>(U[0], P[0], K[0]);
        if(F.transport) properties<NS, NT>();
        if(NT) { gradients<NS, NT>(); eddy<NS, NT>(S); }
        setBitsKernel<<<1, 1, 0, main>>>(F.dtbits, 0x7ff0000000000000ULL);  // +infinity, on the device (G8)
        timed("stable step", [&] { stableDtKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F); });
        if(status(kReportDt + 1)) throw std::runtime_error("device step: the stable step's refresh met a non-admissible state");
        double dt;
        std::memcpy(&dt, hostReport + kReportDt, sizeof dt);
        return dt;
    }
    // One right-hand side and stage update: refresh, slopes, the faces (the injector face on the side stream,
    // beside the others), the transport, then the update. Returns the status bits.
    template <int NS, int NT> int stage(const double* u, const double* p, const double* k, double t, double dt, bool second,
                                        double* uout, double* pout, double* kout, bool force = false) {
        launchStage<NS, NT>(u, p, k, t, dt, second, uout, pout, kout, kReportRates);
        if(force) orStatusKernel<<<1, 1, 0, main>>>(F.status, kInadmissible);
        const int code = status(kReportSlots);
        std::memcpy(&stageRates[second ? 1 : 0], hostReport + kReportRates, sizeof(Rates));
        return code;
    }
    // The stage's launches only, its status into the slot F.status names and its rates into report slot `rates`.
    template <int NS, int NT> void launchStage(const double* u, const double* p, const double* k, double t, double dt, bool second,
                                               double* uout, double* pout, double* kout, int rates) {
        resetStatus();
        refresh<NS, NT>(u, p, k);
        timed("slopes", [&] { slopesKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F); });
        if(profiling) {
            timed("injector face", [&] { injectorFaceKernel<NS, NT><<<(nr + 31) / 32, 32, 0, main>>>(F, t); });
            timed("radial faces", [&] { radialFaceKernel<NS, NT><<<blocks(nz * nr), kBlock, 0, main>>>(F); });
            timed("axial faces", [&] { axialFaceKernel<NS, NT><<<blocks(NA - nr), kBlock, 0, main>>>(F); });
        } else {
            check(cudaEventRecord(slopesDone, main), "event");
            check(cudaStreamWaitEvent(side, slopesDone, 0), "wait");
            injectorFaceKernel<NS, NT><<<(nr + 31) / 32, 32, 0, side>>>(F, t);
            check(cudaEventRecord(injectorDone, side), "event");
            radialFaceKernel<NS, NT><<<blocks(nz * nr), kBlock, 0, main>>>(F);
            axialFaceKernel<NS, NT><<<blocks(NA - nr), kBlock, 0, main>>>(F);
            check(cudaStreamWaitEvent(main, injectorDone, 0), "wait");
        }
        if(F.transport) {
            // transportFluxes: the properties, the gradients, mu_t (no sources), the viscous faces (Flow::rhs runs them
            // after the convective faces, which they do not read).
            properties<NS, NT>();
            if(F.wallFunctions) timed("wall law", [&] { wallLawKernel<NS, NT><<<blocks(F.nWall), kBlock, 0, main>>>(F); });
            gradients<NS, NT>();
            if(NT) eddy<NS, NT>(nullptr);
            timed("viscous axial faces", [&] { viscousAxialKernel<NS, NT><<<blocks(NA), kBlock, 0, main>>>(F); });
            timed("viscous radial faces", [&] { viscousRadialKernel<NS, NT><<<blocks(nz * nr), kBlock, 0, main>>>(F); });
        }
        timed("update", [&] {
            updateKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(F, U[0], P[0], K[0], U[1], P[1], K[1], uout, pout, kout, dt, second, igniterPower);
        });
        timed("rates", [&] { ratesKernel<<<1, 1, 0, main>>>(F, igniterPower, reinterpret_cast<double*>(report + rates)); });
    }
    // G8b (docs/evidence/GPU_PORT.md): both stages launched with one synchronisation after the second, where nothing
    // synchronises between them (no wall functions). The first stage's status and rates go to their slots, the second's
    // to theirs; then Flow::step's decisions in its order: the first stage's error bits thrown, else its non-admissible
    // state rejects the attempt whatever the second holds (the temperature guesses restored from Tsave, taken before
    // the second stage, so the retry starts where the CPU's does), else the second stage's bits as before.
    template <int NS, int NT> bool bothStages(double t, double dt, bool force) {
        launchStage<NS, NT>(U[0], P[0], K[0], t, dt, false, U[1], P[1], K[1], kReportRates);
        if(force) orStatusKernel<<<1, 1, 0, main>>>(F.status, kInadmissible);
        copy(Tsave, F.T, static_cast<std::size_t>(N));
        int* first = F.status;
        F.status = reinterpret_cast<int*>(report + kReportStatus2);
        launchStage<NS, NT>(U[1], P[1], K[1], t + dt, dt, true, U[2], P[2], K[2], kReportRates2);
        F.status = first;
        check(cudaGetLastError(), "launch");
        check(cudaMemcpyAsync(hostReport, report, kReportSlots * sizeof(unsigned long long), cudaMemcpyDeviceToHost, main), "report");
        check(cudaStreamSynchronize(main), "sync");
        ++traffic.deviceToHost; ++traffic.synchronisations;
        int a, b;
        std::memcpy(&a, hostReport + kReportStatus, sizeof a);
        std::memcpy(&b, hostReport + kReportStatus2, sizeof b);
        std::memcpy(&stageRates[0], hostReport + kReportRates, sizeof(Rates));
        std::memcpy(&stageRates[1], hostReport + kReportRates2, sizeof(Rates));
        if(a & ~kInadmissible) throw std::runtime_error("device step: " + statusText(a));
        if(a) { copy(F.T, Tsave, static_cast<std::size_t>(N)); return false; }
        if(b & ~kInadmissible) throw std::runtime_error("device step: " + statusText(b));
        return b == 0;
    }
    double nextEvent(double t) const {
        double next = std::numeric_limits<double>::infinity();
        auto consider = [&](double e) { if(e > t) next = std::min(next, e); };
        for(const auto& s : supplies) { consider(s.opens); consider(s.opens + s.ramp); }
        if(igniterEnergy > 0) { consider(igniterStart); consider(igniterStart + igniterDuration); }
        return next;
    }
    void copy(double* to, const double* from, std::size_t n) {
        check(cudaMemcpyAsync(to, from, n * sizeof(double), cudaMemcpyDeviceToDevice, main), "copy");
    }
    // Flow::step: beginStep, then firstStage and secondStage (with SST the half sources around them, Strang-split as
    // Flow's) up to 14 times, halving the step after a non-admissible stage, then accept.
    template <int NS, int NT> double step(double maxDt) {
        if(!(maxDt > 0)) throw std::invalid_argument("Step interval must be positive.");
        double dt = std::min(stableDt<NS, NT>(), maxDt);
        const double event = nextEvent(time);
        bool landing = false;
        if(event - time <= dt) { dt = event - time; landing = true; }
        if(NT) { copy(Kstart, K[0], 2 * static_cast<std::size_t>(N)); copy(Sstart, S, 5 * static_cast<std::size_t>(N)); }
        for(int attempt = 0; attempt < 14; ++attempt) {
            bool ok = true;
            // Flow::firstStage: the igniter's mean power over [t, t + dt] (steps end on its switching times).
            igniterPower = 0;
            if(igniterEnergy > 0) {
                double overlap = std::min(time + dt, igniterStart + igniterDuration) - std::max(time, igniterStart);
                if(overlap > 0) igniterPower = igniterEnergy / igniterDuration * overlap / dt;
            }
            if(NT) {
                copy(K[0], Kstart, 2 * static_cast<std::size_t>(N));
                resetStatus();
                source(U[0], K[0], Sstart, 0.5 * dt);
                timed("admissible", [&] { admissibleKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(U[0], P[0], K[0], F); });
                ok = status() == 0;
            }
            const bool force = steps == forceReject && attempt == 0;
            if(!F.wallFunctions && !serialStages) ok = ok && bothStages<NS, NT>(time, dt, force);
            else
                ok = ok && stage<NS, NT>(U[0], P[0], K[0], time, dt, false, U[1], P[1], K[1], force) == 0 && prescribe<NS, NT>(U[1], P[1], K[1]) &&
                     stage<NS, NT>(U[1], P[1], K[1], time + dt, dt, true, U[2], P[2], K[2]) == 0 && prescribe<NS, NT>(U[2], P[2], K[2]);
            if(ok && NT) {
                // secondStage's end: the coefficients at the new state, then the second half source.
                resetStatus();
                refresh<NS, NT>(U[2], P[2], K[2]);
                properties<NS, NT>(); gradients<NS, NT>(); eddy<NS, NT>(S);
                source(U[2], K[2], S, 0.5 * dt);
                timed("admissible", [&] { admissibleKernel<NS, NT><<<blocks(N), kBlock, 0, main>>>(U[2], P[2], K[2], F); });
                ok = status() == 0;
            }
            if(ok) {
                std::swap(U[0], U[2]); std::swap(P[0], P[2]); std::swap(K[0], K[2]);
                time = landing ? event : time + dt;
                ++steps;
                book(dt);
                acc.time = time; acc.dt = dt; acc.steps = steps; acc.rejected = rejected;
                return dt;
            }
            ++rejected; acc.rejected = rejected; dt *= 0.5; landing = false;
        }
        if(NT) copy(K[0], Kstart, 2 * static_cast<std::size_t>(N));
        throw std::runtime_error("Could not advance an admissible gas state after 14 timestep reductions.");
    }
};

Solver::Solver(const Setup& s) : impl_(new Impl) {
    auto& m = *impl_;
    m.nz = s.nz; m.nr = s.nr; m.ns = s.ns; m.nt = s.nt; m.N = s.nz * s.nr; m.NA = (s.nz + 1) * s.nr; m.NR = s.nz * (s.nr + 1);
    if(!((s.ns == 1 && s.nt == 0) || (s.ns == 10 && (s.nt == 0 || s.nt == 2))))
        throw std::invalid_argument("device step: built for 1 species, or 10 with or without SST (gpu/device_solver.cu).");
    if(s.nt && !s.transport) throw std::invalid_argument("device step: SST needs transport.");
    if(s.supplies.size() > kMaxSupplies) throw std::invalid_argument("device step: too many supplies.");
    if(s.nz < 3 || s.nr < 3) throw std::invalid_argument("device step: needs nz, nr >= 3.");
    m.supplies = s.supplies; m.time = s.time;
    Constants c{};
    c.nz = s.nz; c.nr = s.nr; c.ns = s.ns; c.nsupply = static_cast<int>(s.supplies.size()); c.cells = m.N;
    c.cfl = s.cfl; c.backPressure = s.backPressure; c.ambientTemperature = s.ambientTemperature;
    c.outletRelaxation = s.outletRelaxation; c.span = s.span; c.dz = s.dz; c.secondOrder = s.secondOrder;
    c.tLowTop = 0;
    for(int k = 0; k < s.ns; ++k) { std::memcpy(&c.species[k], &s.species[k], sizeof(DevSpecies)); c.tLowTop = std::max(c.tLowTop, s.species[k].tLow); }
    for(std::size_t n = 0; n < s.supplies.size(); ++n) {
        const auto& u = s.supplies[n];
        c.supplyMassFlow[n] = u.massFlow; c.supplyT0[n] = u.totalTemperature; c.supplyOpens[n] = u.opens; c.supplyRamp[n] = u.ramp;
        c.supplyArea[n] = u.area; c.supplyIntensity[n] = u.turbulenceIntensity; c.supplyViscosityRatio[n] = u.viscosityRatio;
        for(int k = 0; k < s.ns; ++k) c.supplyY[n][k] = u.composition[k];
    }
    if(s.ambient.size() != static_cast<std::size_t>(s.ns + s.nt)) throw std::invalid_argument("device step: ambient of the wrong size.");
    for(int k = 0; k < s.ns + s.nt; ++k) c.ambient[k] = s.ambient[k];
    c.prandtl = s.prandtl; c.schmidt = s.schmidt; c.wallOmegaFactor = s.wallOmegaFactor;
    c.wallKappa = s.wallKappa; c.wallB = s.wallB;
    c.igniterVolume = s.igniterVolume;
    check(cudaMemcpyToSymbol(C, &c, sizeof c), "constants");
    // One allocation, carved.
    const std::size_t N = m.N, NA = m.NA, NR = m.NR, ns = s.ns, nw = s.ns + s.nt;
    const std::size_t doubles = 3 * (4 + ns) * N            // state, stage, next
        + 4 * N                                                // mesh per cell
        + NA + 5 * NR                                          // mesh per face
        + (4 + 2 + nw) * N                                     // prim, T, a, frac
        + (4 + nw) * N                                         // axial slopes
        + (8 + 2 * nw + 1) * N                                 // radial states, pressure source
        + (4 + nw) * (NA + NR);                                // face fluxes
    const std::size_t ints = s.nr + 4;
    m.bytes = doubles * sizeof(double) + ints * sizeof(int) + sizeof(unsigned long long);
    check(cudaMalloc(&m.base, m.bytes), "allocation");
    double* cursor = m.base;
    auto take = [&](std::size_t n) { double* p = cursor; cursor += n; return p; };
    for(int b = 0; b < 3; ++b) { m.U[b] = take(4 * N); m.P[b] = take(ns * N); }
    Fields& F = m.F;
    F.N = m.N; F.NA = m.NA; F.NR = m.NR;
    auto upload = [&](const std::vector<double>& v, std::size_t n) {
        if(v.size() != n) throw std::invalid_argument("device step: setup array of the wrong size.");
        double* p = take(n);
        check(cudaMemcpy(p, v.data(), n * sizeof(double), cudaMemcpyHostToDevice), "upload");
        return p;
    };
    F.volume = upload(s.volume, N); F.cellR = upload(s.cellR, N); F.pmeasure = upload(s.pressureMeasure, N); F.second = upload(s.secondMoment, N);
    F.axialArea = upload(s.axialArea, NA);
    F.raz = upload(s.radialAz, NR); F.rar = upload(s.radialAr, NR); F.rarea = upload(s.radialArea, NR);
    F.rradius = upload(s.radialRadius, NR); F.rsecond = upload(s.radialSecond, NR);
    F.prim = take(4 * N); F.T = take(N); F.a = take(N); F.frac = take(nw * N);
    F.slopes = take(4 * N); F.fslopes = take(nw * N);
    F.rlow = take(4 * N); F.rhigh = take(4 * N); F.flo = take(nw * N); F.fhi = take(nw * N); F.psource = take(N);
    F.aflux = take(4 * NA); F.atrans = take(nw * NA); F.rflux = take(4 * NR); F.rtrans = take(nw * NR);
    // The 8-byte step bits first (cursor is 8-byte aligned), then the status and the ring supplies.
    F.dtbits = reinterpret_cast<unsigned long long*>(cursor);
    int* icursor = reinterpret_cast<int*>(cursor + 1);
    F.status = icursor; F.faceSupply = icursor + 1;
    check(cudaMemcpy(const_cast<int*>(F.faceSupply), s.faceSupply.data(), s.nr * sizeof(int), cudaMemcpyHostToDevice), "faces");
    // Zero the face arrays (the injector rings' transported entries are never written, as on the CPU).
    check(cudaMemset(F.aflux, 0, (4 + nw) * (NA + NR) * sizeof(double)), "zero");
    if(s.state.size() != 4 * N || s.partial.size() != ns * N || s.temperature.size() != N) throw std::invalid_argument("device step: state size.");
    check(cudaMemcpy(m.U[0], s.state.data(), 4 * N * sizeof(double), cudaMemcpyHostToDevice), "state");
    check(cudaMemcpy(m.P[0], s.partial.data(), ns * N * sizeof(double), cudaMemcpyHostToDevice), "partial");
    check(cudaMemcpy(F.T, s.temperature.data(), N * sizeof(double), cudaMemcpyHostToDevice), "temperature");
    F.transport = s.transport ? 1 : 0;
    if(s.transport) {
        const std::size_t pairs = ns * (ns + 1) / 2;
        if(s.viscosityFits.size() != 5 * ns || s.conductivityFits.size() != 5 * ns || s.diffusionFits.size() != 5 * pairs ||
           s.wilkeMass.size() != ns * ns || s.wilkeInverseRoot.size() != ns * ns || s.molarMass.size() != ns)
            throw std::invalid_argument("device step: transport data of the wrong size.");
        TransportConstants t{};
        t.wallSlip = s.wallSlip; t.wallTemperature = s.wallTemperature; t.plateTemperature = s.plateTemperature; t.floor = s.transportFloor;
        for(std::size_t k = 0; k < ns; ++k) for(int c = 0; c < 5; ++c) {
            t.viscosity[k][c] = s.viscosityFits[5 * k + c]; t.conductivity[k][c] = s.conductivityFits[5 * k + c];
        }
        for(std::size_t p = 0; p < pairs; ++p) for(int c = 0; c < 5; ++c) t.diffusion[p][c] = s.diffusionFits[5 * p + c];
        for(std::size_t e = 0; e < ns * ns; ++e) { t.wilkeMass[e] = s.wilkeMass[e]; t.wilkeInverseRoot[e] = s.wilkeInverseRoot[e]; }
        for(std::size_t k = 0; k < ns; ++k) { t.molarMass[k] = s.molarMass[k]; t.inverseMass[k] = 1 / s.molarMass[k]; }  // Medium's inverseMass_
        check(cudaMemcpyToSymbol(TC, &t, sizeof t), "transport constants");
        const std::size_t nf = 3 + nw;
        const std::size_t tdoubles = (2 + 2 * ns) * N + 2 * nf * N + (4 + nw) * (NA + NR)  // properties, gradients, viscous faces
            + N + NA + NR + 4 * 4 * N + 3 * N + NA + NR;                                    // geometry, stencil, lengths
        const std::size_t tbytes = tdoubles * sizeof(double) + 3 * 4 * N * sizeof(int);
        check(cudaMalloc(&m.transportBase, tbytes), "transport allocation");
        m.bytes += tbytes;
        cursor = m.transportBase;
        F.visc = take(N); F.cond = take(N); F.diff = take(ns * N); F.moles = take(ns * N);
        F.gz = take(nf * N); F.gr = take(nf * N);
        F.avis = take(4 * NA); F.avisT = take(nw * NA); F.rvis = take(4 * NR); F.rvisT = take(nw * NR);
        check(cudaMemset(F.avis, 0, (4 + nw) * (NA + NR) * sizeof(double)), "zero");
        F.cellZ = upload(s.cellZ, N); F.ringMiddle = upload(s.ringMiddle, NA); F.radialMiddle = upload(s.radialMiddle, NR);
        F.nbDz = upload(s.neighbourDz, 4 * N); F.nbDr = upload(s.neighbourDr, 4 * N); F.nbNz = upload(s.neighbourNz, 4 * N);
        F.nbNr = upload(s.neighbourNr, 4 * N); F.ls = upload(s.leastSquares, 3 * N);
        F.alen = upload(s.axialLength, NA); F.rlen = upload(s.radialLength, NR);
        int* ic = reinterpret_cast<int*>(cursor);
        auto uploadInts = [&](const std::vector<int>& v) {
            if(v.size() != 4 * N) throw std::invalid_argument("device step: stencil array of the wrong size.");
            int* p = ic; ic += 4 * N;
            check(cudaMemcpy(p, v.data(), 4 * N * sizeof(int), cudaMemcpyHostToDevice), "upload");
            return static_cast<const int*>(p);
        };
        F.nbKind = uploadInts(s.neighbourKind); F.nbCell = uploadInts(s.neighbourCell); F.nbPlate = uploadInts(s.neighbourPlate);
    }
    if(s.nt) {
        if(s.turbulence.size() != 2 * N || s.wallDistance.size() != N || s.wallCell.size() != N)
            throw std::invalid_argument("device step: turbulence arrays of the wrong size.");
        const std::size_t kdoubles = 3 * 2 * N + 2 * N + 2 * 5 * N  // K x 3, Kstart, S, Sstart
            + 2 * N + 2 * N + 2 * N;                                 // eddy, eddyCond, eddyDiff (2), wallOmega, wallDist
        const std::size_t kbytes = kdoubles * sizeof(double) + N * sizeof(int);
        check(cudaMalloc(&m.turbulenceBase, kbytes), "turbulence allocation");
        m.bytes += kbytes;
        cursor = m.turbulenceBase;
        for(int b = 0; b < 3; ++b) m.K[b] = take(2 * N);
        m.Kstart = take(2 * N); m.S = take(5 * N); m.Sstart = take(5 * N);
        F.eddy = take(N); F.eddyCond = take(N); F.eddyDiff = take(2 * N); F.wallOmega = take(N);
        check(cudaMemset(F.wallOmega, 0, N * sizeof(double)), "zero");
        F.wallDist = upload(s.wallDistance, N);
        int* wc = reinterpret_cast<int*>(cursor);
        check(cudaMemcpy(wc, s.wallCell.data(), N * sizeof(int), cudaMemcpyHostToDevice), "upload");
        F.wallCell = wc;
        check(cudaMemcpy(m.K[0], s.turbulence.data(), 2 * N * sizeof(double), cudaMemcpyHostToDevice), "turbulence");
        if(s.wallFunctions) {
            const std::size_t W = s.wallFaceCell.size();
            if(s.wallFacePlate.size() != W || s.wallFaceNz.size() != W || s.wallFaceNr.size() != W || s.wallFaceDistance.size() != W ||
               s.plateWallFace.size() != static_cast<std::size_t>(s.nr) || s.cellWallFace.size() != N)
                throw std::invalid_argument("device step: wall-function arrays of the wrong size.");
            const std::size_t wbytes = 8 * W * sizeof(double) + (2 * W + s.nr + N) * sizeof(int);
            check(cudaMalloc(&m.wallBase, wbytes), "wall-function allocation");
            m.bytes += wbytes;
            cursor = m.wallBase;
            F.wfNz = upload(s.wallFaceNz, W); F.wfNr = upload(s.wallFaceNr, W); F.wfDist = upload(s.wallFaceDistance, W);
            F.ws = take(5 * W);
            int* wi = reinterpret_cast<int*>(cursor);
            auto uploadWallInts = [&](const std::vector<int>& v) {
                int* p = wi; wi += v.size();
                check(cudaMemcpy(p, v.data(), v.size() * sizeof(int), cudaMemcpyHostToDevice), "upload");
                return static_cast<const int*>(p);
            };
            F.wfCell = uploadWallInts(s.wallFaceCell); F.wfPlate = uploadWallInts(s.wallFacePlate);
            F.plateWallFace = uploadWallInts(s.plateWallFace); F.cellWallFace = uploadWallInts(s.cellWallFace);
            F.nWall = static_cast<int>(W); F.wallFunctions = 1;
        }
    }
    // The igniter's cells, and the budgets' host side (Flow::resetAccounting's initial sums, in cell order).
    m.igniterEnergy = s.igniterEnergy; m.igniterStart = s.igniterStart; m.igniterDuration = s.igniterDuration;
    if(s.igniterCell.size() != N || s.igniterCellVolume.size() != N) throw std::invalid_argument("device step: igniter arrays of the wrong size.");
    if(s.igniterEnergy > 0) {
        check(cudaMalloc(&m.igniterBase, N * (sizeof(double) + sizeof(int))), "igniter allocation");
        m.bytes += N * (sizeof(double) + sizeof(int));
        cursor = m.igniterBase;
        F.igniterCellVolume = upload(s.igniterCellVolume, N);
        int* ig = reinterpret_cast<int*>(cursor);
        check(cudaMemcpy(ig, s.igniterCell.data(), N * sizeof(int), cudaMemcpyHostToDevice), "upload");
        F.igniterCell = ig;
    }
    for(std::size_t q = 0; q < N; ++q) {
        m.acc.initialMass += s.state[q] * s.volume[q];
        m.acc.initialMomentum += s.state[N + q] * s.volume[q];
        m.acc.initialEnergy += s.state[3 * N + q] * s.volume[q];
    }
    m.acc.time = s.time;
    // The report block (G8): the status, the stable step's bits and the table's counts move into it from their places
    // in the main allocation (left unused there).
    check(cudaMalloc(&m.report, kReportSlots * sizeof(unsigned long long)), "report");
    check(cudaMemset(m.report, 0, kReportSlots * sizeof(unsigned long long)), "report");
    m.bytes += kReportSlots * sizeof(unsigned long long);
    F.status = reinterpret_cast<int*>(m.report + kReportStatus);
    F.dtbits = m.report + kReportDt;
    m.counts = m.report + kReportCounts;
    check(cudaMallocHost(&m.hostReport, kReportSlots * sizeof(unsigned long long)), "pinned");
    check(cudaMalloc(&m.Tsave, N * sizeof(double)), "temperature copy");
    m.bytes += N * sizeof(double);
    check(cudaStreamCreateWithFlags(&m.main, cudaStreamNonBlocking), "stream");
    check(cudaStreamCreateWithFlags(&m.side, cudaStreamNonBlocking), "stream");
    check(cudaEventCreateWithFlags(&m.slopesDone, cudaEventDisableTiming), "event");
    check(cudaEventCreateWithFlags(&m.injectorDone, cudaEventDisableTiming), "event");
    check(cudaEventCreate(&m.t0), "event"); check(cudaEventCreate(&m.t1), "event");
    check(cudaDeviceSynchronize(), "setup");
}
Solver::~Solver() {
    if(!impl_) return;
    cudaFree(impl_->base);
    if(impl_->transportBase) cudaFree(impl_->transportBase);
    if(impl_->turbulenceBase) cudaFree(impl_->turbulenceBase);
    if(impl_->wallBase) cudaFree(impl_->wallBase);
    if(impl_->igniterBase) cudaFree(impl_->igniterBase);
    if(impl_->tableBase) cudaFree(impl_->tableBase);
    cudaFree(impl_->report);
    cudaFree(impl_->Tsave);
    cudaFreeHost(impl_->hostReport);
    cudaStreamDestroy(impl_->main); cudaStreamDestroy(impl_->side);
    cudaEventDestroy(impl_->slopesDone); cudaEventDestroy(impl_->injectorDone);
    cudaEventDestroy(impl_->t0); cudaEventDestroy(impl_->t1);
    delete impl_;
}
double Solver::step(double maxDt) {
    auto& m = *impl_;
    if(m.ns == 1) return m.step<1, 0>(maxDt);
    if(m.nt == 0) return m.step<10, 0>(maxDt);
    return m.step<10, 2>(maxDt);
}
void Solver::download(std::vector<double>& state, std::vector<double>& partial) const {
    const auto& m = *impl_;
    state.resize(4 * static_cast<std::size_t>(m.N)); partial.resize(static_cast<std::size_t>(m.ns) * m.N);
    check(cudaMemcpy(state.data(), m.U[0], state.size() * sizeof(double), cudaMemcpyDeviceToHost), "download");
    check(cudaMemcpy(partial.data(), m.P[0], partial.size() * sizeof(double), cudaMemcpyDeviceToHost), "download");
    impl_->other.deviceToHost += 2; impl_->other.pageable += 2;
}
void Solver::downloadTurbulence(std::vector<double>& turbulence) const {
    const auto& m = *impl_;
    turbulence.clear();
    if(!m.nt) return;
    turbulence.resize(2 * static_cast<std::size_t>(m.N));
    check(cudaMemcpy(turbulence.data(), m.K[0], turbulence.size() * sizeof(double), cudaMemcpyDeviceToHost), "download");
    ++impl_->other.deviceToHost; ++impl_->other.pageable;
}
void Solver::useEquilibriumTable(const TableData& t) {
    auto& m = *impl_;
    const std::size_t ns = m.ns, nodes = t.f.size() * static_cast<std::size_t>(t.nT) * t.nRho;
    if(t.elements.size() != 2 * ns || t.values.size() != nodes * (ns + 1) || t.inertEnergy.size() != t.inert.size() * t.nT || t.f.size() < 2)
        throw std::invalid_argument("device step: table arrays of the wrong size.");
    if(m.tableBase) { cudaFree(m.tableBase); m.tableBase = nullptr; }
    const std::size_t doubles = t.elements.size() + t.f.size() + t.inertEnergy.size() + t.values.size();
    const std::size_t bytes = doubles * sizeof(double) + 3 * sizeof(unsigned long long) + (t.inert.size() + m.N) * sizeof(int);
    check(cudaMalloc(&m.tableBase, bytes), "table allocation");
    m.bytes += bytes;
    double* cursor = m.tableBase;
    auto upload = [&](const std::vector<double>& v) {
        double* p = cursor; cursor += v.size();
        check(cudaMemcpy(p, v.data(), v.size() * sizeof(double), cudaMemcpyHostToDevice), "table upload");
        return static_cast<const double*>(p);
    };
    m.table.elements = upload(t.elements); m.table.f = upload(t.f); m.table.inertEnergy = upload(t.inertEnergy); m.table.values = upload(t.values);
    int* ic = reinterpret_cast<int*>(reinterpret_cast<unsigned long long*>(cursor) + 3);  // three unused slots (the counts are in the report)
    check(cudaMemcpy(ic, t.inert.data(), t.inert.size() * sizeof(int), cudaMemcpyHostToDevice), "table upload");
    m.table.inert = ic; m.outside = ic + t.inert.size();
    m.table.nf = static_cast<int>(t.f.size()); m.table.nInert = static_cast<int>(t.inert.size()); m.table.nT = t.nT; m.table.nRho = t.nRho;
    m.table.tMin = t.tMin; m.table.tMax = t.tMax; m.table.lnRhoMin = t.lnRhoMin; m.table.lnRhoMax = t.lnRhoMax;
}
ProjectionCounts Solver::project() {
    auto& m = *impl_;
    if(!m.tableBase) throw std::logic_error("device step: no equilibrium table.");
    if(m.ns != 10) throw std::logic_error("device step: Table A is built for 10 species.");
    check(cudaMemsetAsync(m.counts, 0, 3 * sizeof(unsigned long long), m.main), "counts");
    m.resetStatus();
    const int blocks = m.blocks(m.N);
    if(m.nt == 0) projectKernel<10, 0><<<blocks, kBlock, 0, m.main>>>(m.U[0], m.P[0], m.K[0], m.table, m.F, m.counts, m.outside);
    else projectKernel<10, 2><<<blocks, kBlock, 0, m.main>>>(m.U[0], m.P[0], m.K[0], m.table, m.F, m.counts, m.outside);
    m.status(kReportCounts + 3);
    const unsigned long long* c = m.hostReport + kReportCounts;
    return ProjectionCounts{c[0], c[1], c[2]};
}
std::vector<int> Solver::outsideCells() const {
    const auto& m = *impl_;
    std::vector<int> flags(m.N), out;
    if(!m.outside) return out;
    check(cudaMemcpy(flags.data(), m.outside, m.N * sizeof(int), cudaMemcpyDeviceToHost), "outside");
    ++impl_->other.deviceToHost; ++impl_->other.pageable; ++impl_->other.hostLoops;
    for(int q = 0; q < m.N; ++q) if(flags[q]) out.push_back(q);
    return out;
}
const Accounting& Solver::accounting() const { return impl_->acc; }
void Solver::downloadTemperature(std::vector<double>& temperature) const {
    temperature.resize(impl_->N);
    check(cudaMemcpy(temperature.data(), impl_->F.T, temperature.size() * sizeof(double), cudaMemcpyDeviceToHost), "download");
    ++impl_->other.deviceToHost; ++impl_->other.pageable;
}
double Solver::time() const { return impl_->time; }
std::uint64_t Solver::steps() const { return impl_->steps; }
std::uint64_t Solver::rejected() const { return impl_->rejected; }
std::size_t Solver::deviceBytes() const { return impl_->bytes; }
Traffic Solver::stepTraffic() const { return impl_->traffic; }
Traffic Solver::otherTraffic() const { return impl_->other; }
void Solver::setTestHooks(bool serialStages, std::uint64_t rejectFirstStageAt) {
    impl_->serialStages = serialStages;
    impl_->forceReject = rejectFirstStageAt;
}
void Solver::setProfiling(bool on) { impl_->profiling = on; impl_->profile.clear(); }
std::string Solver::profile() const {
    std::ostringstream out;
    double total = 0;
    for(const auto& [name, e] : impl_->profile) total += e.first;
    for(const auto& [name, e] : impl_->profile)
        out << "  " << name << ": " << e.first << " ms over " << e.second << " launches (" << 100 * e.first / total << "%)\n";
    return out.str();
}
std::string Solver::deviceName() {
    cudaDeviceProp p{};
    check(cudaGetDeviceProperties(&p, 0), "properties");
    std::ostringstream out;
    out << p.name << ", sm_" << p.major << p.minor << ", " << p.multiProcessorCount << " SMs, " << (p.totalGlobalMem >> 20) << " MiB";
    return out.str();
}
}  // namespace crucible::gpu
