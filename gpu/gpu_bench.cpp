// The device gas step's check G1 against the CPU Flow, and its benchmark (docs/evidence/GPU_PORT.md).
//
// The case: the C1 chamber of tests/step_cost.cpp (contour and supply copied from there), h2o2.yaml's species,
// inviscid with slip walls, the supply fully open from t = 0, and a flowing initial state: the quasi-1-D
// isentropic flow of complete-combustion products (H2O and H2 at O/F 5) at T0 3000 K and p0 2.8 MPa through
// the contour, with the frozen ratio of specific heats at T0, as Flow's Nozzle fill builds it. Frozen
// chemistry: the gas step alone.
//
// Usage:
//   crucible_gpu_bench check <nz> <nr> <steps> [viscous]   G1 (G2 with viscous): CPU Flow (1 thread) and device, free march
//   crucible_gpu_bench gpu <nz> <nr> <warm> <steps> <reps> [profile] [viscous]
//   crucible_gpu_bench cpu <nz> <nr> <warm> <steps> <threads> [viscous]
// viscous: h2o2.yaml's mixture-averaged transport, no-slip walls at 600 K (tests/step_cost.cpp's viscous case without SST).
// sst: the same with SST-2003 as tests/step_cost.cpp's viscous case (check G3); wallfn: with its wall functions (G4);
// cold: viscous with a 150 K slug below the transport floor (G2c); table: G1's case under Table A (G5; CRUCIBLE_EQ_TABLE).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "adapters/reacting_flow.hpp"
#include "adapters/reaction.hpp"
#include "core/equilibrium_table.hpp"
#include "core/flow.hpp"
#include "gpu/device_flow.hpp"
#include "gpu/device_solver.hpp"

using namespace crucible;

namespace {
// tests/step_cost.cpp's chamber geometry and supply (keep them equal).
constexpr double kPi = std::numbers::pi;
constexpr double kRt = 0.010, kRc = 0.025, kArc = 0.020, kBlend = 0.020;
const double kAlpha = 30 * kPi / 180, kTheta = 15 * kPi / 180, kEps = 10;
constexpr double kMixtureRatio = 5, kMassFlow = 0.4, kAmbientP = 1000, kAmbientT = 300;
constexpr double kT0 = 3000, kP0 = 2.8e6;

struct Geometry {
  std::vector<std::array<double, 2>> contour;
  double throat = 0;
};
Geometry geometry() {
  const double re = kRt * std::sqrt(kEps);
  const double z1 = -kArc * std::sin(kAlpha), r1 = kRt + kArc * (1 - std::cos(kAlpha));
  const double rb = kRc - kBlend * (1 - std::cos(kAlpha)), zb = z1 - (rb - r1) / std::tan(kAlpha);
  const double zc = zb - kBlend * std::sin(kAlpha);
  const double z2 = kArc * std::sin(kTheta), r2 = kRt + kArc * (1 - std::cos(kTheta));
  const double ze = z2 + (re - r2) / std::tan(kTheta);
  const double z0 = -ze;
  std::vector<std::array<double, 2>> c;
  auto add = [&](double z, double r) {
    if (c.empty() || z > c.back()[0] + 1e-12) c.push_back({z, r});
  };
  const int n = 400;
  add(z0, kRc);
  add(zc, kRc);
  for (int k = 1; k <= n; ++k) {
    double a = kAlpha * k / n;
    add(zc + kBlend * std::sin(a), kRc - kBlend + kBlend * std::cos(a));
  }
  add(z1, r1);
  for (int k = 1; k <= 2 * n; ++k) {
    double a = -kAlpha + (kAlpha + kTheta) * k / (2 * n);
    add(kArc * std::sin(a), kRt + kArc - kArc * std::cos(a));
  }
  add(ze, re);
  Geometry g;
  for (auto& p : c) g.contour.push_back({p[0] - z0, p[1]});
  g.throat = -z0;
  return g;
}

struct BenchCase {
  Definition definition;
  std::vector<Primitive> primitives;
  std::vector<double> fractions, guesses;
  bool sst = false;
};
BenchCase makeCase(int nz, int nr, bool viscous, bool sst = false, bool cold = false, bool wallFunctions = false) {
  thermo::ReactionSource source("h2o2.yaml");
  const auto geo = geometry();
  BenchCase out;
  Definition& d = out.definition;
  d.experiment = crucible::Case::Chamber;
  d.nz = nz;
  d.nr = nr;
  d.contour = geo.contour;
  d.species = source.medium().species();
  d.composition = source.massFractions("N2:1");
  d.backPressure = kAmbientP;
  d.ambientTemperature = kAmbientT;
  Supply s;
  s.outerRadius = kRc;
  s.massFlow = kMassFlow;
  s.totalTemperature = 300;
  auto h2 = source.massFractions("H2:1"), o2 = source.massFractions("O2:1");
  s.composition.resize(h2.size());
  for (std::size_t k = 0; k < h2.size(); ++k) s.composition[k] = (h2[k] + kMixtureRatio * o2[k]) / (1 + kMixtureRatio);
  s.opens = 0;
  s.ramp = 0;  // fully open from t = 0, no schedule event
  d.supplies = {s};
  if (viscous || sst) {  // tests/step_cost.cpp's viscous configuration (without SST unless sst): transport, no-slip walls at 600 K
    // G2c names the fits' lowest temperature (300 K), so that main's 80ee90d records a floor and holds the fits below it.
    d.transport = cold ? thermo::transportFits("h2o2.yaml", 300) : thermo::transportFits("h2o2.yaml");
    d.wallTemperature = 600;
  }
  if (sst) {  // tests/step_cost.cpp's turbulence: supply I 0.05 and viscosity ratio 10, its Spalart-Rumsey ambient
    d.turbulence.enabled = true;
    d.supplies[0].turbulenceIntensity = 0.05;
    d.supplies[0].viscosityRatio = 10;
    const Medium medium = d.medium();
    const auto y = d.composition;
    std::vector<double> diffusion(y.size()), work;
    const double a0 = medium.soundSpeed(kAmbientT, y.data()), rho0 = kAmbientP / (medium.gasConstant(y.data()) * kAmbientT);
    const double mu0 = medium.transport(kAmbientT, kAmbientP, y.data(), diffusion.data(), work).viscosity;
    d.turbulence.ambientK = 9e-9 * a0 * a0;
    d.turbulence.ambientOmega = 1e-6 * rho0 * a0 * a0 / mu0;
    d.turbulence.wallFunctions = wallFunctions;  // G4: Nichols and Nelson's law on the 600 K wall
  }
  // The flowing state: complete combustion at O/F 5 is 5 H2O + 3 H2 by moles.
  const auto y = source.massFractions("H2O:5, H2:3");
  const Medium medium = d.medium();
  const Mesh mesh(d);
  const double gasR = medium.gasConstant(y.data()), cv0 = medium.cv(kT0, y.data()), g = (cv0 + gasR) / cv0;
  const std::size_t cells = static_cast<std::size_t>(nz) * nr, ns = y.size();
  out.primitives.resize(cells);
  out.fractions.resize(cells * ns);
  out.guesses.resize(cells);
  for (int i = 0; i < nz; ++i) {
    const double radius = (mesh.radius[i] + mesh.radius[i + 1]) / 2;
    const double m = machFromArea(std::max(1.0, (radius / kRt) * (radius / kRt)), (i + 0.5) * mesh.dz > geo.throat, g);
    const double factor = 1 + (g - 1) * m * m / 2, t = kT0 / factor;
    Primitive base;
    base.p = kP0 / std::pow(factor, g / (g - 1));
    base.rho = base.p / (gasR * t);
    base.uz = m * std::sqrt(g * gasR * t);
    for (int j = 0; j < nr; ++j) {
      const auto q = mesh.index(i, j);
      auto w = base;
      w.ur = w.uz * mesh.cells[q].r / radius * (mesh.radius[i + 1] - mesh.radius[i]) / mesh.dz;
      out.primitives[q] = w;
      std::copy(y.begin(), y.end(), out.fractions.begin() + static_cast<std::ptrdiff_t>(q * ns));
      out.guesses[q] = w.p / (w.rho * medium.gasConstant(y.data()));  // Flow::setInitialState's temperature_
    }
  }
  if (cold) {
    // G2c: the first quarter of the columns refilled with the supply's premixed H2/O2 at 150 K (below the transport
    // fits' floor), at the isentropic state's local pressure and velocity.
    const auto& ys = d.supplies[0].composition;
    const double gasS = medium.gasConstant(ys.data());
    for (int i = 0; i < nz / 4; ++i)
      for (int j = 0; j < nr; ++j) {
        const auto q = mesh.index(i, j);
        out.primitives[q].rho = out.primitives[q].p / (gasS * 150.0);
        std::copy(ys.begin(), ys.end(), out.fractions.begin() + static_cast<std::ptrdiff_t>(q * ns));
        out.guesses[q] = out.primitives[q].p / (out.primitives[q].rho * medium.gasConstant(ys.data()));
      }
    double coldest = 1e300;
    for (double t : out.guesses) coldest = std::min(coldest, t);
    std::printf("G2c: transport floor %.3f K, coldest cell %.3f K\n", d.transport.floor, coldest);
  }
  out.sst = sst;
  return out;
}
// The flow's initial state; with SST, tests/step_cost.cpp's k = 3/2 (0.05 |u|)^2 + ambient k and omega = rho k / (10 mu).
void initialise(Flow& flow, const BenchCase& c) {
  flow.setInitialState(c.primitives, c.fractions);
  if (!c.sst) return;
  const Medium medium = c.definition.medium();
  const std::size_t cells = c.primitives.size(), ns = medium.size();
  std::vector<double> kOmega(2 * cells), diffusion(ns), work;
  for (std::size_t q = 0; q < cells; ++q) {
    const auto& w = c.primitives[q];
    const double mu = medium.transport(c.guesses[q], w.p, c.fractions.data() + q * ns, diffusion.data(), work).viscosity;
    const double k = 1.5 * std::pow(0.05 * std::hypot(w.uz, w.ur), 2) + c.definition.turbulence.ambientK;
    kOmega[2 * q] = k;
    kOmega[2 * q + 1] = w.rho * k / (10 * mu);
  }
  flow.setTurbulence(kOmega);
}

double since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// G1's measure: the largest field-scaled difference, per component and overall.
struct Difference {
  double bulk[4]{}, species{}, turbulence[2]{}, all{};
  std::size_t identical{};
};
Difference compare(const Flow& cpu, const gpu::Solver& device) {
  std::vector<double> u, p;
  device.download(u, p);
  const auto& cu = cpu.state();
  const auto& cp = cpu.partialDensities();
  const std::size_t N = cu.size(), ns = cp.size() / N;
  Difference d;
  double scale[4]{}, rhoMax = 0;
  for (std::size_t q = 0; q < N; ++q) {
    for (int k = 0; k < 4; ++k) scale[k] = std::max(scale[k], std::abs(cu[q][k]));
    rhoMax = std::max(rhoMax, std::abs(cu[q][0]));
  }
  for (std::size_t q = 0; q < N; ++q) {
    bool same = true;
    for (int k = 0; k < 4; ++k) {
      const double g = u[k * N + q], c = cu[q][k];
      d.bulk[k] = std::max(d.bulk[k], std::abs(g - c) / scale[k]);
      same = same && std::memcmp(&g, &c, sizeof g) == 0;
    }
    for (std::size_t k = 0; k < ns; ++k) {
      const double g = p[k * N + q], c = cp[q * ns + k];
      d.species = std::max(d.species, std::abs(g - c) / rhoMax);
      same = same && std::memcmp(&g, &c, sizeof g) == 0;
    }
    d.identical += same;
  }
  std::vector<double> t;
  device.downloadTurbulence(t);
  const auto& ct = cpu.turbulence();
  if (!t.empty()) {
    double tscale[2]{};
    for (std::size_t q = 0; q < N; ++q) for (int k = 0; k < 2; ++k) tscale[k] = std::max(tscale[k], std::abs(ct[2 * q + k]));
    std::size_t same = 0;
    for (std::size_t q = 0; q < N; ++q) {
      bool equal = true;
      for (int k = 0; k < 2; ++k) {
        const double g = t[k * N + q], c = ct[2 * q + k];
        d.turbulence[k] = std::max(d.turbulence[k], std::abs(g - c) / tscale[k]);
        equal = equal && std::memcmp(&g, &c, sizeof g) == 0;
      }
      same += equal;
    }
    d.identical = std::min(d.identical, same);  // a lower bound on the cells equal in all 16 values
  }
  d.all = std::max({d.bulk[0], d.bulk[1], d.bulk[2], d.bulk[3], d.species, d.turbulence[0], d.turbulence[1]});
  return d;
}

int check(int nz, int nr, int steps, bool viscous, bool sst, bool cold, bool wallFunctions) {
  sst = sst || wallFunctions;
  BenchCase c = makeCase(nz, nr, viscous || cold, sst, cold, wallFunctions);
  Flow cpu(c.definition);
  initialise(cpu, c);
  gpu::Solver device(gpu::setupFrom(cpu, c.guesses));
  std::printf("%s %dx%d (%zu cells) on %s, device memory %.1f MiB\n", wallFunctions ? "G4 (wall functions)" : sst ? "G3 (SST)" : cold ? "G2c (cold)" : viscous ? "G2 (transport)" : "G1", nz, nr, cpu.state().size(), gpu::Solver::deviceName().c_str(),
              device.deviceBytes() / 1048576.0);
  std::printf("%5s %12s %12s %10s %10s %10s %10s %10s %10s %10s %9s %s\n", "n", "t cpu [s]", "dt cpu [s]", "dt rel", "t rel", "D rho",
              "D rho uz", "D rho ur", "D E", "D Y", "identical", "verdict");
  bool pass = true;
  for (int n = 1; n <= steps; ++n) {
    const double a = cpu.step(), b = device.step(std::numeric_limits<double>::infinity());
    if (n == 1 || n == 10 || n == 100 || n == steps || n % 50 == 0) {
      const auto d = compare(cpu, device);
      const double trel = std::abs(device.time() - cpu.time()) / cpu.time();
      const bool judged = n == 1 || n == 10 || n == 100;
      const bool ok = d.all <= 1e-13 * n && trel <= 1e-13 * n;
      if (judged) pass = pass && ok;
      std::printf("%5d %12.6e %12.6e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %9.4f %s", n, cpu.time(), a, std::abs(b - a) / a, trel,
                  d.bulk[0], d.bulk[1], d.bulk[2], d.bulk[3], d.species, double(d.identical) / cpu.state().size(),
                  judged ? (ok ? "PASS" : "FAIL") : "-");
      if (sst) std::printf("  D rho k %.3e, D rho omega %.3e", d.turbulence[0], d.turbulence[1]);
      std::printf("\n");
      std::fflush(stdout);
    }
  }
  std::printf("%s %dx%d: %s (bound D(n) <= 1e-13 n at n = 1, 10, 100); cpu rejected %llu, device rejected %llu\n", wallFunctions ? "G4" : sst ? "G3" : cold ? "G2c" : viscous ? "G2" : "G1", nz, nr,
              pass ? "PASS" : "FAIL", static_cast<unsigned long long>(cpu.measurements().rejectedSteps),
              static_cast<unsigned long long>(device.rejected()));
  return pass ? 0 : 1;
}

// G5: Table A's lookup on the device against ReactingFlow's table path (LocalEquilibrium, audit 0), on G1's case.
int checkTable(int nz, int nr, int steps) {
  const char* path = std::getenv("CRUCIBLE_EQ_TABLE");
  if (!path) throw std::runtime_error("G5 needs CRUCIBLE_EQ_TABLE (Table A for h2o2.yaml).");
  const auto table = EquilibriumTable::load(path);
  std::printf("G5 table %s: %s\n", path, table.provenance.c_str());
  BenchCase c = makeCase(nz, nr, false);
  Flow cpu(c.definition);
  initialise(cpu, c);
  gpu::Solver device(gpu::setupFrom(cpu, c.guesses));
  device.useEquilibriumTable(gpu::tableFrom(table, cpu));
  thermo::ReactingFlow reacting(cpu, "h2o2.yaml", 1, 1e-6, 1e-12, thermo::Chemistry::LocalEquilibrium);
  reacting.useEquilibriumTable(table, 0);
  std::printf("G5 (Table A) %dx%d (%zu cells) on %s, device memory %.1f MiB\n", nz, nr, cpu.state().size(), gpu::Solver::deviceName().c_str(),
              device.deviceBytes() / 1048576.0);
  std::printf("%5s %12s %10s %10s %10s %10s %10s %10s %10s %9s %10s %10s %10s %s\n", "n", "t cpu [s]", "t rel", "D rho", "D rho uz", "D rho ur", "D E",
              "D Y", "D all", "identical", "dev table", "dev clamp", "dev out", "verdict");
  bool pass = true;
  std::uint64_t outsideDevice = 0;
  for (int n = 1; n <= steps; ++n) {
    reacting.step();
    device.step(std::numeric_limits<double>::infinity());
    const auto counts = device.project();
    outsideDevice += counts.outside;
    if (n == 1 || n == 10 || n == 100 || n == steps || n % 50 == 0) {
      const auto d = compare(cpu, device);
      const double trel = std::abs(device.time() - cpu.time()) / cpu.time();
      const bool judged = n == 1 || n == 10 || n == 100;
      const bool ok = d.all <= 1e-13 * n && trel <= 1e-13 * n;
      if (judged) pass = pass && ok;
      std::printf("%5d %12.6e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e %9.4f %10llu %10llu %10llu %s\n", n, cpu.time(), trel, d.bulk[0], d.bulk[1],
                  d.bulk[2], d.bulk[3], d.species, d.all, double(d.identical) / cpu.state().size(), static_cast<unsigned long long>(counts.table),
                  static_cast<unsigned long long>(counts.clamped), static_cast<unsigned long long>(counts.outside), judged ? (ok ? "PASS" : "FAIL") : "-");
      std::fflush(stdout);
    }
  }
  const auto fallbacks = reacting.stats().tableFallbacks;
  const bool judgeable = outsideDevice == 0 && fallbacks == 0;
  std::printf("G5 %dx%d: %s (bound D(n) <= 1e-13 n at n = 1, 10, 100); cells outside the table: device %llu, cpu fallbacks %llu\n", nz, nr,
              !judgeable ? "NOT JUDGED (cells left the table)" : pass ? "PASS" : "FAIL", static_cast<unsigned long long>(outsideDevice),
              static_cast<unsigned long long>(fallbacks));
  return judgeable && pass ? 0 : 1;
}

int benchGpu(int nz, int nr, int warm, int steps, int reps, bool profile, bool viscous, bool sst) {
  BenchCase c = makeCase(nz, nr, viscous, sst);
  Flow cpu(c.definition);
  initialise(cpu, c);
  gpu::Solver device(gpu::setupFrom(cpu, c.guesses));
  const std::size_t cells = cpu.state().size();
  std::printf("gpu %dx%d (%zu cells) on %s, device memory %.1f MiB (%.0f B per cell)\n", nz, nr, cells, gpu::Solver::deviceName().c_str(),
              device.deviceBytes() / 1048576.0, double(device.deviceBytes()) / cells);
  for (int i = 0; i < warm; ++i) device.step(std::numeric_limits<double>::infinity());
  for (int r = 0; r < reps; ++r) {
    const double sim0 = device.time();
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < steps; ++i) device.step(std::numeric_limits<double>::infinity());
    const double wall = since(t0);
    std::printf("gpu %dx%d rep %d: %d steps, mean dt %.4e s, wall/step %.4e s, cell updates/s %.4e\n", nz, nr, r, steps,
                (device.time() - sim0) / steps, wall / steps, double(cells) * steps / wall);
    std::fflush(stdout);
  }
  if (profile) {
    device.setProfiling(true);
    for (int i = 0; i < steps; ++i) device.step(std::numeric_limits<double>::infinity());
    std::printf("profile over %d steps (serialised, each kernel group timed alone):\n%s", steps, device.profile().c_str());
  }
  std::printf("device rejected %llu\n", static_cast<unsigned long long>(device.rejected()));
  return 0;
}

int benchCpu(int nz, int nr, int warm, int steps, int threads, bool viscous, bool sst) {
  BenchCase c = makeCase(nz, nr, viscous, sst);
  Flow flow(c.definition);
  initialise(flow, c);
  flow.setThreads(threads);
  const std::size_t cells = flow.state().size();
  for (int i = 0; i < warm; ++i) flow.step();
  const double sim0 = flow.time();
  const auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < steps; ++i) flow.step();
  const double wall = since(t0);
  std::printf("cpu %dx%d (%zu cells) threads %d: %d steps, mean dt %.4e s, wall/step %.4e s, cell updates/s %.4e\n", nz, nr, cells,
              flow.threads(), steps, (flow.time() - sim0) / steps, wall / steps, double(cells) * steps / wall);
  return 0;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "";
    auto flag = [&](int from, const char* name) {
      for (int a = from; a < argc; ++a)
        if (std::string(argv[a]) == name) return true;
      return false;
    };
    if (mode == "check" && argc >= 5 && flag(5, "table")) return checkTable(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]));
    if (mode == "check" && argc >= 5) return check(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), flag(5, "viscous"), flag(5, "sst"), flag(5, "cold"), flag(5, "wallfn"));
    if (mode == "gpu" && argc >= 7)
      return benchGpu(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), std::atoi(argv[5]), std::atoi(argv[6]), flag(7, "profile"),
                      flag(7, "viscous"), flag(7, "sst"));
    if (mode == "cpu" && argc >= 7)
      return benchCpu(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), std::atoi(argv[5]), std::atoi(argv[6]), flag(7, "viscous"), flag(7, "sst"));
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  std::fprintf(stderr,
               "usage: %s check <nz> <nr> <steps> [viscous | cold | sst | wallfn | table] | gpu <nz> <nr> <warm> <steps> <reps> [profile] [viscous | sst] | "
               "cpu <nz> <nr> <warm> <steps> <threads> [viscous | sst]\n",
               argv[0]);
  return 2;
}
