// Check E2 of the evaluation at the end of a run (docs/evidence/EVALUATION.md, section 7), registered before this
// file was written: the shared ledger's identities on the evaluation's elements, over 200 random windows of 1 to 50
// samples of 1 to 20 rings each, with a random liquid element, power in, wall heat and storage. No Flow: the rings
// and the running totals are synthetic, the medium three constant-cp species (H2, O2, H2O). NOT BUILT tonight.
#include "core/evaluation.hpp"
#include "core/medium.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <random>
#include <vector>

using namespace crucible;

namespace {
int failures = 0;
void check(const char* name, double value, double bar, const char* tag = "E2") {
  const bool ok = value <= bar;  // NaN fails
  std::printf("%s %-3s %-66s %.3e (bar %.0e)\n", ok ? "PASS" : "FAIL", tag, name, value, bar);
  if (!ok) ++failures;
}
// The larger of two, NaN if either is (std::max would drop a NaN in its second argument).
double worse(double w, double v) { return std::isfinite(w) && std::isfinite(v) ? std::max(w, v) : std::nan(""); }
Medium hoMedium() {
  // cp = 3.5 R for each; h(0) from the NASA a5 term: 0 for H2 and O2, about -241.8 kJ/mol for H2O.
  auto species = [](const char* name, double molar, double a5) {
    Species s;
    s.name = name;
    s.molarMass = molar;
    s.low = {3.5, 0, 0, 0, 0, a5, 0};
    s.high = s.low;
    return s;
  };
  return Medium({species("H2", 2.016, 0), species("O2", 31.998, 0), species("H2O", 18.015, -29084)});
}
// The lines of two ledgers apart, over a scale.
double apart(const ledger::Ledger& a, const ledger::Ledger& b, double scale) {
  const double x[] = {a.massFlow - b.massFlow, a.thrust - b.thrust, a.availablePower - b.availablePower, a.jetPower - b.jetPower,
                      a.unmixed - b.unmixed, a.bound - b.bound, a.thermal - b.thermal, a.turbulent - b.turbulent,
                      a.liquid - b.liquid, a.transverse - b.transverse, a.nonUniform - b.nonUniform, a.wallHeat - b.wallHeat,
                      a.storage - b.storage, a.pressureCredit - b.pressureCredit, a.residual - b.residual};
  // The mass flow and the thrust relative to their own size, the lines to the scale.
  const double own[] = {std::fabs(b.massFlow), std::fabs(b.thrust) + 1};
  double worst = 0;
  for (std::size_t k = 0; k < std::size(x); ++k) worst = worse(worst, std::fabs(x[k]) / (k < 2 ? own[k] : scale));
  return worst;
}
}  // namespace

int main() {
  const Medium medium = hoMedium();
  std::mt19937_64 rng(20261129);
  auto u = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
  double kinetic = 0, jet = 0, residual = 0, energy = 0, mass = 0, thrust = 0, same = 0, lowest = 0;
  double massB = 0, thrustB = 0;  // E2b (registered after E2's first run): the reference on the records' own periods
  for (int set = 0; set < 200; ++set) {
    evaluation::Setup setup;
    setup.medium = &medium;
    const double fh = u(0.05, 0.95);
    setup.supplies = {{u(0.1, 1.0), u(-1e6, 1e6), {fh, 1 - fh, 0}}};
    setup.liquidComposition = {0, 1, 0};
    setup.chamberFlow = u(1, 5);
    setup.inletFlow = u(1, 5);
    evaluation::Totals start, totals;
    start.time = u(0, 1);
    totals = start;
    const int samples = std::min(50, 1 + static_cast<int>(u(0, 50)));
    std::vector<evaluation::Record> window;
    double massIntegral = 0, thrustIntegral = 0, energyIntegral = 0;
    double massRecorded = 0, thrustRecorded = 0, previous = start.time;
    for (int k = 0; k < samples; ++k) {
      const double period = u(1e-6, 2e-5);
      totals.time += period;
      const double recorded = totals.time - previous;  // the period as the evaluation takes it
      previous = totals.time;
      totals.outletMass += u(0, 1) * period;
      totals.inletEnergy += u(0, 1e7) * period;
      totals.outletEnergy += u(0, 1e7) * period;
      totals.wallHeat += u(-1e5, 1e5) * period;
      totals.gasEnergy += u(-1e5, 1e5) * period;
      evaluation::Record r;
      r.totals = totals;
      const int rings = std::min(20, 1 + static_cast<int>(u(0, 20)));
      for (int j = 0; j < rings; ++j) {
        evaluation::Ring g;
        g.massFlow = u(1e-3, 1);
        g.axialVelocity = u(-5000, 5000);
        g.transverseSpeed = u(0, 2000);
        g.pressureForce = u(0, 1e4);
        g.deadEnthalpy = u(-1.3e7, 0);
        g.zeroEnthalpy = g.deadEnthalpy + u(0, 1e6);
        g.enthalpy = g.zeroEnthalpy + u(0, 5e6);
        g.turbulentEnthalpy = u(0, 1e5);
        massIntegral += period * g.massFlow;
        thrustIntegral += period * (g.massFlow * g.axialVelocity + g.pressureForce);
        massRecorded += recorded * g.massFlow;
        thrustRecorded += recorded * (g.massFlow * g.axialVelocity + g.pressureForce);
        energyIntegral += period * g.massFlow *
                          (g.enthalpy + g.turbulentEnthalpy + 0.5 * (g.axialVelocity * g.axialVelocity + g.transverseSpeed * g.transverseSpeed));
        r.rings.push_back(g);
      }
      r.thrust = u(1e3, 2e3);
      r.cstar = u(1e3, 2e3);
      window.push_back(r);
    }
    // The liquid over the window: in and out, as changes of the last sample's running totals.
    const double span = window.back().totals.time - start.time, gasIn = setup.supplies[0].massFlow;
    const double liquidIn = u(0, 6) * gasIn * span, liquidOut = u(0, 0.1) * massIntegral, ul = u(0, 200);
    const double energyOut = liquidOut * (u(-1.3e7, 1e6) + 0.5 * ul * ul);
    evaluation::Totals& last = window.back().totals;
    last.injectedMass += liquidIn;
    last.injectedEnergy += liquidIn * u(-4e6, -3e6);
    last.outflowMass += liquidOut;
    last.outflowMomentum += liquidOut * ul;
    last.outflowEnergy += energyOut;
    last.liquidEnergy += u(-1e3, 1e3);
    last.wallLoss += u(0, 10) * span;

    const evaluation::Result res = evaluation::evaluate(start, window, setup);
    const ledger::Ledger& l = res.ledger;
    const double momentumPower = 0.5 * l.momentumFlow * l.momentumFlow / l.massFlow;
    const double scale = std::fabs(l.availablePower) + l.kineticPower + l.jetPower + std::fabs(l.unmixed) + l.bound + l.thermal +
                         l.turbulent + std::fabs(l.liquid) + std::fabs(l.wallHeat) + std::fabs(l.storage) + std::fabs(l.pressureCredit);
    kinetic = worse(kinetic, std::fabs(l.kineticPower - (momentumPower + l.nonUniform + l.transverse)) / scale);
    jet = worse(jet, std::fabs(l.jetPower - (momentumPower + l.pressureCredit)) / scale);
    const double closed = l.availablePower - l.jetPower -
                          (l.unmixed + l.bound + l.thermal + l.turbulent + l.liquid + l.transverse + l.nonUniform + l.wallHeat + l.storage) +
                          l.pressureCredit;
    residual = worse(residual, std::fabs(l.residual - closed) / scale);
    energy = worse(energy, std::fabs(ledger::totalEnergyFlow(res.inputs) - (energyIntegral + energyOut) / span) / scale);
    mass = worse(mass, std::fabs(l.massFlow / ((massIntegral + liquidOut) / span) - 1));
    thrust = worse(thrust, std::fabs(l.thrust - (thrustIntegral + liquidOut * ul) / span) /
                                  (std::fabs(thrustIntegral / span) + liquidOut * ul / span + 1));
    massB = worse(massB, std::fabs(l.massFlow / ((massRecorded + liquidOut) / span) - 1));
    thrustB = worse(thrustB, std::fabs(l.thrust - (thrustRecorded + liquidOut * ul) / span) /
                                 (std::fabs(thrustRecorded / span) + liquidOut * ul / span + 1));
    lowest = -worse(worse(-lowest, -l.nonUniform / l.kineticPower), -l.transverse / l.kineticPower);

    // A window of identical samples gives the ledger of one sample.
    {
      std::vector<evaluation::Record> copies, one;
      evaluation::Totals t = start, step;
      step.outletMass = 0.3, step.wallHeat = -2e3, step.gasEnergy = 50;
      const double period = 1e-5;
      for (int k = 0; k < samples; ++k) {
        t.time += period, t.outletMass += step.outletMass * period, t.wallHeat += step.wallHeat * period, t.gasEnergy += step.gasEnergy * period;
        evaluation::Record r = window.front();
        r.totals = t;
        copies.push_back(r);
        if (k == 0) one.push_back(r);
      }
      const ledger::Ledger a = evaluation::evaluate(start, copies, setup).ledger, b = evaluation::evaluate(start, one, setup).ledger;
      same = worse(same, apart(a, b, std::fabs(b.availablePower) + b.kineticPower + b.jetPower + b.thermal + 1));
    }
  }
  check("kinetic identity, worst of 200 windows, of the scale", kinetic, 1e-12);
  check("jet identity", jet, 1e-12);
  check("the residual is P_av less every line (liquid included) plus the credit", residual, 1e-12);
  check("totalEnergyFlow against the rings' weighted total energy plus the liquid's", energy, 1e-12);
  check("mass flow against the time mean of the samples' sums plus the liquid", mass, 1e-12);
  check("thrust against the time mean of the samples' sums plus the liquid", thrust, 1e-12);
  check("mass flow, the reference on the records' own periods", massB, 1e-12, "E2b");
  check("thrust, the reference on the records' own periods", thrustB, 1e-12, "E2b");
  check("identical samples against one sample, every line", same, 1e-12);
  check("lowest non-uniform or transverse, of the kinetic power (minus)", -lowest, 1e-12);
  std::printf("%d failed\n", failures);
  return failures ? 1 : 0;
}
