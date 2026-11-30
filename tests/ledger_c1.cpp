// Check L4 of the shared performance ledger (docs/LEDGER.md, section 6): the ledger on the settled C1 chamber
// (tests/c1_eqtt.hpp: premixed H2/O2 at O/F 5, 0.4 kg/s, Table A's local equilibrium, SST, 600 K walls).
// Usage: CRUCIBLE_EQ_TABLE=<Table A> crucible_ledger_c1 [end time s = 8e-3] [nz = 64] [nr = 12] [threads = 1]
// The period mean is taken over the run's last millisecond. Needs the table, so it is not a ctest.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "adapters/reacting_flow.hpp"
#include "core/equilibrium_table.hpp"
#include "core/evaluation.hpp"
#include "core/ledger.hpp"
#include "tests/c1_eqtt.hpp"

using namespace crucible;

int main(int argc, char** argv) {
  const double end = argc > 1 ? std::atof(argv[1]) : 8e-3;
  const int nz = argc > 2 ? std::atoi(argv[2]) : 64, nr = argc > 3 ? std::atoi(argv[3]) : 12;
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  const double window = 1e-3;
  const char* path = std::getenv("CRUCIBLE_EQ_TABLE");
  if (!path) throw std::runtime_error("crucible_ledger_c1 needs CRUCIBLE_EQ_TABLE (Table A's file)");
  const EquilibriumTable table = EquilibriumTable::load(path);
  thermo::ReactionSource source("h2o2.yaml");
  const Definition d = c1_eqtt::c1eqtt(source, nz, nr);
  Flow flow(d);
  thermo::ReactingFlow reacting(flow, "h2o2.yaml", threads, 1e-6, 1e-12, thermo::Chemistry::LocalEquilibrium);
  reacting.useEquilibriumTable(table, 0);
  std::printf("C1 eqtt %dx%d to %.4g s, %d thread(s); table %s\n", nz, nr, end, threads, table.provenance.c_str());
  Measurements before{};
  bool marked = false;
  double nextPrint = 1e-3;
  while (flow.time() < end) {
    const double target = !marked ? end - window : end;
    reacting.step(target - flow.time());
    if (!marked && flow.time() >= end - window) {
      before = flow.measurements();
      marked = true;
    }
    if (flow.time() >= nextPrint) {
      const Measurements m = flow.measurements();
      std::printf("t %.4e s  p_inj %.6e Pa  mdot_out %.6e kg/s  F %.6e N  steps %llu\n", m.time, m.injectorPressure, m.outletMassFlow,
                  m.deviceThrust, static_cast<unsigned long long>(m.steps));
      std::fflush(stdout);
      nextPrint += 1e-3;
    }
  }
  const Measurements now = flow.measurements();
  const Measurements mean = periodMean(now, before);
  const double storage = (now.energy - before.energy) / (now.time - before.time);
  std::printf("period mean over (%.6e, %.6e] s: outlet mass flow %.9e kg/s, outlet momentum flow with pressure %.9e N, "
              "supply %.9e kg/s, wall heat into the gas %.6e W, storage %.6e W\n",
              before.time, now.time, mean.outletMassFlow, mean.outletMomentumFlux, mean.supplyMassFlow, mean.wallHeatFlow, storage);
  int failures = 0;
  // L4 (cell values, kept for the record, not judged again) and L4b (extrapolated to the exit face, judged).
  for (const bool atFace : {false, true}) {
    ledger::Inputs in = ledger::ofChamber(flow, mean, storage, atFace);
    for (ledger::Element& e : in.elements) e.turbulentEnthalpy = 0;  // L4 and L4b as they were registered: no turbulent line
    const ledger::Ledger l = ledger::evaluate(in);
    const char* tag = atFace ? "L4b" : "L4";
    std::printf("--- elements %s\n", atFace ? "at the exit face (L4b)" : "at the last cells (L4)");
    std::fputs(ledger::table(l).c_str(), stdout);
    std::printf("eta %.6f\n", l.efficiency);
    auto check = [&](const char* name, double value) {
      const bool ok = value <= 0.01;
      std::printf("%s %s %-52s %.4e (bar 1.0e-02)\n", ok ? "PASS" : "FAIL", tag, name, value);
      if (!ok && atFace) ++failures;
    };
    check("mass flow, elements against the booked outlet", std::fabs(l.massFlow / mean.outletMassFlow - 1));
    check("vacuum thrust at the exit, elements against booked", std::fabs(l.thrust / mean.outletMomentumFlux - 1));
    check("residual over the available power", std::fabs(l.residual / l.availablePower));
  }
  // L4c (LEDGER.md, registered 29 November before this was written): the exit-face elements with the turbulent line,
  // and the elements' total energy flow against the engine's booked outlet energy flow.
  {
    const ledger::Inputs in = ledger::ofChamber(flow, mean, storage, true);
    const ledger::Ledger l = ledger::evaluate(in);
    const double span = now.time - before.time, available = l.availablePower;
    const double efflux = ledger::totalEnergyFlow(in);
    const double igniter = (now.igniterEnergy - before.igniterEnergy) / span;
    // The power in as the ledger takes it (the supplies' total enthalpy flow at their present opening, and the igniter).
    const double supplied = available + mean.supplyMassFlow * in.enthalpyZero;
    std::printf("--- elements at the exit face with the turbulent line (L4c)\n");
    std::fputs(ledger::table(l).c_str(), stdout);
    std::printf("eta %.6f; turbulent line %.6e W (%.4f %% of the available power)\n", l.efficiency, l.turbulent, 100 * l.turbulent / available);
    std::printf("energy flows over the window [W]: the elements' total %.9e, booked outlet %.9e; booked inlet %.9e + igniter %.6e, "
                "the ledger's power in %.9e; wall heat into the gas %.6e; storage %.6e\n",
                efflux, mean.outletEnergyFlow, mean.inletEnergyFlow, igniter, supplied, mean.wallHeatFlow, storage);
    std::printf("reported, over the available power: the supply side (booked inlet + igniter - the ledger's power in) %.4e; the booked "
                "budget's closure (inlet + igniter + wall heat - outlet - storage) %.4e\n",
                (mean.inletEnergyFlow + igniter - supplied) / available,
                (mean.inletEnergyFlow + igniter + mean.wallHeatFlow - mean.outletEnergyFlow - storage) / available);
    std::printf("booked sources as mean powers over the window [W]: turbulence correction %.6e, clipped rho k %.6e, prescribed rho k %.6e\n",
                (now.correctionEnergy - before.correctionEnergy) / span, (now.clippedTurbulentEnergy - before.clippedTurbulentEnergy) / span,
                (now.prescribedTurbulentEnergy - before.prescribedTurbulentEnergy) / span);
    auto check = [&](const char* name, double value) {
      const bool ok = value <= 0.01;
      std::printf("%s L4c %-64s %.4e (bar 1.0e-02)\n", ok ? "PASS" : "FAIL", name, value);
      if (!ok) ++failures;
    };
    check("mass flow, elements against the booked outlet", std::fabs(l.massFlow / mean.outletMassFlow - 1));
    check("vacuum thrust at the exit, elements against booked", std::fabs(l.thrust / mean.outletMomentumFlux - 1));
    check("total energy flow, elements less booked outlet, over the available", std::fabs(efflux - mean.outletEnergyFlow) / available);
    check("residual over the available power, with the turbulent line", std::fabs(l.residual / available));
  }
  // E3 (docs/evidence/EVALUATION.md, registered before this was written): with no liquid, the evaluation over the
  // last millisecond, one record at the run's end, is ofChamber's: every line within 1e-12 of the available power,
  // and the mass flow, the thrust and eta within 1e-12 relative.
  {
    evaluation::Record r;
    r.totals = evaluation::gasTotals(now);
    auto every = [](std::size_t) { return true; };
    r.rings = evaluation::exitRings(flow, every, every, true);
    r.thrust = mean.deviceThrust;
    r.cstar = std::nan("");
    evaluation::Setup setup;
    setup.medium = &flow.medium();
    setup.supplies = evaluation::gasSupplies(flow);
    setup.chamberFlow = setup.inletFlow = mean.supplyMassFlow;
    setup.label = "C1, E3";
    const evaluation::Result e = evaluation::evaluate(evaluation::gasTotals(before), {r}, setup);
    const ledger::Ledger a = e.ledger, b = ledger::evaluate(ledger::ofChamber(flow, mean, storage, true));
    const double lines[] = {a.availablePower - b.availablePower, a.jetPower - b.jetPower, a.unmixed - b.unmixed, a.bound - b.bound,
                            a.thermal - b.thermal, a.turbulent - b.turbulent, a.liquid - b.liquid, a.transverse - b.transverse,
                            a.nonUniform - b.nonUniform, a.wallHeat - b.wallHeat, a.storage - b.storage,
                            a.pressureCredit - b.pressureCredit, a.residual - b.residual};
    // A NaN anywhere fails (std::fmax would drop it).
    double worst = 0;
    auto note = [&](double v) { worst = std::isfinite(v) && std::isfinite(worst) ? std::fmax(worst, v) : std::nan(""); };
    for (double v : lines) note(std::fabs(v) / std::fabs(b.availablePower));
    note(std::fabs(a.massFlow / b.massFlow - 1));
    note(std::fabs(a.thrust / b.thrust - 1));
    note(std::fabs(a.efficiency / b.efficiency - 1));
    std::fputs(evaluation::report(e).c_str(), stdout);
    const bool ok = worst <= 1e-12;  // NaN fails
    std::printf("%s E3 %-64s %.4e (bar 1.0e-12)\n", ok ? "PASS" : "FAIL", "the evaluation against ofChamber, worst line or ratio", worst);
    if (!ok) ++failures;
  }
  std::printf("%d failed\n", failures);
  return failures ? 1 : 0;
}
