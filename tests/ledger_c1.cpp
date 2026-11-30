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
    const ledger::Inputs in = ledger::ofChamber(flow, mean, storage, atFace);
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
  std::printf("%d failed\n", failures);
  return failures ? 1 : 0;
}
