// Gates B2' and B3' of docs/evidence/TABLE_ALL.md section 5 (stated 29 November 2026 before this code was built or
// run): a Table B file against direct CVODES on the CVODES updates' start states that tier 1 dumped (FALLBACKDUMP).
// For each dumped row of the chosen reasons, the table's ManifoldRuntime::advance over the row's dt either places
// it (Cause::Table) or refuses it by a cause; a placed state is also integrated by ReactionStep at tier 1's
// tolerances (rtol 1e-6, atol 1e-12) over the same dt, and the two end states are compared:
//   B2': the share of the rows the table places, against 90%;
//   B3': over the placed rows, |T_table - T_CVODES| <= 3 K and max_k |Y_table - Y_CVODES| <= 0.01 (Table B's E2 bars).
// The refusals are reported by cause. NOT BUILT when written (backhouse closed for its disk repair).
//
// Usage: crucible_table_dump_replay <table.bin> <mechanism> <reasons, comma separated (ReactingFlow's FallbackReason
//        numbers; "all")> <dump.csv> [more dumps...]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "adapters/reacting_flow.hpp"
#include "adapters/reaction.hpp"
#include "core/manifold_runtime.hpp"
#include "core/manifold_table.hpp"

using namespace crucible;

int main(int argc, char** argv) {
  if (argc < 5) {
    std::fprintf(stderr, "usage: %s <table.bin> <mechanism> <reasons|all> <dump.csv> [...]\n", argv[0]);
    return 2;
  }
  try {
    const ManifoldTable table = ManifoldTable::load(argv[1]);
    thermo::ReactionSource source(argv[2]);
    const Medium medium = source.medium();
    const std::size_t ns = source.nSpecies(), ne = source.nElements();
    // The species' element mass fractions, as ReactingFlow::useManifoldTable builds them.
    std::size_t eH = ne, eO = ne, eN = ne;
    for (std::size_t m = 0; m < ne; ++m) {
      const auto name = source.elementName(m);
      if (name == "H") eH = m;
      else if (name == "O") eO = m;
      else if (name == "N") eN = m;
    }
    std::vector<ManifoldRuntime::Elements> elements(ns);
    std::vector<double> unit(ns, 0.0);
    for (std::size_t k = 0; k < ns; ++k) {
      unit[k] = 1;
      const auto z = source.elementMassFractions(unit.data());
      elements[k] = {z[eH], z[eO], eN < ne ? z[eN] : 0.0};
      unit[k] = 0;
    }
    const ManifoldRuntime runtime(table, medium, elements);
    auto work = runtime.work();
    thermo::ReactionStep step(source, 1e-6, 1e-12);
    std::vector<int> reasons;
    const bool all = std::string(argv[3]) == "all";
    if (!all) {
      std::stringstream list(argv[3]);
      for (std::string item; std::getline(list, item, ',');) reasons.push_back(std::atoi(item.c_str()));
    }
    constexpr auto kCauses = static_cast<std::size_t>(ManifoldRuntime::Cause::Count);
    std::vector<long> byCause(kCauses, 0);
    long rows = 0, placed = 0, badT = 0, badY = 0, failedCvodes = 0;
    double worstT = 0, worstY = 0;
    std::vector<double> errorsT;
    for (int a = 4; a < argc; ++a) {
      std::ifstream in(argv[a]);
      std::string line;
      std::getline(in, line);  // the header
      while (std::getline(in, line)) {
        std::stringstream s(line);
        std::vector<double> v;
        for (std::string field; std::getline(s, field, ',');) v.push_back(std::atof(field.c_str()));
        if (v.size() != 6 + ns) continue;
        const int reason = static_cast<int>(v[0]);
        if (!all && std::find(reasons.begin(), reasons.end(), reason) == reasons.end()) continue;
        ++rows;
        const double dt = v[2], rho = v[3], e = v[4], t = v[5];
        std::vector<double> y(v.begin() + 6, v.end()), y0 = y;
        const auto p = runtime.advance(e, rho, t, y.data(), dt, work);
        ++byCause[static_cast<std::size_t>(p.cause)];
        if (p.cause != ManifoldRuntime::Cause::Table) continue;
        ++placed;
        double sum = 0;
        for (double c : y) sum += c;
        for (double& c : y) c /= sum;
        const double tTable = medium.temperature(e, y.data(), t);
        std::vector<double> z(ns + 1);
        z[0] = t;
        std::copy(y0.begin(), y0.end(), z.begin() + 1);
        try {
          step.advance(rho, z.data(), dt);
        } catch (const std::exception&) {
          ++failedCvodes;
          continue;
        }
        const double dT = std::abs(tTable - z[0]);
        double dY = 0;
        for (std::size_t k = 0; k < ns; ++k) dY = std::max(dY, std::abs(y[k] - std::max(z[k + 1], 0.0)));
        worstT = std::max(worstT, dT), worstY = std::max(worstY, dY);
        badT += dT > 3, badY += dY > 0.01;
        errorsT.push_back(dT);
      }
    }
    std::sort(errorsT.begin(), errorsT.end());
    auto pct = [&](double q) { return errorsT.empty() ? 0.0 : errorsT[static_cast<std::size_t>(q * (errorsT.size() - 1))]; };
    std::printf("rows %ld, placed %ld (%.2f%%); refused by cause:", rows, placed, rows ? 100.0 * placed / rows : 0.0);
    for (std::size_t c = 1; c < kCauses; ++c)
      if (byCause[c]) std::printf(" %s %ld;", ManifoldRuntime::causeName(static_cast<ManifoldRuntime::Cause>(c)), byCause[c]);
    std::printf("\n|T_table - T_CVODES| median %.3g, 99th percentile %.3g, largest %.3g K; largest max|dY| %.3g; CVODES failed %ld\n",
                pct(0.5), pct(0.99), worstT, worstY, failedCvodes);
    const bool b2 = rows > 0 && placed >= 0.9 * rows, b3 = placed > 0 && badT == 0 && badY == 0 && failedCvodes == 0;
    std::printf("B2' (placed at least 90%%): %s\nB3' (every placed row within 3 K and dY 0.01): %s (%ld over 3 K, %ld over 0.01)\n",
                b2 ? "PASS" : "FAIL", b3 ? "PASS" : "FAIL", badT, badY);
    return b2 && b3 ? 0 : 1;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 2;
  }
}
