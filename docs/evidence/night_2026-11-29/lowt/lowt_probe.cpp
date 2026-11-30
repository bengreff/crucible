// Print-only probe for low_temperature_verification's test 4 abort (worker lowt, 29 Nov 2026). Not committed code.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#define private public
#include "core/medium.hpp"
#undef private
#include "adapters/reaction.hpp"

using namespace crucible;

struct Out { double t; int n; int how; };  // how: 0 stop test, 1 adjacent-doubles stop, 2 no convergence (throw)

// The unfixed loop, copied from core/medium.cpp at 7f883db, with a counter.
Out oldLoop(const Medium& m, double e, const double* y, double guess, bool trace=false) {
    if(!(e>m.energyFloor(y)) || !std::isfinite(e)) return {std::numeric_limits<double>::quiet_NaN(),0,0};
    double lo=0,hi=std::numeric_limits<double>::infinity();
    double t=guess>0 && std::isfinite(guess)?guess:300;
    int above=-1;
    for(int n=0;n<100;++n) {
        bool lowest=true;
        if(t<m.tLowTop_) {
            if(above<0) above=e>=m.internalEnergy(m.tLowTop_,y);
            lowest=!above;
        }
        auto q=m.properties(t,y,lowest);
        double f=q.e-e;
        double next=t-f/q.cv;
        if(trace && n>=0) std::printf("    n %2d t %.17g lowest %d f %+.6e (%+.2f ulp(e)) cv %.6g step %+.3e tol %.3e lo %.17g hi %.17g\n",
                               n,t,(int)lowest,f,f/(std::nextafter(std::abs(e),1e300)-std::abs(e)),q.cv,next-t,1e-13*t,lo,hi);
        if(std::abs(next-t)<=1e-13*t) return {next,n+1,0};
        if(f>0) hi=t; else lo=t;
        if(!(next>lo && next<hi)) next=std::isfinite(hi)?0.5*(lo+hi):2*t;
        t=next;
    }
    return {t,100,2};
}

// The fixed loop, copied from core/medium.cpp after LOW_T_THERMO.md (f), with a counter and the bracket's state.
struct OutN { double t; int n; int how; bool adjacent; };
OutN newLoop(const Medium& m, double e, const double* y, double guess) {
    if(!(e>m.energyFloor(y)) || !std::isfinite(e)) return {std::numeric_limits<double>::quiet_NaN(),0,0,false};
    double lo=0,hi=std::numeric_limits<double>::infinity();
    double t=guess>0 && std::isfinite(guess)?guess:300;
    int above=-1;
    for(int n=0;n<100;++n) {
        bool lowest=true;
        if(t<m.tLowTop_) {
            if(above<0) above=e>=m.internalEnergy(m.tLowTop_,y);
            lowest=!above;
        }
        auto q=m.properties(t,y,lowest);
        double f=q.e-e;
        double next=t-f/q.cv;
        if(std::abs(next-t)<=1e-13*t) return {next,n+1,0,false};
        if(f>0) hi=t; else lo=t;
        if(!(next>lo && next<hi)) next=std::isfinite(hi)?0.5*(lo+hi):2*t;
        if(next==t) return {t,n+1,1,!(std::nextafter(lo,hi)<hi)};
        t=next;
    }
    return {t,100,2,false};
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "diag";
    thermo::ReactionSource source(CRUCIBLE_SOURCE_DIR "/tools/mechanisms/h2o2_highT.yaml");
    const std::vector<Species> before = source.medium().species();
    const std::vector<Species> after = thermo::withLowTemperatureRanges(before);
    const Medium old(before), now(after);
    const std::size_t ns = old.size();
    std::vector<std::vector<double>> compositions;
    for (std::size_t k = 0; k < ns; ++k) { compositions.emplace_back(ns, 0.0); compositions.back()[k] = 1; }
    std::mt19937_64 rng(20261024);
    std::uniform_real_distribution<double> unit(0, 1);
    while (compositions.size() < 64) {
        std::vector<double> y(ns); double sum = 0;
        for (auto& v : y) sum += v = std::pow(unit(rng), 4);
        for (auto& v : y) v /= sum;
        compositions.push_back(y);
    }
    if (mode == "diag") {
        std::printf("species:");
        for (auto& s : after) std::printf(" %s(tLow %g)", s.name.c_str(), s.tLow);
        std::printf("\n");
        int fails = 0, printed = 0; long total = 0;
        double worstStep = 0;
        for (std::size_t c = 0; c < compositions.size(); ++c) {
            const auto& y = compositions[c];
            for (int i = 0; i <= 400; ++i) {
                const double t0 = 20 + (199.99 - 20) * i / 400.0, e = now.internalEnergy(t0, y.data());
                for (double g : {t0, 300.0, 20.0}) {
                    ++total;
                    bool threw = false;
                    try { (void)now.temperature(e, y.data(), g); } catch (const std::runtime_error&) { threw = true; }
                    Out o = oldLoop(now, e, y.data(), g);
                    if (threw != (o.how == 2)) std::printf("  COPY MISMATCH c %zu i %d g %g\n", c, i, g);
                    if (!threw) continue;
                    ++fails;
                    if (printed < 4) {
                        ++printed;
                        std::printf("FAIL composition %zu, i %d, T0 %.17g, guess %.17g, e %.17g J/kg, floor %.17g\n  y:", c, i, t0, g, e, now.energyFloor(y.data()));
                        for (std::size_t k = 0; k < ns; ++k) std::printf(" %s %.6e", after[k].name.c_str(), y[k]);
                        std::printf("\n  terms w_k (hR_k - T) at T0 [J/kg]:");
                        for (std::size_t k = 0; k < ns; ++k) {
                            const double w = y[k] * now.specificR_[k];
                            const auto& s = after[k];
                            const auto& b = t0 < s.tLow ? now.lowestEnthalpy_[k] : now.lowEnthalpy_[k];
                            const double hr = t0 * (b[0] + t0 * (b[1] + t0 * (b[2] + t0 * (b[3] + t0 * b[4])))) + b[5];
                            std::printf(" %.3e", w * (hr - t0));
                        }
                        std::printf("\n  iterates:\n");
                        Out tr = oldLoop(now, e, y.data(), g, true);
                        // the residual on the doubles around the last iterate
                        std::printf("  residual on neighbouring doubles of the last iterate (in ulp(e)):\n   ");
                        double t = tr.t;
                        for (int k = 0; k < 10; ++k) t = std::nextafter(t, 0.0);
                        const double ue = std::nextafter(std::abs(e), 1e300) - std::abs(e);
                        for (int k = 0; k < 21; ++k) {
                            auto q = now.properties(t, y.data(), true);
                            std::printf(" %+.1f", (q.e - e) / ue);
                            t = std::nextafter(t, 1e9);
                        }
                        auto q = now.properties(tr.t, y.data(), true);
                        std::printf("\n  ulp(e) %.3e J/kg, cv %.6g, ulp(e)/cv %.3e K, ulp(T) %.3e K, tol 1e-13 T %.3e K\n", ue, q.cv, ue / q.cv,
                                    std::nextafter(tr.t, 1e9) - tr.t, 1e-13 * tr.t);
                    }
                }
            }
        }
        std::printf("test 4 inversions %ld, throwing %d\n", total, fails);
        (void)worstStep;
    }
    if (mode == "sweep") {
        const bool fixedTree = argc > 2 && std::string(argv[2]) == "fixed";
        std::FILE* out = std::fopen(argv[3], "w");
        std::vector<double> temps;
        for (int i = 0; i <= 400; ++i) temps.push_back(20 + (199.99 - 20) * i / 400.0);
        for (int i = 0; i < 300; ++i) temps.push_back(200 * std::pow(100.0, i / 299.0));
        const double nan = std::numeric_limits<double>::quiet_NaN();
        long total = 0, libMismatch = 0, oldConverged = 0, oldThrew = 0, sameConverged = 0, changedConverged = 0,
             newStopOnThrow = 0, newStopElsewhere = 0, newThrew = 0, notAdjacent = 0, worstIter = 0;
        double worstNewStop = 0;
        const Medium* media[2] = {&old, &now};
        auto same = [](double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; };
        for (int mi = 0; mi < 2; ++mi)
            for (std::size_t c = 0; c < compositions.size(); ++c) {
                const auto& y = compositions[c];
                for (std::size_t it = 0; it < temps.size(); ++it) {
                    const double t0 = temps[it], e = media[mi]->internalEnergy(t0, y.data());
                    int gi = 0;
                    for (double g : {t0, 0.7 * t0, 1.3 * t0, 20.0, 300.0, 3000.0, 0.0, nan}) {
                        ++total;
                        bool threw = false; double lib = 0;
                        try { lib = media[mi]->temperature(e, y.data(), g); } catch (const std::runtime_error&) { threw = true; }
                        const Out o = oldLoop(*media[mi], e, y.data(), g);
                        const OutN w = newLoop(*media[mi], e, y.data(), g);
                        if (fixedTree) libMismatch += threw != (w.how == 2) || (!threw && !same(lib, w.t));
                        else libMismatch += threw != (o.how == 2) || (!threw && !same(lib, o.t));
                        if (o.how == 0) {
                            ++oldConverged;
                            if (w.how == 0 && w.n == o.n && same(w.t, o.t)) ++sameConverged; else ++changedConverged;
                            worstIter = std::max<long>(worstIter, o.n);
                        } else {
                            ++oldThrew;
                            if (w.how == 1) {
                                ++newStopOnThrow;
                                worstNewStop = std::max(worstNewStop, std::abs(w.t - t0) / t0);
                                notAdjacent += !w.adjacent;
                                if (newStopOnThrow <= 12)
                                    std::printf("  new stop: medium %d composition %zu T0 %.17g guess %.6g after %d iterations, T %.17g, |T-T0|/T0 %.3e\n",
                                                mi, c, t0, g, w.n, w.t, std::abs(w.t - t0) / t0);
                            }
                        }
                        if (w.how == 1 && o.how != 2) ++newStopElsewhere;
                        if (w.how == 2) ++newThrew;
                        unsigned long long bits;
                        std::memcpy(&bits, &lib, sizeof bits);
                        std::fprintf(out, "%d %zu %zu %d %d %016llx\n", mi, c, it, gi, threw ? 1 : 0, threw ? 0ULL : bits);
                        ++gi;
                    }
                }
            }
        std::fclose(out);
        std::printf("tree %s: %ld inversions; library differs from its tree's copy: %ld\n", fixedTree ? "fixed" : "unfixed", total, libMismatch);
        std::printf("unfixed loop: %ld converge (most iterations %ld), %ld throw\n", oldConverged, worstIter, oldThrew);
        std::printf("fixed loop on the converging ones: %ld same T and iteration count, %ld changed\n", sameConverged, changedConverged);
        std::printf("fixed loop on the throwing ones: %ld end on the new stop, worst |T-T0|/T0 %.3e, bracket not adjacent %ld\n",
                    newStopOnThrow, worstNewStop, notAdjacent);
        std::printf("new stop where the unfixed did not throw: %ld; fixed loop throws: %ld\n", newStopElsewhere, newThrew);
    }
    return 0;
}
