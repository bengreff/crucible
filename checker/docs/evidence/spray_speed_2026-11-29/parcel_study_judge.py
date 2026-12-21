#!/usr/bin/env python3
"""Judges the parcel-count study (SPRAY_SPEED.md section 5, criteria pre-registered there). Run on backhouse:
parcel_study_judge.py /home/greff/crucible_n29_spray/study. Reads each run's <name>_DEVELOPMENT_series.csv, takes the
window means over [22, 25] ms, and per rate factor the mean and seed-to-seed standard deviation over its seeds."""
import math
import os
import sys

D = sys.argv[1]
RUNS = {1.0: ["r1s1", "r1s2", "r1s3"], 0.5: ["r2s1", "r2s2"], 0.25: ["r4s1", "r4s2"]}
COLS = ["mdot_kg_s", "fvac_N", "p0_Pa", "cstar_m_s", "liquid_kg", "parcels"]
T0, T1 = 22e-3, 25e-3


def window(path):
    names, sums, n = None, {}, 0
    for line in open(path):
        if line.startswith("#"):
            continue
        if names is None:
            names = line.strip().split(",")
            continue
        v = dict(zip(names, (float(x) for x in line.strip().split(","))))
        if T0 - 1e-12 <= v["t_s"] <= T1 + 1e-12:
            n += 1
            for c in COLS:
                sums[c] = sums.get(c, 0) + v[c]
    return {c: sums[c] / n for c in COLS}, n


stats = {}
for factor, names in RUNS.items():
    means = []
    for name in names:
        path = os.path.join(D, name, f"{name}_DEVELOPMENT_series.csv")
        m, n = window(path)
        print(f"{name} (factor {factor}): {n} rows in [{T0 * 1e3:.0f}, {T1 * 1e3:.0f}] ms; " +
              ", ".join(f"{c} {m[c]:.6g}" for c in COLS))
        means.append(m)
    k = len(means)
    stats[factor] = {c: (sum(m[c] for m in means) / k,
                         math.sqrt(sum((m[c] - sum(x[c] for x in means) / k) ** 2 for m in means) / (k - 1)), k) for c in COLS}
base = stats[1.0]
for factor in (0.5, 0.25):
    s = stats[factor]
    verdicts = []
    for c in COLS[:-1]:
        (m1, s1, n1), (mr, sr, nr) = base[c], s[c]
        bound = 3 * math.sqrt(s1 * s1 / n1 + sr * sr / nr)
        ratio = sr / s1 if s1 > 0 else float("nan")
        ok = abs(mr - m1) <= bound
        verdicts.append(ok)
        print(f"factor {factor} {c}: bias {mr - m1:+.4g} against 3 SE {bound:.4g}: {'PASS' if ok else 'FAIL'}; "
              f"seed spread {sr:.4g} (factor 1: {s1:.4g}), ratio {ratio:.3f} against r^-1/2 {factor ** -0.5:.3f}")
    print(f"factor {factor}: {'PASS' if all(verdicts) else 'FAIL'} (parcels at the window: {s['parcels'][0]:.0f} against "
          f"{base['parcels'][0]:.0f})")
