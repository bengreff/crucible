#!/usr/bin/env python3
"""Tier 1 series of two runs from the same checkpoint, row by row (SPRAY_SPEED.md 3.1's run-level bands).
Usage: compare_series.py a.csv b.csv t_from t_to. Prints each column's largest relative difference over the rows
with t_from <= t <= t_to (rows matched by t), and where it falls. Run on backhouse."""
import sys


def rows(path):
    out = {}
    names = None
    for line in open(path):
        if line.startswith("#"):
            continue
        if names is None:
            names = line.strip().split(",")
            continue
        v = line.strip().split(",")
        out[round(float(v[0]) * 1e8)] = [float(x) for x in v]
    return names, out


na, a = rows(sys.argv[1])
_, b = rows(sys.argv[2])
lo, hi = float(sys.argv[3]), float(sys.argv[4])
keys = sorted(k for k in a if k in b and lo - 1e-12 <= k * 1e-8 <= hi + 1e-12)
print(f"{len(keys)} common rows from {keys[0] * 1e-8:.5f} to {keys[-1] * 1e-8:.5f} s")
for j, name in enumerate(na):
    if j == 0:
        continue
    worst, at = 0.0, None
    for k in keys:
        x, y = a[k][j], b[k][j]
        d = abs(y - x) / max(abs(x), 1e-300)
        if d > worst:
            worst, at = d, k * 1e-8
    print(f"  {name:>14}: largest relative difference {worst:.3e}" + (f" at {at:.5f} s" if at is not None else ""))
