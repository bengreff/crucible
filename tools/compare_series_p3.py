#!/usr/bin/env python3
"""Gate P3(b) of docs/evidence/TABLE_ALL.md: two tier 1 _series.csv files, sample by sample.

usage: compare_series_p3.py <reference_series.csv> <routes_series.csv> [bar, default 1e-5]

Every column but t, liquid_kg and parcels: |a - b| / max(|ref|, 1e-30) at every row, a NaN in both counting as equal
and a NaN in one as a failure. The rows' t must match exactly. Prints each column's largest difference, where it
is, and PASS or FAIL against the bar.
"""
import math
import sys


def read(path):
    rows, header = [], None
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            if header is None:
                header = line.strip().split(",")
                continue
            rows.append([float(v) for v in line.strip().split(",")])
    return header, rows


def main():
    ref_path, new_path = sys.argv[1], sys.argv[2]
    bar = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
    h1, a = read(ref_path)
    h2, b = read(new_path)
    if h1 != h2:
        print("FAIL: the headers differ")
        return 1
    n = min(len(a), len(b))
    print(f"rows: reference {len(a)}, routes {len(b)}; compared {n}")
    ok = len(a) == len(b)
    for i in range(n):
        if a[i][0] != b[i][0]:
            print(f"FAIL: t differs at row {i}: {a[i][0]!r} against {b[i][0]!r}")
            return 1
    for c, name in enumerate(h1):
        if name in ("t_s", "liquid_kg", "parcels"):
            continue
        worst, where, bad = 0.0, None, 0
        for i in range(n):
            x, y = a[i][c], b[i][c]
            if math.isnan(x) and math.isnan(y):
                continue
            if math.isnan(x) or math.isnan(y):
                bad += 1
                continue
            d = abs(y - x) / max(abs(x), 1e-30)
            if d > worst:
                worst, where = d, a[i][0]
        flag = "PASS" if worst <= bar and bad == 0 else "FAIL"
        ok = ok and flag == "PASS"
        at = f" at t {where * 1e3:.3f} ms" if where is not None else ""
        print(f"  {name:16s} largest {worst:.3e}{at}; NaN in one only: {bad}  {flag}")
    print(f"P3(b) against {bar:g}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
