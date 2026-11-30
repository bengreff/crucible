#!/usr/bin/env python3
"""Two tier-1 series against each other (IMPLICIT_TIER1.md, S1, S2, K2).

Usage: compare.py <run.csv> <reference.csv> [t0_ms t1_ms]
Samples are matched by their index on the 10 us grid. Prints the first sample (index and time) where any column
differs as text, the number of common samples, and over [t0, t1] (default the whole common span), for each judged
observable, the RMS and the largest |run - reference| over the reference's RMS magnitude on the window, in units
(not %), and the non-finite values of the run there. Plain Python, no numpy.
"""
import math
import sys

COLUMNS = ["t_s", "mdot_kg_s", "fvac_N", "isp_chamber_s", "isp_inlet_s", "p0_Pa", "pface_Pa", "cstar_m_s",
           "qwall_W", "qface_W", "liquid_kg", "parcels"]
JUDGED = [("mdot", "mdot_kg_s"), ("F_vac", "fvac_N"), ("p0", "p0_Pa"), ("p_face", "pface_Pa"), ("q_wall", "qwall_W"),
          ("q_face (reported)", "qface_W")]


def read(path):
    rows = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or line.startswith("t_s"):
                continue
            text = line.strip().split(",")
            if len(text) != len(COLUMNS):
                continue
            k = round(float(text[0]) / 1e-5)
            rows[k] = text
    return rows


def main():
    run, ref = read(sys.argv[1]), read(sys.argv[2])
    common = sorted(set(run) & set(ref))
    first = next((k for k in common if run[k] != ref[k]), None)
    print(f"common samples {len(common)} (to {common[-1] * 1e-2:.2f} ms)" if common else "no common samples")
    if first is None:
        print("identical as text on every common sample")
    else:
        cols = [COLUMNS[i] for i in range(len(COLUMNS)) if run[first][i] != ref[first][i]]
        print(f"first differing sample {first} (t {first * 1e-2:.2f} ms), columns: {' '.join(cols)}; "
              f"identical as text on samples before it")
    t0 = float(sys.argv[3]) if len(sys.argv) > 3 else -1
    t1 = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9
    window = [k for k in common if t0 - 1e-9 <= k * 1e-2 <= t1 + 1e-9]
    if not window:
        return
    print(f"window [{t0}, {t1}] ms: {len(window)} samples")
    for name, col in JUDGED:
        i = COLUMNS.index(col)
        a = [float(run[k][i]) for k in window]
        b = [float(ref[k][i]) for k in window]
        bad = sum(1 for v in a if not math.isfinite(v))
        pairs = [(x, y) for x, y in zip(a, b) if math.isfinite(x) and math.isfinite(y)]
        scale = math.sqrt(sum(y * y for _, y in pairs) / len(pairs))
        rms = math.sqrt(sum((x - y) ** 2 for x, y in pairs) / len(pairs)) / scale
        largest = max(abs(x - y) for x, y in pairs) / scale
        at = max(pairs, key=lambda p: abs(p[0] - p[1]))
        kat = window[[(x, y) for x, y in zip(a, b)].index(at)]
        print(f"  {name:18s} RMS {rms:.3e}  largest {largest:.3e} (at {kat * 1e-2:.2f} ms)  non-finite in run {bad}")


if __name__ == "__main__":
    main()
