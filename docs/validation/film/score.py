"""Film heat flux ratio against NASA TN D-6638. python3 score.py"""
import os
H = os.path.dirname(os.path.abspath(__file__))
P = [l.strip().split(",") for l in open(H + "/predictions.csv") if l[0].isdigit()]
M = {(1, .02): {}, (1, .0375): {}, (2, .0375): {}, (2, .075): {}}
for l in open(H + "/SEALED_outcomes.md").read().split("## Film region")[1].split("## Down")[0].split("\n"):
    c = [x.strip() for x in l.split("|")[1:-1]]
    if len(c) != 8 or not c[0][:1].isdigit(): continue
    v = [float(x) if x != "-" else None for x in c[1:]]; s = int(c[0][0])
    for k, a, b in (((1, .02), 1, 0), ((1, .0375), 2, 0), ((2, .0375), 4, 3), ((2, .075), 5, 3)):
        if v[a] and v[b]: M[k][s] = v[a] / v[b]
d = []
for k, m in M.items():
    for s, x in m.items():
        p = [float(r[6]) for r in P if (int(r[1]), float(r[2]), int(r[3])) == (*k, s)]; p = sum(p) / len(p)
        d.append(p - x); print(f"injector {k[0]}, film {100 * k[1]:.2f}%, station {s}: predicted {p:.2f}, measured {x:.2f}, error {p - x:+.2f}")
print(f"RMS error {(sum(x * x for x in d) / len(d)) ** .5:.3f}, mean {sum(d) / len(d):+.3f}, {len(d)} points")
