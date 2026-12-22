"""Hot-firing linear aerospike, case A, against its measurements. python3 score.py"""
import os, re
H = os.path.dirname(os.path.abspath(__file__)) + "/"
P = {l.split(",")[0]: [float(x) if x not in ("true\n", "false\n") else 0 for x in l.split(",")[1:]] for l in open(H + "predictions.csv") if l[0] == "A"}
S = open(H + "SEALED_outcomes.md").read()
def rows(a, b): return [[c.strip() for c in l.split("|")[1:-1]] for l in S.split(a)[1].split(b)[0].split("\n") if l.startswith("|") and not l.startswith("|--")][1:]
def show(name, d): print(f"{name}: mean {100 * sum(d) / len(d):+.1f}%, RMS {100 * (sum(x * x for x in d) / len(d)) ** .5:.1f}%, worst {100 * max(d, key=abs):+.1f}% ({len(d)} points)")
t1, isp, t2, hit = [], [], [], 0
for r in rows("## Case A, TB1", "Transcription"):
    f = 121.2 if r[0] == "A-26" else float(r[2]); p = P[r[0]]
    t1.append(p[2] / 1e3 / f - 1); isp.append(p[3] / float(r[3]) - 1); hit += p[4] <= float(r[3]) <= p[5]
for r in rows("## Case A, TB2", "V2 Table 5"):
    if r[0] in P: t2.append(P[r[0]][2] / float(r[2]) - 1)
show("thrust, bed 1", t1); show("  the same without A-26, whose printed thrust and flow contradict each other", t1[:25] + t1[26:]); show("thrust, bed 2", t2); show("thrust, both", t1 + t2); show("engine Isp, bed 1", isp); print(f"  Isp inside the burning range alone: {hit} of {len(isp)}")
for lo, hi in ((0, 56), (56, 70), (70, 99)):
    d = [P[r[0]][3] / float(r[3]) - 1 for r in rows("## Case A, TB1", "Transcription") if lo <= P[r[0]][1] < hi]; show(f"  engine Isp at pressure ratio {lo} to {hi}", d)
b = [[1.05 / (float(r[0]) * float(r[1])) - 1 for r in rows(a, z)] for a, z in (("TB1, V1 Fig. 60", "TB2, V2"), ("TB2, V2 Fig. 47", "## Case A: TB1 ramp"))]
show("base pressure, both beds", b[0] + b[1])
w = []
W = {(653, 47.3): {10.5: 12.9, 28: 36, 47: 23, 68: 14, 88: 14}, (880, 63.8): {10.5: 11.8, 28: 24.2, 47: 30.2, 68: 14.8, 88: 14.5}, (1220, 88.4): {10.5: 19.5, 28: 8.8, 47: 27, 88: 16}}
for (pc, npr), m in W.items():
    k = min((x for x in P if x[1] == "-"), key=lambda x: abs(P[x][0] - pc) + 0 * npr)
    for i, x in enumerate((10.5, 28, 47, 68, 88)):
        if x in m: p = P[k][7 + i] * pc; w.append(p / m[x] - 1); print(f"  ramp, Pc {pc}, X/Rt {x}: predicted {p:.1f} psia (from {k}), measured {m[x]}")
show("ramp pressure", w)
