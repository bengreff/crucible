"""Case B against its measurements. python3 score_b.py"""
import re, math
P = [l.strip() for l in open("predictions_b.txt") if not l.startswith("#")]
pred = {}
for l in P:
    f = [x.strip() for x in l.split(",")]
    d = {}
    for x in f[2:]:
        m = re.match(r"(central|wake low|wake high|half grid|no friction) ([\d.]+)(?: base/p0 ([\d.]+))?", x)
        d[m[1]] = (float(m[2]), float(m[3]) if m[3] else None)
    pred[f[0], float(f[1])] = d
F = {"full": {51.9: .983, 69.8: .979, 75.9: .985, 83: .979, 89: .979, 94: .981, 109: .982, 137: .984, 138: .986, 155: .983, 157: .992, 169: .986, 232: .989, 275: .991, 413: .987, 420: .985, 524: .985, 824: .980},
     "21%": {69: .964, 90: .974, 121: .972, 132: .963, 275: .982, 536: .980, 806: .979}, "10%": {70: .952, 132: .958, 213: .966, 270: .971, 524: .963, 886: .955}, "0%": {70: .947, 214: .970, 269: .966, 280: .972, 529: .959, 875: .962}}
B = {"0%": {72: 1.02, 92: 1.06, 137: 1.40, 221: 2.22, 286: 2.83, 370: 3.71, 539: 5.2, 883: 8.7}, "10%": {72: 1.11, 93: 1.15, 123: 1.19, 142: 1.36, 223: 2.13, 290: 2.78, 375: 3.58, 531: 5.01, 920: 8.7}}
def rms(d): return (sum(x * x for x in d) / len(d)) ** .5
def at(p, r, what="central"):
    if (p, r) in pred: return pred[p, r][what][0]
    k = sorted(x for q, x in pred if q == p)
    a, b = max(x for x in k if x < r), min(x for x in k if x > r)
    f = math.log(r / a) / math.log(b / a)
    return pred[p, a][what][0] * (1 - f) + f * pred[p, b][what][0]
everything = []
for p, m in F.items():
    d = [100 * (at(p, r) / v - 1) for r, v in m.items()]; everything += d
    print(f"{p:5} thrust over ideal thrust: mean {sum(d) / len(d):+.2f}%, RMS {rms(d):.2f}%, worst {max(d, key=abs):+.2f}% ({len(d)} points)")
print(f"all four: RMS {rms(everything):.2f}% ({len(everything)} points)")
hit = n = 0
for p, m in B.items():
    for r, v in m.items():
        d = pred[p, r]; lo, hi = d["wake low"][1], d["wake high"][1]
        hit += lo <= v <= hi; n += 1
        print(f"{p} base at {r}: predicted {d['central'][1]:.2f} ({lo:.2f} to {hi:.2f}), measured {v:.2f}")
print(f"base pressure inside its range: {hit} of {n}")
