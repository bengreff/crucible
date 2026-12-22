"""Case A against its measurements. python3 score_a.py [predictions file]"""
import re, sys
P = open(sys.argv[1] if len(sys.argv) > 1 else "predictions_a.txt").read().split("\n")
S = open("SEALED_outcomes.md").read()
def rms(d): return (sum(x * x for x in d) / len(d)) ** .5
walls, force, base = {}, {}, {}
for i, l in enumerate(P):
    m = re.match(r"(\S+) NPR ([\d.]+) (central|half grid|no friction): F/\(p A_max\) (\S+), .*?(?:base Cp ([+-][\d.]+))?$", l)
    if not m: continue
    c, r = m[1], float(m[2])
    force[c, r, m[3]] = float(m[4])
    if m[3] == "central":
        if m[5]: base[c, r] = float(m[5])
        walls[c, r] = {float(a): float(b) for a, b in re.findall(r" (-?[\d.]+):([\d.]+)", P[i + 1])}
def table(title):
    rows = [[c.strip() for c in l.split("|")[1:-1]] for l in S.split(title)[1].split("\n###")[0].split("\n") if l.startswith("|")]
    return rows[0], rows[2:]
near, far = [], []
for title, c in (("### A1.", "8-R-0"), ("### A2.", "8-F-30")):
    h, rows = table(title)
    for k, r in enumerate(h[1:], 1):
        if (c, float(r)) not in walls: continue
        d = [(float(x[0]), walls[c, float(r)].get(float(x[0]), None), float(x[k])) for x in rows]
        d = [q for q in d if q[1] is not None]
        a, b = [p - m for x, p, m in d if x <= .401], [p - m for x, p, m in d if x > .401]
        near += a; far += b
        print(f"{c} NPR {r}: wall pressure error RMS {rms(a):.3f} up to x/l 0.4, {rms(b):.3f} beyond; mean {sum(a + b) / len(a + b):+.3f}")
print(f"wall pressure: RMS {rms(near):.3f} of chamber pressure over {len(near)} points up to x/l 0.4; {rms(far):.3f} over {len(far)} beyond")
M = {"8-R-0": {2.00: .384, 2.47: .540, 2.87: .662, 4.04: 1.015}, "8-F-30": {1.90: .245, 2.07: .321, 2.61: .494, 2.78: .536, 3.14: .661, 3.78: .861, 4.03: .953}}
e = []
for c, v in M.items():
    for r, m in v.items():
        p = force[c, r, "central"]; e.append((c, 100 * (p / m - 1)))
        print(f"{c} NPR {r}: thrust coefficient {p:.3f}, measured {m:.3f} ({100 * (p / m - 1):+.1f}%)")
print(f"thrust: RMS {rms([x for _, x in e]):.1f}%; full plug {rms([x for c, x in e if c == '8-R-0']):.1f}%, cut plug {rms([x for c, x in e if c != '8-R-0']):.1f}%")
B = {2.07: .03, 2.61: .05, 3.14: -.01, 3.78: .35, 4.03: .18}
b = [base["8-F-30", r] - m for r, m in B.items()]
print("base pressure coefficient, predicted minus measured:", ", ".join(f"{r}: {x:+.2f}" for r, x in zip(B, b)))
