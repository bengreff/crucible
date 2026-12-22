"""Three wall-layer models against the measurements. python3 score.py [predictions file]"""
import sys
P = [l.strip().split(",") for l in open(sys.argv[1] if len(sys.argv) > 1 else "predictions_20.csv") if not l.startswith("#")]
S = open("SEALED_outcomes.md").read()
def rows(title):
    t = S.split(title)[1].split("\n#")[0].split("\nSkin friction")[0]
    r = [[c.strip() for c in l.split("|")[1:-1]] for l in t.split("\n") if l.startswith("|")]
    return r[0], r[2:]
def rms(d): return (sum(x * x for x in d) / len(d)) ** .5
nominal = {"30deg": [206.8, 109.6, 75.8, 51.9, 30.9, 20.1], "60deg": [206.8, 110.6, 75.8, 52.0, 30.6, 20.3]}
measured = {}
for shape, title in (("30deg", "### A1a"), ("60deg", "### A1b")):
    for r in rows(title)[1]:
        for k, p in enumerate(nominal[shape]): measured[shape, p, int(r[0])] = float(r[2 + k])
models = list(dict.fromkeys(l[2] for l in P if l[0] == "nozzle"))
total = {}
print("Nozzles: heat transfer coefficient, predicted over measured: RMS error (mean error), stations 2 to 17")
print("shape   P0      " + "".join(f"{m:>22}" for m in models))
for shape in nominal:
    for p in nominal[shape]:
        line = f"{shape} {p:6.1f}  "
        for m in models:
            # The last three stations of the long nozzle are left to a separate line: their readings rise again at low pressure.
            d = [float(l[6]) / measured[shape, p, int(l[4])] - 1 for l in P if l[0] == "nozzle" and l[1] == shape and l[2] == m and float(l[3]) == p]
            total.setdefault(m, []).extend(d)
            line += f"{100 * rms(d):10.0f}% ({100 * sum(d) / len(d):+4.0f}%)   "
        print(line)
print("all stations and runs: " + ", ".join(f"{m} RMS {100 * rms(d):.0f}% (n {len(d)})" for m, d in total.items()))
st = {int(r[0]): float(r[2]) for r in rows("## A2 flat plate")[1] if len(r) > 5 and r[4] != "-"}
print("Accelerated wall, Stanton number, plates 5 to 23:")
for m in models:
    d = {int(l[2]): float(l[4]) / st[int(l[2])] - 1 for l in P if l[0] == "wall" and l[1] == m and l[2].isdigit()}
    e = [x for k, x in d.items() if k >= 5]
    print(f"  {m:8} RMS {100 * rms(e):.1f}%, mean {100 * sum(e) / len(e):+.1f}%: " + " ".join(f"{100 * x:+.0f}" for k, x in d.items() if k >= 5))
