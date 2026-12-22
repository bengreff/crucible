"""Second batch: python3 second.py RESULTS_FOLDER. Reads the runs made on backhouse (one folder per engine), writes SECOND_BATCH.md. Rules: RULES.md."""
import glob, json, os, sys
import make, table as T
D = sys.argv[1]
def got(n):
    f = glob.glob(os.path.join(D, make.fname(n)[:-5], "*.json"))
    return json.load(open(f[0])) if f else None
WALL = json.load(open(os.path.join(D, "walls.json")))  # from `cargo run --example contour`: the metal wall, which area ratios refer to
def at(a, ratio, key):
    """Value where the metal wall has this area ratio, downstream of the throat."""
    w = WALL[make.fname(next(n for n, e in make.E.items() if e["name"] == a["spec"]["name"]))[:-5]]
    k = min(range(len(w)), key=lambda i: w[i][1])
    for (z0, r0), (z1, r1) in zip(w[k:], w[k + 1:]):
        if r0 <= ratio <= r1:
            z = z0 + (ratio - r0) / (r1 - r0) * (z1 - z0)
            for x, y in zip(a["profile"], a["profile"][1:]):
                if x["z"] <= z <= y["z"]: return x[key] + (z - x["z"]) / (y["z"] - x["z"]) * (y[key] - x[key])
def rows(names, tag):
    # The first batch's ideal c* reference runs are used unchanged.
    return [(label, T.quantities(a, tag(n)) if (a := got(n)) else None) for label, n in names]
o = ["# Second batch of predictions", "", f"Build {open(os.path.join(D, 'BUILD')).read().strip()}, 16 cells across, on backhouse. Rules and blindness: `RULES.md`, last section. Computed before cases 1 and 7 were opened.", ""]
perf = ["Isp", "thrust", "CF", "flow", "c*"]
o += ["## Case 1, the four readings the first build could not run", ""]
o += T.table("reading, area ratio, mixture", rows([(f"{r}, {e}, {of}", f"c1 {r} class") for r, e, _, of in make.CASE1 if r in (116, 117, 123, 124)], lambda n: "c1"), perf)
RAT = [12, 20, 50, 100, 200, 300, 388, 500, 635, 800, 975]
def along(title, runs, ratios, key, scale, form):
    out = [title, "", "| area ratio | " + " | ".join(l for l, _ in runs) + " |", "|" + "---|" * (len(runs) + 1)]
    data = [(got(n)) for _, n in runs]
    for r in ratios: out.append(f"| {r} | " + " | ".join("none" if a is None or at(a, r, key) is None else format(at(a, r, key) * scale, form) for a in data) + " |")
    return out + [""]
o += along("## Case 1, wall static pressure, kPa", [(str(r), f"c1 {r} class") for r, *_ in make.CASE1], RAT, "pressure", 1e-3, ".3f")
o += along("## Case 2, wall static pressure, kPa (not blind)", [(str(c[0]), f"c2 {c[0]} class") for c in make.CASE2], RAT, "pressure", 1e-3, ".2f")
o += along("## Case 2, wall heat flux, kW/m2, wall at 600 K (not blind)", [(str(c[0]), f"c2 {c[0]} class") for c in make.CASE2], RAT, "heat_flux", 1e-3, ".0f")
o += ["## Case 4, wall heat flux along the chamber, MW/m2, clean wall at 600 K (not blind)", ""]
R4 = [("28", "28"), ("29b", "29b"), ("x", "x"), ("33", "33")]
data = [got(f"c4 {r} injector") for _, r in R4]
o += ["| cm from the throat | " + " | ".join(l for l, _ in R4) + " |", "|---|---|---|---|---|"]
def near(a, z):
    p = a["profile"]
    for x, y in zip(p, p[1:]):
        if x["z"] <= z <= y["z"]: return x["heat_flux"] + (z - x["z"]) / (y["z"] - x["z"]) * (y["heat_flux"] - x["heat_flux"])
for z in (-24, -20, -16, -12, -8, -6, -4, -2, -1, 0, 1, 2, 4, 6, 8, 12):
    v = [near(a, z / 100) if a else None for a in data]
    if any(v): o.append(f"| {z} | " + " | ".join("none" if q is None else f"{q / 1e6:.1f}" for q in v) + " |")
o += ["", "## Case 7, film-cooled thruster", ""]
for film in (60, 75):
    o += [f"{film}% of the fuel as film:", ""] + T.table("nominal pressure kPa, mixture", rows([(f"{pc}, {of}", f"c7 p{pc} of{of} film{film}") for pc in make.OF7 for of in make.OF7[pc]], lambda n: "c7 " + n.split()[1]), ["Isp", "thrust", "c*", "eff"])
# The same engines on both builds and machines.
worst, n = (0, ""), 0
for name in make.E:
    a, b = T.load(name), got(name)
    if a and b:
        n += 1
        d = abs(b["bands"]["isp_vac"]["central"] / a["bands"]["isp_vac"]["central"] - 1)
        worst = max(worst, (d, name))
o += ["## Agreement with the first batch", "", f"{n} engines were run in both. Largest difference in vacuum Isp: {100 * worst[0]:.4f}% ({worst[1]}).", ""]
open(os.path.join(make.HERE, "SECOND_BATCH.md"), "w").write("\n".join(o))
print(f"{n} engines in both, worst Isp difference {100 * worst[0]:.4f}% ({worst[1]})")
