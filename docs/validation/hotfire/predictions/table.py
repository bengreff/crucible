"""Turns results/ into the tables of PREDICTIONS.md (everything below its marker line). Called by: python3 make.py table"""
import json, math, os
import make
G0 = 9.80665
MARK = "<!-- tables below are written by table.py -->"

def load(n):
    f = make.saved(n)
    return json.load(open(f)) if f else None
def why(n):
    """The tool's closing message. Solver crashes print a long trace first and always close with the gas-model message."""
    t = open(make.F).read().split(f"{n}: exit")[1].split(": exit")[0]
    return "the flow did not settle for this shape" if "did not settle" in t.split("\n")[0] else "outside what the gas model covers"
def burn_of(a): return (1 + a["ledger"]["unmixed"] / a["ledger"]["jet"]) ** -0.5
def ends(b, skip=()):
    lo = hi = b["central"]
    for s in b["sources"]:
        if s["name"] in skip: continue
        lo += min(s["low_end"], s["high_end"], 0); hi += max(s["low_end"], s["high_end"], 0)
    return b["central"], lo, hi
def with_burn(a, burn):
    """The same run with another burning (central, low, high): RULES.md, change 2."""
    f, out = burn[0] / burn_of(a), {}
    for q, k in (("isp_vac", f), ("cstar", f), ("mdot", 1 / f), ("thrust_vac", 1)):
        b = a["bands"][q]
        c = b["central"] * k
        rel = [0, 0] if q == "thrust_vac" else [(x / burn[0]) ** (-1 if q == "mdot" else 1) - 1 for x in burn[1:]]
        src = [{"name": "mixing and burning", "low_end": c * rel[0], "high_end": c * rel[1]}] + [{"name": s["name"], "low_end": s["low_end"] * k, "high_end": s["high_end"] * k} for s in b["sources"] if s["name"] != "mixing and burning"]
        out[q] = {"central": c, "sources": src}
    return dict(a, bands=out)

def ideal(tag, of):
    """Ideal c* at a mixture ratio: parabola through the three nearest reference runs."""
    pts = [(e["feed"]["burned"]["mixture_ratio"], load(n)) for n, e in make.E.items() if n.startswith(f"ref {tag} ")]
    pts = sorted(((x, a["bands"]["cstar"]["central"]) for x, a in pts if a), key=lambda p: abs(p[0] - of))[:3]
    if not pts: return None
    return sum(y * math.prod((of - x2) / (x - x2) for x2, _ in pts if x2 != x) for x, y in pts)

def quantities(a, tag=None):
    s = a["spec"]; p0, rt = s["pressure_mpa"] * 1e6, s["shape"]["throat_radius_mm"] * 1e-3
    of, b = s["feed"]["burned"]["mixture_ratio"], a["bands"]
    q = {"Isp": ends(b["isp_vac"]), "thrust": tuple(v / 1e3 for v in ends(b["thrust_vac"])), "CF": tuple(v / (p0 * math.pi * rt * rt) for v in ends(b["thrust_vac"], ("pressure mpa",))),
         "flow": ends(b["mdot"]), "c*": ends(b["cstar"])}
    i = ideal(tag, of) if tag else None
    if i: q["eff"] = tuple(100 * v / i for v in q["c*"])
    return q
FORM = {"Isp": ("Isp, s", 1), "thrust": ("thrust, kN", 4), "CF": ("CF", 4), "flow": ("flow, kg/s", 4), "c*": ("c\\*, m/s", 0), "eff": ("c\\* efficiency, %", 1), "flux": ("peak heat flux, MW/m2", 1)}
def cell(v, d): return "none" if v is None else f"{v[0]:.{d}f} ({v[1]:.{d}f} to {v[2]:.{d}f})"
def table(first, rows, keys):
    out = ["| " + " | ".join([first] + [FORM[k][0] for k in keys]) + " |", "|" + "---|" * (len(keys) + 1)]
    for name, q in rows: out.append("| " + " | ".join([name] + [cell(q.get(k) if q else None, FORM[k][1]) for k in keys]) + " |")
    return out + [""]
def row(n, tag=None, burn=None, extra=None):
    a = load(n)
    if not a: return None
    q = quantities(with_burn(a, burn) if burn else a, tag)
    if extra: q.update(extra(a))
    return q

STORABLE, KEROSENE = [0.941, 0.877, 0.973], [0.967, 0.939, 0.992]
def main():
    o, perf = [], ["Isp", "thrust", "CF", "flow", "c*"]
    o += ["## Case 1: gaseous hydrogen and oxygen, 25.4 mm throat", "", "**THE prediction** (class average 0.980, 0.978 to 0.990). Area ratio 1025 stands for the printed 1030.", ""]
    o += table("reading, area ratio, mixture", [(f"{r}, {eps}, {of}", row(f"c1 {r} class", "c1")) for r, eps, _, of in make.CASE1], perf)
    o += ["Same chamber, nozzle of area ratio 1.4 (p0 2.44 MPa):", ""]
    o += table("mixture", [(f"{of:g}", row(f"c1 low area of{of:g} class", "c1")) for of in (3.0, 4.0, 5.0, 6.0)], ["c*", "eff"])
    o += ["For the record, reading 112 with the class the tool picks alone (storables, 0.941; derived):", ""]
    o += table("reading", [("112", row("c1 112 class", "c1", STORABLE))], perf)
    o += ["## Case 2: liquid oxygen and gaseous hydrogen, 25.4 mm throat", "", "**THE prediction** (class average 0.980, 0.978 to 0.990).", ""]
    o += table("reading, area ratio, mixture", [(f"{r}, {eps}, {of}", row(f"c2 {r} class")) for r, eps, _, _, of, *_ in make.CASE2], perf)
    o += ["Injector variant (oxygen tubes treated as coaxial elements with slow hydrogen; outside the model's tested range; no input ranges in the band):", ""]
    o += table("reading", [(str(r), row(f"c2 {r} injector")) for r in (569, 570, 602)], perf)
    o += ["For the record, reading 569 with the class the tool picks alone (liquid hydrocarbon, 0.967; derived):", ""]
    o += table("reading", [("569", row("c2 569 class", None, KEROSENE))], perf)

    o += ["## Case 3: N2O4 with 50/50 hydrazine and UDMH, 0.6895 MPa", "", "**THE prediction: injector model, injector C.** Short nozzles, by chamber (nominal L\\*):", ""]
    ofs = (1.4, 1.6, 1.8, 2.0, 2.2)
    def fill(rows):
        """Values at 1.6 and 2.0 from the parabola through 1.4, 1.8 and 2.2."""
        if any(r is None for r in rows): return [rows[0], None, rows[1], None, rows[2]]
        mid = lambda w: {k: tuple(sum(c * r[k][j] for c, r in zip(w, rows)) for j in range(3)) for k in rows[0]}
        return [rows[0], mid((0.375, 0.75, -0.125)), rows[1], mid((-0.125, 0.75, 0.375)), rows[2]]
    for l in make.CHAMBERS3:
        o += [f"L\\* {l} in:", ""] + table("mixture", list(zip([f"{x:g}" for x in ofs], fill([row(f"c3 L{l} of{x:g} injector", "c3") for x in make.OF3]))), ["c*", "eff"])
    o += ["The same with the class average (derived; the L\\* 42.6 in chamber, but the class does not depend on L\\*):", ""]
    o += table("mixture", list(zip([f"{x:g}" for x in ofs], fill([row(f"c3 L42.6 of{x:g} injector", "c3", STORABLE) for x in make.OF3]))), ["c*", "eff"])
    label = {"cone60": "60:1 cone", "sps60": "60:1 SPS contour (80% Rao bell stands in)", "transtage40": "40:1 transtage contour (80% Rao bell stands in)"}
    for n in make.LARGE3:
        o += [f"{label[n]}, **THE prediction** (injector model):", ""] + table("mixture", list(zip([f"{x:g}" for x in ofs], fill([row(f"c3 {n} of{x:g} injector", "c3") for x in make.OF3]))), ["Isp", "CF", "eff"])
        o += [f"{label[n]}, class average (derived):", ""] + table("mixture", list(zip([f"{x:g}" for x in ofs], fill([row(f"c3 {n} of{x:g} injector", "c3", STORABLE) for x in make.OF3]))), ["Isp", "CF", "eff"])

    o += ["## Case 4: LOX/RP-1 calorimeter, short chamber", "", "**THE prediction** (injector model). The heat flux is for a clean wall at 600 K; its band was set in RULES.md, not printed by the tool.", ""]
    def peak(n): a = load(n); return a["peak_heat_flux"] / 1e6 if a else None
    ratio = []
    for r in ("28", "33"):
        v = [peak(f"c4 {r} wall400"), peak(f"c4 {r} injector"), peak(f"c4 {r} wall800")]
        ratio.append(None if None in v else (v[0] / v[1], v[2] / v[1]))
    ok = [x for x in ratio if x]
    span = [sum(x[k] for x in ok) / len(ok) for k in (0, 1)] if ok else None
    def flux(a): q = a["peak_heat_flux"] / 1e6; return {"flux": (q, 0.8 * q * span[1], 1.2 * q * span[0])} if span else {}
    tag = lambda n: "c4" if n == 1 else "c4hi"
    names = [(f"{r}, {pc} MPa, {of}", r, n) for r, pc, of, n in make.CASE4]
    o += table("run, pressure, mixture", [(s, row(f"c4 {r} injector", tag(n), None, flux)) for s, r, n in names], ["c*", "eff", "flux"])
    o += ["Class average (derived):", ""] + table("run, pressure, mixture", [(s, row(f"c4 {r} injector", tag(n), KEROSENE)) for s, r, n in names], ["c*", "eff"])
    o += ["Check with a 25 degree converging part instead of 8.7 (no input ranges in the band; wall 600 K):", ""]
    for r in ("28", "33"):
        q, p = row(f"c4 {r} converge25", "c4" if r == "28" else "c4hi"), peak(f"c4 {r} converge25")
        o += [f"- run {r}: " + ("none" if not q else f"c\\* {cell(q['c*'], 0)} m/s, efficiency {cell(q.get('eff'), 1)}%, peak heat flux {p:.1f} MW/m2")]
    o += ["", f"Wall-temperature effect used for the flux band: {span[0]:.3f} times at 400 K, {span[1]:.3f} times at 800 K (mean of runs 28 and 33: {ratio}).", ""] if span else [""]

    o += ["## Case 7: film-cooled gaseous hydrogen/oxygen thruster", ""]
    for film in (60, 75):
        o += [f"**THE prediction**, {film}% of the fuel as film:", ""]
        o += table("nominal pressure kPa, mixture", [(f"{pc}, {of}", row(f"c7 p{pc} of{of} film{film}", f"c7 p{pc}")) for pc in make.OF7 for of in make.OF7[pc]], ["Isp", "thrust", "c*", "eff"])
    o += ["Class average 0.980 (0.978 to 0.990), no film (derived):", ""]
    o += table("nominal pressure kPa, mixture", [(f"{pc}, {of}", row(f"c7 p{pc} of{of} film60", f"c7 p{pc}", make.GAS_LIQUID)) for pc in make.OF7 for of in make.OF7[pc]], ["Isp", "thrust", "c*", "eff"])

    missing = [n for n in make.E if not make.saved(n)]
    o += ["## Points without a result", ""] + [f"- {n}: the tool stopped: \"engines/{make.fname(n)}: {why(n)}\"" if n in make.FAILED else f"- {n}: not run" for n in missing] + ([] if missing else ["None."]) + [""]
    o += ["## Warnings the tool printed", ""]
    seen = {}
    for n in make.E:
        a = load(n)
        if a and not n.startswith("ref"):
            for w in a["warnings"]: seen.setdefault(w, []).append(n)
    for w, ns in seen.items(): o.append(f"- {w} ({len(ns)} runs: {', '.join(ns[:4])}{', ...' if len(ns) > 4 else ''})")
    f = os.path.join(make.HERE, "PREDICTIONS.md")
    head = open(f).read().split(MARK)[0] if os.path.exists(f) else "# Predictions\n\n"
    open(f, "w").write(head + MARK + "\n\n" + "\n".join(o) + "\n")
    done = sum(1 for n in make.E if make.saved(n))
    print(done, "of", len(make.E), "runs tabulated")
