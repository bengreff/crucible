#!/usr/bin/env python3
"""Assemble the judged band of each reported quantity from several runs' evaluation files.

docs/evidence/EVALUATION.md, section 6 (registered 29 November 2026 before this file was written). Pure standard
library. Written on the Mac while backhouse was closed: NOT RUN (its check is E4, `--selftest`).

    assemble_band.py CENTRAL.tsv [--var CLASS NAME FILE]... [--mesh FILE RATIO [ORDER]]...
    assemble_band.py --selftest

CENTRAL.tsv is the central run's <out>_evaluation.tsv. Each --var is a run with one source moved to one end of its
bracket (CLASS one of discretization, model, input); its deviation is its central value less the central run's. Two
--var with the same CLASS and NAME are the bracket's two ends; one alone is one end and the other is 0. Each --mesh is
a run at another resolution, RATIO its cell size over the central run's (2 coarser, 0.5 finer), ORDER the assumed
order (1 if omitted, a guess); its deviation is the Richardson estimate of the central run's error, the other end 0.

The rule (RL10A33A_PROTOCOL.md section 4, LEDGER.md section 5): the lower edge is the central value less the sum of
each contribution's larger fall (0 if neither end falls), the upper edge the central value plus the sum of the larger
rises; the quadrature sums of the same shares are printed beside, not judged. Two bands per quantity: the ledger band
(every class) and the protocol band (discretization, model and input; settling only if the central window is
unsettled; no closure).
"""
import math
import os
import sys
import tempfile

CLASSES = ("discretization", "settling", "model", "input", "closure")


def read(path):
    """One evaluation file: its meta, its lines, its beside values, and its quantities in order."""
    doc = {"path": path, "meta": {}, "lines": [], "beside": {}, "quantities": {}, "order": []}
    with open(path, encoding="utf-8") as f:
        for number, raw in enumerate(f, 1):
            row = raw.rstrip("\n").split("\t")
            if not row or not row[0]:
                continue
            kind = row[0]
            try:
                if kind == "meta":
                    doc["meta"][row[1]] = row[2]
                elif kind == "line":
                    doc["lines"].append((row[1], float(row[2]), float(row[3])))
                elif kind == "beside":
                    doc["beside"][row[1]] = float(row[2])
                elif kind == "quantity":
                    doc["quantities"][row[1]] = {"unit": row[2], "central": float(row[3]), "filled": [], "slots": []}
                    doc["order"].append(row[1])
                elif kind == "contribution":
                    q = doc["quantities"][row[1]]
                    if row[2] not in CLASSES:
                        raise ValueError("unknown source class " + row[2])
                    entry = {"class": row[2], "name": row[3], "first": float(row[4]), "second": float(row[5])}
                    (q["filled"] if row[6] == "1" else q["slots"]).append(entry)
                else:
                    raise ValueError("unknown row kind " + kind)
            except (IndexError, KeyError, ValueError) as e:
                raise SystemExit("%s:%d: %s" % (path, number, e))
    if doc["meta"].get("format") != "crucible-evaluation 1":
        raise SystemExit("%s: not a crucible-evaluation 1 file" % path)
    return doc


def fall(c):
    return max(0.0, -c["first"], -c["second"])


def rise(c):
    return max(0.0, c["first"], c["second"])


def band(central, contributions):
    """The judged band of LEDGER.md section 5, summed in the order given (as ledger::Band does)."""
    below = above = qb = qa = 0.0
    sub = {k: [0.0, 0.0] for k in CLASSES}
    for c in contributions:
        f, r = fall(c), rise(c)
        below += f
        above += r
        qb += f * f
        qa += r * r
        sub[c["class"]][0] += f
        sub[c["class"]][1] += r
    return {"lower": central - below, "upper": central + above, "quadrature_below": math.sqrt(qb),
            "quadrature_above": math.sqrt(qa), "subtotals": sub}


def richardson(central, other, ratio, order):
    """The Richardson estimate of the central run's error from a run at cell size ratio times the central's."""
    if ratio > 1:
        return (central - other) / (ratio ** order - 1)
    if 0 < ratio < 1:
        rp = (1 / ratio) ** order
        return (other - central) * rp / (rp - 1)
    raise SystemExit("--mesh: RATIO must be positive and not 1, got %g" % ratio)


def assemble(central, variants, meshes):
    """Every quantity of the central file with its contributions: the central file's filled ones, then one per
    (class, name) of the variants, then one per mesh run. Returns a list of (name, unit, central, contributions,
    empty slots, notes)."""
    out = []
    settled = central["meta"].get("settled") == "1"
    for name in central["order"]:
        q = central["quantities"][name]
        value = q["central"]
        contributions = [dict(c) for c in q["filled"]]
        slots = [dict(c) for c in q["slots"]]
        notes = []
        groups = {}
        keys = []
        for cls, label, doc in variants:
            if name not in doc["quantities"]:
                notes.append("%s has no %s" % (doc["path"], name))
                continue
            key = (cls, label)
            if key not in groups:
                groups[key] = []
                keys.append(key)
            groups[key].append(doc["quantities"][name]["central"] - value)
            if doc["meta"].get("settled") != "1":
                notes.append("%s (%s %s) is unsettled: its deviation carries its own settling error" % (doc["path"], cls, label))
        for key in keys:
            devs = groups[key]
            if len(devs) > 2:
                raise SystemExit("%s %s: more than two ends" % key)
            contributions.append({"class": key[0], "name": key[1], "first": devs[0], "second": devs[1] if len(devs) == 2 else 0.0})
        for doc, ratio, order in meshes:
            if name not in doc["quantities"]:
                notes.append("%s has no %s" % (doc["path"], name))
                continue
            dev = richardson(value, doc["quantities"][name]["central"], ratio, order)
            mesh = next((s["name"] for s in slots if s["class"] == "discretization"), "mesh")
            contributions.append({"class": "discretization", "name": "%s (ratio %g, order %g%s)" % (mesh, ratio, order, ", assumed" if order == 1 else ""),
                                  "first": dev, "second": 0.0, "slot": mesh})
            if doc["meta"].get("settled") != "1":
                notes.append("%s (mesh) is unsettled" % doc["path"])
        filled = {(c["class"], c.get("slot", c["name"])) for c in contributions}
        slots = [s for s in slots if (s["class"], s["name"]) not in filled]
        out.append((name, q["unit"], value, contributions, slots, notes, settled))
    return out


def protocol(contributions, settled):
    return [c for c in contributions if c["class"] in ("discretization", "model", "input") or (c["class"] == "settling" and not settled)]


def show(result, central):
    meta = central["meta"]
    print("central: %s (%s; window %s to %s s, %s samples; judged %s, settled %s)" % (
        central["path"], meta.get("label", ""), meta.get("start"), meta.get("end"), meta.get("samples"), meta.get("judged"), meta.get("settled")))
    for name, unit, value, contributions, slots, notes, settled in result:
        print("\n%s [%s]: central %.17g" % (name, unit, value))
        for c in contributions:
            print("  %-14s %-48s %+.6g %+.6g  (fall %.6g, rise %.6g)" % (c["class"], c["name"], c["first"], c["second"], fall(c), rise(c)))
        for label, cs in (("ledger band", contributions), ("protocol band", protocol(contributions, settled))):
            b = band(value, cs)
            print("  %-13s [%.10g, %.10g]  quadrature -%.6g +%.6g (beside, not judged)" % (
                label, b["lower"], b["upper"], b["quadrature_below"], b["quadrature_above"]))
            print("  %-13s by class: %s" % ("", ", ".join("%s -%.6g +%.6g" % (k, v[0], v[1]) for k, v in b["subtotals"].items() if v[0] or v[1])))
        if slots:
            print("  empty: " + "; ".join("%s %s" % (s["class"], s["name"]) for s in slots))
        for n in notes:
            print("  note: " + n)


def parse(argv):
    if not argv:
        raise SystemExit(__doc__)
    central, variants, meshes = None, [], []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "--var":
            if len(argv) - i < 4:
                raise SystemExit("--var needs CLASS NAME FILE")
            cls, label, path = argv[i + 1], argv[i + 2], argv[i + 3]
            if cls not in ("discretization", "model", "input"):
                raise SystemExit("--var: CLASS must be discretization, model or input, got " + cls)
            variants.append((cls, label, read(path)))
            i += 4
        elif a == "--mesh":
            if len(argv) - i < 3:
                raise SystemExit("--mesh needs FILE RATIO [ORDER]")
            path, ratio = argv[i + 1], float(argv[i + 2])
            order = 1.0
            i += 3
            if i < len(argv):
                try:
                    order = float(argv[i])
                    i += 1
                except ValueError:
                    pass
            meshes.append((read(path), ratio, order))
        elif central is None:
            central = read(a)
            i += 1
        else:
            raise SystemExit("unexpected argument " + a)
    if central is None:
        raise SystemExit("no central file")
    return central, variants, meshes


def selftest():
    """E4: L5's hand example through files (LEDGER.md section 6), and the Richardson deviations of a mesh run."""
    failures = 0

    def check(name, value, expected, bar=1e-12):
        nonlocal failures
        ok = abs(value - expected) <= bar * max(1.0, abs(expected))
        failures += not ok
        print("%s E4 %-52s %.15g (expected %.15g)" % ("PASS" if ok else "FAIL", name, value, expected))

    with tempfile.TemporaryDirectory() as d:
        def write(name, value, filled=(), slots=(), settled=1):
            path = os.path.join(d, name)
            with open(path, "w", encoding="utf-8") as f:
                f.write("meta\tformat\tcrucible-evaluation 1\nmeta\tlabel\tE4 %s\nmeta\tsettled\t%d\nmeta\tjudged\t1\n" % (name, settled))
                f.write("quantity\tQ\t1\t%.17g\n" % value)
                for cls, label, a, b in filled:
                    f.write("contribution\tQ\t%s\t%s\t%.17g\t%.17g\t1\n" % (cls, label, a, b))
                for cls, label in slots:
                    f.write("contribution\tQ\t%s\t%s\t0\t0\t0\n" % (cls, label))
            return path

        central = write("central.tsv", 100.0, [("settling", "batch means", -0.5, 0.5)],
                        [("discretization", "mesh"), ("model", "a"), ("model", "b")])
        argv = [central]
        for cls, label, value, tag in (("discretization", "mesh", 98, "d1"), ("discretization", "mesh", 103, "d2"),
                                       ("model", "a", 101, "a1"), ("model", "a", 104, "a2"),
                                       ("model", "b", 95, "b1"), ("model", "b", 99, "b2")):
            argv += ["--var", cls, label, write(tag + ".tsv", value)]
        c, v, m = parse(argv)
        name, unit, value, contributions, slots, notes, settled = assemble(c, v, m)[0]
        b = band(value, contributions)
        check("(a) lower edge", b["lower"], 92.5)
        check("(a) upper edge", b["upper"], 107.5)
        check("(a) quadrature below", b["quadrature_below"], math.sqrt(4 + 25 + 0.25))
        check("(a) quadrature above", b["quadrature_above"], math.sqrt(9 + 16 + 0.25))
        check("(a) the model class below", b["subtotals"]["model"][0], 5.0)
        check("(a) the model class above", b["subtotals"]["model"][1], 4.0)
        check("(a) empty slots left", float(len(slots)), 0.0)
        mesh = write("mesh.tsv", 98.0)
        for order, expected in ((1.0, 2.0), (2.0, 2.0 / 3.0)):
            c, v, m = parse([central, "--mesh", mesh, "2", repr(order)])
            name, unit, value, contributions, slots, notes, settled = assemble(c, v, m)[0]
            disc = [x for x in contributions if x["class"] == "discretization"][0]
            check("(b) mesh at ratio 2, order %g: rise" % order, rise(disc), expected)
            check("(b) mesh at ratio 2, order %g: fall" % order, fall(disc), 0.0)
    print("%d failed" % failures)
    return 1 if failures else 0


def main(argv):
    if argv[:1] == ["--selftest"]:
        return selftest()
    central, variants, meshes = parse(argv)
    show(assemble(central, variants, meshes), central)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
