"""Score committed blind predictions against a sealed outcome file (PREDICTION_PROTOCOL.md, step 6).

Usage: python3 score_batch.py SEALED.json BATCH [BATCH ...]     from any folder; read-only.
Written and committed before any outcome of b1 or b3 was opened. Nothing here can be adjusted per engine:
- the engine basis is compared unless the source says its value is the thrust chamber's;
- the bar for n engines is the largest count that a true 90% band reaches with at least 95% probability (22 of 27);
- test and flight values are validation; rated, design and unlabelled ones are reported apart.
"""
import hashlib, json, math, statistics as st, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
git = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True)
KEYS = {"isp_vacuum_s": ("isp_vacuum", "isp_vac"), "isp_sea_level_s": ("isp_sea_level", "isp_sl"), "c_star_m_s": ("c_star", "cstar"),
        "thrust_vacuum_n": ("thrust_vacuum", "thrust_vac"), "thrust_sea_level_n": ("thrust_sea_level", "thrust_sl"), "mass_flow_kg_s": ("mass_flow", "mdot")}

def bar(n):
    p = lambda k: sum(math.comb(n, i) * 0.9**i * 0.1 ** (n - i) for i in range(k, n + 1))
    return max((k for k in range(n + 1) if p(k) >= 0.95), default=0)

def predicted(engine, quantity, basis, units):
    q = engine["quantities"]
    side = "chamber" if basis == "thrust_chamber" else "engine"
    for stem in KEYS[quantity]:
        for name in (f"{stem}_{side}", stem):
            if name in q:
                x = q[name]
                lo, hi = x.get("band") or (x["lo"], x["hi"])
                # Unit fix made after the first scoring (21 December 2026): b1 stores thrust in kN.
                k = 1e3 if units == "kN" and quantity.startswith("thrust") else 1.
                return k * x["central"], k * lo, k * hi
    return None

def check(batch, sealed):
    """The register's commit and hash must match the file, unchanged, and precede the sealed file's commit."""
    row = next(l for l in (HERE / "REGISTER.md").read_text().splitlines() if l.startswith(f"| {batch} |"))
    _, _, commit, path, digest, *_ = [c.strip() for c in row.split("|")]
    then = git("show", f"{commit}:{path}").stdout
    assert hashlib.sha256(then).hexdigest() == digest, f"{batch}: the committed prediction does not match the register"
    assert then == (ROOT / path).read_bytes(), f"{batch}: predictions.json changed since its commit"
    outcome = git("log", "--diff-filter=A", "--format=%H", "--", str(sealed.relative_to(ROOT))).stdout.decode().split()
    if outcome:
        assert git("merge-base", "--is-ancestor", commit, outcome[-1]).returncode == 0, f"{batch}: not committed before the outcomes"
    print(f"{batch}: prediction {commit[:7]} is unchanged" + (f" and precedes the outcomes ({outcome[-1][:7]})" if outcome else "; the outcomes are NOT yet committed"))
    return json.loads(then)

def main():
    sealed = Path(sys.argv[1]).resolve()
    outcomes = {o["id"]: o for o in json.loads(sealed.read_text())["outcomes"]}
    for batch in sys.argv[2:]:
        print()
        doc = check(batch, sealed)
        engines, units = {e["id"]: e for e in doc["engines"]}, doc["units"].get("thrust_*")
        for quantity in KEYS:
            rows = []
            for i, e in engines.items():
                m = outcomes.get(i, {}).get("quantities", {}).get(quantity)
                p = m and predicted(e, quantity, m.get("basis"), units)
                if p:
                    c, lo, hi = p
                    rows.append((i, e["group"], m["label"], c, lo, hi, m["value"], c / m["value"] - 1, lo <= m["value"] <= hi, m.get("basis")))
            if not rows:
                continue
            print(f"\n  {quantity}")
            if quantity == "isp_vacuum_s":
                for r in sorted(rows, key=lambda r: r[7]):
                    print(f"    {r[0]:38}{r[1]} {r[2]:12}{r[9] or '-':15} predicted {r[3]:7.1f} [{r[4]:6.1f}, {r[5]:6.1f}]  measured {r[6]:7.1f}  {100*r[7]:+6.2f}%  {'in' if r[8] else 'OUT'}")
            groups = {"all": rows, "test or flight": [r for r in rows if r[2] in ("test", "flight")], "rated, design or unlabelled": [r for r in rows if r[2] not in ("test", "flight")],
                      "group P": [r for r in rows if r[1] == "P"], "group S": [r for r in rows if r[1] == "S"]}
            for name, g in groups.items():
                if g:
                    e = [100 * r[7] for r in g]
                    k = sum(r[8] for r in g)
                    print(f"    {name:28} n {len(g):2}  inside {k:2} (bar {bar(len(g))})  mean {st.mean(e):+6.2f}%  RMS {math.sqrt(st.mean(x*x for x in e)):5.2f}%  median size {st.median(map(abs, e)):5.2f}%  worst {max(e, key=abs):+6.2f}%  typical half-width {st.median(50*(r[5]-r[4])/r[3] for r in g):4.1f}%")

main()
