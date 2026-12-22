"""Hot-fire cases 1, 2, 3, 4, 7: writes the engine files, runs the frozen simulator, tabulates. The mapping is explained in RULES.md.
python3 make.py engines | run BINARY | table"""
import glob, json, math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ENG, RUNS = os.path.join(HERE, "engines"), os.path.join(HERE, "runs")
IN = 25.4  # mm

GAS_LIQUID = [0.980, 0.978, 0.990]  # the simulator's own class average for hydrogen with liquid oxygen
A50 = {"N2H4(L)": 0.5, "C2H8N2(L),UDMH": 0.5}
E = {}  # name -> engine

def eng(name, ox, fuel, of, p0, shape, wall, dwall, dof, dp, injector=None, burning=None):
    e = {"name": name, "feed": {"burned": {"oxidizer": ox, "fuel": fuel if isinstance(fuel, dict) else {fuel: 1.0}, "mixture_ratio": of}},
         "pressure_mpa": round(p0, 5), "shape": shape, "wall": {"temperature_k": wall, "regenerative": False}}
    if injector: e["injector"] = injector
    if burning: e["burning"] = burning
    u = {k: round(v, 5) for k, v in (("wall_k", dwall), ("mixture_ratio", dof), ("pressure_mpa", dp)) if v}
    if u: e["uncertain"] = u
    assert name not in E
    E[name] = e

# ---- cases 1 and 2: one throat, the same Rao contour
def shape12(rt_mm, cr, eps, nozzle):
    return {"throat_radius_mm": rt_mm, "contraction": cr, "expansion": eps, "cylinder": round(152.4 / rt_mm, 4), "converge_deg": 25, "upstream_radius": 2.0, "downstream_radius": 0.4, "nozzle": nozzle}
N1025 = {"bell": {"start_deg": 43.0, "end_deg": 8.5, "length": 0.8731}}
N428 = {"bell": {"start_deg": 42.5, "end_deg": 15.0, "length": 0.5958}}
N440 = {"bell": {"start_deg": 42.5, "end_deg": 15.0, "length": 0.5988}}
CASE1 = [(112, 1025, 2449, 3.84), (113, 1025, 2430, 4.36), (114, 1025, 2460, 5.08), (115, 1025, 2423, 5.49), (116, 1025, 2445, 2.85), (117, 1025, 2421, 3.19), (120, 1025, 2418, 4.30),
         (121, 1025, 2450, 4.11), (123, 1025, 2414, 3.19), (124, 1025, 2455, 2.78), (125, 1025, 2408, 3.74), (136, 428, 2353, 3.04), (137, 428, 2426, 4.29)]
for r, eps, pt, of in CASE1:
    eng(f"c1 {r} class", "O2", "H2", of, pt / 1e3, shape12(12.7, 4.22, eps, N1025 if eps == 1025 else N428), 500, 200, 0.007 * of, 0.005 * pt / 1e3, burning=GAS_LIQUID)
for of in (3.0, 4.0, 5.0, 6.0):
    eng(f"c1 low area of{of:g} class", "O2", "H2", of, 2.44, shape12(12.7, 4.22, 1.4, {"cone": {"half_deg": 15}}), 500, 200, 0.007 * of, 0.0122, burning=GAS_LIQUID)
eng("c1 112 literal", "O2", "H2", 3.84, 2.449, shape12(12.7, 4.22, 1025, N1025), 500, 200, 0.027, 0.0122)
CASE2 = [(569, 1025, 12.485, 12.448, 3.89, 16.563, 297.1, 13.509, 112.6), (570, 1025, 12.867, 12.797, 5.97, 15.316, 297.1, 14.393, 117.8), (571, 1025, 12.675, 12.621, 4.70, 15.863, 297.3, 13.967, 121.6),
         (575, 1025, 14.562, 14.502, 4.65, 18.317, 296.3, 16.138, 108.6), (576, 1025, 14.850, 14.775, 5.68, 17.837, 296.8, 16.778, 111.6), (577, 1025, 14.429, 14.373, 4.47, 18.353, 296.8, 15.998, 115.0),
         (580, 1025, 16.586, 16.531, 4.27, 21.422, 298.9, 18.521, 106.6), (601, 440, 12.993, 12.923, 6.15, 15.311, 300.7, 14.480, 109.1), (602, 440, 12.740, 12.681, 5.11, 15.570, 299.5, 14.011, 109.6),
         (603, 440, 12.621, 12.581, 4.01, 16.431, 299.3, 13.707, 113.0)]
for r, eps, pa, pt, of, pf, tf, po, to in CASE2:
    s = shape12(12.7, 4.223, 1025, N1025) if eps == 1025 else shape12(12.62, 4.274, 440, N440)
    inj = {"element": "shear_coax", "elements": 36, "gas": "fuel", "drop_oxidizer": round(po / pa - 1, 4), "drop_fuel": round(pf / pa - 1, 4), "hole_fuel_mm": 8.47, "oxidizer_k": to, "fuel_k": tf}
    eng(f"c2 {r} class", "O2(L)", "H2", of, pt, s, 600, 200, 0.007 * of, 0.005 * pt, burning=GAS_LIQUID)
    eng(f"c2 {r} injector", "O2(L)", "H2", of, pt, s, 600, 200, 0.007 * of, 0.005 * pt, injector=inj)
eng("c2 569 literal", "O2(L)", "H2", 3.89, 12.448, shape12(12.7, 4.223, 1025, N1025), 600, 200, 0.027, 0.0622)

# ---- case 3: Apollo storables, 100 psia at the throat
P3, OF3 = 0.689476, (1.4, 1.6, 1.8, 2.0, 2.2)
INJ_C = {"element": "triplet", "elements": 129, "hole_oxidizer_mm": 1.410, "hole_fuel_mm": 1.545, "oxidizer_k": 290, "fuel_k": 290}
def shape3(cr, cyl, eps, nozzle, rt=3.91 * IN):
    return {"throat_radius_mm": round(rt, 3), "contraction": cr, "expansion": eps, "cylinder": cyl, "converge_deg": 15, "upstream_radius": 2.0, "downstream_radius": 2.0, "nozzle": nozzle}
CHAMBERS3 = {"12.7": (1.897, 0.2276), "32.6": (1.897, 2.913), "42.6": (1.897, 4.2557), "52.5": (1.897, 5.5984), "62.5": (1.897, 6.9411), "45.9": (2.320, 3.7114)}
CONE15 = {"cone": {"half_deg": 15}}
LARGE3 = {"cone60": (60, CONE15, 3.91 * IN), "sps60": (60, {"rao_bell": {"length": 0.8}}, 3.91 * IN), "transtage40": (40, {"rao_bell": {"length": 0.8}}, 3.738 * IN)}
for of in OF3:
    for l, (cr, cyl) in CHAMBERS3.items():
        eng(f"c3 L{l} of{of:g} injector", "N2O4(L)", A50, of, P3, shape3(cr, cyl, 1.3, CONE15), 1500, 500, 0.01 * of, 0.005 * P3, injector=INJ_C)
    eng(f"c3 L42.6 of{of:g} class", "N2O4(L)", A50, of, P3, shape3(1.897, 4.2557, 1.3, CONE15), 1500, 500, 0.01 * of, 0.005 * P3)
    for n, (eps, noz, rt) in LARGE3.items():
        s = shape3(1.897, 4.2557, eps, noz, rt)
        eng(f"c3 {n} of{of:g} injector", "N2O4(L)", A50, of, P3, s, 1500, 500, 0.01 * of, 0.005 * P3, injector=INJ_C)
        eng(f"c3 {n} of{of:g} class", "N2O4(L)", A50, of, P3, s, 1500, 500, 0.01 * of, 0.005 * P3)

# ---- case 4: LOX/RP-1 calorimeter, short chamber
FACE4 = 0.983  # stagnation pressure at the nozzle entrance over the pressure at the face
def shape4(conv, cyl): return {"throat_radius_mm": 32.95, "contraction": 3.43, "expansion": 5.8, "cylinder": cyl, "converge_deg": conv, "nozzle": CONE15}
def inj4(n): return {"element": "triplet", "elements": 37, "hole_oxidizer_mm": 1.489 if n == 1 else 2.18, "hole_fuel_mm": 1.702 if n == 1 else 2.00, "oxidizer_k": 100, "fuel_k": 298}
CASE4 = [("28", 4.29, 2.626, 1), ("29a", 4.34, 2.795, 1), ("29b", 4.33, 3.006, 1), ("31a", 4.34, 2.860, 1), ("31b", 4.31, 2.990, 1), ("32a", 4.35, 2.386, 1), ("32b", 4.32, 2.664, 1), ("x", 4.32, 3.32, 1), ("33", 8.87, 3.324, 2)]
for r, pc, of, n in CASE4:
    p0, s = FACE4 * pc, shape4(8.7, 1.945)
    eng(f"c4 {r} injector", "O2(L)", "RP-1", of, p0, s, 600, 200, 0.01 * of, 0.01 * p0, injector=inj4(n))
    eng(f"c4 {r} class", "O2(L)", "RP-1", of, p0, s, 600, 200, 0.01 * of, 0.01 * p0)
    if r in ("28", "33"):
        for t in (400, 800): eng(f"c4 {r} wall{t}", "O2(L)", "RP-1", of, p0, s, t, 0, 0, 0)
        eng(f"c4 {r} converge25", "O2(L)", "RP-1", of, p0, shape4(25, 5.326), 600, 0, 0, 0, injector=inj4(n))

# ---- case 7: film-cooled GH2/GO2 thruster
SHAPE7 = {"throat_radius_mm": 6.35, "contraction": 4.0, "expansion": 33, "cylinder": 15.8, "converge_deg": 30, "nozzle": {"cone": {"half_deg": 19}}}
FACE7 = 0.987
for pc in (255, 370, 500):
    for of in (4, 5, 6, 7, 8):
        p0 = FACE7 * pc / 1e3
        eng(f"c7 p{pc} of{of} class", "O2", "H2", of, p0, SHAPE7, 450, 150, 0.01 * of, 0.01 * p0, burning=GAS_LIQUID)
        for film in (60, 75):
            inj = {"element": "shear_coax", "elements": 40, "gas": "fuel", "hole_oxidizer_mm": 0.2, "film": film / 100, "mixing": 0.95}
            eng(f"c7 p{pc} of{of} film{film}", "O2", "H2", of, p0, SHAPE7, 450, 150, 0.01 * of, 0.01 * p0, injector=inj)

# ---- ideal characteristic velocity: a throat of 1 m radius with gentle walls and complete burning, so friction and curvature hardly count
REF = {"throat_radius_mm": 1000, "contraction": 10, "expansion": 3, "cylinder": 2, "converge_deg": 20, "upstream_radius": 10, "downstream_radius": 2, "nozzle": CONE15}
def ref(tag, ox, fuel, p0, ofs):
    for of in ofs: eng(f"ref {tag} of{of:g}", ox, fuel, of, p0, REF, 1500, 0, 0, 0, burning=[1.0, 1.0, 1.0])
ref("c1", "O2", "H2", 2.44, (2.5, 3.25, 4.0, 4.75, 5.5, 6.25))
ref("c2", "O2(L)", "H2", 13.5, (3.5, 4.25, 5.0, 5.75, 6.5))
ref("c3", "N2O4(L)", A50, P3, OF3)
ref("c4", "O2(L)", "RP-1", FACE4 * 4.32, (2.3, 2.7, 3.0, 3.4))
ref("c4hi", "O2(L)", "RP-1", FACE4 * 8.87, (3.324,))
for pc in (255, 370, 500): ref(f"c7 p{pc}", "O2", "H2", FACE7 * pc / 1e3, (4, 5, 6, 7, 8))

def fname(n): return n.replace(" ", "-") + ".json"
def safe(n): return "".join(c.lower() if c.isascii() and c.isalnum() else "-" for c in n)
def saved(n):
    f = [p for p in glob.glob(os.path.join(RUNS, safe(n) + "-????????.json"))]
    assert len(f) <= 1, f
    return f[0] if f else None

def engines():
    os.makedirs(ENG, exist_ok=True)
    for n, e in E.items():
        with open(os.path.join(ENG, fname(n)), "w") as f: f.write(json.dumps(e, indent=1) + "\n")
    print(len(E), "engine files")

def run(binary):
    """One simulator at a time, low priority. Runs already saved are skipped; failures are recorded as printed."""
    os.makedirs(RUNS, exist_ok=True)
    for n in E:
        if saved(n): continue
        r = subprocess.run(["nice", "-n", "15", binary, "run", os.path.join("engines", fname(n)), "--out", "runs"], cwd=HERE, capture_output=True, text=True)
        if r.returncode or not saved(n):
            with open(os.path.join(HERE, "failures.txt"), "a") as f: f.write(f"{n}: exit {r.returncode}: {r.stderr.strip()[:600]}\n")
        print(n, r.returncode, flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "engines": engines()
    elif sys.argv[1] == "run": run(sys.argv[2])
    elif sys.argv[1] == "table":
        import table
        table.main()
