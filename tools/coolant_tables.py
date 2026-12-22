"""Property tables of rocket coolants for crates/crucible/src/coolant.rs, written to data/coolants/*.json.

    uv run --python 3.12 --with CoolProp==8.1.0 --with rocketprops==0.1.10 tools/coolant_tables.py

Sources
- hydrogen (para and normal), methane, oxygen, water, ethanol: CoolProp's reference equations of state and transport models.
- rp1: liquid density, heat capacity, viscosity, conductivity, vapor pressure, latent heat and surface tension along the saturation line from
  RocketProps (which draws on NIST's RP-1 model). Pressure dependence and the supercritical region follow n-dodecane's equation of state
  (CoolProp) at the same reduced temperature and pressure, scaled to meet the RP-1 line. Good to a few percent as a liquid; above about 640 K only a guide.
- mmh, udmh, hydrazine, a50: RocketProps' saturated-liquid lines with its compressed-liquid density; vapor as an ideal gas with a compressibility
  chosen to meet the critical point. Liquid only up to 97% of the critical temperature.

Layout: rows of constant pressure (log-spaced), columns of enthalpy (the same for every row, unevenly spaced). Each node holds temperature,
density, heat capacity, viscosity and conductivity. Two-phase nodes hold the homogeneous mixture. Enthalpy is zero for the liquid at the first node.
"""
import json, math, sys
from pathlib import Path
import numpy as np
import CoolProp.CoolProp as CP
from rocketprops.rocket_prop import get_prop

OUT = Path(__file__).resolve().parent.parent / "data" / "coolants"
NP, NH = 36, 150
sig = lambda x, n=5: float(f"{x:.{n}g}")


def two_phase(x, l, v):
    """Homogeneous mixture of liquid l and vapor v at quality x: (T, rho, cp, mu, k)."""
    rho = 1 / (x / v[1] + (1 - x) / l[1])
    return (l[0], rho, (1 - x) * l[2] + x * v[2], 1 / (x / v[3] + (1 - x) / l[3]), 1 / (x / v[4] + (1 - x) / l[4]))


class Fluid:
    """CoolProp fluid."""
    def __init__(self, name, t0, t1):
        self.f, self.t0, self.t1 = name, t0, t1
        self.tc, self.pc, self.m = CP.PropsSI("Tcrit", name), CP.PropsSI("pcrit", name), CP.PropsSI("M", name)
        self.as_ = CP.AbstractState("HEOS", name)
        self.t0 = self.coldest(2 * self.pc)
        self.ref = CP.PropsSI("H", "T", self.t0, "P", 2 * self.pc, name)

    def sat(self, p):
        if p >= 0.999 * self.pc: return None
        g = lambda k, q: CP.PropsSI(k, "P", p, "Q", q, self.f)
        side = lambda q: (g("T", q), g("D", q), g("C", q), self.tr("V", p, q), self.tr("L", p, q))
        return dict(t=g("T", 0), hl=g("H", 0) - self.ref, hv=g("H", 1) - self.ref, l=side(0), v=side(1), s=self.sigma(g("T", 0)))
    def sigma(self, t):
        try: return CP.PropsSI("I", "T", t, "Q", 0, self.f)
        except Exception: return 0.
    def coldest(self, p):
        """Lowest liquid temperature at this pressure: the freezing line, or t0."""
        try: return max(self.t0, self.as_.melting_line(CP.iT, CP.iP, p) + 0.1)
        except ValueError: return self.t0
    def tr(self, k, p, q): return CP.PropsSI(k, "P", p, "Q", q, self.f)
    def pt(self, p, t):
        a = self.as_
        a.update(CP.PT_INPUTS, p, t)
        return a.hmass() - self.ref, (t, a.rhomass(), a.cpmass(), self.visc(a), a.conductivity())
    def visc(self, a): return a.viscosity()
    def at(self, p, h):
        s = self.sat(p)
        if s and s["hl"] < h < s["hv"]: return two_phase((h - s["hl"]) / (s["hv"] - s["hl"]), s["l"], s["v"])
        a = self.as_
        try:
            a.update(CP.HmassP_INPUTS, h + self.ref, p)
            if a.T() < self.coldest(p) - 1e-6 or a.T() > self.t1: raise ValueError
            return (a.T(), a.rhomass(), a.cpmass(), self.visc(a), a.conductivity())
        except ValueError:
            # Colder than the table's range at this pressure (or hotter): hold the end state and let T follow the heat capacity.
            c = self.coldest(p)
            lo = self.pt(p, c)
            if h < lo[0]: return (max(c + (h - lo[0]) / lo[1][2], 0.5 * c),) + lo[1][1:]
            hi = self.pt(p, self.t1)
            return (self.t1 + (h - hi[0]) / hi[1][2],) + hi[1][1:]


class Kerosene:
    """RP-1: saturated liquid from RocketProps, everything else by corresponding states with n-dodecane."""
    F = "n-Dodecane"
    def __init__(self):
        self.r = get_prop("RP1")
        self.tc, self.pc, self.m = self.r.Tc / 1.8, self.r.Pc * 6894.757, 0.1748
        self.td, self.pd = CP.PropsSI("Tcrit", self.F), CP.PropsSI("pcrit", self.F)
        self.t0, self.t1 = 270., 719.
        self.as_ = CP.AbstractState("HEOS", self.F)
        # Ratios RP-1 / dodecane along the liquid saturation line, frozen above 0.93 of the critical temperature.
        self.ts = np.linspace(self.t0, 0.93 * self.tc, 60)
        self.k = np.array([self._ratio(t) for t in self.ts])
        # Enthalpy on isobars from the scaled heat capacity.
        self.grid = np.unique(np.concatenate([np.linspace(self.t0, self.t1, 450), self.tc + np.linspace(-15, 15, 90)]))
        self.iso = {}
    def _ratio(self, t):
        r = self.r; R = 1.8 * t; td = t * self.td / self.tc
        g = lambda k: CP.PropsSI(k, "T", td, "Q", 0, self.F)
        return [r.SGLiqAtTdegR(R) * 1000 / g("D"), r.CpAtTdegR(R) * 4186.8 / g("C"), r.ViscAtTdegR(R) * 0.1 / g("V"), r.CondAtTdegR(R) * 1.730735 / g("L")]
    def raw(self, p, t):
        a = self.as_
        a.update(CP.PT_INPUTS, p * self.pd / self.pc, min(t * self.td / self.tc, 699.9))
        k = [np.interp(t, self.ts, self.k[:, j]) for j in range(4)]
        return (t, a.rhomass() * k[0], a.cpmass() * k[1], a.viscosity() * k[2], a.conductivity() * k[3])
    def line(self, p):
        if p not in self.iso:
            s = self.sat(p, False)
            t = self.grid if s is None else self.grid[abs(self.grid - s) > 0.05]
            v = [self.raw(p, x) for x in t]
            c = np.array([x[2] for x in v]); h = np.concatenate([[0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(t))])
            lat = 0.
            if s is not None:
                lat = self.r.HvapAtTdegR(1.8 * s) * 2326.
                h = h + np.where(t > s, lat, 0.)
            self.iso[p] = (h, t, v, s, lat)
        return self.iso[p]
    def sat(self, p, full=True):
        if p >= 0.995 * self.pc: return None
        lo, hi = 0.5 * self.tc, self.tc
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if self.r.PvapAtTdegR(1.8 * m) * 6894.757 < p: lo = m
            else: hi = m
        t = 0.5 * (lo + hi)
        if not full: return t
        h, ts, v, _, lat = self.line(p)
        i = int(np.searchsorted(ts, t))
        hl = h[i - 1] + v[i - 1][2] * (t - ts[i - 1])
        a = dict(t=t, hl=hl, hv=hl + lat, l=(t,) + v[i - 1][1:], v=(t,) + v[i][1:], s=self.r.SurfAtTdegR(1.8 * t) * 175.1268)
        return a
    def at(self, p, h):
        s = self.sat(p)
        if s and s["hl"] < h < s["hv"]: return two_phase((h - s["hl"]) / (s["hv"] - s["hl"]), s["l"], s["v"])
        hs, ts, v, _, _ = self.line(p)
        i = min(max(int(np.searchsorted(hs, h)), 1), len(hs) - 1)
        f = (h - hs[i - 1]) / (hs[i] - hs[i - 1])
        f = min(max(f, 0.), 1.) if h <= hs[-1] else 1.
        o = [a + f * (b - a) for a, b in zip(v[i - 1], v[i])]
        if h > hs[-1]: o[0] = ts[-1] + (h - hs[-1]) / v[-1][2]
        return tuple(o)


class Storable:
    """MMH, UDMH, hydrazine, A-50: liquid lines from RocketProps, ideal-gas-like vapor."""
    def __init__(self, name, molar, cpv):
        self.r = get_prop(name); r = self.r
        self.tc, self.pc, self.m, self.cpv = r.Tc / 1.8, r.Pc * 6894.757, molar, cpv
        self.t0, self.t1 = r.Tfreeze / 1.8 + 2, 0.97 * self.tc
        self.grid = np.linspace(self.t0, self.t1, 400)
        c = np.array([self.liq(1e5, t)[2] for t in self.grid])
        self.h = np.concatenate([[0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(self.grid))])
    def liq(self, p, t):
        r, R = self.r, 1.8 * t
        sg = r.SGLiqAtTdegR(R)
        try:
            c = r.SG_compressed(R, p / 6894.757)
            if isinstance(c, float) and sg <= c < 1.4 * sg: sg = c
        except Exception: pass
        return (t, sg * 1000, r.CpAtTdegR(R) * 4186.8, r.ViscAtTdegR(R) * 0.1, r.CondAtTdegR(R) * 1.730735)
    def sat(self, p):
        if p >= 0.6 * self.pc: return None
        lo, hi = self.t0, self.t1
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if self.r.PvapAtTdegR(1.8 * m) * 6894.757 < p: lo = m
            else: hi = m
        t = 0.5 * (lo + hi)
        hl = float(np.interp(t, self.grid, self.h)); lat = self.r.HvapAtTdegR(1.8 * t) * 2326.
        return dict(t=t, hl=hl, hv=hl + lat, l=self.liq(p, t), v=self.vap(p, t), s=self.r.SurfAtTdegR(1.8 * t) * 175.1268)
    def vap(self, p, t):
        z = 1 - 0.55 * (p / self.pc) ** 0.7 * (self.tc / t) ** 3 if t < 1.6 * self.tc else 1.
        mu = 1.1e-5 * (t / 400) ** 0.9
        return (t, p * self.m / (8.314463 * t * max(z, 0.35)), self.cpv, mu, mu * self.cpv / 0.85)
    def at(self, p, h):
        s = self.sat(p)
        if s and h > s["hl"]:
            if h < s["hv"]: return two_phase((h - s["hl"]) / (s["hv"] - s["hl"]), s["l"], s["v"])
            return self.vap(p, s["t"] + (h - s["hv"]) / self.cpv)
        t = float(np.interp(h, self.h, self.grid)) if h <= self.h[-1] else self.t1 + (h - self.h[-1]) / self.liq(p, self.t1)[2]
        o = self.liq(p, min(t, self.t1))
        return (t,) + o[1:]


FLUIDS = {
    "parahydrogen": (lambda: Fluid("ParaHydrogen", 14.5, 1000.), "CoolProp 8.1.0 (Leachman 2009 equation of state; its hydrogen transport models)", 0.4, 60e6),
    "hydrogen": (lambda: Fluid("Hydrogen", 14.5, 1000.), "CoolProp 8.1.0 (Leachman 2009; Muzny 2013 viscosity; Assael 2011 conductivity)", 0.4, 60e6),
    "methane": (lambda: Fluid("Methane", 92., 900.), "CoolProp 8.1.0 (Setzmann and Wagner 1991; its methane transport models)", 0.1, 60e6),
    "oxygen": (lambda: Fluid("Oxygen", 56., 900.), "CoolProp 8.1.0 (Schmidt and Wagner 1985; Lemmon and Jacobsen 2004 transport)", 0.1, 60e6),
    "water": (lambda: Fluid("Water", 274., 1000.), "CoolProp 8.1.0 (IAPWS-95 and IAPWS transport)", 0.005, 60e6),
    "ethanol": (lambda: Fluid("Ethanol", 250., 640.), "CoolProp 8.1.0 (Schroeder 2014; its ethanol transport models)", 0.02, 40e6),
    "rp1": (Kerosene, "RocketProps 0.1.10 liquid line; n-dodecane corresponding states (CoolProp 8.1.0) for pressure and above critical", 0.1, 60e6),
    "mmh": (lambda: Storable("MMH", 0.046072, 2100.), "RocketProps 0.1.10 liquid lines; vapor approximate", 0.02, 30e6),
    "udmh": (lambda: Storable("UDMH", 0.060098, 1900.), "RocketProps 0.1.10 liquid lines; vapor approximate", 0.02, 30e6),
    "hydrazine": (lambda: Storable("N2H4", 0.032045, 1900.), "RocketProps 0.1.10 liquid lines; vapor approximate", 0.01, 30e6),
    "a50": (lambda: Storable("A50", 0.0418, 1950.), "RocketProps 0.1.10 liquid lines; vapor approximate", 0.02, 30e6),
}


def build(name):
    make, source, lo, p1 = FLUIDS[name]
    f = make()
    ps = np.geomspace(lo * f.pc, p1, NP)
    ps[int(np.argmin(abs(np.log(ps / f.pc))))] = 1.01 * f.pc if not isinstance(f, Storable) else ps[int(np.argmin(abs(np.log(ps / f.pc))))]
    # Enthalpy nodes: half evenly spaced in temperature (stretched), half in enthalpy, on a mid-pressure isobar.
    hi = max(f.at(p, 0.)[0] for p in ps[:1])
    span = lambda t: brent_h(f, 2 * f.pc if not isinstance(f, Storable) else 0.3 * f.pc, t)
    top = f.t1 if not isinstance(f, Storable) else f.t1
    h1 = span(top)
    if isinstance(f, Storable): h1 = max(h1, (f.sat(ps[0])["hv"]) * 1.1)
    ts = f.t0 + (top - f.t0) * np.linspace(0, 1, NH - NH // 2) ** 1.8
    hs = np.unique(np.concatenate([[span(t) for t in ts], np.linspace(0, h1, NH // 2 + 2)[1:-1]]))
    rows = [[f.at(p, h) for h in hs] for p in ps]
    sats = []
    for p in ps:
        s = f.sat(p)
        if s: sats.append([sig(x, 6) for x in (p, s["t"], s["hl"], s["hv"], s["l"][1], s["v"][1], s["s"], s["l"][2], s["l"][3], s["l"][4])])
    d = dict(name=name, source=source, t_crit=sig(f.tc, 6), p_crit=sig(f.pc, 6), molar_mass=sig(f.m, 6), t_min=f.t0, t_max=f.t1,
             p=[sig(p, 7) for p in ps], h=[sig(h, 7) for h in hs],
             columns=["temperature", "density", "heat_capacity", "viscosity", "conductivity"],
             nodes=[[sig(v) for q in r for v in q] for r in rows],
             saturation_columns=["p", "t", "h_liquid", "h_vapor", "rho_liquid", "rho_vapor", "surface_tension", "cp_liquid", "mu_liquid", "k_liquid"], saturation=sats)
    (OUT / f"{name}.json").write_text(json.dumps(d, separators=(",", ":")) + "\n")
    print(name, "p", ps[0], ps[-1], "h", hs[0], hs[-1], "bytes", (OUT / f"{name}.json").stat().st_size, "finite", all(math.isfinite(v) for r in rows for q in r for v in q), flush=True)


def brent_h(f, p, t):
    """Enthalpy at (p, T) by bisection on the table function."""
    if isinstance(f, Fluid): return f.pt(p, max(t, f.coldest(p)))[0]
    if isinstance(f, Storable): return float(np.interp(t, f.grid, f.h))
    h, ts, _, _, _ = f.line(p)
    return float(np.interp(t, ts, h))


def check(name, points=1500):
    """Worst 1% of the interpolation error in percent above 1.2 times critical pressure, read the way coolant.rs reads the table."""
    f = FLUIDS[name][0]()
    if not isinstance(f, Fluid): return
    d = json.loads((OUT / f"{name}.json").read_text())
    p, h = np.array(d["p"]), np.array(d["h"])
    n = np.array(d["nodes"]).reshape(len(p), len(h), 5)
    n[:, :, 1] = p[:, None] / n[:, :, 1]
    r, err = np.random.default_rng(1), []
    for _ in range(points):
        q, e = math.exp(r.uniform(math.log(1.2 * f.pc), math.log(0.8 * p[-1]))), r.uniform(h[5], h[-2] * (0.35 if r.random() < 0.6 else 1.))
        i, j = np.clip(np.searchsorted(p, q), 1, len(p) - 1), np.clip(np.searchsorted(h, e), 1, len(h) - 1)
        a, b = (q - p[i - 1]) / (p[i] - p[i - 1]), (e - h[j - 1]) / (h[j] - h[j - 1])
        v = (1 - a) * ((1 - b) * n[i - 1, j - 1] + b * n[i - 1, j]) + a * ((1 - b) * n[i, j - 1] + b * n[i, j])
        v[1] = q / v[1]
        err.append(np.abs(v / np.array(f.at(q, e)) - 1))
    print("  error, worst 1% [%], T rho cp mu k:", np.round(100 * np.percentile(err, 99, axis=0), 2), flush=True)


if __name__ == "__main__":
    for n in sys.argv[1:] or FLUIDS:
        build(n)
        check(n)
