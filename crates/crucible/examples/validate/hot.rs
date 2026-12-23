//! Whole engines fired on a stand, each described in the program's own input format, and the nuclear thermal engine's nozzle flow.
use crate::{heat, walls, csv, each, json, num, Ask, Case, Point};
use crucible::{assess::*, case::{self, Detail, Numbers}, engine::*, equilibrium::Mixture, gas::numbers, plan::Plan, rocket1d, spec::*};
use std::{collections::BTreeMap, f64::consts::PI, sync::{Arc, Mutex}};

pub fn engine(file: &str) -> Spec { serde_json::from_value(json(file)).unwrap() }
/// An engine's numbers, with their error band when it was asked for.
pub struct Solved { pub spec: Spec, pub o: Outcome, pub a: Option<Assessment>, n: Numbers }
/// Solved once per run, however many cases ask for it.
pub fn solve(spec: &Spec, ask: &Ask) -> Result<Arc<Solved>, String> {
    static DONE: Mutex<BTreeMap<String, Arc<Solved>>> = Mutex::new(BTreeMap::new());
    let key = serde_json::to_string(spec).unwrap();
    if let Some(x) = DONE.lock().unwrap().get(&key) { return Ok(x.clone()) }
    let x = Arc::new(fresh(spec, ask)?);
    DONE.lock().unwrap().insert(key, x.clone());
    Ok(x)
}
fn fresh(spec: &Spec, ask: &Ask) -> Result<Solved, String> {
    if ask.band {
        let (a, o) = assess_here(&case::Case::Gas(spec.clone()), &Default::default(), &Plan { nr: ask.nr, band_nr: 8.max(ask.nr / 2), cores: 1, seconds: 0. }, Watch::default()).map_err(|e| format!("{}: {e}", spec.name))?;
        let Detail::Gas(o) = o.detail else { unreachable!() };
        let n = a.bands.iter().map(|(k, b)| (k.clone(), b.central)).collect();
        return Ok(Solved { spec: spec.clone(), o: *o, a: Some(a), n });
    }
    let burn = spec.burning_range()[0];
    let at = |nr| std::panic::catch_unwind(|| run(&spec.engine(), &Settings { nr, ..Default::default() })).map_err(|_| format!("{} could not be solved", spec.name));
    let (a, b) = rayon::join(|| at(ask.nr), || at(ask.nr / 2));
    let (a, b) = (a?, b?);
    if !(a.converged && b.converged) { return Err(format!("{} did not settle", spec.name)) }
    let (x, y) = (numbers(&a, burn), numbers(&b, burn));
    let n = x.iter().filter_map(|(k, v)| Some((k.clone(), 2. * v - y.get(k)?))).collect();
    Ok(Solved { spec: spec.clone(), o: a, a: None, n })
}
impl Solved {
    pub fn value(&self, name: &str) -> f64 { self.n.get(name).copied().unwrap_or(f64::NAN) }
    /// One of the program's own quantities, scaled, against its measurement. Sources in `but` do not count.
    pub fn point(&self, name: &str, as_: &str, unit: &str, at: &str, scale: f64, but: &[&str], measured: f64) -> Point {
        let p = Point::new(as_, at, unit, measured, scale * self.value(name));
        let Some(b) = self.a.as_ref().and_then(|a| a.bands.get(name)) else { return p };
        let (mut lo, mut hi) = (b.central, b.central);
        let moves = &self.a.as_ref().unwrap().moves;
        for s in b.sources.iter().filter(|s| !moves.iter().any(|m| m.name == s.name && but.contains(&m.key.as_str()))) { lo += s.low_end.min(s.high_end).min(0.); hi += s.low_end.max(s.high_end).max(0.); }
        p.within(scale * lo, scale * hi)
    }
    pub fn throat_area(&self) -> f64 { PI * (self.spec.shape.throat_radius_mm * 1e-3).powi(2) }
    /// Thrust over stagnation pressure and throat area: nothing of the burning is in it.
    pub fn thrust_coefficient(&self, at: &str, measured: f64) -> Point { self.point("thrust_vac", "vacuum thrust coefficient", "", at, 1. / (self.spec.pressure_mpa * 1e6 * self.throat_area()), &["pressure_mpa"], measured) }
    /// Pressure [Pa] and heat flux [W/m2] where the metal wall has this area ratio past the throat.
    pub fn wall(&self, ratio: f64) -> Option<[f64; 2]> {
        let c = self.spec.chamber().contour();
        let rt = c.throat().1;
        let k = (0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= ratio)?;
        let z = c.z[k];
        let (p, q): (Vec<(f64, f64)>, Vec<(f64, f64)>) = self.o.wall_p.iter().zip(&self.o.layer).map(|(w, l)| (*w, (w.0, l.q))).unzip();
        (z <= p.last()?.0 * 1.02).then(|| [crate::lerp(&p, z), crate::lerp(&q, z)])
    }
}
/// The characteristic velocity of complete burning in one dimension.
pub fn ideal_cstar(s: &Spec) -> f64 { let sup = s.supply(); rocket1d::ideal(&Mixture::new(&sup), s.pressure_mpa * 1e6, sup.h0, s.shape.expansion, false).cstar }
pub fn told<T>(r: Result<T, String>) -> Option<T> { r.map_err(crate::unsolved).ok() }

pub fn cases() -> Vec<Case> {
    vec![
        Case { folder: "hydrogen_gas", title: "Hydrogen and oxygen gas, area ratio 1025", source: "NASA TP-2720 and TP-2726 (1987): 13 firings, 25 mm throat, 2.4 MPa, nozzles of area ratio 1025 and 428 in vacuum. NASA TM-100917 (1988): the same up to 6.9 MPa.", learned: &[("wall pressure", "no"), ("wall heat flux, ", "no"), ("characteristic", "no"), ("flow", "no"), ("", "which of two calming rules to use; the rule's numbers are from air")], solve: |a| hydrogen("hydrogen_gas", a) },
        Case { folder: "hydrogen_lox", title: "Hydrogen and liquid oxygen, area ratio 1025", source: "NASA/TP-1999-208522: 10 firings, 25 mm throat, 12 to 17 MPa, area ratios 1025 and 440 in vacuum.", learned: &[("wall", "no"), ("impact", "no"), ("thrust", "no"), ("vacuum thrust", "no"), ("", "upper end of the burning range")], solve: |a| hydrogen("hydrogen_lox", a) },
        Case { folder: "storable", title: "Apollo storables, 27 kN", source: "NASA TN D-3566 (1966): N2O4 with Aerozine-50, 0.69 MPa, three large nozzles in vacuum and six chamber lengths.", learned: &[], solve: storable },
        Case { folder: "kerosene", title: "Kerosene calorimeter chamber", source: "NASA TP-2862 (1988): liquid oxygen and RP-1, 4.3 and 8.9 MPa, water-cooled chamber that measures its own heat load.", learned: &[], solve: kerosene },
        Case { folder: "film_thruster", title: "Film-cooled thruster, 110 N", source: "NASA TM-106281 (1993): hydrogen and oxygen gas, 60 or 75% of the hydrogen as a cooling film, area ratio 33 cone.", learned: &[("", "the film mixing law was adopted because it helped here")], solve: film },
        Case { folder: "rl10a33a", title: "RL10A-3-3A", source: "NASA TM-107318 (1997), Table 6.1.1: a cycle model held to engine tests within 4%, not a measurement.", learned: &[], solve: rl10 },
        Case { folder: "nuclear_thermal", title: "Nuclear thermal, XE-Prime", source: "Aerojet NTO-R-0171 (1969): hydrogen from a reactor, six steady holds; flow partly from the same chamber pressure.", learned: &[], solve: nuclear },
    ]
}
fn hydrogen(dir: &str, ask: &Ask) -> Vec<Point> {
    let (base, walls) = (engine(&format!("{dir}/engine.json")), csv(&format!("{dir}/wall_pressure.csv")));
    let mut v = each(&csv(&format!("{dir}/firings.csv")), |r| {
        let mut s = base.clone();
        let (id, eps, p, of) = (r["reading"].as_str(), num(r, "area_ratio"), num(r, "pressure_mpa"), num(r, "mixture_ratio"));
        s.name = format!("{dir} {id}");
        (s.shape.expansion, s.pressure_mpa) = (eps, p);
        // The chamber stays as it is whatever the throat was that day.
        let rt = num(r, "throat_radius_mm");
        (s.shape.contraction, s.shape.throat_radius_mm) = (s.shape.contraction * (s.shape.throat_radius_mm / rt).powi(2), rt);
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
        s.uncertain.insert("mixture_ratio".into(), 0.007 * of);
        s.uncertain.insert("pressure_mpa".into(), 0.005 * p);
        let Some(x) = told(solve(&s, ask)) else { return vec![] };
        let mut v = vec![
            x.point("isp_vac", "vacuum Isp", "s", id, 1., &[], num(r, "isp_vac_s")), x.point("thrust_vac", "thrust in vacuum", "N", id, 1., &[], num(r, "thrust_vac_n")), x.thrust_coefficient(id, num(r, "thrust_coefficient")),
            x.point("cstar", "characteristic velocity", "m/s", id, 1., &[], num(r, "cstar_m_s")), x.point("mdot", "flow", "kg/s", id, 1., &[], num(r, "flow_kg_s")),
        ];
        let taps: Vec<(f64, f64)> = if dir == "hydrogen_gas" { walls.iter().filter(|w| w["reading"] == id).flat_map(|w| w.iter().filter(|q| q.0 != "reading").map(|q| (q.0.parse().unwrap(), q.1.parse().unwrap()))).collect() } else { walls.iter().filter(|w| w["reading"] == id).map(|w| (num(w, "area_ratio"), num(w, "pressure_kpa"))).collect() };
        for (a, m) in taps { if let Some(w) = x.wall(a) { v.push(Point::new(if a <= 500. { "wall pressure, area ratio up to 500" } else { "wall pressure, area ratio 635 to 975" }, format!("{id} at {a}"), "kPa", m, w[0] / 1e3)) } }
        v
    });
    v.extend(heat::against(walls::rockets(dir), ask, |_| "wall heat flux in the nozzle".into()));
    if dir == "hydrogen_lox" {
        let mut readings: Vec<String> = csv("hydrogen_lox/rakes.csv").iter().map(|r| r["reading"].clone()).collect();
        readings.dedup();
        v.extend(each(&readings, |n| walls::rakes(n, ask.nr.max(32)).into_iter().map(|(y, m, o)| Point::new(if y < 0.7 { "impact pressure at the exit, within 0.7 in of the wall" } else { "impact pressure at the exit, further out" }, format!("{n}, {y} in"), "kPa", m, o)).collect()));
    }
    if dir == "hydrogen_gas" { v.extend(heat::against(walls::sweep(), ask, |t| format!("wall heat flux, {}", t.group.replace("TM-100917 ", "")))) }
    v
}
/// The three large nozzles with the walls the report prints.
pub fn storable_nozzle(which: &str, of: f64) -> Spec {
    let mut s = engine("storable/engine.json");
    s.name = format!("storable {which}");
    if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
    s.uncertain.insert("mixture_ratio".into(), 0.01 * of);
    if which != "cone" {
        let (file, rt) = if which == "sps" { ("storable/sps_contour.csv", 3.910) } else { ("storable/transtage_contour.csv", 3.740) };
        s.shape.throat_radius_mm = rt * 25.4;
        if which == "transtage" { s.shape.expansion = 40.; }
        s.shape.nozzle = NozzleSpec::Points { wall: csv(file).iter().map(|r| [num(r, "x_in") / rt, num(r, "r_in") / rt]).collect(), error: 0.0005 };
    }
    s
}
fn storable(ask: &Ask) -> Vec<Point> {
    let mut v = each(&csv("storable/nozzles.csv"), |r| {
        let (which, of) = (r["nozzle"].as_str(), num(r, "mixture_ratio"));
        let Some(x) = told(solve(&storable_nozzle(which, of), ask)) else { return vec![] };
        let at = format!("{which}, mixture {of}");
        let mut v = vec![x.thrust_coefficient(&at, num(r, "thrust_coefficient"))];
        if num(r, "isp_vac_s").is_finite() { v.push(x.point("isp_vac", "vacuum Isp", "s", &at, 1., &[], num(r, "isp_vac_s"))) }
        v
    });
    v.extend(each(&csv("storable/chambers.csv"), |r| {
        let mut s = storable_nozzle("cone", num(r, "mixture_ratio"));
        let (l, cr) = (r["l_star_in"].as_str(), num(r, "contraction"));
        s.shape.expansion = 1.3;
        (s.shape.contraction, s.shape.cylinder) = (cr, num(r, "cylinder"));
        let Some(x) = told(solve(&s, ask)) else { return vec![] };
        let short = l == "12.7";
        vec![x.point("cstar", if short { "c* efficiency, very short chamber" } else { "c* efficiency" }, "%", &format!("L* {l} in, mixture {}", r["mixture_ratio"]), 100. / ideal_cstar(&s), &["pressure_mpa", "mixture_ratio"], num(r, "cstar_efficiency"))]
    }));
    v
}
fn kerosene(ask: &Ask) -> Vec<Point> {
    let base = engine("kerosene/engine.json");
    each(&csv("kerosene/firings.csv"), |r| {
        let mut s = base.clone();
        let (id, of) = (r["run"].as_str(), num(r, "mixture_ratio"));
        s.name = format!("kerosene {id}");
        // Stagnation pressure at the nozzle over pressure at the face, for this contraction.
        s.pressure_mpa = 0.983 * num(r, "face_pressure_mpa");
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
        if let Some(j) = &mut s.injector { if r["injector"] == "2" { (j.hole_oxidizer_mm, j.hole_fuel_mm) = (Some(2.18), Some(2.0)) } }
        s.uncertain.insert("mixture_ratio".into(), 0.01 * of);
        s.uncertain.insert("pressure_mpa".into(), 0.01 * s.pressure_mpa);
        let Some(x) = told(solve(&s, ask)) else { return vec![] };
        let q = if r["injector"] == "2" { "throat heat flux, 8.9 MPa" } else { "throat heat flux, 4.3 MPa" };
        vec![x.point("cstar", "c* efficiency", "%", id, 100. / ideal_cstar(&s), &["pressure_mpa", "mixture_ratio"], num(r, "cstar_efficiency")), Point::new(q, format!("run {id}, mixture {of}"), "MW/m2", num(r, "throat_flux_mw_m2"), x.wall(1.0005).map_or(f64::NAN, |w| w[1] / 1e6))]
    }).into_iter().filter(|p| p.measured.is_finite()).collect()
}
fn film(ask: &Ask) -> Vec<Point> {
    let base = engine("film_thruster/engine.json");
    each(&csv("film_thruster/firings.csv"), |r| {
        let mut s = base.clone();
        let (p, of, f) = (num(r, "face_pressure_kpa"), num(r, "mixture_ratio"), num(r, "film_percent"));
        s.pressure_mpa = 0.987 * p / 1e3;
        s.name = format!("film thruster {p} {of} {f}");
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
        if let Some(j) = &mut s.injector { j.film = f / 100. }
        s.uncertain.insert("mixture_ratio".into(), 0.01 * of);
        s.uncertain.insert("pressure_mpa".into(), 0.01 * s.pressure_mpa);
        told(solve(&s, ask)).map(|x| x.point("isp_vac", &format!("vacuum Isp, {f}% film"), "s", &format!("{p} kPa, mixture {of}"), 1., &[], num(r, "isp_vac_s"))).into_iter().collect()
    })
}
fn rl10(ask: &Ask) -> Vec<Point> {
    let s = engine("rl10a33a/engine.json");
    let Some(x) = told(solve(&s, ask)) else { return vec![] };
    let m = json("rl10a33a/measured.json");
    let v = |k: &str| m[k].as_f64().unwrap();
    let at = "O/F 5.055";
    vec![x.point("isp_vac", "vacuum Isp", "s", at, 1., &[], v("isp_vac_s")), x.point("thrust_vac", "thrust in vacuum", "N", at, 1., &[], v("thrust_vac_n")), x.point("mdot", "flow", "kg/s", at, 1., &[], v("flow_kg_s")), Point::new("heat into the walls", at, "MW", v("wall_heat_mw"), x.o.heat / 1e6)]
}
fn nuclear(ask: &Ask) -> Vec<Point> {
    let base = engine("nuclear_thermal/engine.json");
    each(&csv("nuclear_thermal/xe_holds.csv"), |r| {
        let mut s = base.clone();
        let t = num(r, "temperature_r") / 1.8;
        s.pressure_mpa = num(r, "pressure_psia") * 6894.757e-6;
        if let Feed::Heated { temperature_k, .. } = &mut s.feed { *temperature_k = t }
        s.name = format!("XE {t:.0} K");
        s.uncertain.insert("temperature_k".into(), num(r, "temperature_error_r") / 1.8);
        s.uncertain.insert("pressure_mpa".into(), num(r, "pressure_error_psia") * 6894.757e-6);
        told(solve(&s, ask)).map(|x| x.point("mdot", "nozzle flow", "kg/s", &format!("{t:.0} K"), 1., &[], num(r, "flow_lb_s") * 0.45359237)).into_iter().collect()
    })
}
