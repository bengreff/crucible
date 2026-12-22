//! Differences between nozzle shapes: two nozzles tested on one stand, one after the other, and the same difference from the program.
use crate::{csv, each, hot::*, num, Ask, Case, Point};
use crucible::{assess::Assessment, compare::compare, equilibrium::Mixture, spec::*, table::Isentrope, G0};
use std::{collections::BTreeMap, sync::Arc};

const WIDTH: &str = "the width of the band on a difference, not the difference";
pub fn cases() -> Vec<Case> {
    vec![
        Case { folder: "shapes_cold_air", title: "Three contoured nozzles and a 15 degree cone, cold air", source: "NASA TN D-293 (1960): one rig, 121 mm throat, 1.05 MPa, each nozzle cut to area ratios 10, 15, 20 and 25.", learned: &[("vacuum", "no"), ("", WIDTH)], solve: cold_air },
        Case { folder: "shapes_cones", title: "Cones of 15, 25 and 29 degrees, warm air", source: "NASA TN D-467 (1960): one rig, 165 mm throat, 1 MPa, 920 K, area ratios near 10 and 25.", learned: &[("", WIDTH)], solve: cones },
        Case { folder: "shapes_storable", title: "Cone, Apollo and Titan nozzles, storables", source: "NASA TN D-3566 (1966): one engine with N2O4 and Aerozine-50, 27 kN; area ratio 60 (cone, Apollo) and 40 (Titan).", learned: &[("", WIDTH)], solve: storables },
        Case { folder: "shapes_small_thruster", title: "Bell and cone of equal length, 110 N", source: "NASA TM-107285 (1996): hydrogen and oxygen gas, area ratio 33, throat Reynolds number 20,000 to 40,000, strong film cooling.", learned: &[("", "the film mixing law, on the same thruster with the cone")], solve: small },
    ]
}
/// One nozzle's solution and its number of interest: thrust or Isp times a constant.
struct Side { x: Arc<Solved>, which: &'static str, scale: f64 }
impl Side {
    /// Vacuum thrust over pressure and throat area.
    fn coefficient(x: Arc<Solved>) -> Self { let scale = 1. / (x.spec.pressure_mpa * 1e6 * x.throat_area()); Self { x, which: "thrust_vac", scale } }
    /// The same over the real flow's share of the ideal flow, as the cold rigs quote it.
    fn momentum(x: Arc<Solved>) -> Self { let scale = G0 / ideal_cstar(&x.spec); Self { x, which: "isp_vac", scale } }
    fn value(&self) -> f64 { self.scale * self.x.value(self.which) }
    fn scaled(&self) -> Option<Assessment> {
        let mut a = self.x.a.clone()?;
        a.bands.get_mut(self.which)?.central *= self.scale;
        for m in &mut a.moves { for r in &mut m.runs { if let Some(v) = r.get_mut(self.which) { *v *= self.scale } } }
        Some(a)
    }
}
/// How much more A gives than B [% of B], measured and ours, with the program's own band on a difference.
fn difference(quantity: &str, at: String, a: &Side, b: &Side, measured: f64, error: f64) -> Point {
    let mut p = Point::new(quantity, at, "pt", measured, 100. * (a.value() / b.value() - 1.));
    p.error = Some(error);
    let (Some(x), Some(y)) = (a.scaled(), b.scaled()) else { return p };
    let c = compare(&x, &y, Some(true)).unwrap();
    let d = &c.difference[a.which];
    let s = 100. / b.value();
    p.within(s * d.lo(), s * d.hi())
}
fn heated(name: String, kelvin: f64, wall: f64, mpa: f64, throat_mm: f64, contraction: f64, expansion: f64, arc: f64, nozzle: NozzleSpec) -> Spec {
    Spec {
        // Nitrogen stands in for air: the same heat capacity per molecule, 3% lighter, and both results are ratios to the ideal of the same gas.
        name, feed: Feed::Heated { gas: "N2".into(), temperature_k: kelvin }, pressure_mpa: mpa,
        shape: Shape { throat_radius_mm: throat_mm, contraction, expansion, cylinder: 0.5, converge_deg: 45., upstream_radius: 2., downstream_radius: arc, nozzle },
        wall: WallSpec { temperature_k: wall, regenerative: false, cooling: None }, injector: None, burning: None, uncertain: [("wall_k".to_string(), 10.)].into(),
    }
}
fn cold_air(ask: &Ask) -> Vec<Point> {
    let names = ["cone", "5.02", "5.82", "6.85"];
    let rows = csv("shapes_cold_air/measured.csv");
    let solved: Vec<(String, f64, f64, Side)> = each(&rows, |r| {
        let (n, a) = (r["nozzle"].as_str(), num(r, "area_ratio"));
        let nozzle = if n == "cone" { NozzleSpec::Cone { half_deg: 15. } } else { NozzleSpec::Points { wall: csv(&format!("shapes_cold_air/contour_{n}.csv")).iter().map(|r| [num(r, "x"), num(r, "r")]).collect(), error: 0.001 } };
        let s = heated(format!("cold air {n} {a}"), 295., 285., 1.0534, 60.325, 3.59, a, 2., nozzle);
        told(solve(&s, ask)).map(|x| (n.to_string(), a, num(r, "momentum_coefficient"), Side::momentum(x))).into_iter().collect()
    });
    let mut v: Vec<Point> = solved.iter().map(|(n, a, m, s)| {
        let p = Point::new("vacuum thrust coefficient", format!("{n} at {a}"), "", *m, s.value());
        match s.scaled() { Some(x) => { let b = &x.bands["isp_vac"]; let k = b.central; p.within(k + s.scale * (b.lo() - k), k + s.scale * (b.hi() - k)) } None => p }
    }).collect();
    for area in [10., 15., 20., 25.] {
        for (i, b) in names.iter().enumerate() {
            for a in &names[i + 1..] {
                let find = |n: &str| solved.iter().find(|s| s.0 == n && s.1 == area);
                let (Some(x), Some(y)) = (find(a), find(b)) else { continue };
                v.push(difference(if *b == "cone" { "contoured nozzle over cone" } else { "one contoured nozzle over another" }, format!("{a} over {b} at {area}"), &x.3, &y.3, 100. * (x.2 / y.2 - 1.), 0.5));
            }
        }
    }
    v
}
/// Thrust over the thrust of the same flow expanded perfectly to the outside pressure, where that pressure is the wall's at the exit.
fn design_ratio(x: &Solved) -> f64 {
    let (o, s) = (&x.o, &x.spec);
    let pe = o.wall_p.last().unwrap().1;
    let sup = s.supply();
    let gas = Mixture::new(&sup);
    let line = Isentrope::build(&gas, &gas.chamber(s.pressure_mpa * 1e6, sup.h0), 1e-5);
    o.thrust_at(pe) / (o.mdot * line.at(pe).1)
}
fn cones(ask: &Ask) -> Vec<Point> {
    let rows = csv("shapes_cones/measured.csv");
    let solved: Vec<(f64, f64, f64, f64, Side)> = each(&rows, |r| {
        let (deg, a) = (num(r, "cone_deg"), num(r, "area_ratio"));
        let s = heated(format!("warm air {deg} {a}"), 922., 820., 1., 82.45, 1.92, a, num(r, "throat_arc"), NozzleSpec::Cone { half_deg: deg });
        told(solve(&s, ask)).map(|x| (deg, a, num(r, "vacuum_coefficient"), num(r, "design_ratio"), Side::momentum(x))).into_iter().collect()
    });
    let mut v = vec![];
    for near in [10., 25.] {
        let set: Vec<_> = solved.iter().filter(|s| (s.1 - near).abs() < 5.).collect();
        for (i, b) in set.iter().enumerate() {
            for a in &set[i + 1..] {
                let at = format!("{} over {} degrees near area ratio {near}", a.0, b.0);
                if near == 10. { v.push(difference("steeper cone over shallower", at, &a.4, &b.4, 100. * (a.2 / b.2 - 1.), 0.5)); continue }
                let ours = 100. * (design_ratio(&a.4.x) / design_ratio(&b.4.x) - 1.);
                // The band of the same difference in vacuum, moved to this one's center.
                let q = difference("steeper cone over shallower", at, &a.4, &b.4, 100. * (a.3 / b.3 - 1.), 0.5);
                let shift = ours - q.ours;
                v.push(Point { ours, band: q.band.map(|b| b.map(|b| b + shift)), ..q });
            }
        }
    }
    v
}
fn storables(ask: &Ask) -> Vec<Point> {
    let rows = csv("storable/nozzles.csv");
    let solved: Vec<(String, f64, f64, Side)> = each(&rows, |r| told(solve(&storable_nozzle(&r["nozzle"], num(r, "mixture_ratio")), ask)).map(|x| (r["nozzle"].clone(), num(r, "mixture_ratio"), num(r, "thrust_coefficient"), Side::coefficient(x))).into_iter().collect());
    solved.iter().filter(|s| s.0 != "cone").filter_map(|s| {
        let b = solved.iter().find(|b| b.0 == "cone" && b.1 == s.1)?;
        Some(difference(if s.0 == "sps" { "Apollo contour over cone, same area ratio" } else { "Titan contour at 40 over cone at 60" }, format!("mixture {}", s.1), &s.3, &b.3, 100. * (s.2 / b.2 - 1.), 0.6))
    }).collect()
}
fn small(ask: &Ask) -> Vec<Point> {
    let base = engine("film_thruster/engine.json");
    let wall: Vec<[f64; 2]> = csv("shapes_small_thruster/bell_contour.csv").iter().map(|r| [num(r, "x_cm") / 0.638, num(r, "r_cm") / 0.638]).collect();
    each(&csv("shapes_small_thruster/measured.csv"), |r| {
        let (p, f) = (num(r, "face_pressure_kpa"), num(r, "film_percent"));
        let mut cone = base.clone();
        cone.pressure_mpa = 0.987 * p / 1e3;
        cone.injector.as_mut().unwrap().film = f / 100.;
        let mut bell = cone.clone();
        (cone.name, bell.name) = ("cone".into(), "bell".into());
        (cone.shape.throat_radius_mm, cone.shape.expansion, cone.shape.nozzle) = (6.30, 34.2, NozzleSpec::Cone { half_deg: 18.9 });
        (bell.shape.throat_radius_mm, bell.shape.expansion, bell.shape.nozzle) = (6.37, 33.5, NozzleSpec::Points { wall: wall.clone(), error: 0.0015 });
        let (a, b) = rayon::join(|| told(solve(&bell, ask)), || told(solve(&cone, ask)));
        let (Some(a), Some(b)) = (a, b) else { return vec![] };
        let (a, b) = (Side::coefficient(a), Side::coefficient(b));
        let at = format!("{p} kPa, {f}% film");
        vec![Point::new("thrust coefficient, bell", at.as_str(), "", num(r, "bell_coefficient"), a.value()), Point::new("thrust coefficient, cone", at.as_str(), "", num(r, "cone_coefficient"), b.value()), difference("bell over cone", at.clone(), &a, &b, num(r, "bell_over_cone_percent"), num(r, "error_percent"))]
    })
}
/// The answer in words, counted from the points themselves.
pub fn verdict(points: &BTreeMap<String, Vec<Point>>) -> String {
    let all: Vec<(&str, &Point)> = points.iter().filter(|p| p.0.starts_with("shapes_")).flat_map(|p| p.1.iter().map(|q| (p.0.as_str(), q))).filter(|p| p.1.error.is_some()).collect();
    let set: Vec<&Point> = all.iter().filter(|p| p.0 != "shapes_small_thruster").map(|p| p.1).collect();
    if set.is_empty() { return "Not solved yet.\n".into() }
    let clear: Vec<_> = set.iter().filter(|p| p.measured.abs() > p.error.unwrap()).collect();
    let right = clear.iter().filter(|p| p.measured * p.ours > 0.).count();
    let mut miss: Vec<f64> = set.iter().map(|p| p.miss().abs()).collect();
    miss.sort_by(f64::total_cmp);
    let at = |f: f64| miss[((miss.len() as f64 * f) as usize).min(miss.len() - 1)];
    let sure: Vec<_> = set.iter().filter(|p| p.band.is_some_and(|b| b[0] > 0. || b[1] < 0.)).collect();
    let wrong = sure.iter().filter(|p| p.measured * p.ours < 0. && p.measured.abs() > p.error.unwrap()).count();
    let answer = if right == clear.len() { "Yes, above about 0.6% of the thrust, for nozzles of 120 mm throat or 27 kN and up that flow full. Below that, no." } else { "Not always: see the counts." };
    let mut o = format!("**{answer}** Tested on pairs of nozzles run on one stand. Differences are in percent of the thrust (\"pt\"): +1 means the first nozzle gives 1% more.\n\n");
    o += &format!("- **Order:** right in {right} of the {} pairs that the test itself could tell apart, out of {}.\n", clear.len(), set.len());
    o += &format!("- **Size:** half of the differences are within {:.2} pt of the measured ones, nine in ten within {:.2}, the worst {:.2} off. The tests' own error is part of that: 0.5 in the one report that states it. The measured differences run from {:+.1} to {:+.1} pt.\n", at(0.5), at(0.9), at(1.), set.iter().map(|p| p.measured).fold(0., f64::min), set.iter().map(|p| p.measured).fold(0., f64::max));
    o += &format!("- **When the program says one nozzle is better:** it did so for {} pairs, and {wrong} of them went the other way in the test.\n", sure.len());
    o += "- **The band:** a comparison carries 0.6% for this either way, set from these same tests, so the \"in band\" counts below prove nothing by themselves. The pairs hold only about 18 independent tests, and none has two nearly equal nozzles.\n";
    if let Some(m) = all.iter().find(|p| p.0 == "shapes_small_thruster") { o += &format!("- **Not shown for small thrusters.** On a 110 N engine a bell beat a cone by 4 to 11% in the test and by {:.0}% here. The bell's thrust reads above the limit of perfect flow at the lowest pressure, so the test is in doubt and does not settle it ([why](validation/shapes_small_thruster/README.md)).\n", m.1.ours) }
    o
}
