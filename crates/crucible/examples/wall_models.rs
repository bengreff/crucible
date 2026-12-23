//! Every wall-layer model against every measured heat flux in docs/validation, on the same solved flows:
//! wall_models [cells=20] [detail] [only=MODEL,MODEL]. "b 3%" is the energy budget with that much turbulence in the incoming gas. Ratios are ours over measured.
use crucible::{boundary::*, contour::*, engine::*, equilibrium::Mixture, spec::*, thermo::*};
use rayon::prelude::*;
use std::collections::BTreeMap;
type Row = BTreeMap<String, String>;
fn csv(file: &str) -> Vec<Row> {
    let t = std::fs::read_to_string(format!("{}/../../docs/validation/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap_or_else(|e| panic!("{file}: {e}"));
    let mut l = t.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let head: Vec<String> = l.next().unwrap().split(',').map(|x| x.trim().to_string()).collect();
    l.map(|l| head.iter().cloned().zip(l.split(',').map(|x| x.trim().to_string())).collect()).collect()
}
fn num(r: &Row, k: &str) -> f64 { r[k].parse().unwrap_or(f64::NAN) }
fn lerp(t: &[(f64, f64)], x: f64) -> f64 { let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1); t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1) }
fn y_o2() -> f64 { 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013) }
fn air_enthalpy(t: f64) -> f64 { y_o2() * gas_enthalpy("O2", t) + (1. - y_o2()) * gas_enthalpy("N2", t) }
fn air(t: f64) -> Supply { let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. }; let mut a = supply(&[s("O2", y_o2()), s("N2", 1. - y_o2())]); a.h0 = air_enthalpy(t); a }
/// Heat into the wall [W/m2] at places along the axis.
struct Test { group: String, name: String, e: Engine, meas: Vec<(f64, f64)> }

fn jpl() -> Vec<Test> {
    let (rt, length) = (0.9015 * 0.0254, 5.925 * 0.0254);
    let c = Chamber { rt, contraction: 7.75, expansion: 2.68, cylinder: 0.4572 / rt, converge_deg: 30., r_corner: 1.305, r_up: 2., r_down: 2., nozzle: Nozzle::Cone { half_deg: 15. } }.contour();
    let mut rows = csv("heat_flux_jpl/sweep.csv");
    rows.extend(csv("heat_flux_jpl/measured.csv").into_iter().map(|mut r| { for (k, v) in [("test", "298"), ("p0_psia", "125.8"), ("T0_R", "2007")] { r.insert(k.into(), v.into()); } r }));
    let mut tests: Vec<String> = rows.iter().map(|r| r["test"].clone()).collect(); tests.dedup();
    tests.into_iter().map(|t| {
        let v: Vec<&Row> = rows.iter().filter(|r| r["test"] == t).collect();
        let (p, t0) = (num(v[0], "p0_psia"), num(v[0], "T0_R") / 1.8);
        let z = |r: &Row| (num(r, "z_over_L") - 0.603) * length;
        let e = Engine { supply: air(t0), p0: p * 6894.757, contour: c.clone(), wall_t: v.iter().map(|r| (z(r), num(r, "tw_R") / 1.8)).collect(), regenerative: false, cooling: None, flows: vec![], plug: None };
        Test { group: format!("JPL {}", if p > 90. { "above 90 psia" } else { "75 psia and below" }), name: format!("JPL {t} {p} psia {t0:.0} K"), e, meas: v.iter().map(|r| (z(r), num(r, "q_btu") * 1055.056 / 0.0254f64.powi(2))).collect() }
    }).collect()
}
fn lewis() -> Vec<Test> {
    [("30deg", [(206.8, 539.3), (109.6, 539.6), (75.8, 537.9), (51.9, 540.4), (30.9, 539.0), (20.1, 538.3)]), ("60deg", [(206.8, 539.2), (110.6, 539.2), (75.8, 539.2), (52.0, 539.2), (30.6, 539.2), (20.3, 539.2)])].into_iter().flat_map(|(shape, v)| v.into_iter().zip(["206.8", "110.3", "75.8", "51.7", "31.0", "20.7"]).map(move |((p, t), col)| {
        let (wall, temps, heat) = (csv(&format!("calming/contour_{shape}.csv")), csv(&format!("calming/wall_temperature_{shape}.csv")), csv(&format!("calming/heat_{shape}.csv")));
        let x0 = num(&wall[0], "x_m");
        let mut z: Vec<f64> = (0..200).map(|i| x0 - 0.431 + 0.431 * i as f64 / 200.).collect();
        let mut r = vec![num(&wall[0], "r_m"); 200];
        for q in &wall { z.push(num(q, "x_m")); r.push(num(q, "r_m")) }
        let mut wall_t = vec![(x0 - 1., t), (x0 - 1e-4, t)];
        wall_t.extend(temps.iter().map(|q| (num(q, "x_cm") * 0.01, num(q, &format!("Tw_K_P0_{col}")))));
        // Coefficients on enthalpy, g/(cm2 s); turned into a flux below, once the speed along the wall is known.
        let meas = heat.iter().map(|h| (num(h, "x_cm") * 0.01, num(h, col) * 10.)).collect();
        Test { group: format!("Lewis {}", if p > 100. { "1.1, 2.1 MPa" } else { "0.2-0.8 MPa" }), name: format!("Lewis {shape} {p}"), e: Engine { supply: air(t), p0: p * 1e4, contour: Contour { z, r }, wall_t, regenerative: false, cooling: None, flows: vec![], plug: None }, meas }
    })).collect()
}
/// Heat capacity of carbon steel over its value at 300 K, 434 J/(kg K), which the reports used throughout (Incropera and DeWitt, table A.1, AISI 1010).
fn steel(t: f64) -> f64 { lerp(&[(250., 0.94), (300., 1.), (400., 1.122), (600., 1.288), (800., 1.578)], t) }
fn rockets(dir: &str) -> Vec<Test> {
    let base: Spec = serde_json::from_value(serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/{dir}/engine.json", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap()).unwrap();
    let (fires, heat) = (csv(&format!("{dir}/firings.csv")), csv(&format!("{dir}/heat_flux.csv")));
    fires.iter().filter(|f| heat.iter().any(|h| h["reading"] == f["reading"])).map(|f| {
        let mut s = base.clone();
        s.pressure_mpa = num(f, "pressure_mpa") * if dir == "hydrogen_gas" { 1.0133 } else { 0.99 };
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = num(f, "mixture_ratio") }
        let c = s.chamber().contour(); let rt = c.throat().1;
        let mut e = s.engine();
        let v: Vec<&Row> = heat.iter().filter(|h| h["reading"] == f["reading"]).collect();
        let z = |a: f64| c.z[(0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= a).unwrap()];
        let eta = num(f, "cstar_m_s") / crucible::rocket1d::ideal(&Mixture::new(&e.supply), e.p0, e.supply.h0, 1025., false).cstar;
        let mut meas = vec![];
        if v[0].contains_key("wall_k") {
            e.wall_t = vec![(-1., 500.), (0., 600.)];
            for h in &v { let (a, t) = (num(h, "area_ratio"), num(h, "wall_k")); e.wall_t.push((z(a), t)); meas.push((z(a), num(h, "heat_flux_kw_m2") * 1e3 * steel(t - 0.3 * (t - 300.)) / eta / eta)) }
        } else { e.wall_t = vec![(-1., 700.), (0., 800.), (0.05, 500.), (0.3, 400.), (0.6, 340.)]; for h in &v { let a = num(h, "area_ratio"); meas.push((z(a), num(h, "heat_flux_kw_m2") * 1e3 * steel(lerp(&[(50., 470.), (100., 390.), (200., 350.), (500., 325.), (1000., 312.)], a)) / eta / eta)) } }
        Test { group: dir.into(), name: format!("{dir} {} O/F {}", f["reading"], f["mixture_ratio"]), e, meas }
    }).collect()
}
/// Ours over measured at a run's stations.
fn ratio(s: &Solved, o: Options) -> Vec<f64> {
    let l = march(&s.lt, &s.ed, &s.wall, o);
    let q: Vec<(f64, f64)> = s.z.iter().zip(&l).map(|(z, l)| (*z, l.q)).collect();
    s.t.meas.iter().map(|(z, m)| lerp(&q, *z) / m).collect()
}
/// The numbers of the fading model from the two families of cooled air nozzles (JPL TR 32-415, NASA TN D-6594). The engines are not used.
fn fit(all: &[Solved]) {
    let air: Vec<&Solved> = all.iter().filter(|s| !s.t.group.starts_with("hydrogen")).collect();
    // The typical error of a run in the logarithm, every run counting alike.
    let score = |f: [f64; 4]| -> f64 { let v: Vec<f64> = air.par_iter().map(|s| { let r = ratio(s, Options { model: Turbulence::Fading, fade: f, ..Default::default() }); r.iter().map(|x| x.max(0.01).ln().powi(2)).sum::<f64>() / r.len() as f64 }).collect(); (v.iter().sum::<f64>() / v.len() as f64).sqrt() };
    println!("never fading: {:.4}; as in use for the band: {:.4}", score([1., 2., 1., 1.]), score(FADE));
    let mut found = vec![];
    for start in [[2.2e-6, 4e-6, 9.2, 150.], [3e-6, 1e-5, 10., 50.], [1.5e-6, 6e-6, 30., 100.], [4e-6, 8e-6, 5., 20.]] {
        let (mut x, mut h) = (start, 0.6f64);
        let mut fx = score(x);
        while h > 0.04 {
            let mut moved = false;
            for i in 0..4 { for sg in [1., -1.] { let mut y = x; y[i] *= (sg * h).exp(); if y[1] <= y[0] * 1.02 { continue } let fy = score(y); if fy < fx { (x, fx, moved) = (y, fy, true); break } } }
            if !moved { h *= 0.5 }
        }
        println!("from {start:?}: K {:.2e} to {:.2e}, fades over {:.1} thicknesses, comes back over {:.0}: {fx:.4}", x[0], x[1], x[2], x[3]);
        found.push((fx, x));
    }
    let best = found.into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1; compare(all, best) }
fn compare(all: &[Solved], best: [f64; 4]) {
    for s in all { let g = |o| { let r = ratio(s, o); r.iter().sum::<f64>() / r.len() as f64 }; println!("{:34} K {:.1e} Re {:.1e}  in use {:.2}  refit {:.2}  laminar {:.2}", s.t.name, s.k, s.re, g(Options::default()), g(Options { model: Turbulence::Fading, fade: best, ..Default::default() }), g(Options { turbulent: false, ..Default::default() })) }
}
struct Solved { t: Test, lt: LayerTable, ed: Vec<Edge>, z: Vec<f64>, wall: Vec<Wall>, k: f64, re: f64 }
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: f64| args.iter().find_map(|a| a.strip_prefix(k)).map_or(d, |x| x.parse().unwrap());
    let (nr, detail) = (get("cells=", 20.) as usize, args.iter().any(|a| a == "detail"));
    let tests: Vec<Test> = [jpl(), lewis(), rockets("hydrogen_gas"), rockets("hydrogen_lox")].into_iter().flatten().collect();
    let solved: Vec<Solved> = tests.into_par_iter().with_max_len(1).map(|mut t| {
        let o = run(&t.e, &Settings { nr, kinetics: false, ..Default::default() });
        assert!(o.converged, "{}", t.name);
        let l = &o.lines[0];
        let lt = LayerTable::build(&Mixture::new(&t.e.supply), &o.chamber, l.p.iter().copied().fold(f64::MAX, f64::min) * 0.5);
        let ed: Vec<Edge> = (0..l.at.len()).map(|k| Edge { x: l.layer[k].x, r: l.at[k][1], p: l.p[k], u: o.edge_speed[k], h0: o.chamber.h }).collect();
        let w = l.at.iter().zip(&ed).map(|(q, e)| Wall::Enthalpy(lt.h_at_t(e.p, lerp(&t.e.wall_t, q[0])))).collect();
        let z: Vec<f64> = l.at.iter().map(|q| q[0]).collect();
        if t.name.starts_with("Lewis") {
            let half: Vec<(f64, f64)> = z.iter().zip(&ed).map(|(z, e)| (*z, 0.5 * e.u * e.u)).collect();
            let h0 = o.chamber.h;
            let hw = |z: f64| air_enthalpy(lerp(&t.e.wall_t, z));
            let m = t.meas.iter().map(|(z, h)| (*z, h * (h0 - lerp(&half, *z) * (1. - 0.71f64.cbrt()) - hw(*z)))).collect();
            t.meas = m;
        }
        let nu = |e: &Edge| { let p = lt.props(e.p, e.h0 - 0.5 * e.u * e.u); p[1] / p[0] };
        let k = (1..ed.len() - 1).map(|i| nu(&ed[i]) / ed[i].u.powi(2) * (ed[i + 1].u - ed[i - 1].u) / (ed[i + 1].x - ed[i - 1].x)).fold(0., f64::max);
        let th = ed.iter().min_by(|a, b| a.r.total_cmp(&b.r)).unwrap();
        Solved { k, re: 2. * th.r * th.u / nu(th), lt, ed, z, wall: w, t }
    }).collect();
    let d = Options::default();
    let mut models: Vec<(&str, Options)> = vec![("in use", d), ("laminar", Options { turbulent: false, ..d }), ("carried", Options { model: Turbulence::Carried, ..d }), ("fading", Options { model: Turbulence::Fading, ..d })];
    let budget = |t: f64| Options { model: Turbulence::Budget, incoming: t, ..d };
    models.extend([("b 1%", budget(0.01)), ("b 3%", budget(0.03)), ("b 10%", budget(0.1)), ("b 20%", budget(0.2))]);
    models.retain(|m| !args.iter().any(|a| a.starts_with("only=")) || args.iter().any(|a| a.strip_prefix("only=").is_some_and(|x| x.split(',').any(|x| x == m.0))));
    if args.iter().any(|a| a == "fit") { return fit(&solved) }
    if args.iter().any(|a| a == "new") { return compare(&solved, [4.7e-6, 8.6e-6, 6.4, 590.]) }
    if let Some(who) = args.iter().find_map(|a| a.strip_prefix("trace=")) {
        for s in solved.iter().filter(|s| s.t.name.starts_with(who)) { for m in &models {
            let l = march(&s.lt, &s.ed, &s.wall, m.1);
            println!("{} {}: z/rt, delta/rt, l, Re_theta, H, K, q ratio to in use, eased", s.t.name, m.0);
            let d0 = march(&s.lt, &s.ed, &s.wall, d);
            let rt = s.ed.iter().map(|e| e.r).fold(f64::MAX, f64::min);
            for k in (0..l.len()).step_by((l.len() / 45).max(1)) {
                let p = s.lt.props(s.ed[k].p, s.ed[k].h0 - 0.5 * s.ed[k].u.powi(2));
                let (a, b) = (k.max(1) - 1, (k + 1).min(l.len() - 1));
                println!("  {:7.2} r {:6.2} d {:.4} l {:.4} Re {:6.0} H {:5.2} K {:8.1e} y+ {:.2} q {:.2} {}", s.z[k] / rt, s.ed[k].r / rt, l[k].delta / rt, l[k].survives, l[k].re_theta, l[k].disp / l[k].theta, p[1] / p[0] / s.ed[k].u.powi(2) * (s.ed[b].u - s.ed[a].u) / (s.ed[b].x - s.ed[a].x), l[k].y_plus, l[k].q / d0[k].q, l[k].eased);
            }
        } }
        return
    }
    let ratios: Vec<Vec<Vec<f64>>> = models.iter().map(|m| solved.par_iter().map(|s| {
        let l = march(&s.lt, &s.ed, &s.wall, m.1);
        let q: Vec<(f64, f64)> = s.z.iter().zip(&l).map(|(z, l)| (*z, l.q)).collect();
        s.t.meas.iter().map(|(z, m)| lerp(&q, *z) / m).collect()
    }).collect()).collect();
    println!("{:34} {:>8} {:>8}   mean of ours over measured", "", "K max", "Re throat");
    for (i, s) in solved.iter().enumerate() {
        println!("{:34} {:8.2e} {:8.2e}  {}", s.t.name, s.k, s.re, models.iter().zip(&ratios).map(|(m, r)| format!("{} {:.2}", m.0, r[i].iter().sum::<f64>() / r[i].len() as f64)).collect::<Vec<_>>().join("  "));
        if detail { for (m, r) in models.iter().zip(&ratios) { println!("    {:8} {}", m.0, r[i].iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join(" ")) } }
    }
    let mut groups: Vec<&String> = solved.iter().map(|s| &s.t.group).collect(); groups.dedup(); groups.sort(); groups.dedup();
    println!();
    for g in groups { println!("{g:28} {}", models.iter().zip(&ratios).map(|(m, r)| { let v: Vec<f64> = solved.iter().zip(r).filter(|q| q.0.t.group == *g).flat_map(|q| q.1.iter().map(|x| x - 1.)).collect(); let n = v.len() as f64; format!("{:8} {:+4.0}% rms {:3.0}%", m.0, 100. * v.iter().sum::<f64>() / n, 100. * (v.iter().map(|x| x * x).sum::<f64>() / n).sqrt()) }).collect::<Vec<_>>().join(" | ")) }
}
