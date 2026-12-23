//! Every wall-layer model against every measured heat flux in docs/validation, on the same solved flows:
//! wall_models [cells=20] [detail] [only=MODEL,MODEL]. Ratios are ours over measured. "x 1.5" counts the calming acceleration 1.5 times.
//! wall_models fit: find the four numbers of `CALMING` again, from the cooled air nozzles alone.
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
        (s.pressure_mpa, s.shape.throat_radius_mm) = (num(f, "pressure_mpa"), num(f, "throat_radius_mm"));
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
/// NASA TM-100917: the gas-fed nozzle again at 2.4 to 6.9 MPa. Its fluxes are already corrected for burning; the wall temperatures are guessed.
fn sweep() -> Vec<Test> {
    let base: Spec = serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/hydrogen_gas/engine.json", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap();
    let rows = csv("hydrogen_gas/pressure_sweep.csv");
    let mut ps: Vec<f64> = rows.iter().map(|r| num(r, "p_psia")).collect(); ps.sort_by(f64::total_cmp); ps.dedup();
    ps.into_iter().map(|p| {
        let mut s = base.clone();
        s.pressure_mpa = p * 0.006894757;
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = 3.8 }
        let c = s.chamber().contour(); let rt = c.throat().1;
        let mut e = s.engine();
        let z = |a: f64| c.z[(0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= a).unwrap()];
        // As measured at 2.45 MPa, rising with the heat that went in.
        let hot = |a: f64| 300. + (lerp(&[(20., 180.), (50., 50.), (100., 30.), (300., 10.), (800., 5.)], a)) * (p / 355.).powf(0.8);
        e.wall_t = vec![(-1., 500.), (0., 600.)];
        for a in [20., 50., 100., 300., 800.] { e.wall_t.push((z(a), hot(a))) }
        let meas = rows.iter().filter(|r| num(r, "p_psia") == p).map(|r| { let a = num(r, "area_ratio"); (z(a), num(r, "q_btu_in2_s") * 1055.056 / 0.0254f64.powi(2) * steel(300. + 0.7 * (hot(a) - 300.))) }).collect();
        Test { group: format!("TM-100917 {}", if p < 400. { "2.4 MPa" } else if p < 800. { "4.5 to 5.2 MPa" } else { "6.8 to 6.9 MPa" }), name: format!("TM-100917 {p} psia"), e, meas }
    }).collect()
}
impl Solved {
    /// The model in use calms no engine that burns a spray, as `engine::run` does; the variants calm every one.
    fn used(&self, o: Options) -> Options { if o == Options::default() { Options { calm: Some(!self.t.e.sprays()), ..o } } else { o } }
}
/// Ours over measured at a run's stations.
fn ratio(s: &Solved, o: Options) -> Vec<f64> {
    let l = march(&s.lt, &s.ed, &s.wall, s.used(o));
    let q: Vec<(f64, f64)> = s.z.iter().zip(&l).map(|(z, l)| (*z, l.q)).collect();
    s.t.meas.iter().map(|(z, m)| lerp(&q, *z) / m).collect()
}
/// The numbers of the fading model from the two families of cooled air nozzles (JPL TR 32-415, NASA TN D-6594). The engines are not used.
fn fit(all: &[Solved]) {
    let air: Vec<&Solved> = all.iter().filter(|s| s.t.group.starts_with("JPL") || s.t.group.starts_with("Lewis")).collect();
    // The typical error of a run in the logarithm, every run counting alike.
    let score = |f: [f64; 4]| -> f64 { let v: Vec<f64> = air.par_iter().map(|s| { let r = ratio(s, Options { calming: f, ..Default::default() }); r.iter().map(|x| x.max(0.01).ln().powi(2)).sum::<f64>() / r.len() as f64 }).collect(); (v.iter().sum::<f64>() / v.len() as f64).sqrt() };
    println!("never calmed: {:.4}; in use: {:.4}", score(calming(0.)), score(CALMING));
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
    let best = found.into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    println!("best {:?}", best.1);
}
/// NASA TN D-6638: hydrogen and liquid oxygen, 109 mm throat. Its coefficient C in St* Pr*^0.7 = C Re_d*^-0.2, one average per injector and
/// station (stations 8 to 19, where it saw nothing left of its films), becomes a heat flux once the flow is known.
fn chamber() -> Vec<Test> {
    let w = csv("film/contour_d6638.csv");
    let contour = Contour { z: w.iter().map(|r| num(r, "x_m")).collect(), r: w.iter().map(|r| num(r, "r_m")).collect() };
    let at: Vec<(i32, f64)> = csv("film/stations_d6638.csv").iter().map(|r| (num(r, "station") as i32, num(r, "x_cm") * 0.01)).collect();
    let c = csv("film/downstream.csv");
    [(1, 211.0, 5.33), (1, 211.0, 4.01), (1, 210.3, 3.11), (1, 286.1, 5.44), (1, 105.5, 5.50), (2, 433.0, 3.75), (2, 433.7, 3.43), (2, 426.1, 5.23), (2, 584.0, 5.28), (3, 364., 5.), (3, 488.8, 5.8), (3, 486.8, 4.86), (3, 428.2, 3.08), (3, 570.9, 4.88)].into_iter().map(|(inj, p, of): (i32, f64, f64)| {
        let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
        let meas = c.iter().filter(|r| num(r, "station") >= 8.).map(|r| (at.iter().find(|a| a.0 == num(r, "station") as i32).unwrap().1, num(r, &format!("inj{inj}")))).filter(|m| m.1.is_finite()).collect();
        Test { group: format!("D-6638 {}", if inj == 1 { "1 to 3 MPa" } else { "3.6 to 6 MPa" }), name: format!("D-6638 {:.1} MPa O/F {of}", p / 100.), e: Engine { supply: supply(&[s("O2(L)", of / (1. + of)), s("H2", 1. / (1. + of))]), p0: p * 1e4, contour: contour.clone(), wall_t: vec![(-1., 600.), (1., 600.)], regenerative: false, cooling: None, flows: vec![("O2(L)".into(), of / (1. + of)), ("H2".into(), 1. / (1. + of))], plug: None }, meas }
    }).collect()
}
struct Solved { t: Test, lt: LayerTable, ed: Vec<Edge>, z: Vec<f64>, wall: Vec<Wall>, k: f64, re: f64 }
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: f64| args.iter().find_map(|a| a.strip_prefix(k)).map_or(d, |x| x.parse().unwrap());
    let (nr, detail) = (get("cells=", 20.) as usize, args.iter().any(|a| a == "detail"));
    let tests: Vec<Test> = [jpl(), lewis(), chamber(), sweep(), rockets("hydrogen_gas"), rockets("hydrogen_lox")].into_iter().flatten().collect();
    let solved: Vec<Solved> = tests.into_par_iter().with_max_len(1).map(|mut t| {
        let o = run(&t.e, &Settings { nr, kinetics: false, ..Default::default() });
        if !o.converged { println!("{} did not settle at {nr} cells", t.name) }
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
        if t.name.starts_with("D-6638") {
            let gas = Mixture::new(&t.e.supply);
            t.meas = t.meas.iter().map(|(x, c)| {
                let on = |f: &dyn Fn(usize) -> f64| lerp(&z.iter().enumerate().map(|(k, z)| (*z, f(k))).collect::<Vec<_>>(), *x);
                let (p, u, d) = (on(&|k| ed[k].p), on(&|k| ed[k].u), 2. * on(&|k| ed[k].r));
                let hs = o.chamber.h - 0.5 * u * u;
                let edge = gas.at_p(p, hs, true, &o.chamber);
                let r = crucible::transport::viscosity_prandtl(&gas, &edge).1.cbrt();
                let star = gas.at_p(p, hs + 0.5 * (gas.at_pt(p, 600., &edge).h - hs) + 0.22 * r * (o.chamber.h - hs), true, &edge);
                let (mu, pr) = crucible::transport::viscosity_prandtl(&gas, &star);
                (*x, c * (star.rho * u * d / mu).powf(-0.2) * pr.powf(-0.7) * star.rho * u * star.cp * (edge.t + r * (o.chamber.t - edge.t) - 600.))
            }).collect();
        }
        let nu = |e: &Edge| { let p = lt.props(e.p, e.h0 - 0.5 * e.u * e.u); p[1] / p[0] };
        let k = (1..ed.len() - 1).map(|i| nu(&ed[i]) / ed[i].u.powi(2) * (ed[i + 1].u - ed[i - 1].u) / (ed[i + 1].x - ed[i - 1].x)).fold(0., f64::max);
        let th = ed.iter().min_by(|a, b| a.r.total_cmp(&b.r)).unwrap();
        Solved { k, re: 2. * th.r * th.u / nu(th), lt, ed, z, wall: w, t }
    }).collect();
    let d = Options::default();
    let mut models: Vec<(&str, Options)> = vec![("in use", d), ("never calmed", Options { calming: calming(0.), ..d }), ("calmed", Options { calm: Some(true), ..d }), ("x 0.67", Options { calming: calming(0.67), ..d }), ("x 1.5", Options { calming: calming(1.5), ..d }), ("x 2", Options { calming: calming(2.), ..d }), ("laminar", Options { turbulent: false, ..d }), ("carried", Options { model: Turbulence::Carried, ..d })];
    models.retain(|m| !args.iter().any(|a| a.starts_with("only=")) || args.iter().any(|a| a.strip_prefix("only=").is_some_and(|x| x.split(',').any(|x| x == m.0))));
    if args.iter().any(|a| a == "fit") { return fit(&solved) }
    if let Some(who) = args.iter().find_map(|a| a.strip_prefix("trace=")) {
        for s in solved.iter().filter(|s| s.t.name.starts_with(who)) { for m in &models {
            let l = march(&s.lt, &s.ed, &s.wall, s.used(m.1));
            println!("{} {}: z/rt, radius, thickness, share alive, Re_theta, K, pressure gradient in wall units, heat over measured model", s.t.name, m.0);
            let d0 = march(&s.lt, &s.ed, &s.wall, Options { calming: calming(0.), ..d });
            let rt = s.ed.iter().map(|e| e.r).fold(f64::MAX, f64::min);
            for k in (0..l.len()).step_by((l.len() / 45).max(1)) {
                let p = s.lt.props(s.ed[k].p, s.ed[k].h0 - 0.5 * s.ed[k].u.powi(2));
                let (a, b) = (k.max(1) - 1, (k + 1).min(l.len() - 1));
                let w = match s.wall[k] { Wall::Enthalpy(h) => s.lt.props(s.ed[k].p, h), Wall::Adiabatic => p };
                let pplus = w[1] / w[0].powi(2) * (s.ed[a].p - s.ed[b].p) / (s.ed[b].x - s.ed[a].x) / (d0[k].tau.abs() / w[0]).powf(1.5);
                println!("  {:7.2} r {:6.2} d {:.4} share {:.3} Re {:6.0} K {:8.1e} p+ {:7.4} rho_e/rho_w {:.2} q {:.2}", s.z[k] / rt, s.ed[k].r / rt, l[k].delta / rt, l[k].survives, l[k].re_theta, p[1] / p[0] / s.ed[k].u.powi(2) * (s.ed[b].u - s.ed[a].u) / (s.ed[b].x - s.ed[a].x), pplus, p[0] / w[0], l[k].q / d0[k].q);
            }
        } }
        return
    }
    let ratios: Vec<Vec<Vec<f64>>> = models.iter().map(|m| solved.par_iter().map(|s| {
        let l = march(&s.lt, &s.ed, &s.wall, s.used(m.1));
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
