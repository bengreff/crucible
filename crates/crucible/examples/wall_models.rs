//! Every wall-layer model against every measured heat flux in docs/validation, on the same solved flows:
//! wall_models [cells=20] [detail] [only=MODEL,MODEL]. Ratios are ours over measured. "x 1.5" counts the calming acceleration 1.5 times.
//! wall_models fit: find the four numbers of `CALMING` again, from the cooled air nozzles alone.
use crucible::boundary::*;
use rayon::prelude::*;
#[allow(dead_code)]
#[path = "validate/walls.rs"]
mod walls;
use walls::*;
use std::collections::BTreeMap;
type Row = BTreeMap<String, String>;
fn csv(file: &str) -> Vec<Row> {
    let t = std::fs::read_to_string(format!("{}/../../docs/validation/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap_or_else(|e| panic!("{file}: {e}"));
    let mut l = t.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let head: Vec<String> = l.next().unwrap().split(',').map(|x| x.trim().to_string()).collect();
    l.map(|l| head.iter().cloned().zip(l.split(',').map(|x| x.trim().to_string())).collect()).collect()
}
fn json(file: &str) -> serde_json::Value { serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap() }
fn num(r: &Row, k: &str) -> f64 { r[k].parse().unwrap_or(f64::NAN) }
fn lerp(t: &[(f64, f64)], x: f64) -> f64 { let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1); t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1) }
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
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: f64| args.iter().find_map(|a| a.strip_prefix(k)).map_or(d, |x| x.parse().unwrap());
    let (nr, detail) = (get("cells=", 20.) as usize, args.iter().any(|a| a == "detail"));
    let tests: Vec<Test> = [jpl(), lewis(), chamber(), sweep(), rockets("hydrogen_gas"), rockets("hydrogen_lox")].into_iter().flatten().collect();
    let solved: Vec<Solved> = tests.into_par_iter().with_max_len(1).map(|t| Solved::new(t, nr)).collect();
    let d = Options::default();
    let mut models: Vec<(&str, Options)> = vec![("in use", d), ("never calmed", Options { calming: calming(0.), ..d }), ("calmed", Options { calm: Some(true), ..d }), ("x 0.67", Options { calming: calming(0.67), calm: Some(true), ..d }), ("x 1.5", Options { calming: calming(1.5), calm: Some(true), ..d }), ("x 2", Options { calming: calming(2.), calm: Some(true), ..d }), ("laminar", Options { turbulent: false, ..d }), ("carried", Options { model: Turbulence::Carried, ..d })];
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
    let ratios: Vec<Vec<Vec<f64>>> = models.iter().map(|m| solved.par_iter().map(|s| ratio(s, m.1)).collect()).collect();
    println!("{:34} {:>8} {:>8}   mean of ours over measured", "", "K max", "Re throat");
    for (i, s) in solved.iter().enumerate() {
        println!("{:34} {:8.2e} {:8.2e}  {}", s.t.name, s.k, s.re, models.iter().zip(&ratios).map(|(m, r)| format!("{} {:.2}", m.0, r[i].iter().sum::<f64>() / r[i].len() as f64)).collect::<Vec<_>>().join("  "));
        if detail { for (m, r) in models.iter().zip(&ratios) { println!("    {:8} {}", m.0, r[i].iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join(" ")) } }
    }
    let mut groups: Vec<&String> = solved.iter().map(|s| &s.t.group).collect(); groups.dedup(); groups.sort(); groups.dedup();
    println!();
    for g in groups { println!("{g:28} {}", models.iter().zip(&ratios).map(|(m, r)| { let v: Vec<f64> = solved.iter().zip(r).filter(|q| q.0.t.group == *g).flat_map(|q| q.1.iter().map(|x| x - 1.)).collect(); let n = v.len() as f64; format!("{:8} {:+4.0}% rms {:3.0}%", m.0, 100. * v.iter().sum::<f64>() / n, 100. * (v.iter().map(|x| x * x).sum::<f64>() / n).sqrt()) }).collect::<Vec<_>>().join(" | ")) }
}
