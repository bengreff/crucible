//! Prediction for a hydrogen-cooled steel-tube chamber (NASA TN D-7207), gas side included: nothing measured on the engine goes in
//! except its shape and its settings. Reads docs/validation/cooling/tube_chamber/input.json and writes prediction.json there.
use crucible::{boundary::{Edge, LayerTable, Options}, cooling::*, equilibrium::Mixture, ledger::Band, table::Isentrope, thermo::biprop};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn lerp(t: &[(f64, f64)], x: f64) -> f64 {
    let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1);
    t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1)
}
/// Monotone cubic through the points, so that the wall's slope is continuous.
fn smooth(t: &[(f64, f64)], x: f64) -> f64 {
    let n = t.len();
    let i = t.partition_point(|q| q.0 <= x).clamp(1, n - 1) - 1;
    let d = |i: usize| (t[i + 1].1 - t[i].1) / (t[i + 1].0 - t[i].0);
    let m = |i: usize| if i == 0 { d(0) } else if i == n - 1 { d(n - 2) } else if d(i - 1) * d(i) <= 0. { 0. } else { 2. / (1. / d(i - 1) + 1. / d(i)) };
    let h = t[i + 1].0 - t[i].0;
    let s = ((x - t[i].0) / h).clamp(0., 1.);
    (1. + 2. * s) * (1. - s).powi(2) * t[i].1 + s * (1. - s).powi(2) * h * m(i) + s * s * (3. - 2. * s) * t[i + 1].1 + s * s * (s - 1.) * h * m(i + 1)
}
fn main() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../docs/validation/cooling/tube_chamber/");
    let d: Value = serde_json::from_str(&std::fs::read_to_string(format!("{dir}input.json")).unwrap()).unwrap();
    let f = |v: &Value| v.as_f64().unwrap();
    let rows: Vec<Vec<f64>> = d["stations"].as_array().unwrap().iter().map(|r| r.as_array().unwrap().iter().map(f).collect()).collect();
    let col = |k: usize| -> Vec<(f64, f64)> { rows.iter().map(|r| (r[0], r[k])).collect() };
    let (height, width, bore) = (col(1), col(2), col(3));
    let (z0, z1, tubes, rc) = (f(&d["injector_mm"]), rows.last().unwrap()[0], f(&d["tubes"]), f(&d["corner_radius_mm"]));
    let n = 140;
    let zs: Vec<f64> = (0..n).map(|i| z0 + (z1 - z0) * i as f64 / (n - 1) as f64).map(|z| if z.abs() < 0.5 * (z1 - z0) / (n - 1) as f64 { 0. } else { z }).collect();
    let mut out = vec![];
    for run in d["runs"].as_array().unwrap() {
        let v: Vec<f64> = run.as_array().unwrap().iter().map(f).collect();
        let (pc, of, mdot, p_in, t_in, t) = (1e6 * v[1], v[2], v[3], v[4], v[5], v[6]);
        // Liquid oxygen and hydrogen gas at room temperature, as the test stand supplied them.
        let sup = biprop("O2(L)", "H2", of);
        let gas = Mixture::new(&sup);
        let ch = gas.chamber(pc, sup.h0);
        let isen = Isentrope::build(&gas, &ch, 1e-3);
        let layer = LayerTable::build(&gas, &ch, 2e-3 * pc);
        let rt = 0.5 * lerp(&bore, 0.);
        let mut x = 0.;
        let edge: Vec<Edge> = (0..n).map(|i| {
            let r = 0.5 * smooth(&bore, zs[i]);
            if i > 0 { x += (1e-3 * (zs[i] - zs[i - 1])).hypot(1e-3 * (r - 0.5 * smooth(&bore, zs[i - 1]))) }
            let p = isen.p_at_area(((r / rt).powi(2)).max(1.0001), zs[i] > 0.);
            Edge { x, r: 1e-3 * r, p, u: isen.at(p).1.max(1.), h0: isen.h0 }
        }).collect();
        let q = flux_table(&layer, &edge, &[150., 400., 700., 1000., 1400.], Options::default());
        let water = gas.species.iter().position(|s| s.name == "H2O").map_or(0., |i| ch.n[i] / ch.n_tot);
        let sites = |k: f64| -> Vec<Site> { (0..n).map(|i| { let (rho, u, t, _) = isen.at(edge[i].p); Site { z: 1e-3 * zs[i], r: edge[i].r, q: q[i].iter().map(|v| (v.0, k * v.1)).collect(), gas: Gas { t, p: edge[i].p, u, rho, cp: ch.cp, h2o: water, co2: 0. } } }).collect() };
        // Inside of the tube: a round crown on the hot side and rounded back corners; the same area as a rectangle of the same width.
        let inner = |z: f64| { let (h, w, r) = (lerp(&height, z), lerp(&width, z), 0.5 * lerp(&bore, z)); let wi = w - 2. * t; let (hi, wm, c) = (h - 2. * t, wi + 0.5 * w * h / r, rc - t); (wi, (wm * hi - (0.5 - PI / 8.) * wm * wm - 0.43 * c * c) / wi) };
        let mut r = Regenerative::with("parahydrogen");
        r.flow_kg_s = Some(mdot);
        r.inlet_pressure_mpa = Some(p_in);
        r.inlet_temperature_k = Some(t_in);
        r.channels = Some(Size::One(tubes));
        r.width_mm = Some(Size::Points(zs.iter().map(|z| [*z, inner(*z).0]).collect()));
        r.height_mm = Some(Size::Points(zs.iter().map(|z| [*z, inner(*z).1]).collect()));
        r.tubes = true;
        r.wall_mm = Some(Size::One(t));
        r.material = d["material"].as_str().map(String::from);
        let solve = |k: f64| assess(&Cooling::Regenerative(r.clone()), &Hot { sites: sites(k), mdot: 1., p0: pc, flows: vec![], soot: false }).unwrap();
        let k = f(&d["flux_spread"]["value"]);
        let (w, lo, hi) = (solve(1.), solve(1. - k), solve(1. + k));
        let read = |w: &Walls, z: f64| -> [f64; 4] { let i = zs.partition_point(|x| *x < z).min(n - 1); let s = &w.sites[i]; [s.t_peak, s.coolant_t, s.coolant_p / 1e6, s.q / 1e6] };
        let own = |b: &Band| b.sources.iter().map(|s| (0.5 * (s.high_end - s.low_end)).powi(2)).sum::<f64>().sqrt();
        let c = &w.circuits[0];
        let rel = own(&w.bands["peak_wall_k"]) / (w.bands["peak_wall_k"].central - c.t_in);
        let (dp, dt) = (c.p_in - c.p_out, c.t_out - c.t_in);
        let stations: Vec<Value> = d["instruments_z_mm"].as_array().unwrap().iter().map(f).map(|z| {
            let (a, l, h) = (read(&w, z), read(&lo, z), read(&hi, z));
            let half = |j: usize| 0.5 * (h[j] - l[j]).abs();
            let done = (p_in - a[2]) / (dp / 1e6);
            json!({"z_mm": z, "wall_k": [a[0].round(), (half(0).hypot(rel * (a[0] - a[1]))).round()], "coolant_k": [(a[1] * 10.).round() / 10., (half(1).max(0.05) * 10.).round() / 10.], "coolant_mpa": [(a[2] * 1e3).round() / 1e3, ((half(2).hypot(done * own(&w.bands["pressure_drop_mpa"]))) * 1e3).round() / 1e3], "flux_mw_m2": [(a[3] * 100.).round() / 100., (half(3) * 100.).round() / 100.]})
        }).collect();
        println!("run {}: outlet {:.1} K ({:.1} to {:.1}), {:.3} MPa; {:?}", v[0], c.t_out, lo.circuits[0].t_out, hi.circuits[0].t_out, c.p_out / 1e6, w.warnings);
        for s in &stations { println!("   {s}") }
        out.push(json!({"run": v[0], "coolant_rise_k": [dt, 0.5 * (hi.circuits[0].t_out - lo.circuits[0].t_out)], "pressure_drop_mpa": [dp / 1e6, own(&w.bands["pressure_drop_mpa"])], "stations": stations, "warnings": w.warnings}));
    }
    std::fs::write(format!("{dir}prediction.json"), serde_json::to_string_pretty(&json!({"case": d["case"], "columns": "central value, plus or minus (root sum of squares)", "note": "wall_k is the hottest point of the tube crown; drops exclude manifolds", "predictions": out})).unwrap() + "\n").unwrap();
}
