//! Prediction for the hydrogen-cooled copper cylinders of the NASA Lewis plug-nozzle chamber.
//! `cargo run --release --example cooling_plug_nozzle` reads docs/validation/cooling/plug_nozzle/input.json and writes prediction.json there.
use crucible::{boundary::LayerTable, cooling::*, equilibrium::Mixture, ledger::Band, thermo::biprop};
use serde_json::{json, Value};
use std::f64::consts::PI;

fn pairs(v: &Value) -> Vec<(f64, f64)> { v.as_array().unwrap().iter().map(|p| (p[0].as_f64().unwrap(), p[1].as_f64().unwrap())).collect() }
fn lerp(t: &[(f64, f64)], x: f64) -> f64 {
    let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1);
    t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1)
}
fn size(v: &Value) -> Size { serde_json::from_value(v.clone()).unwrap() }

fn main() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../docs/validation/cooling/plug_nozzle/");
    let d: Value = serde_json::from_str(&std::fs::read_to_string(format!("{dir}input.json")).unwrap()).unwrap();
    let f = |v: &Value| v.as_f64().unwrap();
    let (r, zt, len, t) = (f(&d["cylinder"]["inside_radius_mm"]) * 1e-3, f(&d["cylinder"]["throat_from_injector_mm"]) * 1e-3, f(&d["cylinder"]["length_mm"]) * 1e-3, f(&d["cylinder"]["wall_mm"]) * 1e-3);
    let pc = f(&d["gas"]["chamber_pressure_mpa"]) * 1e6;
    // How the flux changes with wall temperature: proportional to the enthalpy difference of the hot gas across the layer.
    let supply = biprop("O2(L)", "H2(L)", f(&d["gas"]["mixture_ratio"]));
    let gas = Mixture::new(&supply);
    let chamber = gas.chamber(pc, supply.h0);
    let table = LayerTable::build(&gas, &chamber, 0.02 * pc);
    let (flux, wall) = (pairs(&d["flux_mw_m2"]), pairs(&d["flux_wall_k"]));
    let n = 77;
    let hot = |scale: f64| Hot {
        sites: (0..n).map(|i| {
            let z = len * i as f64 / (n - 1) as f64 - zt;
            let (q, tw) = (1e6 * scale * lerp(&flux, 100. * z), lerp(&wall, 100. * z));
            let h = |t: f64| chamber.h - table.h_at_t(0.5 * pc, t);
            // The cylinder has no throat of its own (the plug makes it): a hair's breadth of taper marks the place.
            Site { z, r: r + 1e-6 * z.abs(), q: [300., 500., 700., 900., 1100.].iter().map(|t| (*t, q * h(*t) / h(tw))).collect(), gas: Gas { p: if z < 0. { pc } else { 0.4 * pc }, t: chamber.t, ..Default::default() } }
        }).collect(),
        mdot: 1., p0: pc, flows: vec![], soot: false,
    };
    let c = &d["coolant"];
    let (ti, dti, pi, dpi) = (f(&c["inlet_temperature_k"]), f(&c["inlet_temperature_spread_k"]), f(&c["inlet_pressure_mpa"]), f(&c["inlet_pressure_spread_mpa"]));
    let depths: Vec<f64> = d["thermocouple_depths_mm"].as_array().unwrap().iter().map(f).collect();
    let copper = metals().find(|m| m.name == "ofhc_copper").unwrap();
    let i0 = (0..n).min_by(|a, b| { let z = |i: usize| (len * i as f64 / (n - 1) as f64 - zt).abs(); z(*a).total_cmp(&z(*b)) }).unwrap();
    let mut out = vec![];
    for g in d["configurations"].as_array().unwrap() {
        for flow in g["flows_kg_s"].as_array().unwrap() {
            let run = |ti: f64, pi: f64, scale: f64| -> (Walls, Vec<f64>) {
                let mut r0 = Regenerative::with(c["name"].as_str().unwrap());
                r0.flow_kg_s = flow.as_f64();
                r0.inlet_temperature_k = Some(ti);
                r0.inlet_pressure_mpa = Some(pi);
                r0.channels = Some(size(&g["channels"]));
                r0.width_mm = Some(size(&g["width_mm"]));
                r0.height_mm = Some(size(&g["height_mm"]));
                r0.wall_mm = Some(Size::One(t * 1e3));
                r0.material = Some("ofhc_copper".into());
                let w = assess(&Cooling::Regenerative(r0), &hot(scale)).unwrap();
                let s = &w.sites[i0];
                let at = |v: &Value| match size(v) { Size::One(x) => x, Size::Points(p) => lerp(&p.iter().map(|q| (q[0], q[1])).collect::<Vec<_>>(), 0.), _ => unreachable!() };
                let (nc, wd, hg) = (at(&g["channels"]), 1e-3 * at(&g["width_mm"]), 1e-3 * at(&g["height_mm"]));
                let k = copper.conductivity(0.5 * (s.t_hot + s.t_cold));
                let sec = Section::new(s.coolant_film, k, wd, 2. * PI * (r + t) / nc - wd, t, hg);
                let base = s.q * r / (r + t) / sec.u;
                let rib = |depth: f64| s.coolant_t + base * sec.rib_at(depth * 1e-3 - t);
                let c = &w.circuits[0];
                let v = [s.t_hot, s.t_peak].into_iter().chain(depths.iter().map(|x| rib(*x))).chain([rib(1e3 * (t + hg + wd)), s.coolant_t, (c.p_in - c.p_out) / 1e6, c.t_out - c.t_in]).collect();
                (w, v)
            };
            let (w, v) = run(ti, pi, 1.);
            let ends = [("coolant inlet temperature", run(ti - dti, pi, 1.).1, run(ti + dti, pi, 1.).1), ("coolant inlet pressure", run(ti, pi - dpi, 1.).1, run(ti, pi + dpi, 1.).1), ("gas-side flux", run(ti, pi, 1. - f(&d["flux_spread"]["value"])).1, run(ti, pi, 1. + f(&d["flux_spread"]["value"])).1)];
            // The coolant correlation's scatter at the throat, scaled from the peak-wall and pressure-drop bands.
            let own = |b: &Band| b.sources.iter().map(|s| (0.5 * (s.high_end - s.low_end)).powi(2)).sum::<f64>().sqrt();
            let (wb, pb) = (own(&w.bands["peak_wall_k"]) / (w.bands["peak_wall_k"].central - v[6 - 1]), own(&w.bands["pressure_drop_mpa"]));
            let names = ["hot_wall_mean_k", "hot_wall_peak_k", "rib_at_0.89mm_k", "rib_at_1.78mm_k", "backside_k", "coolant_k", "pressure_drop_mpa", "coolant_rise_k"];
            let mut o = serde_json::Map::new();
            for (j, name) in names.iter().enumerate() {
                let mut s2: f64 = ends.iter().map(|e| (0.5 * (e.2[j] - e.1[j])).powi(2)).sum();
                s2 += if j < 5 { (wb * (v[j] - v[5])).powi(2) } else if j == 6 { pb * pb } else { 0. };
                o.insert(name.to_string(), json!([(v[j] * 100.).round() / 100., (s2.sqrt() * 100.).round() / 100.]));
            }
            println!("config {} at {:.3} kg/s: {}", g["name"].as_str().unwrap(), flow, serde_json::to_string(&o).unwrap());
            out.push(json!({"configuration": g["name"], "flow_kg_s": flow, "throat": o, "warnings": w.warnings}));
        }
    }
    let doc = json!({"case": d["case"], "columns": "central value, plus or minus (root sum of squares of the sources)", "position": "throat; pressure drop and coolant rise over the whole cylinder, manifolds not included", "predictions": out});
    std::fs::write(format!("{dir}prediction.json"), serde_json::to_string_pretty(&doc).unwrap() + "\n").unwrap();
}
