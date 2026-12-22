//! Cooled walls: hydrogen through copper cylinders and through a chamber of steel tubes.
use crate::{json, lerp, Case, Point};
use crucible::{boundary::{Edge, LayerTable, Options}, cooling::*, equilibrium::Mixture, ledger::Band, table::Isentrope, thermo::biprop};
use rayon::prelude::*;
use serde_json::Value;
use std::f64::consts::PI;

pub fn cases() -> Vec<Case> {
    vec![Case { folder: "cooling", title: "Hydrogen-cooled walls", source: "NASA TM-105679 (1992): copper cylinders at 54 MW/m2, whose heat flux is a measured input; and NASA TN D-7207 (1973): a chamber of 150 steel tubes, our own gas side.", learned: &[], solve: |_| { let (mut a, b) = rayon::join(cylinders, tubes); a.extend(b); a } }]
}
fn f(v: &Value) -> f64 { v.as_f64().unwrap() }
fn pairs(v: &Value) -> Vec<(f64, f64)> { v.as_array().unwrap().iter().map(|p| (f(&p[0]), f(&p[1]))).collect() }
fn size(v: &Value) -> Size { serde_json::from_value(v.clone()).unwrap() }
fn own(b: &Band) -> f64 { b.sources.iter().map(|s| (0.5 * (s.high_end - s.low_end)).powi(2)).sum::<f64>().sqrt() }
/// Temperatures in the wall at the throat, and the pressure drop.
fn cylinders() -> Vec<Point> {
    let (d, m) = (json("cooling/plug_nozzle/input.json"), json("cooling/plug_nozzle/measured.json"));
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
    // Hot face, 0.89 and 1.78 mm deep, outside, coolant, pressure drop: each with its uncertainty.
    let solve = |g: &Value, flow: f64| -> [[f64; 2]; 6] {
        let one = |ti: f64, pi: f64, scale: f64| -> (Walls, [f64; 6]) {
            let mut r0 = Regenerative::with(c["name"].as_str().unwrap());
            r0.flow_kg_s = Some(flow);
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
            let v = [s.t_hot, rib(depths[0]), rib(depths[1]), rib(1e3 * (t + hg + wd)), s.coolant_t, (c.p_in - c.p_out) / 1e6];
            (w, v)
        };
        let (w, v) = one(ti, pi, 1.);
        let k = f(&d["flux_spread"]["value"]);
        let ends = [(one(ti - dti, pi, 1.).1, one(ti + dti, pi, 1.).1), (one(ti, pi - dpi, 1.).1, one(ti, pi + dpi, 1.).1), (one(ti, pi, 1. - k).1, one(ti, pi, 1. + k).1)];
        // The coolant correlation's scatter at the throat, scaled from the peak-wall and pressure-drop bands.
        let wb = own(&w.bands["peak_wall_k"]) / (w.bands["peak_wall_k"].central - v[4]);
        std::array::from_fn(|j| {
            let s2: f64 = ends.iter().map(|e| (0.5 * (e.1[j] - e.0[j])).powi(2)).sum::<f64>() + if j < 4 { (wb * (v[j] - v[4])).powi(2) } else if j == 5 { own(&w.bands["pressure_drop_mpa"]).powi(2) } else { 0. };
            [v[j], s2.sqrt()]
        })
    };
    let find = |n: &Value| d["configurations"].as_array().unwrap().iter().find(|g| g["name"] == *n).unwrap();
    let mut out: Vec<Point> = m["thermocouples"]["rows"].as_array().unwrap().par_iter().map(|r| {
        let v = solve(find(&r[0]), f(&r[1]));
        let list = r[3].as_array().unwrap();
        let mean = list.iter().map(f).sum::<f64>() / list.len() as f64;
        let at = format!("copper {} at {} kg/s", r[0].as_str().unwrap(), r[1]);
        let (what, at, q) = if let Some(x) = r[2].as_f64() {
            // Straight through the solid wall, then the rib's own exponential fall toward the coolant.
            let s = if x < 0.89 { x / 0.89 } else { (x - 0.89) / 0.89 };
            let q = if x < 0.89 { [v[0][0] + s * (v[1][0] - v[0][0]), v[0][1] + s * (v[1][1] - v[0][1])] } else { [v[4][0] + (v[1][0] - v[4][0]) * ((v[2][0] - v[4][0]) / (v[1][0] - v[4][0])).powf(s), v[1][1] + s * (v[2][1] - v[1][1])] };
            ("copper: inside the wall", format!("{at}, {x} mm deep"), q)
        } else { ("copper: outside of the wall", at, v[3]) };
        Point::new(what, at, "K", mean, q[0]).within(q[0] - q[1], q[0] + q[1])
    }).collect();
    out.par_extend(m["pressure_drop"]["rows"].as_array().unwrap().par_iter().map(|r| { let q = solve(find(&r[0]), f(&r[1]))[5]; Point::new("copper: pressure drop of the coolant", format!("copper {} at {} kg/s", r[0].as_str().unwrap(), r[1]), "MPa", f(&r[2]), q[0]).within(q[0] - q[1], q[0] + q[1]) }));
    out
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
fn tubes() -> Vec<Point> {
    let (d, m) = (json("cooling/tube_chamber/input.json"), json("cooling/tube_chamber/measured.json"));
    let rows: Vec<Vec<f64>> = d["stations"].as_array().unwrap().iter().map(|r| r.as_array().unwrap().iter().map(f).collect()).collect();
    let col = |k: usize| -> Vec<(f64, f64)> { rows.iter().map(|r| (r[0], r[k])).collect() };
    let (height, width, bore) = (col(1), col(2), col(3));
    let (z0, z1, tubes, rc) = (f(&d["injector_mm"]), rows.last().unwrap()[0], f(&d["tubes"]), f(&d["corner_radius_mm"]));
    let n = 140;
    let zs: Vec<f64> = (0..n).map(|i| z0 + (z1 - z0) * i as f64 / (n - 1) as f64).map(|z| if z.abs() < 0.5 * (z1 - z0) / (n - 1) as f64 { 0. } else { z }).collect();
    let rows_of = |k: &str, run: &Value| -> Vec<Vec<f64>> { m[k]["rows"].as_array().unwrap().iter().filter(|r| f(&r[0]) == f(&run[0])).map(|r| r.as_array().unwrap().iter().map(f).collect()).collect() };
    d["runs"].as_array().unwrap().par_iter().flat_map_iter(|run| {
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
        let c = &w.circuits[0];
        let rel = own(&w.bands["peak_wall_k"]) / (w.bands["peak_wall_k"].central - c.t_in);
        let (dp, dt) = (c.p_in - c.p_out, c.t_out - c.t_in);
        let half = |z: f64, j: usize| 0.5 * (read(&hi, z)[j] - read(&lo, z)[j]).abs();
        let mut out = vec![];
        for r in rows_of("wall_k", run) { let a = read(&w, r[1]); let e = half(r[1], 0).hypot(rel * (a[0] - a[1])); out.push(Point::new("tubes: hot side of the wall", format!("run {}, {} mm", r[0], r[1]), "K", 0.5 * (r[2] + r[3]), a[0]).within(a[0] - e, a[0] + e)) }
        for r in rows_of("coolant_mpa", run) { let a = read(&w, r[1]); let e = half(r[1], 2).hypot((p_in - a[2]) / (dp / 1e6) * own(&w.bands["pressure_drop_mpa"])); out.push(Point::new("tubes: coolant pressure", format!("run {}, {} mm", r[0], r[1]), "MPa", r[2], a[2]).within(a[2] - e, a[2] + e)) }
        for r in rows_of("outlet_k", run) { let e = 0.5 * (hi.circuits[0].t_out - lo.circuits[0].t_out); out.push(Point::new("tubes: coolant temperature rise", format!("run {}", r[0]), "K", r[2] - r[1], dt).within(dt - e, dt + e)) }
        out
    }).collect()
}
