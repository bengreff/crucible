//! Blind predictions for docs/validation/calming/INPUTS.md with both wall-layer models: two cooled nozzles at six pressures, and a
//! wall with acceleration and recovery. calming CELLS OUTFOLDER
use crucible::{boundary::*, contour::*, engine::*, thermo::*};
use rayon::prelude::*;
use std::fmt::Write;

fn table(f: &str) -> Vec<Vec<f64>> {
    std::fs::read_to_string(format!("docs/validation/calming/{f}")).unwrap().lines().filter(|l| !l.starts_with('#')).skip(1)
        .map(|l| l.split(',').map(|x| x.parse().unwrap_or(f64::NAN)).collect()).collect()
}
struct Air;
impl LayerGas for Air {
    fn props(&self, p: f64, h: f64) -> [f64; 3] { let t = h / 1006.; [p / (287.05 * t), 1.458e-6 * t.powf(1.5) / (t + 110.4), 0.71] }
}
/// Monotone cubic through the points (Fritsch and Carlson).
fn smooth(v: &[(f64, f64)], x: f64) -> f64 {
    if x <= v[0].0 { return v[0].1 }
    if x >= v[v.len() - 1].0 { return v[v.len() - 1].1 }
    let s = |k: usize| (v[k + 1].1 - v[k].1) / (v[k + 1].0 - v[k].0);
    let m = |k: usize| if k == 0 || k + 1 == v.len() { 0. } else { let (a, b) = (s(k - 1), s(k)); if a * b <= 0. { 0. } else { 2. * a * b / (a + b) } };
    let k = v.partition_point(|q| q.0 <= x).clamp(1, v.len() - 1) - 1;
    let h = v[k + 1].0 - v[k].0;
    let t = (x - v[k].0) / h;
    let (t2, t3) = (t * t, t * t * t);
    (2. * t3 - 3. * t2 + 1.) * v[k].1 + (t3 - 2. * t2 + t) * h * m(k) + (3. * t2 - 2. * t3) * v[k + 1].1 + (t3 - t2) * h * m(k + 1)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (n, out): (usize, &str) = (a[1].parse().unwrap(), &a[2]);
    let models = [("local", Turbulence::Local), ("carried", Turbulence::Carried), ("lagged", Turbulence::Lagged), ("fading", Turbulence::Fading)];
    // A model's name as a third argument runs that one alone.
    let models: Vec<_> = models.into_iter().filter(|m| a.get(3).is_none_or(|x| x == m.0)).collect();
    let mut text = String::new();
    // The accelerated wall.
    let rows: Vec<Vec<f64>> = table("plate_kearney_070869_inputs.csv");
    let kind = std::fs::read_to_string("docs/validation/calming/plate_kearney_070869_inputs.csv").unwrap();
    let plates: Vec<(f64, f64, f64, f64)> = kind.lines().filter(|l| l.contains(",plate,")).map(|l| { let c: Vec<&str> = l.split(',').collect(); let v = |k: usize| c[k].parse::<f64>().unwrap(); (v(0), v(3), v(5), v(7)) }).collect();
    let _ = rows;
    let u: Vec<(f64, f64)> = plates.iter().map(|p| (p.1, p.2)).collect();
    let tw: Vec<(f64, f64)> = plates.iter().map(|p| (p.1, p.3)).collect();
    let (t0, p0) = (295.6, 101_250.);
    for &(name, model) in &models {
        let run = |start: f64| {
            let m = 700;
            let x: Vec<f64> = (0..m).map(|i| { let f = i as f64 / (m - 1) as f64; 0.002 + (2.33 - start - 0.002) * f.powf(1.4) }).collect();
            let e: Vec<Edge> = x.iter().map(|x| { let v = smooth(&u, x + start); Edge { x: *x, r: 1., p: p0, u: v, h0: 1006. * t0 + 0.5 * v * v } }).collect();
            let w: Vec<Wall> = x.iter().map(|x| Wall::Enthalpy(1006. * if x + start < 0. { t0 } else { smooth(&tw, x + start) })).collect();
            let s = march(&Air, &e, &w, Options { model, ..Default::default() });
            (e, s)
        };
        let at = |e: &[Edge], s: &[Station], start: f64, x: f64, f: &dyn Fn(usize) -> f64| { let k = e.partition_point(|q| q.x + start < x).clamp(1, s.len() - 1); let g = (x - start - e[k - 1].x) / (e[k].x - e[k - 1].x); f(k - 1) + g * (f(k) - f(k - 1)) };
        // The layer must reach the measured thickness where the test begins; its unknown origin is chosen for that.
        let (mut lo, mut hi) = (-2., 0.3);
        for _ in 0..14 {
            let m = 0.5 * (lo + hi);
            let (e, s) = run(m);
            if at(&e, &s, m, 0.3508, &|k| s[k].theta) > 1.641e-3 { lo = m } else { hi = m }
        }
        let start = 0.5 * (lo + hi);
        let (e, s) = run(start);
        let rho = p0 / (287.05 * t0);
        writeln!(text, "# accelerated wall, {name}: origin {start:.3} m, momentum thickness {:.3} mm, enthalpy thickness {:.3} mm at 0.3508 m (measured 1.641 and 1.361)", 1e3 * at(&e, &s, start, 0.3508, &|k| s[k].theta), 1e3 * at(&e, &s, start, 0.3508, &|k| s[k].deficit / (rho * e[k].u * 1006. * (t0 - smooth(&tw, e[k].x + start))))).unwrap();
        writeln!(text, "wall,{name},plate,x_in,stanton").unwrap();
        for p in &plates {
            let st = |k: usize| -s[k].q / (rho * e[k].u * 1006. * (smooth(&tw, e[k].x + start) - t0));
            // Averaged over the plate, as measured.
            let mean = (0..9).map(|i| at(&e, &s, start, p.1 + (i as f64 / 8. - 0.5) * 0.0965, &st)).sum::<f64>() / 9.;
            writeln!(text, "wall,{name},{},{:.2},{:.6}", p.0, p.1 / 0.0254, mean).unwrap();
        }
        for x in [21.81, 25.86, 29.81, 33.59, 37.46] {
            writeln!(text, "profile,{name},{x},Re_theta {:.0},cf/2 {:.6}", at(&e, &s, start, x * 0.0254, &|k| s[k].re_theta), at(&e, &s, start, x * 0.0254, &|k| s[k].tau / (rho * e[k].u * e[k].u))).unwrap();
        }
    }
    // The cooled nozzles.
    let y_o2 = 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013);
    let enthalpy = |t: f64| y_o2 * gas_enthalpy("O2", t) + (1. - y_o2) * gas_enthalpy("N2", t);
    let cases: Vec<(&str, usize, f64, f64)> = [("30deg", [(206.8, 539.3), (109.6, 539.6), (75.8, 537.9), (51.9, 540.4), (30.9, 539.0), (20.1, 538.3)]), ("60deg", [(206.8, 539.2), (110.6, 539.2), (75.8, 539.2), (52.0, 539.2), (30.6, 539.2), (20.3, 539.2)])]
        .into_iter().flat_map(|(n, v)| v.into_iter().enumerate().map(move |(k, (p, t))| (n, k, p, t))).collect();
    let jobs: Vec<_> = cases.iter().flat_map(|c| models.iter().map(|m| (*c, *m)).collect::<Vec<_>>()).collect();
    let done: Vec<String> = jobs.par_iter().map(|((shape, col, p, t), (name, model))| {
        let wall = table(&format!("contour_{shape}.csv"));
        let x0 = wall[0][0];
        let mut z: Vec<f64> = (0..200).map(|i| x0 - 0.431 + 0.431 * i as f64 / 200.).collect();
        let mut r = vec![wall[0][1]; 200];
        for q in &wall { z.push(q[0]); r.push(q[1]) }
        let temps = table(&format!("wall_temperature_{shape}.csv"));
        let mut wall_t = vec![(x0 - 1., *t), (x0 - 1e-4, *t)];
        wall_t.extend(temps.iter().map(|q| (q[1] * 0.01, q[2 + col])));
        let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
        let mut air = supply(&[s("O2", y_o2), s("N2", 1. - y_o2)]);
        air.h0 = enthalpy(*t);
        let e = Engine { supply: air, p0: p * 1e4, contour: Contour { z, r }, wall_t, regenerative: false, cooling: None, flows: vec![], plug: None };
        let o = run(&e, &Settings { nr: n, kinetics: false, layer: Options { model: *model, ..Default::default() }, ..Default::default() });
        let l = &o.lines[0];
        let mut text = String::new();
        writeln!(text, "# nozzle {shape}, {p} N/cm2, {name}: flow {:.4} kg/s, throat Reynolds number {:.2e}, settled {}", o.mdot, 4. * o.mdot / (std::f64::consts::PI * 2. * e.contour.throat().1 * 2.6e-5), o.converged).unwrap();
        for q in &temps {
            let x = q[1] * 0.01;
            let k = l.at.partition_point(|a| a[0] < x);
            if k == 0 || k >= l.at.len() { continue }
            let g = (x - l.at[k - 1][0]) / (l.at[k][0] - l.at[k - 1][0]);
            let mix = |f: &dyn Fn(usize) -> f64| f(k - 1) + g * (f(k) - f(k - 1));
            // h_i = q / (i_ad - i_w), with a recovery factor of 0.71^(1/3), in g/(cm2 s) as reported.
            let half = mix(&|k| 0.5 * o.edge_speed[k].powi(2));
            let driving = enthalpy(*t) - half * (1. - 0.71f64.cbrt()) - enthalpy(q[2 + col]);
            writeln!(text, "nozzle,{shape},{name},{p},{},{:.3},{:.4}", q[0], q[1], mix(&|k| l.layer[k].q) / driving / 10.).unwrap();
        }
        text
    }).collect();
    text += &done.concat();
    std::fs::write(format!("{out}/predictions_{n}.csv"), &text).unwrap();
    print!("{}", text.lines().filter(|l| l.starts_with('#')).collect::<Vec<_>>().join("\n"));
    println!();
}
