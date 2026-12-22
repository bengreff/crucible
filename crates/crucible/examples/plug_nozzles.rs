//! Published plug nozzles: the calibration set for base pressure, and the two blind cases of docs/validation/plug/INPUTS.md.
//! plug_nozzles calibrate|a|b CELLS
use crucible::{contour::*, engine::*, region::*, thermo::*};
use rayon::prelude::*;
use std::f64::consts::PI;
const IN: f64 = 0.0254;
const ATM: f64 = 101_325.;

fn gas(parts: &[(&str, f64)], t: f64) -> Supply {
    let mut s = supply(&parts.iter().map(|(n, y)| Stream { name: (*n).into(), mass_fraction: *y, extra_enthalpy: 0. }).collect::<Vec<_>>());
    s.h0 = parts.iter().map(|(n, y)| y * gas_enthalpy(n, t)).sum();
    s
}
fn air(t: f64) -> Supply { let o = 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013); gas(&[("O2", o), ("N2", 1. - o)], t) }
/// An uncooled, insulated plug nozzle from its two walls.
fn engine(supply: Supply, p0: f64, inner: &[[f64; 2]], outer: &[[f64; 2]]) -> Engine {
    let (i, o, t, beyond) = duct(inner, outer);
    let gap = ((o[t][0] - i[t][0]).powi(2) + (o[t][1] - i[t][1]).powi(2)).sqrt();
    let throat = PI * gap * (o[t][1] + i[t][1]);
    let lip = o.last().unwrap()[1];
    let c = Chamber { rt: (throat / PI).sqrt(), contraction: 3., expansion: (PI * lip * lip / throat).max(1.05), cylinder: 1., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
    let mut e = Engine::chamber(supply, p0, &c, None, false);
    e.plug = Some(Plug::Walls { inner: i, outer: o, throat: t, beyond });
    e
}
fn set(n: usize, pa: f64) -> Settings { Settings { nr: n, kinetics: false, outside: [pa, 0., 0., 0.], ..Default::default() } }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a[2].parse().unwrap();
    match a[1].as_str() {
        "calibrate" => {
            // Mueller and others (Notre Dame, 1972): cold air, 10 degree plugs inside a straight shroud that ends 0.3 in past the throat.
            let text = std::fs::read_to_string("docs/validation/plug/calibration.csv").unwrap();
            let rows: Vec<Vec<&str>> = text.lines().skip(1).map(|l| l.split(',').collect()).collect();
            println!("nozzle, length past throat [in], base radius [in], end Mach, end pressure / chamber, measured base / chamber, base / end");
            let out: Vec<String> = rows.par_iter().map(|r| {
                let v = |k: usize| r[k].parse::<f64>().unwrap() * IN;
                let (l, rb, rs, ls) = (v(5), v(6), v(7), v(8));
                let crest = rb + l * 10f64.to_radians().tan();
                // The converging part is not given: a smooth hump ahead of the throat.
                let hump = 0.35 * IN;
                let mut inner: Vec<[f64; 2]> = (0..60).map(|k| { let x = 1. - k as f64 / 60.; [-ls - hump * x, crest - 0.45 * hump * x * x] }).collect();
                inner.push([-ls, crest]);
                inner.push([-ls + l, rb]);
                let outer: Vec<[f64; 2]> = (0..=60).map(|k| [-ls - hump + (ls + hump) * k as f64 / 60., rs]).collect();
                let e = engine(air(294.), 1e6, &inner, &outer);
                let o = run(&e, &set(n, 0.));
                let f = &o.field;
                let c = f.cells[(f.nz - 1) * f.nr];
                let meas: f64 = r[9].parse().unwrap();
                format!("{}, {:.3}, {:.3}, {:.3}, {:.4}, {:.3}, {:.3}, settled {}", r[0], l / IN, rb / IN, c[5], c[3] / 1e6, meas, meas * 1e6 / c[3], o.converged)
            }).collect();
            for l in out { println!("{l}") }
        }
        "a" => {
            // Berrier (Langley, 1969): 15 degree plug, throat at the shroud's lip, hot hydrogen peroxide gas.
            let table: [(f64, f64); 14] = [(-6.14, 3.05), (-5.12, 3.12), (-4.36, 3.30), (-3.60, 3.63), (-3.09, 3.91), (-2.58, 4.39), (-2.08, 4.88), (-1.57, 5.21), (-1.31, 5.28), (-1.06, 5.33), (-0.81, 5.36), (-0.55, 5.33), (-0.30, 5.31), (-0.09, 5.26)];
            let supply = gas(&[("H2O", 0.1 + 0.9 * 18.015 / 34.015), ("O2", 0.9 * 15.9995 / 34.015)], 1013.);
            let runs: Vec<(&str, (f64, f64), Vec<f64>)> = vec![("8-R-0", (19.51, 0.), vec![1.99, 2.00, 2.47, 2.87, 4.04]), ("8-F-30", (13.62, 1.57), vec![1.90, 2.07, 2.61, 2.78, 3.14, 3.78, 4.03])];
            let jobs: Vec<(&str, (f64, f64), f64)> = runs.iter().flat_map(|(n, e, v)| v.iter().map(move |r| (*n, *e, *r))).collect();
            let out: Vec<String> = jobs.par_iter().map(|(name, end, npr)| {
                let mut inner: Vec<[f64; 2]> = table.iter().map(|q| [q.0 * 0.01, q.1 * 0.01]).collect();
                inner.push([end.0 * 0.01, end.1 * 0.01]);
                let inner = rounded(&inner, 0.01);
                let outer = rounded(&[[-0.077, 0.0686], [-0.0274, 0.0686], [0., 0.06475]], 0.03);
                let e = engine(supply.clone(), npr * ATM, &inner, &outer);
                let mut lines = vec![];
                let base = set(n, ATM);
                let vary: [(&str, Settings); 5] = [("central", base), ("half grid", Settings { nr: n / 2, ..base }), ("no friction", Settings { friction: false, ..base }), ("wake low", Settings { wake: CLOSED_WAKE[1], ..base }), ("wake high", Settings { wake: CLOSED_WAKE[2], ..base })];
                for (what, s) in vary {
                    if what.starts_with("wake") && end.1 == 0. { continue }
                    let o = run(&e, &s);
                    let (_, walls, b) = &o.air[0];
                    let f = o.outside[1].1;
                    let mut l = format!("{name} NPR {npr} {what}: F/(p A_max) {:.4}, F/F_ideal {:.4}, flow {:.4} kg/s, settled {}", f / (ATM * 182.41e-4), f / ideal(o.mdot, 376.2, 1.266, 1013., *npr), o.mdot, o.converged);
                    if let Some(b) = b { l += &format!(", base/p_t {:.4}, base Cp {:+.4}", b.pressure / (npr * ATM), b.pressure / ATM - 1.) }
                    if let (Some(w), "central" | "half grid") = (walls.iter().find(|w| w.side == crucible::mesh::Side::Body), what) {
                        l += "\n   p/p_t at x/l:";
                        for x in [-0.028, -0.005, 0.076, 0.141, 0.206, 0.271, 0.336, 0.401, 0.466, 0.531, 0.597, 0.662, 0.727, 0.792, 0.857, 0.929] {
                            let z = x * 0.1951;
                            let k = w.at.partition_point(|q| q[0] < z);
                            if k == 0 || k >= w.at.len() { continue }
                            let g = (z - w.at[k - 1][0]) / (w.at[k][0] - w.at[k - 1][0]);
                            l += &format!(" {x}:{:.4}", (w.p[k - 1] + g * (w.p[k] - w.p[k - 1])) / (npr * ATM));
                        }
                    }
                    lines.push(l);
                }
                lines.join("\n")
            }).collect();
            for l in out { println!("{l}") }
        }
        "b" => {
            // Wasko (Lewis, 1968): isentropic plug with internal expansion to area ratio 6.3, dried air at 1000 psia.
            let r1: [(f64, f64); 19] = [(16.930, 2.950), (16.647, 3.447), (16.344, 3.804), (10.250, 1.987), (9.5, 1.763), (9.0, 1.631), (8.5, 1.507), (8.0, 1.389), (7.5, 1.281), (7.0, 1.178), (6.5, 1.081), (6.0, 0.989), (5.5, 0.896), (5.0, 0.800), (4.5, 0.715), (4.0, 0.633), (3.5, 0.552), (2.963, 0.463), (0., 0.)];
            let r2: [(f64, f64); 10] = [(17.345, 3.430), (16.890, 3.604), (16.415, 3.886), (16.0, 4.076), (15.5, 4.120), (15.0, 4.092), (14.5, 4.024), (14.0, 3.926), (13.5, 3.811), (13.074, 3.764)];
            let at = |q: &(f64, f64)| [(13.074 - q.0) * IN, q.1 * IN];
            // The plug's crest is rounded until the throat matches the stated internal area ratio of 6.3.
            let lip = PI * (3.764f64.powi(2) - 2.829f64.powi(2)) * IN * IN;
            let outer = rounded(&r2.iter().map(at).collect::<Vec<_>>(), 0.05);
            let crest = |r: f64, cut: f64| -> Vec<[f64; 2]> {
                let p: Vec<[f64; 2]> = r1.iter().map(at).collect();
                let mut v = rounded(&p[..4], r);
                v.extend(p[4..].iter());
                let k = v.partition_point(|q| q[0] < cut);
                if k < v.len() { let (a, b) = (v[k - 1], v[k]); let f = (cut - a[0]) / (b[0] - a[0]); v.truncate(k); v.push([cut, a[1] + f * (b[1] - a[1])]) }
                v
            };
            let area = |r: f64| { let (i, o, t, _) = duct(&crest(r, 1.), &outer); PI * ((o[t][0] - i[t][0]).powi(2) + (o[t][1] - i[t][1]).powi(2)).sqrt() * (o[t][1] + i[t][1]) };
            let (mut lo, mut hi) = (0.0005, 0.02);
            for _ in 0..12 { let m = 0.5 * (lo + hi); if lip / area(m) > 6.3 { lo = m } else { hi = m } }
            println!("crest radius {:.2} mm, throat {:.3e} m2, internal area ratio {:.3}", 1e3 * lo, area(lo), lip / area(lo));
            let runs: Vec<(&str, f64, Vec<f64>)> = vec![("full", 1., vec![22., 40., 68., 120., 290., 500., 840.]), ("21%", 2.824 * IN, vec![69., 90., 121., 132., 275., 536., 806.]), ("10%", 1.307 * IN, vec![70., 72., 93., 123., 132., 142., 213., 223., 270., 290., 375., 524., 531., 886., 920.]), ("0%", 0., vec![70., 72., 92., 137., 214., 221., 269., 280., 286., 370., 529., 539., 875., 883.])];
            let jobs: Vec<(&str, f64, f64)> = runs.iter().flat_map(|(n, e, v)| v.iter().map(move |r| (*n, *e, *r))).collect();
            let only = a.get(3).cloned();
            let above: f64 = a.get(4).and_then(|x| x.parse().ok()).unwrap_or(0.);
            jobs.par_iter().filter(|j| only.as_deref().is_none_or(|o| o == j.0) && j.2 >= above).for_each(|(name, cut, npr)| {
                let e = engine(air(290.), 6.895e6, &crest(lo, *cut), &outer);
                let pa = 6.895e6 / npr;
                let base = set(n, pa);
                let mut l = format!("{name}, {npr}");
                for (what, s) in [("central", base), ("half grid", Settings { nr: n / 2, ..base }), ("no friction", Settings { friction: false, ..base })] {
                    let o = run(&e, &s);
                    let f = |scale: f64| {
                        // The base only adds its own push, so its range needs no new flow solution.
                        let b = o.air[0].2;
                        let force = b.map_or(0., |b| { let closed = b.closed / CLOSED_WAKE[0] * scale; (closed.max(OPEN_WAKE * pa) - b.pressure) * b.area });
                        ((o.outside[1].1 + force) / ideal(o.mdot, 287.05, 1.4, 290., *npr), b.map(|b| (b.closed / CLOSED_WAKE[0] * scale).max(OPEN_WAKE * pa) / pa))
                    };
                    let (c, p) = f(CLOSED_WAKE[0]);
                    l += &format!(", {what} {c:.4}{}{}", p.map_or(String::new(), |p| format!(" base/p0 {p:.3}")), if o.converged { "" } else { " NOT SETTLED" });
                    if what == "central" && *name != "full" { for (w, k) in [("wake low", 1), ("wake high", 2)] { let (c, p) = f(CLOSED_WAKE[k]); l += &format!(", {w} {c:.4} base/p0 {:.3}", p.unwrap_or(0.)) } }
                }
                if a.get(5).is_some() { let o = run(&e, &Settings { friction: false, ..base }); if let Some(b) = o.base { l = format!("{name}, vacuum: end pressure/chamber {:.5}, end Mach {:.3}, settled {}", b.end[0] / 6.895e6, b.end[1], o.converged) } }
                println!("{l}");
            });
        }
        _ => {}
    }
}
/// Thrust of the same flow expanded perfectly to the outside pressure, a constant ratio of specific heats, as both reports define it.
fn ideal(mdot: f64, r: f64, g: f64, t: f64, npr: f64) -> f64 { mdot * (2. * r * g / (g - 1.) * t * (1. - npr.powf(-(g - 1.) / g))).sqrt() }
