//! Fit the four numbers of the fading model to the two nozzles of NASA TN D-6594 (docs/validation/calming), nothing else.
use crucible::{boundary::*, contour::*, engine::*, equilibrium::Mixture, thermo::*};
use rayon::prelude::*;
fn table(f: &str) -> Vec<Vec<f64>> {
    std::fs::read_to_string(format!("docs/validation/calming/{f}")).unwrap().lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(|x| x.parse().unwrap_or(f64::NAN)).collect()).collect()
}
struct Case { name: String, lt: LayerTable, ed: Vec<Edge>, z: Vec<f64>, wall: Vec<Wall>, meas: Vec<(f64, f64, f64)> }
fn main() {
    let y = 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013);
    let enthalpy = |t: f64| y * gas_enthalpy("O2", t) + (1. - y) * gas_enthalpy("N2", t);
    let sealed = std::fs::read_to_string("docs/validation/calming/SEALED_outcomes.md").unwrap();
    let measured = |title: &str| -> Vec<Vec<f64>> { sealed.split(title).nth(1).unwrap().split("\n#").next().unwrap().lines().filter(|l| l.starts_with('|')).skip(2).map(|l| l.split('|').skip(1).filter_map(|c| c.trim().parse().ok()).collect()).collect() };
    let runs: Vec<(&str, &str, usize, f64, f64)> = [("30deg", "### A1a", [(206.8, 539.3), (109.6, 539.6), (75.8, 537.9), (51.9, 540.4), (30.9, 539.0), (20.1, 538.3)]), ("60deg", "### A1b", [(206.8, 539.2), (110.6, 539.2), (75.8, 539.2), (52.0, 539.2), (30.6, 539.2), (20.3, 539.2)])].into_iter().flat_map(|(n, t, v)| v.into_iter().enumerate().map(move |(k, (p, q))| (n, t, k, p, q))).collect();
    let cases: Vec<Case> = runs.par_iter().map(|(shape, title, col, p, t)| {
        let wall = table(&format!("contour_{shape}.csv"));
        let x0 = wall[0][0];
        let mut z: Vec<f64> = (0..200).map(|i| x0 - 0.431 + 0.431 * i as f64 / 200.).collect();
        let mut r = vec![wall[0][1]; 200];
        for q in &wall { z.push(q[0]); r.push(q[1]) }
        let temps = table(&format!("wall_temperature_{shape}.csv"));
        let mut wall_t = vec![(x0 - 1., *t), (x0 - 1e-4, *t)];
        wall_t.extend(temps.iter().map(|q| (q[1] * 0.01, q[2 + col])));
        let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
        let mut air = supply(&[s("O2", y), s("N2", 1. - y)]);
        air.h0 = enthalpy(*t);
        let e = Engine { supply: air, p0: p * 1e4, contour: Contour { z, r }, wall_t: wall_t.clone(), regenerative: false, cooling: None, flows: vec![], plug: None };
        let o = run(&e, &Settings { nr: 20, kinetics: false, ..Default::default() });
        let l = &o.lines[0];
        let lt = LayerTable::build(&Mixture::new(&e.supply), &o.chamber, l.p.iter().copied().fold(f64::MAX, f64::min) * 0.5);
        let mut x = 0.;
        let ed: Vec<Edge> = (0..l.at.len()).map(|k| { x += if k == 0 { l.layer[0].x } else { ((l.at[k][0] - l.at[k - 1][0]).powi(2) + (l.at[k][1] - l.at[k - 1][1]).powi(2)).sqrt() }; Edge { x, r: l.at[k][1], p: l.p[k], u: o.edge_speed[k], h0: o.chamber.h } }).collect();
        let at = |z: f64| { let k = wall_t.partition_point(|q| q.0 <= z).clamp(1, wall_t.len() - 1); let (a, b) = (wall_t[k - 1], wall_t[k]); a.1 + ((z - a.0) / (b.0 - a.0)).clamp(0., 1.) * (b.1 - a.1) };
        let w = l.at.iter().zip(&ed).map(|(q, e)| Wall::Enthalpy(lt.h_at_t(e.p, at(q[0])))).collect();
        let m = measured(title);
        let meas = m.iter().zip(&temps).map(|(m, t)| (m[1] * 0.01, m[2 + col], t[2 + col])).collect();
        Case { name: format!("{shape} {p}"), lt, ed, z: l.at.iter().map(|q| q[0]).collect(), wall: w, meas }
    }).collect();
    let score = |f: [f64; 4], model: Turbulence| -> Vec<Vec<f64>> {
        cases.par_iter().map(|c| {
            let s = march(&c.lt, &c.ed, &c.wall, Options { model, fade: f, ..Default::default() });
            c.meas.iter().filter_map(|(z, h, tw)| {
                let k = c.z.partition_point(|a| a < z);
                if k == 0 || k >= c.z.len() { return None }
                let g = (z - c.z[k - 1]) / (c.z[k] - c.z[k - 1]);
                let q = s[k - 1].q + g * (s[k].q - s[k - 1].q);
                let u = c.ed[k - 1].u + g * (c.ed[k].u - c.ed[k - 1].u);
                Some(q / (c.ed[0].h0 - 0.5 * u * u * (1. - 0.71f64.cbrt()) - enthalpy(*tw)) / 10. / h)
            }).collect()
        }).collect()
    };
    let sum = |v: &[Vec<f64>]| { let l: Vec<f64> = v.iter().flatten().map(|x| x.max(0.01).ln().powi(2)).collect(); (l.iter().sum::<f64>() / l.len() as f64).sqrt() };
    let rms = |v: &[f64]| (v.iter().map(|x| (x - 1.).powi(2)).sum::<f64>() / v.len() as f64).sqrt();
    println!("local model: log error {:.3}", sum(&score(FADE, Turbulence::Local)));
    let mut best = (f64::MAX, FADE);
    // Coordinate search from several starts, in the logarithm of each number.
    for start in [[2e-6, 4e-6, 10., 10.], [1e-6, 3e-6, 5., 30.], [2.5e-6, 3.5e-6, 20., 50.], [0.5e-6, 2e-6, 20., 20.]] {
        let mut x = start;
        let mut fx = sum(&score(x, Turbulence::Fading));
        let mut h = 0.6f64;
        while h > 0.04 {
            let mut moved = false;
            for i in 0..4 { for sg in [1., -1.] {
                let mut y = x;
                y[i] *= (sg * h).exp();
                if y[1] <= y[0] * 1.02 { continue }
                let fy = sum(&score(y, Turbulence::Fading));
                if fy < fx { (x, fx, moved) = (y, fy, true); break }
            } }
            if !moved { h *= 0.5 }
        }
        println!("from {start:?}: K1 {:.2e} K2 {:.2e} fade {:.1} recover {:.1} thicknesses, log error {fx:.3}", x[0], x[1], x[2], x[3]);
        if fx < best.0 { best = (fx, x) }
    }
    let (a, b) = (score(FADE, Turbulence::Local), score(best.1, Turbulence::Fading));
    for (k, c) in cases.iter().enumerate() { println!("{}: local {:.0}%, fading {:.0}%  | {}", c.name, 100. * rms(&a[k]), 100. * rms(&b[k]), b[k].iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join(" ")) }
    println!("all: local {:.0}%, fading {:.0}%", 100. * rms(&a.concat()), 100. * rms(&b.concat()));
}
