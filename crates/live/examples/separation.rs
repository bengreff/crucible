//! Where the flow leaves the wall. Two published tests, inputs in docs/validation/hotfire/INPUTS.md:
//!   separation cold NR NPR[,NPR...]   Hunter's flat cold-air nozzle (AIAA 98-3107), nozzle pressure ratios
//!   separation hot NR EPS HALF_DEG PC_PSIA[,PC...]   JPL's nitric acid and aniline cones (PR 4-103); kerosene-like fuel chemistry of the pair
//! Prints JSON: wall pressures and the separation point.
use crucible::{contour::*, equilibrium::Mixture, rocket1d, table::Isentrope, thermo::*, RU};
use crucible_live::{case::smooth, gas::GasTable, *};
use std::f64::consts::PI;

const IN: f64 = 0.0254;
const PSI: f64 = 6894.757;

/// Hunter's coordinates [in], rounded entry and throat arcs between tangent points.
fn hunter() -> Contour {
    let mut p: Vec<(f64, f64)> = vec![];
    let line = |a: (f64, f64), b: (f64, f64), n: usize, p: &mut Vec<(f64, f64)>| for k in 0..n { let t = k as f64 / n as f64; p.push((a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1))); };
    let arc = |c: (f64, f64), r: f64, up: f64, x0: f64, x1: f64, n: usize, p: &mut Vec<(f64, f64)>| for k in 0..n { let x = x0 + (x1 - x0) * k as f64 / n as f64; p.push((x, c.1 + up * (r * r - (x - c.0).powi(2)).max(0.).sqrt())); };
    line((-3., 1.386), (0., 1.386), 200, &mut p);
    arc((0., -0.614), 2.0, 1., 0., 0.917, 200, &mut p);
    line((0.917, 1.163), (1.988, 0.611), 200, &mut p);
    arc((2.275, 1.166), 0.625, -1., 1.988, 2.394, 200, &mut p);
    line((2.394, 0.553), (4.550, 0.972), 600, &mut p);
    p.push((4.550, 0.972));
    // z = 0 at the throat, as everywhere else.
    let k = (0..p.len()).min_by(|a, b| p[*a].1.total_cmp(&p[*b].1)).unwrap();
    let z0 = p[k].0;
    Contour { z: p.iter().map(|q| (q.0 - z0) * IN).collect(), r: p.iter().map(|q| q.1 * IN).collect() }
}
struct Run { sup: Supply, p0: f64, contour: Contour, planar: bool, p_air: f64, wall: f64, nr: usize, turbulence: bool }
fn go(gpu: &std::sync::Arc<Gpu>, r: &Run) -> (Live, Vec<(f64, f64)>, f64, f64) {
    let g = Mixture::new(&r.sup);
    let ch = if r.planar { let t = 294.; let s = g.at(1500., 1., None); let f = g.freeze(&s); let mut c = f.at(t, r.p0 / (287. * t), None); c.h = r.sup.h0; c } else { g.chamber(r.p0, r.sup.h0) };
    let gas_model = if r.planar { g.freeze(&g.at(1500., 1., None)) } else { g };
    let isen = Isentrope::build(&gas_model, &ch, 3e-3);
    let gas = GasTable::build(&|_| r.sup.clone(), vec![0., 1.], (ch.rho * 1e-4, ch.rho * 3.), (ch.t * 1.4).max(900.));
    let (z0, zt, rt) = (r.contour.inlet().0, r.contour.throat().0, r.contour.throat().1);
    let at = if r.planar { 2. * rt } else { PI * rt * rt };
    let case = Case {
        contour: r.contour.clone(), planar: r.planar, nr: r.nr, aspect: 1.5, wall_cell: std::env::var("WALLCELL").map_or(0.35, |v| v.parse().unwrap()), mdot: isen.flux * at * 0.99, p_design: r.p0, dp_inj: 0.3 * r.p0,
        rings: vec![Ring { share: 1., z: 0.5, h: r.sup.h0 }], release: smooth(z0, z0 + 0.35 * (zt - z0)), ramp: 0., p_air: r.p_air, t_air: 294.,
        wall_t: vec![(0., r.wall)], friction: true, turbulence: r.turbulence, local_time: true, cfl: 0.8, start: Start::Ignition,
    };
    let mut l = Live::new(gpu.clone(), case, &gas, &|_| (0., 0., 0.));
    // Every cell at its own pace: settle for a number of steps set by the grid's length, then average a stretch of the same size.
    let steps = std::env::var("STEPS").map_or(60, |v| v.parse().unwrap()) * l.grid.nz as u64;
    let (mut mean, mut n, mut face, mut next) = (vec![0.; l.grid.nz], 0., 0., steps);
    loop {
        l.advance();
        if l.steps < next { continue }
        let q = l.read();
        assert!(l.healthy(&q), "broke at step {}", l.steps);
        for (m, w) in mean.iter_mut().zip(l.wall_pressure(&q)) { *m += w.1; }
        let i = (0..l.grid.nz).find(|i| l.grid.z[*i] > z0 + 0.4 * (zt - z0)).unwrap();
        let c = q.cells[i * q.nr + q.nr / 3].map(|v| v as f64);
        let (m2, k) = ((c[1] * c[1] + c[2] * c[2]) / (c[9] * c[9]), c[0] * c[9] * c[9] / c[3]);
        face += c[3] * (1. + 0.5 * (k - 1.) * m2).powf(k / (k - 1.));
        n += 1.;
        if std::env::var("TRACE").is_ok() { let w = l.wall_pressure(&q); eprintln!("  step {:7} separation {:?}", l.steps, separated_at(&w, 0., r.p_air).map(|s| s.0 / r.contour.throat().1)); }
        next += steps / 20;
        if l.steps > 2 * steps { break }
    }
    let end = l.steps as f64;
    let wall = (0..l.grid.nz).map(|i| (0.5 * (l.grid.z[i] + l.grid.z[i + 1]), mean[i] / n)).collect();
    (l, wall, face / n, end)
}
/// Separation: where the wall pressure, past its lowest point downstream of the throat, starts to climb (halfway to the outside pressure's first rise).
fn separated_at(w: &[(f64, f64)], zt: f64, p_air: f64) -> Option<(f64, f64)> {
    let k0 = w.iter().position(|q| q.0 > zt)?;
    let k = (k0..w.len()).min_by(|a, b| w[*a].1.total_cmp(&w[*b].1))?;
    (w.last()?.1 > 1.12 * w[k].1 && w[k].1 < 0.95 * p_air).then_some(w[k])
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nr: usize = a[2].parse().unwrap();
    let gpu = Gpu::open().unwrap();
    let list = |s: &str| -> Vec<f64> { s.split(',').map(|v| v.parse().unwrap()).collect() };
    let mut out = vec![];
    if a[1] == "cold" {
        let mut sup = supply(&[Stream { name: "N2".into(), mass_fraction: 0.767, extra_enthalpy: 0. }, Stream { name: "O2".into(), mass_fraction: 0.233, extra_enthalpy: 0. }]);
        let g = Mixture::new(&sup);
        sup.h0 = g.freeze(&g.at(1500., 1., None)).at(294., 1.2, None).h;
        for npr in list(&a[3]) {
            let p_air = 14.85 * PSI;
            let r = Run { sup: sup.clone(), p0: npr * p_air, contour: hunter(), planar: true, p_air, wall: 285., nr, turbulence: a.get(4).is_none() };
            let t = std::time::Instant::now();
            let (l, w, p0, _) = go(&gpu, &r);
            let xt = 2.275 * IN;
            let sep = separated_at(&w, 0., p_air);
            eprintln!("NPR asked {npr}, got {:.3}; separation at x/x_throat {}  ({} cells, {:.0} s)", p0 / p_air, sep.map_or("none".into(), |s| format!("{:.3}, p/p0 {:.4}", 1. + s.0 / xt, s.1 / p0)), l.cells(), t.elapsed().as_secs_f64());
            out.push(serde_json::json!({"npr_asked": npr, "npr": p0 / p_air, "separation_x_over_xt": sep.map(|s| 1. + s.0 / xt), "separation_p_over_p0": sep.map(|s| s.1 / p0), "x_over_xt": w.iter().map(|q| 1. + q.0 / xt).collect::<Vec<_>>(), "p_over_p0": w.iter().map(|q| q.1 / p0).collect::<Vec<_>>()}));
        }
    } else {
        let (eps, half): (f64, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
        let _ = (RU, rocket1d::ideal as fn(&Mixture, f64, f64, f64, bool) -> rocket1d::Ideal);
        for pc in list(&a[5]) {
            // Nitric acid with 7% NO2 against aniline at 1.9, as liquids; see README.
            let sup = biprop("HNO3(L)", "C6H5NH2(L)", 1.9);
            let c = Chamber { rt: 0.7725 * IN, contraction: 6.7, expansion: eps, cylinder: 6., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.75, nozzle: Nozzle::Cone { half_deg: half } };
            let p_air = 14.2 * PSI;
            let r = Run { sup, p0: pc * PSI, contour: c.contour(), planar: false, p_air, wall: 700., nr, turbulence: true };
            let t = std::time::Instant::now();
            let (l, w, p0, _) = go(&gpu, &r);
            let rt = c.rt;
            let area = |z: f64| (r.contour.radius(z) / rt).powi(2);
            let sep = separated_at(&w, 0., p_air);
            eprintln!("pc asked {pc} psia, got {:.1}; separation at area ratio {}  ({} cells, {:.0} s)", p0 / PSI, sep.map_or("none".into(), |s| format!("{:.2}, p/p_air {:.3}", area(s.0), s.1 / p_air)), l.cells(), t.elapsed().as_secs_f64());
            out.push(serde_json::json!({"pc_psia_asked": pc, "pc_psia": p0 / PSI, "separation_area_ratio": sep.map(|s| area(s.0)), "separation_p_over_ambient": sep.map(|s| s.1 / p_air), "area_ratio": w.iter().map(|q| area(q.0)).collect::<Vec<_>>(), "p_over_pc": w.iter().map(|q| q.1 / p0).collect::<Vec<_>>()}));
        }
    }
    println!("{}", serde_json::to_string(&out).unwrap());
}
