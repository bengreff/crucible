//! Rocketdyne's linear aerospike test beds: predictions by the rules in docs/validation/plug_hot/RULES.md. plug_hot CELLS [every Nth case]
use crucible::{contour::*, engine::*, equilibrium::Mixture, mesh::Side, spike::Fan, table::Isentrope, thermo::*, G0};
use rayon::prelude::*;
use std::f64::consts::PI;
const IN: f64 = 0.0254;
const PSI: f64 = 6894.757;
/// Radius of the ring that stands in for the straight row [m].
const FAR: f64 = 1000.;
/// Burning efficiency of the hydrogen class.
const BURN: [f64; 3] = [0.980, 0.978, 1.0];

/// Smooth curve through the traced ramp: least squares in `K` powers of the square root of the distance.
fn ramp<const K: usize>(points: &[(f64, f64)], x0: f64, x1: f64) -> impl Fn(f64) -> f64 + use<K> {
    let t = move |x: f64| ((x - x0) / (x1 - x0)).max(0.).sqrt();
    let mut m = vec![vec![0f64; K + 1]; K];
    for (x, y) in points { let v: [f64; K] = std::array::from_fn(|k| t(*x).powi(k as i32)); for i in 0..K { for j in 0..K { m[i][j] += v[i] * v[j] } m[i][K] += v[i] * y } }
    for i in 0..K { let p = (i..K).max_by(|a, b| m[*a][i].abs().total_cmp(&m[*b][i].abs())).unwrap(); m.swap(i, p); let d = m[i][i]; for c in i..=K { m[i][c] /= d } let r = m[i].clone(); for (j, q) in m.iter_mut().enumerate() { if j != i { let f = q[i]; for c in i..=K { q[c] -= f * r[c] } } } }
    let c: [f64; K] = std::array::from_fn(|k| m[k][K]);
    move |x| (0..K).map(|k| c[k] * t(x).powi(k as i32)).sum()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nr: usize = a.get(1).map_or(24, |x| x.parse().unwrap());
    let every: usize = a.get(2).map_or(1, |x| x.parse().unwrap());
    let folder = "docs/validation/plug_hot/";
    let trace: Vec<(f64, f64)> = std::fs::read_to_string(format!("{folder}contour_ltb.csv")).unwrap().lines().skip(1).map(|l| { let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect(); (v[0] * 0.456 * IN, v[1] * 0.456 * IN) }).collect();
    let cases: Vec<Vec<String>> = std::fs::read_to_string(format!("{folder}operating_points_ltb.csv")).unwrap().lines().skip(1).map(|l| l.replace("\"0,0\"", "0").replace("\"+7,+7\"", "7").split(',').map(String::from).collect::<Vec<_>>()).filter(|c| c[2] == "0").collect();
    let propellants = |of: f64| { let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. }; supply(&[s("O2(L)", of / (1. + of)), s("H2(L)", 1. / (1. + of))]) };
    // Tilt from the design: overall area ratio 112.94, segment 3.88, at the design pressure and mixture ratio.
    let design = { let s = propellants(5.85); let g = Mixture::new(&s); let ch = g.chamber(1224. * PSI, s.h0); Fan::new(&Isentrope::build(&g, &ch, 1e-5)) };
    let tilt = design.angle_for(112.94) - design.angle_for(3.88);
    println!("# tilt of the segments {:.1} degrees, {} cells across", tilt.to_degrees(), nr);
    println!("case,Pc_psia,Pc_over_Pa,thrust_lbf,engine_isp_s,isp_low,isp_high,base_over_ambient,p10.5_over_Pc,p28,p47,p68,p88,settled");
    let rows: Vec<String> = cases.par_iter().step_by(every).with_max_len(1).map(|c| {
        let num = |k: usize| c[k].parse::<f64>().unwrap();
        let (bed, pc, npr, of) = (c[1].as_str(), num(6) * PSI, num(7), num(9));
        // Turbine flow over chamber flow: printed for bed 1; for bed 2 from the two mixture ratios, with bed 1's mean turbine mixture 0.86.
        let gg = c.get(10).and_then(|x| x.parse::<f64>().ok()).unwrap_or_else(|| { let (e, f) = (num(8), 0.86 / 1.86); (of / (1. + of) - e / (1. + of)) / (e * (1. - f) - f) });
        let pa = pc / npr;
        let (throat, row) = if bed == "TB1" { (111.38 * IN * IN, 120. * IN) } else { (54.84 * IN * IN, 60. * IN) };
        let gap = throat / (2. * row);
        let s = propellants(of);
        let g = { let m = Mixture::new(&s).chamber(pc, s.h0); m.rho * m.a * m.a / m.p };
        // Momentum loss from the injector to the end of burning at contraction ratio 3.25.
        let m2 = { let (mut lo, mut hi) = (0.01, 1.); for _ in 0..60 { let m: f64 = 0.5 * (lo + hi); if (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m > 3.25 { lo = m } else { hi = m } } lo * lo };
        let p0 = pc * (1. + (g - 1.) / 2. * m2).powf(g / (g - 1.)) / (1. + g * m2);
        // The segment in its own frame: along the flow, and half the opening.
        let exit = 3.88 * if bed == "TB1" { 102.6 / 111.38 } else { 51.3 / 54.84 } * gap;
        let long = 2.55 * IN;
        let (h0, h1) = (0.5 * gap, 0.5 * exit);
        let (s0, s1) = (24f64.to_radians().tan(), 6f64.to_radians().tan());
        let cross = (h1 - h0 - s1 * long) / (s0 - s1);
        assert!(cross > 0. && cross < long, "no smooth bell: {cross} of {long}");
        let bell = |x: f64| { let (mut lo, mut hi) = (0., 1.); for _ in 0..50 { let t: f64 = 0.5 * (lo + hi); if 2. * t * (1. - t) * cross + t * t * long < x { lo = t } else { hi = t } } let t = lo; (1. - t).powi(2) * h0 + 2. * t * (1. - t) * (h0 + s0 * cross) + t * t * h1 };
        let half = |x: f64| if x < 0. { let r = 1.5 * gap; let bend = r * 6f64.to_radians().sin(); let y = if x > -bend { r - (r * r - x * x).sqrt() } else { r * (1. - 6f64.to_radians().cos()) + (-x - bend) * 6f64.to_radians().tan() }; (h0 + y).min(3.25 * h0) } else {
            // A small arc into the bell, so that the throat has no corner.
            let r = 0.4 * gap; let end = r * 24f64.to_radians().sin(); let lift = r * (1. - 24f64.to_radians().cos()) - end * s0; let b = bell(x); if x < end { h0 + r - (r * r - x * x).sqrt() } else { (b + lift * (1. - (x - end) / (long - end))).max(h0 + r * (1. - 24f64.to_radians().cos())) } };
        // The cowl's lip is at x = 0. The ramp's first point is one opening away from it, square to the segment.
        let across = [tilt.sin(), tilt.cos()];
        let start_x = -exit * across[0];
        // A third argument tries a stiffer (4) or a looser (7) curve through the trace: how much the answer hangs on it.
        let (from, to) = (start_x - 0.002, 100. * 0.456 * IN);
        let curve: Box<dyn Fn(f64) -> f64 + Sync> = match std::env::args().nth(3).as_deref() { Some("4") => Box::new(ramp::<4>(&trace, from, to)), Some("7") => Box::new(ramp::<7>(&trace, from, to)), _ => Box::new(ramp::<5>(&trace, from, to)) };
        let lip = [0., curve(start_x) + exit * across[1]];
        let center = |x: f64| { let d = long - x; [lip[0] - 0.5 * exit * across[0] - d * tilt.cos(), lip[1] - 0.5 * exit * across[1] + d * tilt.sin()] };
        let back = 5. * IN;
        let n = 1500;
        let xs: Vec<f64> = (0..=n).map(|k| -back + (back + long) * k as f64 / n as f64).collect();
        let wall = |sign: f64| -> Vec<[f64; 2]> { xs.iter().map(|x| { let (c, h) = (center(*x), half(*x)); [c[0] + sign * h * across[0], FAR + c[1] + sign * h * across[1]] }).collect() };
        let (inner, outer) = (wall(-1.), wall(1.));
        let t = (0..=n).min_by(|a, b| half(xs[*a]).total_cmp(&half(xs[*b]))).unwrap();
        let end_x = 100. * 0.456 * IN;
        let beyond: Vec<[f64; 2]> = std::iter::once(*inner.last().unwrap()).chain((1..=800).map(|k| { let x = start_x + (end_x - start_x) * k as f64 / 800.; [x, FAR + curve(x)] })).collect();
        let area = 2. * PI * FAR * gap;
        let chamber = Chamber { rt: (area / PI).sqrt(), contraction: 3.25, expansion: 112.94, cylinder: 1., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
        let mut e = Engine::chamber(s, p0, &chamber, Some(800.), true);
        e.plug = Some(Plug::Walls { inner, outer: outer.clone(), throat: t, beyond });
        let o = run(&e, &Settings { nr, tolerance: 3e-4, outside: [pa, 0., 0., 0.], ..Default::default() });
        let (_, walls, base) = &o.air[0];
        let base = base.unwrap();
        // Take the ring's own end faces out again, and put the real half-height back in.
        let (lip_r, base_r) = (outer.last().unwrap()[1], FAR + curve(end_x));
        let closing = PI * lip_r * lip_r;
        let gas = (o.outside[1].1 + pa * closing) / o.kinetic_factor - base.pressure * PI * base_r * base_r;
        let (width, flow) = (2. * row, o.mdot / (2. * PI * FAR));
        let thrust = width * (gas / (2. * PI * FAR) * o.kinetic_factor + base.pressure * curve(end_x) - pa * lip[1]);
        let isp = |burn: f64| thrust / (width * flow / burn * (1. + gg)) / G0;
        let spike = walls.iter().find(|w| w.side == Side::Body).unwrap();
        let taps: Vec<String> = [10.5, 28., 47., 68., 88.].iter().map(|x| { let z = x * 0.456 * IN; let k = spike.at.partition_point(|q| q[0] < z).clamp(1, spike.at.len() - 1); let f = (z - spike.at[k - 1][0]) / (spike.at[k][0] - spike.at[k - 1][0]); format!("{:.5}", (spike.p[k - 1] + f * (spike.p[k] - spike.p[k - 1])) / pc) }).collect();
        format!("{},{:.0},{npr},{:.0},{:.1},{:.1},{:.1},{:.3},{},{}", c[0], pc / PSI, thrust / 4.448222, isp(BURN[0]), isp(BURN[1]), isp(BURN[2]), base.pressure / pa, taps.join(","), o.converged)
    }).collect();
    for r in rows { println!("{r}") }
}
