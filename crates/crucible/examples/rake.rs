//! Impact pressure at the exit of the hydrogen and liquid oxygen nozzle against the rakes of NASA/TP-1999-208522 (Tables XIV and XV).
use crucible::{boundary::*, engine::*, equilibrium::Mixture, spec::*};
fn main() {
    let base: Spec = serde_json::from_str(&std::fs::read_to_string("docs/validation/hydrogen_lox/engine.json").unwrap()).unwrap();
    for (name, eps, p, of, taps) in [("589", 1025f64, 12.383, 3.97, vec![(0.0655, 9.263), (0.6796, 22.177), (1.3135, 32.818), (1.9345, 38.169), (2.5645, 32.911), (3.1615, 31.239), (3.7865, 28.477)]), ("592", 1025., 12.787, 5.91, vec![(0.0655, 8.546), (0.6796, 20.969), (1.3135, 31.762), (1.9345, 36.235), (2.5645, 30.381), (3.1615, 31.069), (3.7865, 28.727)]), ("597", 1025., 12.421, 3.89, vec![(0.0440, 5.985), (0.0895, 11.429), (0.3845, 18.073), (0.4380, 20.221), (0.7535, 25.062), (0.8240, 26.863), (1.1280, 31.898)]),
        ("608", 440., 12.458, 4.95, vec![(0.0900, 43.385), (0.7045, 88.65), (1.2970, 80.4), (1.9155, 77.799), (2.5375, 83.583), (3.1515, 88.192)]), ("613", 440., 12.592, 4.76, vec![(0.0680, 43.564), (0.2845, 65.898), (0.4195, 81.269), (0.6440, 88.403)])] {
        let mut s = base.clone();
        (s.shape.expansion, s.pressure_mpa) = (eps, p);
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
        let mut e = s.engine();
        e.wall_t = vec![(-1., 700.), (0., 800.), (0.05, 500.), (0.3, 400.), (0.6, 340.)];
        let nr = 32;
        let o = run(&e, &Settings { nr, ..Default::default() });
        let l = &o.lines[0];
        let lt = LayerTable::build(&Mixture::new(&e.supply), &o.chamber, l.p.iter().copied().fold(f64::MAX, f64::min) * 0.5);
        let ed: Vec<Edge> = (0..l.at.len()).map(|k| Edge { x: l.layer[k].x, r: l.at[k][1], p: l.p[k], u: o.edge_speed[k], h0: o.chamber.h }).collect();
        let w: Vec<Wall> = l.at.iter().zip(&ed).map(|(q, e)| { let t = &e_t(q[0]); Wall::Enthalpy(lt.h_at_t(e.p, *t)) }).collect();
        let f = &o.field; let i = f.nz - 1;
        let rw = f.nodes[i * (nr + 1) + nr][1] + l.layer.last().unwrap().disp;
        // Behind a normal shock the impact pressure of a hypersonic stream is close to 0.94 of rho u2 (ratio of specific heats about 1.2 to 1.3).
        let core: Vec<(f64, f64)> = (0..nr).rev().map(|j| { let c = f.cells[i * nr + j]; let n = |j: usize| f.nodes[i * (nr + 1) + j][1]; (rw - 0.5 * (n(j) + n(j + 1)), c[3] + 0.94 * c[0] * (c[1] * c[1] + c[2] * c[2])) }).collect();
        let at = |t: &[(f64, f64)], y: f64| { let k = t.partition_point(|q| q.0 <= y).clamp(1, t.len() - 1); t[k - 1].1 + ((y - t[k - 1].0) / (t[k].0 - t[k - 1].0)).clamp(0., 1.) * (t[k].1 - t[k - 1].1) };
        println!("\n{name}, area ratio {eps}, O/F {of}. At depths [in] {:?}", taps.iter().map(|t| t.0).collect::<Vec<_>>());
        println!("  measured, kPa      {}", taps.iter().map(|t| format!("{:6.1}", t.1)).collect::<String>());
        let d = Options::default();
        for (n, opt) in [("in use", d), ("energy budget", Options { model: Turbulence::Budget, incoming: 0.1, ..d }), ("carried", Options { model: Turbulence::Carried, ..d }), ("laminar", Options { turbulent: false, ..d })] {
            let mut last = vec![];
            let r = march_seen(&lt, &ed, &w, opt, &mut |_, p| last = p.to_vec());
            let z = r.last().unwrap(); let q = ed.last().unwrap();
            let edge = lt.props(q.p, q.h0 - 0.5 * q.u * q.u)[0] * q.u * q.u;
            // The stream outside is not even: the layer's shape times the core's own profile.
            let ours: Vec<(f64, f64)> = last.iter().map(|x| { let rho = lt.props(q.p, x[2] - 0.5 * x[1] * x[1])[0]; (x[0], (q.p + 0.94 * rho * x[1] * x[1]) / (q.p + 0.94 * edge)) }).collect();
            println!("  {n:14} kPa  {}   layer {:.2} in, momentum {:.3} in, lacking {:.0} N, exit heat {:.0} kW/m2, thrust {:.0} N", taps.iter().map(|t| { let y = t.0 * 0.0254; format!("{:6.1}", at(&ours, y) * at(&core, y) / 1e3) }).collect::<String>(), z.delta / 0.0254, z.theta / 0.0254, edge * z.theta * 2. * std::f64::consts::PI * q.r, z.q / 1e3, o.thrust_vac);
        }
    }
    fn e_t(z: f64) -> f64 { let t = [(-1., 700.), (0., 800.), (0.05, 500.), (0.3, 400.), (0.6, 340.)]; let k = t.partition_point(|q| q.0 <= z).clamp(1, t.len() - 1); let (a, b) = (t[k - 1], t[k]); a.1 + ((z - a.0) / (b.0 - a.0)).clamp(0., 1.) * (b.1 - a.1) }
}
