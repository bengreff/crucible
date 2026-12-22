//! The general solver against the bell-only solver it replaces: same engine, same grid.
use crucible::{engine::*, equilibrium::Mixture, euler, flow::*, mesh::Side, region::Region, spec::Spec, table::*, G0};
use std::time::Instant;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let s: Spec = serde_json::from_str(&std::fs::read_to_string(&args[1]).unwrap()).unwrap();
    let sizes: Vec<usize> = args[2].split(',').map(|x| x.parse().unwrap()).collect();
    let e = s.engine();
    let mix = Mixture::new(&e.supply);
    let one = crucible::rocket1d::ideal(&mix, e.p0, e.supply.h0, e.contour.expansion(), false);
    let (ch, ex) = (&one.chamber, &one.exit);
    let isen = Isentrope::build(&mix, ch, (ex.p / ch.p * 0.05).min(1e-3));
    let cold = mix.at_pt(ex.p * 0.1, (ex.t * 0.35).max(120.), ex);
    let table = Table::build(&mix, ex.rho * 0.02, ch.rho * 1.4, cold.e, ch.e + 0.15 * (ch.e - cold.e));
    let gas = HotGas { table: &table };
    let _ = Settings::default();
    let region = Region::bell(&e.contour);
    let mut old: Option<euler::Flow> = None;
    let mut new: Option<Flow<5, HotGas>> = None;
    for n in sizes {
        if args.len() < 4 {
            let t0 = Instant::now();
            let mut f = euler::Flow::new(euler::Grid::new(&e.contour, n, 2.), &table, &isen);
            if let Some(p) = &old { f.restart_from(p) }
            let r = f.solve(1e-5, 40000, false, None);
            let t = f.totals();
            println!("old {n:3}: Isp {:.4} s, flow {:.6} kg/s, {} steps {} {:.2} s", t.thrust / t.mdot / G0, t.mdot, r.0, if r.2 { "settled" } else { "NOT settled" }, t0.elapsed().as_secs_f64());
            old = Some(f);
        }
        let t0 = Instant::now();
        let mesh = region.mesh(n, 2.);
        let it = region.throat as f64 / (region.inner.len() - 1) as f64;
        let w: Vec<W5> = (0..mesh.cells.len()).map(|k| {
            let i = k / mesh.nj;
            let q = 0.5 * (mesh.t[i] + mesh.t[i + 1]);
            let near = (q * (region.inner.len() - 1) as f64) as usize;
            let p = isen.p_at_area((region.area(near) / region.area(region.throat)).max(1.0001), q > it);
            let (rho, u, _, _) = isen.at(p);
            let c = mesh.cells[k];
            let (a, b) = (mesh.nodes[c[0] as usize], mesh.nodes[c[1] as usize]);
            let (dz, dr) = (b[0] - a[0], b[1] - a[1]);
            let l = (dz * dz + dr * dr).sqrt();
            [rho, u * dz / l, u * dr / l, isen.h0 - 0.5 * u * u - p / rho, 0.]
        }).collect();
        let out = [ex.rho, 0., 0., ex.e, 1.];
        let mut f = Flow::new(mesh, &gas, surroundings(&gas, &isen, out), w);
        if let Some(c) = std::env::var("CFL").ok().and_then(|x| x.parse().ok()) { f.cfl = c }
        if let Some(p) = &new { f.restart_from(p) }
        let r = f.settle(1e-5, 6000, false, None, &|f| { let x = f.through(Side::Exit); vec![x[0], x[1]] });
        let x = f.through(Side::Exit);
        let (i, wall) = (f.through(Side::Inlet), f.through(Side::Shell));
        println!("new {n:3}: Isp {:.4} s, flow {:.6} kg/s, {} steps {} {:.2} s; from the walls {:.4} s", x[1] / x[0] / G0, x[0], r.steps, if r.converged { "settled" } else { "NOT settled" }, t0.elapsed().as_secs_f64(), -(i[1] + wall[1]) / x[0] / G0);
        new = Some(f);
    }
}
