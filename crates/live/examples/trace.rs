//! trace ENGINE.json NR P_AIR_PA PLANES[,...]: mean flow by plane while an engine settles, to find where one goes wrong.
use crucible::spec::Spec;
use crucible_live::{case::Setup, *};
use std::f64::consts::PI;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut spec: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    if let Ok(e) = std::env::var("EPS") { spec.shape.expansion = e.parse().unwrap(); }
    let (nr, p_air): (usize, f64) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let s = Setup::new(&spec);
    let mut c = s.case.clone();
    (c.nr, c.p_air, c.local_time, c.ramp, c.start, c.air_from, c.wall_cell) = (nr, p_air, true, 0., Start::Running, s.detached_from(p_air), 0.2);
    println!("air from {:?}", c.air_from);
    let mut l = s.start(Gpu::open().unwrap(), c);
    l.slice = std::time::Duration::from_millis(1);
    for at in a[4].split(',').map(|v| v.parse::<f64>().unwrap()) {
        while (l.steps as f64) < at * l.grid.nz as f64 { l.batch = l.batch.min(((at * l.grid.nz as f64) as u64 - l.steps).max(1) as u32); l.advance(); }
        let q = l.read();
        println!("after {at} planes of steps: fed {:.2}, out {:.2}", l.fed(&q), l.sums(&q).1);
        for i in (0..q.nz).step_by((q.nz / 26).max(1)) {
            let flow: f64 = (0..nr).map(|j| { let c = &q.cells[i * nr + j]; c[0] as f64 * c[1] as f64 * PI * l.grid.rw[i].powi(2) * (l.s[j + 1].powi(2) - l.s[j].powi(2)) }).sum();
            let (m, w) = (&q.cells[i * nr + nr / 3], &q.cells[i * nr + nr - 1]);
            println!("  z {:7.1} mm  flow {:8.2}  third out: p {:8.1} kPa u {:7.0} T {:5.0} rho {:.4} Z {:.3} air {:.2} | wall: p {:8.1} u {:6.0} T {:5.0} air {:.2}", l.grid.z[i] * 1e3, flow, m[3] / 1e3, m[1], m[8], m[0], m[5], m[6], w[3] / 1e3, w[1], w[8], w[6]);
        }
    }
}
