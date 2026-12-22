//! One engine at several grids, one line each: one ENGINE.json 8,16,32
use crucible::{engine::*, spec::Spec};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let s: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    for n in a[2].split(',') {
        let t = std::time::Instant::now();
        let o = run(&s.engine(), &Settings { nr: n.parse().unwrap(), parallel: true, ..Default::default() });
        println!("{n:>3}: Isp {:.3} s (ideal {:.2}, frictionless {:.3}, chemistry {:.5}), flow {:.4} kg/s, heat {:.3} MW, peak {:.2} MW/m2, residual {:.1e}, {} steps, settled {}, {:.2} s", o.isp_vac, o.ideal_isp, o.inviscid_isp, o.kinetic_factor, o.mdot, o.heat / 1e6, o.layer.iter().map(|l| l.q).fold(0., f64::max) / 1e6, o.ledger.residual / o.ledger.available, o.steps, o.converged, t.elapsed().as_secs_f64());
        for (p, f) in &o.outside { println!("     outside {:.0} Pa: {:.1} N, Isp {:.2} s", p, f, f / o.mdot / 9.80665) }
        if let Some(b) = o.base { println!("     base {:.4} m2 at {:.0} Pa: {:.1} N", b.area, b.pressure, b.force) }
    }
}
