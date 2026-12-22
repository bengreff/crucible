//! why ENGINE.json NR[,NR...]: whether and how the steady solver settles.
use crucible::{engine::*, spec::Spec};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let spec: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    for nr in a[2].split(',').map(|v| v.parse().unwrap()) {
        let t = std::time::Instant::now();
        let o = run(&spec.engine(), &Settings { nr, parallel: true, ..Default::default() });
        let cold = o.field.cells.iter().map(|c| c[4]).fold(f64::MAX, f64::min);
        println!("nr {nr}: settled {} in {} steps, {:.1} s; Isp {:.3} (frictionless {:.3}, ideal {:.3}), flow {:.5}, coldest {cold:.1} K", o.converged, o.steps, t.elapsed().as_secs_f64(), o.isp_vac, o.inviscid_isp, o.ideal_isp, o.mdot);
    }
}
