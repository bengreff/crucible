//! settle ENGINE.json NR P_AIR_PA[,...]: the resolved flow run to rest, against the steady solver.
use crucible::{engine::*, spec::Spec};
use crucible_live::{settle::{engine, leaves, Want, PATIENCE}, Gpu};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut spec: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    if let Ok(e) = std::env::var("EPS") { spec.shape.expansion = e.parse().unwrap(); }
    let nr: usize = a[2].parse().unwrap();
    let o = run(&spec.engine(), &Settings { nr: 16, ..Default::default() });
    let gpu = Gpu::open().unwrap();
    // With computed cooling, only what the circuit picks up comes back, and the wall has the temperature it was given.
    let back = o.walls.as_ref().map_or(o.heat / o.mdot, |w| w.circuits.iter().filter(|k| k.propellant).map(|k| k.dh * k.mdot).sum::<f64>() / o.mdot);
    let wall_t: Vec<(f64, f64)> = o.walls.as_ref().map_or(vec![], |w| w.sites.iter().map(|s| (s.z, s.t_hot)).collect());
    println!("returned {:.2} MW of {:.2} MW", back * o.mdot / 1e6, o.heat / 1e6);
    let theta: Vec<(f64, f64)> = o.wall_p.iter().zip(&o.layer).map(|(w, l)| (w.0, l.theta)).collect();
    let mix = spec.burn().map_or(1., |b| b.isp_efficiency[0] / b.vaporization_efficiency);
    println!("steady: thrust {:.2} kN, flow {:.3} kg/s, Isp without chemistry loss {:.2} s, exit wall pressure {:.1} kPa, heat into the wall {:.2} MW", o.thrust_vac / 1e3, o.mdot, o.isp_vac / o.kinetic_factor * mix, o.wall_p.last().unwrap().1 / 1e3, o.heat / 1e6);
    for p in a[3].split(',') {
        let p_air: f64 = p.parse().unwrap();
        let t = std::time::Instant::now();
        let w = Want { nr, p_air, theta: theta.clone(), wall_t: wall_t.clone(), returned: if std::env::var("LOSE").is_ok() { 0. } else { back }, patience: std::env::var("PATIENCE").map_or(PATIENCE, |v| v.parse().unwrap()) };
        match engine(&gpu, &spec, &w, &mut |_, _| true) {
            Ok(Some(s)) => println!("air {:6.1} kPa: thrust {:.2} kN, flow {:.3}, Isp {:.2} s, heat {:.2} MW, mass balance {:+.2}%, sways {:.2}%, settled {}, leaves {:?}; {} planes, {:.0} planes of steps, {:.0} s", p_air / 1e3, s.thrust / 1e3, s.flow, s.thrust / s.flow / 9.80665, s.heat / 1e6, 100. * s.balance(), 100. * s.wander, s.settled, leaves(&s.live.case.contour, &s.wall_p), s.live.grid.nz, s.live.steps as f64 / s.live.grid.nz as f64, t.elapsed().as_secs_f64()),
            Ok(None) => println!("stopped"),
            Err(e) => println!("air {:6.1} kPa: {e}", p_air / 1e3),
        }
    }
}
