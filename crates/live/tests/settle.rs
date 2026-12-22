//! The resolved flow against the steady solver: two flow methods and two friction models on the same engine. Needs a graphics chip.
use crucible::{engine::{run, Settings}, spec::Spec};
use crucible_live::{case::Setup, settle::{self, engine, leaves, Want, PATIENCE}, Gpu, Start};
use std::time::Duration;

fn compare(expansion: f64, p_air: f64, patience: u64) -> (f64, crucible_live::settle::Settled) {
    let mut spec: Spec = serde_json::from_str(include_str!("../../../engines/hydrogen-oxygen.json")).unwrap();
    spec.shape.expansion = expansion;
    let o = run(&spec.engine(), &Settings { nr: 12, ..Default::default() });
    let theta = o.wall_p.iter().zip(&o.layer).map(|(w, l)| (w.0, l.theta)).collect();
    let want = Want { nr: 48, p_air, theta, wall_t: vec![], returned: o.heat / o.mdot, patience };
    let s = engine(&Gpu::open().unwrap(), &spec, &want, &mut |_, _| true).unwrap().unwrap();
    (o.isp_vac / o.kinetic_factor, s)
}
#[test]
fn attached_flow_agrees_with_the_steady_solver() {
    let (isp, s) = compare(20., 101_325., PATIENCE);
    assert!(s.settled && s.balance().abs() < 3e-3, "mass balance {}", s.balance());
    assert!(leaves(&s.live.case.contour, &s.wall_p).is_none());
    let mine = s.thrust / s.flow / 9.80665;
    assert!((mine / isp - 1.).abs() < 6e-3, "{mine} against {isp}");
}
/// Still air ahead of a supersonic jet once froze cells for good and stopped the flow; this nozzle is far too large for sea level.
#[test]
fn separated_flow_conserves_mass() {
    let (_, s) = compare(100., 101_325., 2 * PATIENCE);
    assert!(s.settled, "mass balance {}, sways {}", s.balance(), s.wander);
    let e = leaves(&s.live.case.contour, &s.wall_p).expect("it must leave the wall");
    assert!((15. ..80.).contains(&e), "leaves at area ratio {e}");
}
/// A slow or busy chip changes how long the run takes and nothing else.
#[test]
fn the_answer_does_not_depend_on_the_pace() {
    let spec: Spec = serde_json::from_str(include_str!("../../../engines/hydrogen-oxygen.json")).unwrap();
    let (gpu, s) = (Gpu::open().unwrap(), Setup::new(&spec));
    let go = |slice: u64| {
        let mut build = |n: usize| {
            let mut c = s.case.clone();
            (c.nr, c.p_air, c.local_time, c.ramp, c.start, c.wall_cell) = (n, 20., true, 0., Start::Running, 0.2);
            let mut l = s.start(gpu.clone(), c);
            l.slice = Duration::from_millis(slice);
            l
        };
        settle::run(&mut build, 24, 30, &mut |_, _| true).unwrap().unwrap()
    };
    let (a, b) = (go(4), go(40));
    println!("{} and {} steps, thrust {} and {}", a.last.steps, b.last.steps, a.thrust, b.thrust);
    assert!(a.last.steps == b.last.steps && a.thrust == b.thrust && a.fed == b.fed && a.last.cells == b.last.cells);
}
