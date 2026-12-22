//! The chip's solver against the double-precision one on the same nozzle, and a timing. Usage: check [cells across] [steps]
use crucible::{engine::{run, Settings}, spec::Spec};
use crucible_live::{case::Setup, *};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nr: usize = a.get(1).map_or(32, |v| v.parse().unwrap());
    let steps: u64 = a.get(2).map_or(20000, |v| v.parse().unwrap());
    let spec: Spec = serde_json::from_str(&std::fs::read_to_string("engines/hydrogen-oxygen.json").unwrap()).unwrap();
    let t = std::time::Instant::now();
    let s = Setup::new(&spec);
    println!("tables {:.2} s, {:.1} MB", t.elapsed().as_secs_f64(), s.gas.bytes() as f64 / 1e6);
    let gpu = Gpu::open().unwrap();
    println!("{}", gpu.name);
    let mut c = s.case.clone();
    (c.nr, c.start, c.friction, c.turbulence, c.p_air, c.ramp) = (nr, Start::Running, false, false, 100., 0.);
    let mut l = s.start(gpu, c);
    println!("{} x {} = {} cells", l.grid.nz, l.grid.nr, l.cells());
    let t = std::time::Instant::now();
    let mut next = 500;
    while l.steps < steps {
        l.advance();
        if l.steps >= next {
            let q = l.read();
            let (f, m, pc) = l.sums(&q);
            println!("step {:6} t {:.3e} dt {:.2e}  thrust {:.1} N  flow {:.4} kg/s  Isp {:.3} s  face {:.4e} Pa  {}", l.steps, q.time, q.dt, f, m, f / m / 9.80665, pc, if l.healthy(&q) { "" } else { "BROKEN" });
            if !l.healthy(&q) { break }
            next = (l.steps as f64 * 1.5) as u64;
        }
    }
    let e = t.elapsed().as_secs_f64();
    println!("{:.1} million cell-steps per second", l.steps as f64 * l.cells() as f64 / e / 1e6);
    let o = run(&spec.engine(), &Settings { nr: 32, friction: false, kinetics: false, ..Default::default() });
    println!("double precision, 32 across: Isp {:.3} s, flow {:.4}", o.isp_vac, o.mdot);
}
