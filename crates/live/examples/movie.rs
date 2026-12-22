//! Run a case from ignition and write snapshots for tools/draw_live.py. Usage: movie ENGINE.json CELLS_ACROSS T_END_MS FRAMES OUT_DIR [plain]
use crucible::spec::Spec;
use crucible_live::{case::Setup, *};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let spec: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let (nr, end, frames, out) = (a[2].parse::<usize>().unwrap(), a[3].parse::<f64>().unwrap() * 1e-3, a[4].parse::<usize>().unwrap(), &a[5]);
    std::fs::create_dir_all(out).unwrap();
    let s = Setup::new(&spec);
    let mut c = s.case.clone();
    c.nr = nr;
    if a.get(6).is_some() { (c.friction, c.turbulence, c.wall_cell) = (false, false, 1.); }
    let mut l = s.start(Gpu::open().unwrap(), c);
    println!("{} x {} = {} cells", l.grid.nz, nr, l.cells());
    let mut g: Vec<f32> = vec![l.grid.nz as f32, nr as f32];
    g.extend(l.grid.z.iter().chain(&l.grid.rw).chain(&l.s).map(|v| *v as f32));
    std::fs::write(format!("{out}/grid.bin"), bytemuck::cast_slice(&g)).unwrap();
    let t = std::time::Instant::now();
    let mut k = 1;
    loop {
        l.advance();
        // Peek at the clock only as often as a frame could be due.
        let q = l.read();
        if !l.healthy(&q) { println!("BROKEN at step {} t {:.3e}", l.steps, q.time); break }
        if q.time >= end * k as f64 / frames as f64 {
            let (f, m, pc) = l.sums(&q);
            println!("frame {k} step {} t {:.3} ms dt {:.2e} thrust {:.1} kN flow {:.2} Isp {:.1} face {:.2} MPa", l.steps, q.time * 1e3, q.dt, f / 1e3, m, f / m / 9.80665, pc / 1e6);
            std::fs::write(format!("{out}/{k:04}.bin"), bytemuck::cast_slice(&q.cells)).unwrap();
            k += 1;
        }
        if k > frames { break }
    }
    println!("{:.0} s, {:.0} million cell-steps per second", t.elapsed().as_secs_f64(), l.steps as f64 * l.cells() as f64 / t.elapsed().as_secs_f64() / 1e6);
}
