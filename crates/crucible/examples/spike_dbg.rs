use crucible::{engine::*, spec::Spec};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let s: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let nr = a[2].parse().unwrap();
    for friction in [false, true] {
        let o = std::panic::catch_unwind(|| run(&s.engine(), &Settings { nr, friction, outside: [101325., 0., 0., 0.], ..Default::default() }));
        match o { Ok(o) => {
            println!("friction {friction}: settled {} thrust {:.1} at sea level {:.1}", o.converged, o.thrust_vac, o.thrust_at(101325.));
            for (p, f) in [(0., &o.field)].into_iter().chain(o.skies.iter().map(|q| (q.0, &q.1))) {
                let n = |i: usize, j: usize| f.nodes[i * (f.nr + 1) + j];
                println!(" outside {p}: {} x {} cells", f.nz, f.nr);
                for i in (f.nz - 12)..=f.nz { let (a, b) = (n(i, 0), n(i, f.nr)); let c = &f.cells[i.min(f.nz - 1) * f.nr]; let d = &f.cells[i.min(f.nz - 1) * f.nr + f.nr - 1]; println!("   line {i}: body {:.5} {:.5}  edge {:.5} {:.5}  angle of line {:.1}  body p {:.0} M {:.2}, edge p {:.0} M {:.2} dir {:.1}", a[0], a[1], b[0], b[1], (b[1] - a[1]).atan2(b[0] - a[0]).to_degrees(), c[3], c[5], d[3], d[5], d[2].atan2(d[1]).to_degrees()); }
            }
        } Err(_) => println!("friction {friction}: failed") }
    }
}
