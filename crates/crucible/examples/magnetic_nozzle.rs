//! One magnetic nozzle at rising plasma pressure and on finer grids: thrust from the exhaust against the push on the coils.
use crucible::{coils::*, magnetic::*};
fn main() {
    let sizes: Vec<usize> = std::env::args().nth(1).map_or(vec![16, 32], |s| s.split(',').map(|x| x.parse().unwrap()).collect());
    let coil = Coil { radius: 0.1, z: 0., width: 0.01, length: 0.01, amp_turns: 2e5 };
    let b = CoilSet::new(&[coil]).field(0., 0.)[1];
    let betas: Vec<f64> = std::env::args().nth(2).map_or(vec![1e-3, 1e-2, 0.1, 0.4], |s| s.split(',').map(|x| x.parse().unwrap()).collect());
    for beta in betas { for n in &sizes {
        let pressure = beta * b * b / (2. * MU0);
        let density = 5. / 3. * pressure / 1e10; // sound at 100 km/s
        let t = std::time::Instant::now();
        let o = MagneticNozzle { coils: vec![coil], from: 0., to: 0.15, radius: 0.02, density, pressure, mach: 1.05, gamma: 5. / 3., halo: HALO, tolerance: 1e-6 }.run(*n);
        println!("beta {beta:5}, {n:2} cells: enters {:.4} N, leaves {:.4} N, gained {:.4}, push on coils {:.4}, own field {:.4} ({:+.1}%), Isp {:.0} s, efficiency {:.3}, Alfven Mach up to {:.2}, {} steps, settled {}, {:.1} s", o.enters, o.leaves, o.leaves - o.enters, o.on_coils, o.own_field, 100. * ((o.on_coils + o.own_field) / (o.leaves - o.enters) - 1.), o.isp(), o.efficiency, o.alfven_mach, o.steps, o.converged, t.elapsed().as_secs_f64());
    } }
}
