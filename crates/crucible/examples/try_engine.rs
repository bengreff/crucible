use crucible::{contour::*, engine::*, thermo::*};
use std::time::Instant;
fn main() {
    // A made-up upper-stage-like engine, not one of the database's.
    let c = Chamber { rt: 0.05, contraction: 4., expansion: 40., cylinder: 3., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.382, nozzle: Nozzle::Bell { start_deg: 33., end_deg: 9., length: 0.8 } };
    for (ox, fu, of) in [("O2(L)", "H2(L)", 5.5), ("O2(L)", "CH4(L)", 3.3)] {
        for nr in [8, 16, 24, 32] {
            let e = Engine::chamber(biprop(ox, fu, of), 5e6, &c, Some(700.), true);
            let t = Instant::now();
            let o = run(&e, &Settings { nr, ..Default::default() });
            println!("{fu} nr {nr:2} {:5.2} s steps {} {}  ideal {:.2}  frictionless {:.2}  kinetic x{:.5}  Isp {:.3}  mdot {:.4}  heat {:.2} MW", t.elapsed().as_secs_f64(), o.steps, o.converged, o.ideal_isp, o.inviscid_isp, o.kinetic_factor, o.isp_vac, o.mdot, o.heat / 1e6);
            if nr == 16 {
                for l in o.ledger.lines() { println!("     {:32} {:7.3}%", l.name, 100. * l.watts / o.ledger.available); }
                let l = o.layer.last().unwrap();
                println!("     layer at exit: displacement {:.2} mm, momentum {:.2} mm, Re_theta {:.0}; y+ max {:.2}", l.disp * 1e3, l.theta * 1e3, l.re_theta, o.layer.iter().map(|x| x.y_plus).fold(0., f64::max));
            }
        }
    }
}
