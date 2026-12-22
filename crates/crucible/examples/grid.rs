//! How the frictionless answer settles as the grid is refined, for three throat and nozzle shapes.
use crucible::{contour::*, engine::*, thermo::*};
use rayon::prelude::*;
fn main() {
    let bell = Nozzle::Bell { start_deg: 33., end_deg: 9., length: 0.8 };
    let base = Chamber { rt: 0.05, contraction: 4., expansion: 40., cylinder: 3., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.382, nozzle: bell };
    let shapes = [("bell, throat arc 0.382", base.clone()), ("bell, throat arc 1.0", Chamber { r_down: 1.0, ..base.clone() }), ("15 deg cone, arc 0.382", Chamber { nozzle: Nozzle::Cone { half_deg: 15. }, ..base })];
    let jobs: Vec<_> = shapes.iter().flat_map(|s| [8, 12, 16, 24, 32].iter().flat_map(move |n| [1.5, 3.].iter().map(move |a| (s, *n, *a)))).collect();
    let r: Vec<_> = jobs.par_iter().map(|((_, c), nr, a)| {
        let e = Engine::chamber(biprop("O2(L)", "H2(L)", 5.5), 5e6, c, None, false);
        let o = run(&e, &Settings { nr: *nr, aspect: *a, friction: false, kinetics: false, ..Default::default() });
        (o.isp_vac, o.converged, o.ledger.residual / o.ledger.available)
    }).collect();
    for (k, ((n, _), nr, a)) in jobs.iter().enumerate() {
        println!("{n:24} nr {nr:2} aspect {a}: Isp {:.3} {}  residual {:.1e}", r[k].0, r[k].1, r[k].2);
    }
}
