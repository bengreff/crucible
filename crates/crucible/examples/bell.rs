//! Does the solver rediscover Rao's thrust-optimized bell? Scan the start and end wall angles of an 80% length bell.
use crucible::{contour::*, engine::*, thermo::*};
use rayon::prelude::*;
fn main() {
    for (eps, rao) in [(10., (26.3, 11.0)), (40., (31.0, 8.0))] {
        let mut jobs = vec![];
        for a in (-3..=3).map(|k| rao.0 + 2. * k as f64) { for b in (-3..=3).map(|k| rao.1 + 1.5 * k as f64) { jobs.push((a, b)); } }
        let mut r: Vec<_> = jobs.par_iter().map(|(a, b)| {
            let c = Chamber { rt: 0.05, contraction: 4., expansion: eps, cylinder: 1., converge_deg: 30., r_corner: 1., r_up: 1.5, r_down: 0.382, nozzle: Nozzle::Bell { start_deg: *a, end_deg: *b, length: 0.8 } };
            (run(&Engine::chamber(biprop("O2(L)", "H2(L)", 5.5), 5e6, &c, Some(700.), true), &Settings { nr: 12, kinetics: false, ..Default::default() }).isp_vac, *a, *b)
        }).collect();
        let at = r.iter().find(|x| x.1 == rao.0 && x.2 == rao.1).unwrap().0;
        r.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!("eps {eps}: chart angles {rao:?} give {at:.2} s; best on the scan {:.2} s at ({:.1}, {:.1}); worst {:.2} s; top five {:?}", r[0].0, r[0].1, r[0].2, r.last().unwrap().0, r.iter().take(5).map(|x| (x.1, x.2)).collect::<Vec<_>>());
    }
}
