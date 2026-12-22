//! NASA TN D-6638: heat flux with a hydrogen film over heat flux without, at the source's stations. Rules: docs/validation/film/RULES.md.
use crucible::{contour::Contour, cooling::*, engine::*, thermo::*};
use rayon::prelude::*;
fn table(f: &str) -> Vec<Vec<f64>> { std::fs::read_to_string(format!("docs/validation/film/{f}")).unwrap().lines().filter_map(|l| l.split(',').map(|x| x.trim().parse().ok()).collect::<Option<Vec<f64>>>()).collect() }
fn main() {
    let nr: usize = std::env::args().nth(1).map_or(24, |x| x.parse().unwrap());
    let wall = table("contour_d6638.csv");
    let stations = table("stations_d6638.csv");
    // Run, injector, pressure [1e4 N/m2], mixture ratio, film share of the hydrogen by sector.
    let runs: Vec<(u32, u32, f64, f64, Vec<f64>)> = [(11, 1, 211.0, 5.33), (12, 1, 211.0, 4.01), (15, 1, 210.3, 3.11), (18, 1, 286.1, 5.44), (25, 1, 105.5, 5.50), (47, 2, 433.0, 3.75), (48, 2, 433.7, 3.43), (51, 2, 426.1, 5.23), (54, 2, 584.0, 5.28)]
        .into_iter().map(|(r, i, p, of)| (r, i, p, of, if i == 1 { vec![0.02, 0.0375] } else { vec![0.0375, 0.075] })).collect();
    let out: Vec<Vec<(u32, u32, f64, usize, f64, f64)>> = runs.par_iter().map(|(run_no, inj, p, of, films)| {
        let solve = |film: f64| -> Vec<f64> {
            let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
            let fixed = Cooling::Fixed { temperature_k: 600. };
            let cooling = if film > 0. { Cooling::Film(Film { coolant: "H2".into(), fraction: film, inlet_temperature_k: Some(290.), slot: Place::Injector, velocity_ratio: 1., wall: Box::new(fixed) }) } else { fixed };
            let e = Engine { supply: supply(&[s("O2(L)", of / (1. + of)), s("H2", 1. / (1. + of))]), p0: p * 1e4, contour: Contour { z: wall.iter().map(|q| q[0]).collect(), r: wall.iter().map(|q| q[1]).collect() }, wall_t: vec![(-1., 600.), (1., 600.)], regenerative: false, cooling: Some(cooling), flows: vec![("O2(L)".into(), of / (1. + of)), ("H2".into(), 1. / (1. + of))], plug: None };
            let o = run(&e, &Settings { nr, kinetics: false, ..Default::default() });
            assert!(o.converged && o.wall_trouble.is_none(), "{run_no}: {:?}", o.wall_trouble);
            let w = o.walls.unwrap().sites;
            stations.iter().map(|q| { let z = q[1] * 0.01; let k = w.partition_point(|s| s.z < z).clamp(1, w.len() - 1); let f = ((z - w[k - 1].z) / (w[k].z - w[k - 1].z)).clamp(0., 1.); w[k - 1].q + f * (w[k].q - w[k - 1].q) }).collect()
        };
        let bare = solve(0.);
        films.iter().flat_map(|f| { let q = solve(*f); q.iter().zip(&bare).enumerate().map(|(k, (a, b))| (*run_no, *inj, *f, stations[k][0] as usize, *a, *b)).collect::<Vec<_>>() }).collect()
    }).collect();
    println!("run,injector,film_share,station,q_film_W_m2,q_bare_W_m2,ratio");
    for (r, i, f, s, a, b) in out.iter().flatten() { println!("{r},{i},{f},{s},{a:.0},{b:.0},{:.4}", a / b) }
    for i in [1, 2] { for f in if i == 1 { [0.02, 0.0375] } else { [0.0375, 0.075] } {
        let v: Vec<String> = (1..=8).map(|s| { let d: Vec<f64> = out.iter().flatten().filter(|q| q.1 == i && q.2 == f && q.3 == s).map(|q| q.4 / q.5).collect(); format!("{:.3}", d.iter().sum::<f64>() / d.len() as f64) }).collect();
        println!("# mean over runs, injector {i}, film {:.2}%: stations 1 to 8: {}", f * 100., v.join(" "));
    } }
}
