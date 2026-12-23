//! Absolute heat transfer in the hydrogen and liquid oxygen chamber of NASA TN D-6638: the report's coefficient C in
//! St* Pr*^0.7 = C Re_d*^-0.2 at stations 8 to 19, where it saw nothing left of its cooling films, from our wall layer.
use crucible::{boundary::*, contour::*, engine::*, equilibrium::Mixture, thermo::*, transport::viscosity_prandtl};
use rayon::prelude::*;
fn main() {
    let table = |f: &str| -> Vec<Vec<f64>> { std::fs::read_to_string(format!("docs/validation/film/{f}")).unwrap().lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(|x| x.parse().unwrap_or(f64::NAN)).collect()).collect() };
    let w = table("contour_d6638.csv");
    let contour = Contour { z: w.iter().map(|r| r[0]).collect(), r: w.iter().map(|r| r[1]).collect() };
    let st: Vec<(f64, f64)> = table("stations_d6638.csv").iter().filter(|s| s[0] >= 8.).map(|s| (s[0], s[1] * 0.01)).collect();
    let meas = [[0.0195, 0.0211, 0.0232, 0.0195, 0.0183, 0.0174, 0.0180, 0.0179], [0.0230, 0.0335, f64::NAN, 0.0195, 0.0222, 0.0152, 0.0151, 0.0204], [0.0212, 0.0309, 0.0235, 0.0187, 0.0208, 0.0180, 0.0205, 0.0205]];
    let runs = [(1, 211.0, 5.33), (1, 211.0, 4.01), (1, 210.3, 3.11), (1, 286.1, 5.44), (1, 105.5, 5.50), (2, 433.0, 3.75), (2, 433.7, 3.43), (2, 426.1, 5.23), (2, 584.0, 5.28), (3, 364., 5.), (3, 488.8, 5.8), (3, 486.8, 4.86), (3, 428.2, 3.08), (3, 570.9, 4.88)];
    for (name, model) in [("in use", Options::default()), ("energy budget 10%", Options { model: Turbulence::Budget, incoming: 0.1, ..Default::default() })] {
        let out: Vec<(usize, f64, Vec<f64>)> = runs.par_iter().map(|(inj, p, of): &(usize, f64, f64)| {
            let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
            let e = Engine { supply: supply(&[s("O2(L)", of / (1. + of)), s("H2", 1. / (1. + of))]), p0: p * 1e4, contour: contour.clone(), wall_t: vec![(-1., 600.), (1., 600.)], regenerative: false, cooling: None, flows: vec![], plug: None };
            let o = run(&e, &Settings { nr: 20, kinetics: false, layer: model, ..Default::default() });
            assert!(o.converged);
            let gas = Mixture::new(&e.supply);
            let at = |f: &dyn Fn(usize) -> f64, z: f64| { let k = o.wall_p.partition_point(|q| q.0 <= z).clamp(1, o.wall_p.len() - 1); let g = (z - o.wall_p[k - 1].0) / (o.wall_p[k].0 - o.wall_p[k - 1].0); f(k - 1) + g * (f(k) - f(k - 1)) };
            let mut re_th = 0.;
            let v = st.iter().map(|(n, z)| {
                let (q, p) = (at(&|k| o.layer[k].q, *z), at(&|k| o.wall_p[k].1, *z));
                let u = at(&|k| o.edge_speed[k], *z);
                let hs = o.chamber.h - 0.5 * u * u;
                let edge = gas.at_p(p, hs, true, &o.chamber);
                let pr = viscosity_prandtl(&gas, &edge).1;
                let taw = edge.t + pr.cbrt() * (o.chamber.t - edge.t);
                let hw = gas.at_pt(p, 600., &edge).h;
                let star = gas.at_p(p, hs + 0.5 * (hw - hs) + 0.22 * pr.cbrt() * (o.chamber.h - hs), true, &edge);
                let (mu, pr) = viscosity_prandtl(&gas, &star);
                let d = 2. * contour.r[(0..contour.z.len()).min_by(|a, b| (contour.z[*a] - z).abs().total_cmp(&(contour.z[*b] - z).abs())).unwrap()];
                let re = star.rho * u * d / mu;
                if *n == 12. { re_th = re }
                q / (taw - 600.) / (star.rho * u * star.cp) * pr.powf(0.7) * re.powf(0.2)
            }).collect();
            (*inj, re_th, v)
        }).collect();
        println!("\n{name}: C at stations {:?}", st.iter().map(|s| s.0 as i32).collect::<Vec<_>>());
        for inj in 1..=3 {
            let mine: Vec<&(usize, f64, Vec<f64>)> = out.iter().filter(|o| o.0 == inj).collect();
            let mean: Vec<f64> = (0..st.len()).map(|k| mine.iter().map(|o| o.2[k]).sum::<f64>() / mine.len() as f64).collect();
            println!("  injector {inj} (Re* at the throat {:.1e} to {:.1e})  ours {}", mine.iter().map(|o| o.1).fold(f64::MAX, f64::min), mine.iter().map(|o| o.1).fold(0., f64::max), mean.iter().map(|x| format!("{x:.4} ")).collect::<String>());
            println!("  {:52}measured {}", "", meas[inj - 1].iter().map(|x| format!("{x:.4} ")).collect::<String>());
            let r: Vec<f64> = mean.iter().zip(&meas[inj - 1]).map(|(a, b)| a / b).collect();
            let good: Vec<f64> = r.iter().copied().filter(|x| x.is_finite()).collect();
            println!("  {:52}ratio    {}  mean {:.2}", "", r.iter().map(|x| format!("{x:.2}   ")).collect::<String>(), good.iter().sum::<f64>() / good.len() as f64);
        }
    }
}
