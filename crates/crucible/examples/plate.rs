//! The energy-budget layer on a flat plate: where it turns turbulent for different roughness of the outside air, and its friction after that.
use crucible::boundary::*;
struct Water; impl LayerGas for Water { fn props(&self, _: f64, _: f64) -> [f64; 3] { [1., 1.5e-5, 0.7] } }
fn main() {
    for nx in [150, 300, 600] { for tu in [0.003, 0.01, 0.02, 0.03, 0.05] {
        let e: Vec<Edge> = (0..nx).map(|i| { let x = 0.003 * (12f64 / 0.003).powf(i as f64 / (nx - 1) as f64); Edge { x, r: 1., p: 1e5, u: 30., h0: 3e5 } }).collect();
        let r = march(&Water, &e, &vec![Wall::Enthalpy(3e5); nx], Options { model: Turbulence::Budget, incoming: tu, ..Default::default() });
        // Transition where friction is least, as measurements place its start (Hall and Gibbings 1972: 190 + exp(6.88 - 103 Tu) at the start, 320 for the end at high Tu).
        let k = (1..nx - 1).find(|k| r[k + 1].tau * (e[k + 1].x).sqrt() > 1.05 * r[*k].tau * e[*k].x.sqrt() && r[k + 1].tau > r[*k].tau).unwrap_or(0);
        print!("{nx} Tu {:.1}%: starts at Re_theta {:.0} (Hall and Gibbings {:.0}); ", 100. * tu, r[k].re_theta, 190. + (6.88 - 103. * tu as f64).exp());
        for t in [2e3, 5e3, 1e4, 3e4] {
            let s = r.iter().min_by(|a, b| (a.re_theta - t).abs().total_cmp(&(b.re_theta - t).abs())).unwrap();
            let ng = 2. / (s.re_theta.ln() / 0.384 + 4.127).powi(2);
            print!("{:.0}: {:+.1}% l {:.3} H {:.2}; ", s.re_theta, 100. * (s.tau / 450. / ng - 1.), s.survives, s.disp / s.theta);
        }
        println!();
    } }
}
