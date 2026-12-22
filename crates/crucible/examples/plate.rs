use crucible::boundary::*;
struct Water; impl LayerGas for Water { fn props(&self, _: f64, _: f64) -> [f64; 3] { [1., 1.5e-5, 0.7] } }
fn main() {
    let nx: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    let e: Vec<Edge> = (0..nx).map(|i| { let x = 0.003 * (12f64 / 0.003).powf(i as f64 / (nx - 1) as f64); Edge { x, r: 1., p: 1e5, u: 30., h0: 3e5 } }).collect();
    let r = march(&Water, &e, &vec![Wall::Enthalpy(3e5); nx], Options { model: Turbulence::Carried, ..Default::default() });
    for t in [1e3, 2e3, 5e3, 1e4, 2e4, 3e4] {
        let s = r.iter().min_by(|a, b| (a.re_theta - t).abs().total_cmp(&(b.re_theta - t).abs())).unwrap();
        let ng = 2. / (s.re_theta.ln() / 0.384 + 4.127).powi(2);
        print!("{:.0}: {:+.1}% H {:.2} d/th {:.1}; ", s.re_theta, 100. * (s.tau / 450. / ng - 1.), s.disp / s.theta, s.delta / s.theta);
    }
    println!();
}
