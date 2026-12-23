//! Thrust and flow of the two area ratio 1025 hydrogen engines with the wall layer as in use, never calmed and laminar. The thrust
//! coefficient has nothing of the burning in it, so it tells how much friction there was.
use crucible::{boundary::*, engine::*, spec::*};
use rayon::prelude::*;
fn main() {
    for dir in ["hydrogen_gas", "hydrogen_lox"] {
        let base: Spec = serde_json::from_str(&std::fs::read_to_string(format!("docs/validation/{dir}/engine.json")).unwrap()).unwrap();
        let rows: Vec<Vec<f64>> = std::fs::read_to_string(format!("docs/validation/{dir}/firings.csv")).unwrap().lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(|x| x.parse().unwrap()).collect()).collect();
        let d = Options::default();
        let miss: Vec<[[f64; 2]; 4]> = rows.par_iter().map(|r| {
            let mut s = base.clone();
            (s.shape.expansion, s.pressure_mpa, s.shape.contraction, s.shape.throat_radius_mm) = (r[1], r[2], s.shape.contraction * (s.shape.throat_radius_mm / r[3]).powi(2), r[3]);
            if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = r[4] }
            [d, Options { calming: calming(0.67), ..d }, Options { calming: calming(0.), ..d }, Options { turbulent: false, ..d }].map(|layer| {
                let at = |nr| { let o = run(&s.engine(), &Settings { nr, layer, ..Default::default() }); [o.thrust_vac / (r[2] * 1e6 * o.throat_area), o.cstar] };
                let (a, b) = (at(32), at(16));
                [2. * a[0] - b[0], 2. * a[1] - b[1]]
            })
        }).collect();
        println!("\n{dir}: thrust coefficient against the measured one, percent\n  reading  eps  O/F    in use  x 0.67  never calmed  laminar   c* efficiency needed to give the measured flow (in use)");
        let mut sum = [[0.; 2]; 4];
        for (r, m) in rows.iter().zip(&miss) {
            let v = m.map(|m| 100. * (m[0] / r[7] - 1.));
            for k in 0..4 { sum[k][0] += v[k]; sum[k][1] += v[k] * v[k] }
            println!("  {:.0} {:6.0} {:5.2}  {}   {:.3}", r[0], r[1], r[4], v.map(|x| format!("{x:+8.2}")).concat(), r[9] / m[0][1]);
        }
        let n = rows.len() as f64;
        println!("  mean {}\n  RMS  {}", sum.map(|s| format!("{:+8.2}", s[0] / n)).concat(), sum.map(|s| format!("{:8.2}", (s[1] / n).sqrt())).concat());
    }
}
