//! The published beamed-core nozzle (Keane and Zhang 2012: linear field, 12.5 T to 0 over 3.8 m, bore 1.5 m, birth at 75%) with
//! pions of one speed and with the measured spectrum. NOT BLIND: the published value, about 0.855, is known.
//! Usage: cargo run --release --example beamed_core -- data/reference/antiproton/spectrum_cbarrel_pip.csv
use crucible::particles::*;

struct Linear { b0: f64, l: f64, r: f64 }
impl Magnetic for Linear {
    fn at(&self, r: f64, z: f64) -> [f64; 2] { if z < 0. || z > self.l || r > self.r { [0.; 2] } else { [0.5 * r * self.b0 / self.l, self.b0 * (1. - z / self.l)] } }
}
fn main() {
    let text = std::fs::read_to_string(std::env::args().nth(1).expect("spectrum csv")).unwrap();
    let pts: Vec<(f64, f64)> = text.lines().filter_map(|l| { let v: Vec<f64> = l.split(',').filter_map(|x| x.trim().parse().ok()).collect(); (v.len() == 4).then(|| (0.5 * (v[0] + v[1]), v[3].max(0.))) }).collect();
    // Cumulative distribution of the momentum, by trapezoids.
    let mut cum = vec![0.];
    for w in pts.windows(2) { cum.push(cum.last().unwrap() + 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0)); }
    let total = *cum.last().unwrap();
    let draw = |u: f64| { let t = u * total; let k = cum.partition_point(|c| *c < t).clamp(1, cum.len() - 1); pts[k - 1].0 + (t - cum[k - 1]) / (cum[k] - cum[k - 1]).max(1e-30) * (pts[k].0 - pts[k - 1].0) };
    let mono = PION * 0.81 / (1f64 - 0.81 * 0.81).sqrt();
    let boost = |p: [f64; 3], b: f64| { let g = 1. / (1. - b * b).sqrt(); let e = (p.iter().map(|x| x * x).sum::<f64>() + PION * PION).sqrt(); [p[0], p[1], g * (p[2] + b * e)] };
    let end = |r: f64, z: f64| (!(0. ..=3.8).contains(&z) || r > 1.5).then_some(Fate::Escaped);
    let n = 60_000;
    println!("{:64}{:>8}{:>8}{:>8}{:>8}", "share of the pions' summed momentum turned into thrust at", "5 T", "12.5 T", "25 T", "50 T");
    for (spectrum, name) in [(false, "one speed, 0.81c"), (true, "measured spectrum")] {
        for (b, decay, open, what) in [(0., true, true, "as our definition"), (0.0728, true, true, "source moving aft (paper)"), (0.0728, false, true, "moving aft, no decay"), (0.0728, false, false, "moving aft, no decay, backward ones not counted against")] {
            print!("{:64}", format!("{name}: {what}"));
            for b0 in [5., 12.5, 25., 50.] {
                let f = Linear { b0, l: 3.8, r: 1.5 };
                let source = |_: usize, g: &mut Rng| { let p = if spectrum { draw(g.unit()) } else { mono }; Particle { x: [0., 0., 2.85], p: boost(g.direction().map(|v| v * p), b), mass: PION, charge: 1. } };
                let w = Rules { field: &f, end: &end, stride: 0.02, turn: 0.05, path_limit: 3000., decay };
                let all = follow_all(n, 5, &source, &w);
                let born: f64 = all.iter().map(|(a, _)| a.p.iter().map(|x| x * x).sum::<f64>().sqrt()).sum();
                let out: f64 = all.iter().map(|(_, e)| if !open && e.last.x[2] < 0. { 0. } else { e.last.p[2] }).sum();
                print!("{:8.3}", out / born);
            }
            println!();
        }
    }
    let m: f64 = (0..n).map(|k| draw((k as f64 + 0.5) / n as f64)).sum::<f64>() / n as f64;
    println!("mean momentum drawn {m:.0} MeV/c (the data's own mean is 330)");
    assert!((m - 330.).abs() < 5.);
}
