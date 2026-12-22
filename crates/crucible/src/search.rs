//! Looking for the best values of several inputs at once, with nothing known about how they act on the answer.
//!
//! Each round tries a dozen points around the present best guess, then moves and reshapes the cloud toward the better ones (the matrix
//! adaptation evolution strategy of Beyer and Sendhoff, IEEE Trans. Evol. Comput. 21, 2017). It needs only which tries were better, so it is
//! not misled by a failed solve or a kink. The tries follow from the scores alone: asked again with the same scores it gives the same tries,
//! which is how a search cut off halfway goes on.
use crate::particles::Rng;
use std::f64::consts::PI;

/// Tries made side by side in each round.
pub const ROUND: usize = 12;

/// All tries decided so far, the start first, each input running from 0 to 1. `score` gives a finished try's score, higher being better and minus
/// infinity a failure, or None while it is missing: then the search has got no further than that round. True once no more tries will follow.
pub fn tries(start: &[f64], most: usize, score: &dyn Fn(usize) -> Option<f64>) -> (Vec<Vec<f64>>, bool) {
    let n = start.len();
    let nf = n as f64;
    let inside = |x: &[f64]| x.iter().map(|v| v.clamp(0., 1.)).collect::<Vec<_>>();
    let w: Vec<f64> = (0..ROUND / 2).map(|k| (ROUND as f64 / 2. + 0.5).ln() - (k as f64 + 1.).ln()).collect();
    let total: f64 = w.iter().sum();
    let w: Vec<f64> = w.iter().map(|x| x / total).collect();
    let eff = 1. / w.iter().map(|x| x * x).sum::<f64>();
    let cs = (eff + 2.) / (nf + eff + 5.);
    let c1 = 2. / ((nf + 1.3).powi(2) + eff);
    let cw = (1. - c1).min(2. * (eff - 2. + 1. / eff) / ((nf + 2.).powi(2) + eff));
    let damp = 1. + cs + 2. * (((eff - 1.) / (nf + 1.)).sqrt() - 1.).max(0.);
    let usual = nf.sqrt() * (1. - 1. / (4. * nf) + 1. / (21. * nf * nf));
    let (mut mean, mut size, mut path) = (inside(start), 0.2, vec![0.; n]);
    let mut m: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1. } else { 0. }).collect()).collect();
    let mut all = vec![mean.clone()];
    while all.len() + ROUND < most {
        let from = all.len();
        let cloud: Vec<(Vec<f64>, Vec<f64>)> = (0..ROUND).map(|k| {
            let mut r = Rng::new(20_261_222, (from + k) as u64);
            let z: Vec<f64> = (0..n).map(|_| (-2. * r.unit().ln()).sqrt() * (2. * PI * r.unit()).cos()).collect();
            let d = m.iter().map(|row| row.iter().zip(&z).map(|(a, b)| a * b).sum()).collect();
            (z, d)
        }).collect();
        let meant: Vec<Vec<f64>> = cloud.iter().map(|(_, d)| mean.iter().zip(d).map(|(a, b)| a + size * b).collect()).collect();
        all.extend(meant.iter().map(|x| inside(x)));
        let Some(s) = (0..ROUND).map(|k| score(from + k)).collect::<Option<Vec<f64>>>() else { return (all, false) };
        // Points beyond the edge were tried at the edge; the farther they were meant to go, the later they come in line.
        let good: Vec<f64> = s.iter().copied().filter(|v| v.is_finite()).collect();
        let spread = good.iter().copied().fold(f64::MIN, f64::max) - good.iter().copied().fold(f64::MAX, f64::min);
        let value = |k: usize| s[k] - spread.max(0.) * meant[k].iter().zip(&all[from + k]).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / (size * size);
        let mut order: Vec<usize> = (0..ROUND).collect();
        order.sort_by(|a, b| value(*b).total_cmp(&value(*a)));
        let best: Vec<(f64, &(Vec<f64>, Vec<f64>))> = w.iter().zip(&order).map(|(w, k)| (*w, &cloud[*k])).collect();
        let z: Vec<f64> = (0..n).map(|i| best.iter().map(|(w, c)| w * c.0[i]).sum()).collect();
        for i in 0..n { mean[i] += size * best.iter().map(|(w, c)| w * c.1[i]).sum::<f64>(); }
        mean = inside(&mean);
        for i in 0..n { path[i] = (1. - cs) * path[i] + (eff * cs * (2. - cs)).sqrt() * z[i]; }
        let turn: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| {
            let one = if i == j { 1. } else { 0. };
            one + 0.5 * c1 * (path[i] * path[j] - one) + 0.5 * cw * (best.iter().map(|(w, c)| w * c.0[i] * c.0[j]).sum::<f64>() - one)
        }).collect()).collect();
        m = m.iter().map(|row| (0..n).map(|j| (0..n).map(|k| row[k] * turn[k][j]).sum()).collect()).collect();
        size *= (cs / damp * (path.iter().map(|x| x * x).sum::<f64>().sqrt() / usual - 1.)).exp();
        // Done when the whole cloud has shrunk to a fiftieth of a percent of every input's range.
        let widest = m.iter().map(|r| r.iter().map(|x| x * x).sum::<f64>().sqrt()).fold(0., f64::max) * size;
        if widest < 2e-4 { break }
    }
    // The middle of the last cloud is usually better than any point in it.
    all.push(mean);
    (all, true)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn best(start: &[f64], most: usize, f: &dyn Fn(&[f64]) -> f64) -> (Vec<f64>, f64, usize) {
        let mut seen: Vec<f64> = vec![];
        loop {
            let (all, done) = tries(start, most, &|k| seen.get(k).copied());
            // The same scores give the same tries.
            assert_eq!(all, tries(start, most, &|k| seen.get(k).copied()).0);
            for x in &all[seen.len()..] { seen.push(f(x)) }
            if done { let k = (0..seen.len()).max_by(|a, b| seen[*a].total_cmp(&seen[*b])).unwrap(); return (all[k].clone(), seen[k], seen.len()) }
        }
    }
    #[test]
    fn finds_what_is_known() {
        // A long, tilted, narrow hill; one with its top outside the range; and one full of failures.
        let tilted = |x: &[f64]| { let (a, b) = (x[0] - 0.7 + (x[1] - 0.3), x[0] - 0.7 - (x[1] - 0.3)); -a * a - 400. * b * b - (x[2] - 0.5).powi(2) - 10. * (x[3] - 0.9).powi(2) - (x[4] - 0.2).powi(2) };
        let (x, v, n) = best(&[0.5; 5], 1200, &tilted);
        println!("{x:.4?} {v:.1e} in {n} tries");
        assert!(v > -1e-5 && (x[0] - 0.7).abs() < 0.01 && (x[3] - 0.9).abs() < 0.01);
        let (x, _, n) = best(&[0.4, 0.4], 300, &|x| -(x[0] - 1.3).powi(2) - (x[1] - 0.6).powi(2));
        println!("{x:.4?} in {n} tries");
        assert!(x[0] > 0.999 && (x[1] - 0.6).abs() < 0.01);
        let (x, _, n) = best(&[0.2, 0.2], 300, &|x| if (x[0] * 7.).fract() > 0.7 { f64::NEG_INFINITY } else { -(x[0] - 0.62).powi(2) - (x[1] - 0.6).powi(2) });
        println!("{x:.4?} in {n} tries");
        assert!((x[0] - 0.62).abs() < 0.01 && (x[1] - 0.6).abs() < 0.01);
    }
}
