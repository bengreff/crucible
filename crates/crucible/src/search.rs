//! Looking for the best values of several inputs at once, with nothing known about how they act on the answer.
//!
//! Each round tries a dozen points around the present best guess, then moves and reshapes the cloud toward the better ones (the matrix
//! adaptation evolution strategy of Beyer and Sendhoff, IEEE Trans. Evol. Comput. 21, 2017). That needs only which tries were better, so it is
//! not misled by a failed solve or a kink. On a smooth hill it would be slow, so two tries of each round are spent on the top of a curved surface
//! fitted through the tries near the best guess; if the surface is wrong, those two lose and no harm is done. The tries follow from the scores alone: asked again with the same scores it gives the same tries,
//! which is how a search cut off halfway goes on.
use crate::particles::Rng;
use std::{f64::consts::PI, hash::{DefaultHasher, Hash, Hasher}, sync::{Arc, Mutex}};

pub struct Tries {
    pub points: Vec<Vec<f64>>,
    /// No more tries will follow.
    pub over: bool,
    /// It ended because nothing got better any more, and not because the tries ran out.
    pub settled: bool,
}
/// Tries made side by side in each round.
pub const ROUND: usize = 12;

/// All tries decided so far, the start first, each input running from 0 to 1. `seeds` are tried next, and the climb begins from the best of all
/// these: a hill can have more than one top, and it only finds the one it stands on. `score` gives a finished try's score, higher being better and minus
/// infinity a failure, or None while it is missing: then the search has got no further than that round. What follows from finished rounds is
/// remembered, so asking again costs next to nothing.
pub fn tries(start: &[f64], seeds: &[Vec<f64>], most: usize, score: &dyn Fn(usize) -> Option<f64>) -> Arc<Tries> {
    // Only whole rounds count, in order: whatever else is finished early waits, so that a search cut off anywhere goes on along the same path.
    let mut scores: Vec<f64> = (0..most).map_while(score).collect();
    let first = 1 + seeds.len();
    scores.truncate(if scores.len() < first { 0 } else { first + (scores.len() - first) / ROUND * ROUND });
    let mut h = DefaultHasher::new();
    (start.len(), most, seeds.len()).hash(&mut h);
    for v in start.iter().chain(seeds.iter().flatten()).chain(&scores) { v.to_bits().hash(&mut h) }
    let key = h.finish();
    static KNOWN: Mutex<Vec<(u64, Arc<Tries>)>> = Mutex::new(vec![]);
    if let Some(t) = KNOWN.lock().unwrap().iter().find(|t| t.0 == key) { return t.1.clone() }
    let t = Arc::new(follow(start, seeds, most, &|k| scores.get(k).copied()));
    let mut known = KNOWN.lock().unwrap();
    if known.len() >= 64 { known.remove(0); }
    known.push((key, t.clone()));
    t
}
fn follow(start: &[f64], seeds: &[Vec<f64>], most: usize, score: &dyn Fn(usize) -> Option<f64>) -> Tries {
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
    let (mut tops, mut settled): (Vec<f64>, bool) = (vec![], false);
    if !seeds.is_empty() {
        all.extend(seeds.iter().map(|x| inside(x)));
        let Some(s) = (0..all.len()).map(score).collect::<Option<Vec<f64>>>() else { return Tries { points: all, over: false, settled: false } };
        mean = all[(0..all.len()).max_by(|a, b| s[*a].total_cmp(&s[*b]).then(b.cmp(a))).unwrap()].clone();
        size = 0.12;
    }
    while all.len() + ROUND < most {
        let from = all.len();
        let known: Vec<(&[f64], f64)> = all.iter().enumerate().filter_map(|(k, x)| Some((&x[..], score(k)?))).filter(|q| q.1.is_finite()).collect();
        let guess = [1.5, 0.5].map(|reach| top(&known, &mean, size, &m, reach * nf.sqrt()));
        let cloud: Vec<(Vec<f64>, Vec<f64>)> = (0..ROUND).map(|k| {
            let mut r = Rng::new(20_261_222, (from + k) as u64);
            let z: Vec<f64> = guess.get(k).cloned().flatten().unwrap_or_else(|| (0..n).map(|_| (-2. * r.unit().ln()).sqrt() * (2. * PI * r.unit()).cos()).collect());
            let d = m.iter().map(|row| row.iter().zip(&z).map(|(a, b)| a * b).sum()).collect();
            (z, d)
        }).collect();
        let meant: Vec<Vec<f64>> = cloud.iter().map(|(_, d)| mean.iter().zip(d).map(|(a, b)| a + size * b).collect()).collect();
        all.extend(meant.iter().map(|x| inside(x)));
        let Some(s) = (0..ROUND).map(|k| score(from + k)).collect::<Option<Vec<f64>>>().filter(|_| score(0).is_some()) else { return Tries { points: all, over: false, settled: false } };
        // Mostly failures teach nothing but that the cloud is too wide: draw it in around the best point there is.
        if s.iter().filter(|v| v.is_finite()).count() < ROUND / 3 {
            if let Some(b) = (0..all.len()).filter_map(|k| Some((k, score(k)?))).filter(|b| b.1.is_finite()).max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0))) { mean = all[b.0].clone(); }
            (size, path) = (0.5 * size, vec![0.; n]);
            if size < 2e-4 { break }
            continue
        }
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
        // Or when five rounds together have gained less than a thousandth of a percent.
        tops.push(good.iter().copied().fold(tops.last().copied().unwrap_or(f64::NEG_INFINITY), f64::max));
        let gained = |rounds: usize| { let k = tops.len(); if k > rounds { tops[k - 1] - tops[k - 1 - rounds] } else { f64::INFINITY } };
        settled = widest < 2e-4 || gained(3) < 3e-4 * tops[tops.len() - 1].abs();
        if widest < 2e-4 || (gained(5) < 1e-5 * tops[tops.len() - 1].abs() && widest < 0.05) { break }
    }
    // The middle of the last cloud is usually better than any point in it.
    all.push(mean);
    Tries { points: all, over: true, settled }
}

/// The highest point, within `reach` of the cloud's middle, of the curved surface that best fits the tries near it, in the cloud's own measure (a
/// point is `mean + size * m * z`). None with too few tries to fit one.
fn top(known: &[(&[f64], f64)], mean: &[f64], size: f64, m: &[Vec<f64>], reach: f64) -> Option<Vec<f64>> {
    let n = mean.len();
    let terms = 1 + n + n * (n + 1) / 2;
    if known.len() * 10 < terms * 13 { return None }
    let back = inverse(m)?;
    let mut near: Vec<(Vec<f64>, f64, f64)> = known.iter().map(|(x, s)| {
        let z: Vec<f64> = back.iter().map(|row| row.iter().zip(x.iter().zip(mean)).map(|(a, (x, o))| a * (x - o) / size).sum()).collect();
        let far = z.iter().map(|v| v * v).sum::<f64>();
        (z, *s, far)
    }).collect();
    near.sort_by(|a, b| a.2.total_cmp(&b.2));
    near.truncate(terms * 5 / 2);
    // The poorest third says little about the top, and much about cliffs.
    near.sort_by(|a, b| b.1.total_cmp(&a.1));
    near.truncate((near.len() * 2 / 3).max(terms * 13 / 10));
    let (hi, lo) = (near[0].1, near[near.len() - 1].1);
    if !(hi > lo) { return None }
    let form = |z: &[f64]| { let mut f = vec![1.]; f.extend(z); for i in 0..n { for j in i..n { f.push(z[i] * z[j]); } } f };
    let (mut a, mut b) = (vec![vec![0.; terms]; terms], vec![0.; terms]);
    for (z, s, far) in &near {
        let (f, w) = (form(z), (1. + far / n as f64).powi(-2));
        for i in 0..terms { b[i] += w * f[i] * (s - lo) / (hi - lo); for j in 0..terms { a[i][j] += w * f[i] * f[j]; } }
    }
    let size_of = (0..terms).map(|i| a[i][i]).sum::<f64>() / terms as f64;
    for (i, row) in a.iter_mut().enumerate() { row[i] += 1e-7 * size_of; }
    let c: Vec<f64> = inverse(&a)?.iter().map(|row| row.iter().zip(&b).map(|(x, y)| x * y).sum()).collect();
    // Climb the surface, never leaving the reach nor the ranges of the inputs.
    let slope = |z: &[f64]| { let mut g = c[1..=n].to_vec(); let mut q = 1 + n; for i in 0..n { for j in i..n { g[i] += c[q] * z[j]; g[j] += c[q] * z[i]; q += 1; } } g };
    let height = |z: &[f64]| form(z).iter().zip(&c).map(|(a, b)| a * b).sum::<f64>();
    let keep = |z: Vec<f64>| -> Vec<f64> {
        let x: Vec<f64> = m.iter().zip(mean).map(|(row, o)| (o + size * row.iter().zip(&z).map(|(a, b)| a * b).sum::<f64>()).clamp(0., 1.)).collect();
        let z: Vec<f64> = back.iter().map(|row| row.iter().zip(x.iter().zip(mean)).map(|(a, (x, o))| a * (x - o) / size).sum()).collect();
        let far = z.iter().map(|v| v * v).sum::<f64>().sqrt();
        if far > reach { z.iter().map(|v| v * reach / far).collect() } else { z }
    };
    let step = 0.5 / c[1 + n..].iter().map(|v| v.abs()).sum::<f64>().max(1e-9);
    [vec![0.; n], keep(near[0].0.clone())].into_iter().map(|mut z| { for _ in 0..400 { let g = slope(&z); z = keep(z.iter().zip(&g).map(|(z, g)| z + step * g).collect()); } z }).max_by(|a, b| height(a).total_cmp(&height(b)))
}
/// Gauss and Jordan, with pivots.
fn inverse(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut w: Vec<Vec<f64>> = a.iter().enumerate().map(|(i, r)| r.iter().copied().chain((0..n).map(|j| if i == j { 1. } else { 0. })).collect()).collect();
    for k in 0..n {
        let p = (k..n).max_by(|a, b| w[*a][k].abs().total_cmp(&w[*b][k].abs()))?;
        if !(w[p][k].abs() > 1e-300) { return None }
        w.swap(k, p);
        let d = w[k][k];
        for v in &mut w[k] { *v /= d }
        let row = w[k].clone();
        for (i, r) in w.iter_mut().enumerate() { if i != k { let f = r[k]; if f != 0. { for (x, y) in r.iter_mut().zip(&row) { *x -= f * y } } } }
    }
    Some(w.into_iter().map(|r| r[n..].to_vec()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn best(start: &[f64], most: usize, f: &dyn Fn(&[f64]) -> f64) -> (Vec<f64>, f64, usize) {
        let mut seen: Vec<f64> = vec![];
        loop {
            let t = tries(start, &[], most, &|k| seen.get(k).copied());
            let (all, done) = (&t.points, t.over);
            // The same scores give the same tries.
            assert_eq!(*all, follow(start, &[], most, &|k| seen.get(k).copied()).points);
            for x in &all[seen.len()..] { seen.push(f(x)) }
            if done { let k = (0..seen.len()).max_by(|a, b| seen[*a].total_cmp(&seen[*b])).unwrap(); return (all[k].clone(), seen[k], seen.len()) }
        }
    }
    /// Whatever order the tries finish in, and wherever the search is cut off, it makes the same tries.
    #[test]
    fn the_order_does_not_matter() {
        let f = |x: &[f64]| -(x[0] - 0.6).powi(2) - 3. * (x[1] - 0.4).powi(2) - x[0] * x[1];
        let go = |backwards: bool| {
            let mut had = std::collections::BTreeMap::new();
            loop {
                let t = tries(&[0.2, 0.8], &[], 90, &|k| had.get(&k).copied());
                if t.over && had.len() == t.points.len() { return t.points.clone() }
                let left: Vec<usize> = (0..t.points.len()).filter(|k| !had.contains_key(k)).collect();
                // One at a time, asking again after each, as if it were cut off there.
                let k = if backwards { left[left.len() - 1] } else { left[0] };
                had.insert(k, f(&t.points[k]));
            }
        };
        assert_eq!(go(false), go(true));
        let clock = std::time::Instant::now();
        for _ in 0..100 { tries(&[0.2, 0.8], &[], 90, &|k| Some(k as f64)); }
        assert!(clock.elapsed().as_secs_f64() < 0.5, "{:?}", clock.elapsed());
    }
    #[test]
    fn finds_what_is_known() {
        // A long, tilted, narrow hill; one with its top outside the range; and one full of failures.
        let tilted = |x: &[f64]| { let (a, b) = (x[0] - 0.7 + (x[1] - 0.3), x[0] - 0.7 - (x[1] - 0.3)); -a * a - 400. * b * b - (x[2] - 0.5).powi(2) - 10. * (x[3] - 0.9).powi(2) - (x[4] - 0.2).powi(2) };
        let (x, v, n) = best(&[0.5; 5], 160, &|x| 10. * (-x.iter().map(|v| (v - 0.3).powi(2)).sum::<f64>()).exp());
        println!("round hill {x:.4?} {:.1e} below its top in {n} tries", 10. - v);
        assert!(v > 10. - 1e-5);
        let (x, v, n) = best(&[0.5; 5], 300, &tilted);
        println!("{x:.4?} {v:.1e} in {n} tries");
        assert!(v > -1e-5 && (x[0] - 0.7).abs() < 0.01 && (x[3] - 0.9).abs() < 0.01);
        let (x, _, n) = best(&[0.4, 0.4], 300, &|x| -(x[0] - 1.3).powi(2) - (x[1] - 0.6).powi(2));
        println!("{x:.4?} in {n} tries");
        assert!(x[0] > 0.999 && (x[1] - 0.6).abs() < 0.01);
        // Two hills: from the foot of the lower one it finds the higher one only if told to look there first.
        let two = |x: &[f64]| (-60. * (x[0] - 0.2).powi(2) - 60. * (x[1] - 0.2).powi(2)).exp() + 2. * (-60. * (x[0] - 0.8).powi(2) - 60. * (x[1] - 0.8).powi(2)).exp();
        let mut seen: Vec<f64> = vec![];
        let seeds = vec![vec![0.9, 0.1], vec![0.75, 0.75]];
        let top = loop { let t = tries(&[0.25, 0.2], &seeds, 150, &|k| seen.get(k).copied()); for x in &t.points[seen.len()..] { seen.push(two(x)) } if t.over { break seen.iter().copied().fold(f64::MIN, f64::max) } };
        assert!(top > 1.9999, "{top}");
        // A hill that is only there close by: everything farther off fails.
        let (x, _, n) = best(&[0.45, 0.45, 0.45, 0.45], 250, &|x| { let far = x.iter().map(|v| (v - 0.5).powi(2)).sum::<f64>(); if far > 0.015 { f64::NEG_INFINITY } else { -far } });
        println!("{x:.4?} in {n} tries, most of them failures at first");
        assert!(x.iter().all(|v| (v - 0.5).abs() < 0.005));
        let (x, _, n) = best(&[0.2, 0.2], 300, &|x| if (x[0] * 7.).fract() > 0.7 { f64::NEG_INFINITY } else { -(x[0] - 0.62).powi(2) - (x[1] - 0.6).powi(2) });
        println!("{x:.4?} in {n} tries");
        assert!((x[0] - 0.62).abs() < 0.01 && (x[1] - 0.6).abs() < 0.01);
    }
}
