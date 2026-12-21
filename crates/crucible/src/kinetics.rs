//! Finite-rate chemistry along a streamline: how much energy stays locked in broken molecules because the gas leaves too fast.
//!
//! The pressure history along the path comes from the flow solution. Composition, temperature and speed are integrated
//! implicitly (second-order backward differences, full Newton) with GRI-Mech 3.0's recombination reactions.
//! Species outside that set are carried unchanged; they are traces.
use crate::{
    equilibrium::{Mixture, State},
    RU,
};
use serde::Deserialize;
use std::{collections::BTreeMap, sync::OnceLock};

#[derive(Deserialize)]
struct RawReaction {
    reactants: BTreeMap<String, f64>,
    products: BTreeMap<String, f64>,
    k: [f64; 3],
    low: Option<[f64; 3]>,
    third: Option<BTreeMap<String, f64>>,
    default: Option<f64>,
    troe: Option<Vec<f64>>,
}
#[derive(Deserialize)]
struct Raw {
    species: Vec<String>,
    reactions: Vec<RawReaction>,
}
fn raw() -> &'static Raw {
    static R: OnceLock<Raw> = OnceLock::new();
    R.get_or_init(|| serde_json::from_str(include_str!("../../../data/kinetics.json")).expect("data/kinetics.json"))
}

struct Reaction {
    nu_f: Vec<(usize, f64)>,
    nu_r: Vec<(usize, f64)>,
    k: [f64; 3],
    low: Option<[f64; 3]>,
    third: Option<Vec<f64>>,
    troe: Option<Vec<f64>>,
    dn: f64,
}

/// The reaction set restricted to a mixture's elements. Active species are indices into the mixture.
pub struct Chemistry {
    active: Vec<usize>,
    reactions: Vec<Reaction>,
    /// Multiplies every rate: 1 is GRI-Mech, the band varies it.
    pub rate_scale: f64,
}

fn arrhenius(k: &[f64; 3], t: f64) -> f64 {
    k[0] * (k[1] * t.ln() - k[2] / t).exp()
}

impl Chemistry {
    pub fn new(gas: &Mixture) -> Self {
        let r = raw();
        let active: Vec<usize> = (0..gas.species.len()).filter(|j| r.species.contains(&gas.species[*j].name)).collect();
        let find = |n: &String| active.iter().position(|j| gas.species[*j].name == *n);
        let map = |m: &BTreeMap<String, f64>| m.iter().map(|(n, v)| find(n).map(|i| (i, *v))).collect::<Option<Vec<_>>>();
        let reactions = r
            .reactions
            .iter()
            .filter_map(|q| {
                let (nu_f, nu_r) = (map(&q.reactants)?, map(&q.products)?);
                let third = q.third.as_ref().map(|t| {
                    active.iter().map(|j| t.get(&gas.species[*j].name).copied().unwrap_or(q.default.unwrap_or(1.))).collect::<Vec<_>>()
                });
                let dn = nu_r.iter().map(|x| x.1).sum::<f64>() - nu_f.iter().map(|x| x.1).sum::<f64>();
                Some(Reaction { nu_f, nu_r, k: q.k, low: q.low, third, troe: q.troe.clone(), dn })
            })
            .collect();
        Self { active, reactions, rate_scale: 1. }
    }

    /// Molar production per mass [mol/(kg s)] and its derivatives with respect to the active mole numbers.
    fn rates(&self, gas: &Mixture, t: f64, rho: f64, n: &[f64], extra: f64, out: &mut [f64], mut jac: Option<&mut Vec<f64>>) {
        let m = self.active.len();
        out.fill(0.);
        if let Some(j) = jac.as_deref_mut() {
            j.fill(0.);
        }
        let g: Vec<f64> = self.active.iter().map(|j| { let q = gas.species[*j].props(t); q[1] - q[2] }).collect();
        let lc = (1e5 / (RU * t)).ln();
        let c: Vec<f64> = n.iter().map(|x| rho * x.max(0.)).collect();
        let prod = |nu: &[(usize, f64)], skip: Option<usize>| {
            nu.iter().enumerate().map(|(q, (i, v))| match skip {
                Some(s) if s == q => if *v == 1. { 1. } else { v * c[*i].powf(v - 1.) },
                _ => if *v == 1. { c[*i] } else { c[*i].powf(*v) },
            }).product::<f64>()
        };
        for r in &self.reactions {
            let dg: f64 = r.nu_r.iter().map(|(i, v)| v * g[*i]).sum::<f64>() - r.nu_f.iter().map(|(i, v)| v * g[*i]).sum::<f64>();
            let kc = (-dg + r.dn * lc).exp();
            let tb = r.third.as_ref().map(|e| e.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>() + rho * extra);
            if tb == Some(0.) {
                continue; // needs a collision partner this gas does not contain
            }
            let kf = self.rate_scale
                * match (&r.low, tb) {
                    (Some(low), Some(mm)) => {
                        let (k0, ki) = (arrhenius(low, t), arrhenius(&r.k, t));
                        let pr = (k0 * mm / ki).max(1e-300);
                        let f = r.troe.as_ref().map_or(1., |a| {
                            let fc = (1. - a[0]) * (-t / a[1]).exp() + a[0] * (-t / a[2]).exp() + a.get(3).map_or(0., |x| (-x / t).exp());
                            let l = fc.max(1e-300).log10();
                            let x = pr.log10() - 0.4 - 0.67 * l;
                            10f64.powf(l / (1. + (x / (0.75 - 1.27 * l - 0.14 * x)).powi(2)))
                        });
                        ki * pr / (1. + pr) * f
                    }
                    (None, Some(mm)) => arrhenius(&r.k, t) * mm,
                    _ => arrhenius(&r.k, t),
                };
            let kr = kf / kc;
            let q = (kf * prod(&r.nu_f, None) - kr * prod(&r.nu_r, None)) / rho;
            for (i, v) in &r.nu_f { out[*i] -= v * q; }
            for (i, v) in &r.nu_r { out[*i] += v * q; }
            if let Some(j) = jac.as_deref_mut() {
                let mut put = |k: usize, d: f64| {
                    for (i, v) in &r.nu_f { j[i * m + k] -= v * d; }
                    for (i, v) in &r.nu_r { j[i * m + k] += v * d; }
                };
                for (s, (k, _)) in r.nu_f.iter().enumerate() { put(*k, kf * prod(&r.nu_f, Some(s))); }
                for (s, (k, _)) in r.nu_r.iter().enumerate() { put(*k, -kr * prod(&r.nu_r, Some(s))); }
                if let (None, Some(e), Some(mm)) = (&r.low, &r.third, tb) {
                    for (k, x) in e.iter().enumerate() { put(k, q * rho * x / mm); }
                }
            }
        }
    }

    /// Follow a fluid particle through `path`, a list of (time step to reach this point is dx/u) distance [m] and pressure [Pa].
    /// `start` is the equilibrium state at path[0], moving at `u0`. Returns the state at every point as (T, u, mole numbers).
    pub fn follow(&self, gas: &Mixture, start: &State, u0: f64, path: &[(f64, f64)]) -> Vec<(f64, f64, Vec<f64>)> {
        let m = self.active.len();
        let h0 = start.h + 0.5 * u0 * u0;
        let mut all = start.n.clone();
        let inert: Vec<usize> = (0..all.len()).filter(|j| !self.active.contains(j)).collect();
        let extra: f64 = inert.iter().map(|j| all[*j]).sum();
        let mut n: Vec<f64> = self.active.iter().map(|j| all[*j]).collect();
        let (mut t, mut u) = (start.t, u0);
        let mut out = vec![(t, u, all.clone())];
        let mut prev: Option<(Vec<f64>, f64)> = None;
        let dim = m + 1;
        let (mut w, mut w2, mut jac) = (vec![0.; m], vec![0.; m], vec![0.; m * m]);
        for k in 1..path.len() {
            let (x, p) = path[k];
            let dl = (p / path[k - 1].1).ln();
            let nrt0 = (n.iter().sum::<f64>() + extra) * RU * t;
            let n_old = n.clone();
            let (t_old, u_old) = (t, u);
            let mut dt = (x - path[k - 1].0) / u;
            for _ in 0..30 {
                let nt = n.iter().sum::<f64>() + extra;
                let rho = p / (nt * RU * t);
                let e2 = (0.5 * u_old * u_old - 0.5 * (nrt0 + nt * RU * t) * dl).max(1.);
                u = (2. * e2).sqrt();
                dt = 2. * (x - path[k - 1].0) / (u + u_old);
                self.rates(gas, t, rho, &n, extra, &mut w, Some(&mut jac));
                let dtemp = 1e-4 * t;
                self.rates(gas, t + dtemp, p / (nt * RU * (t + dtemp)), &n, extra, &mut w2, None);
                // Variable-step second-order backward difference: c0 n - c1 n_old + c2 n_older = dt w.
                let (c0, c1, c2) = match &prev { Some((_, dp)) => { let r = dt / dp; ((1. + 2. * r) / (1. + r), 1. + r, r * r / (1. + r)) } None => (1., 1., 0.) };
                let mut a = vec![0.; dim * dim];
                let mut b = vec![0.; dim];
                let (mut h, mut cp) = (0., 0.);
                for j in &inert { let q = gas.species[*j].props(t); h += all[*j] * RU * t * q[1]; cp += all[*j] * RU * q[0]; }
                for i in 0..m {
                    let older = prev.as_ref().map_or(0., |q| q.0[i]);
                    b[i] = -(c0 * n[i] - c1 * n_old[i] + c2 * older - dt * w[i]);
                    for j in 0..m { a[i * dim + j] = -dt * jac[i * m + j]; }
                    a[i * dim + i] += c0;
                    a[i * dim + m] = -dt * (w2[i] - w[i]) / dtemp;
                    let q = gas.species[self.active[i]].props(t);
                    h += n[i] * RU * t * q[1];
                    cp += n[i] * RU * q[0];
                    a[m * dim + i] = RU * t * (q[1] - 0.5 * dl); // d(h + u^2/2)/dn
                }
                a[m * dim + m] = cp - 0.5 * nt * RU * dl;
                b[m] = h0 - h - e2;
                solve_dense(&mut a, &mut b, dim);
                let mut big: f64 = (b[m] / t).abs();
                t += b[m].clamp(-0.1 * t, 0.1 * t);
                for i in 0..m { n[i] += b[i]; big = big.max(b[i].abs() / nt); }
                if big < 1e-11 { break; }
            }
            for v in n.iter_mut() { *v = v.max(0.); }
            debug_assert!((t / t_old).ln().abs() < 1.);
            prev = Some((n_old, dt));
            for (q, j) in self.active.iter().enumerate() { all[*j] = n[q]; }
            out.push((t, u, all.clone()));
        }
        out
    }
}

/// Gaussian elimination with partial pivoting; the answer replaces `b`.
fn solve_dense(a: &mut [f64], b: &mut [f64], n: usize) {
    for i in 0..n {
        let p = (i..n).max_by(|x, y| a[x * n + i].abs().total_cmp(&a[y * n + i].abs())).unwrap();
        if p != i {
            for j in 0..n { a.swap(i * n + j, p * n + j); }
            b.swap(i, p);
        }
        let d = a[i * n + i];
        for r in i + 1..n {
            let f = a[r * n + i] / d;
            if f != 0. {
                for j in i..n { a[r * n + j] -= f * a[i * n + j]; }
                b[r] -= f * b[i];
            }
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n { b[i] -= a[i * n + j] * b[j]; }
        b[i] /= a[i * n + i];
    }
}

/// Exhaust "impulse speed" u + p/(rho u) of a kinetic state, for comparison with the equilibrium one at the same pressure.
pub fn impulse(p: f64, s: &(f64, f64, Vec<f64>)) -> f64 {
    let rho = p / (s.2.iter().sum::<f64>() * RU * s.0);
    s.1 + p / (rho * s.1)
}
