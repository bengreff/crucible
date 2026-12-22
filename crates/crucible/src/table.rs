//! The working gas as a fast lookup table in density and internal energy, and as a tabulated isentrope.
//!
//! The density axis is the floating-point number's own exponent and leading mantissa bits: a cheap, exactly invertible
//! stand-in for log2(rho). Within one table cell the interpolation is linear in rho and in e.
use crate::equilibrium::{Mixture, State};
use rayon::prelude::*;

pub const NODES_PER_OCTAVE: usize = 32;
pub const N_E: usize = 640;

#[derive(Clone)]
pub struct Table {
    octave0: i64,
    nl: usize,
    pub e0: f64,
    pub de: f64,
    /// p/rho, sound speed, temperature, entropy at each node.
    data: Vec<[f64; 4]>,
}

#[inline(always)]
fn pseudo_log2(rho: f64) -> f64 {
    rho.to_bits() as f64 * (1. / (1u64 << 52) as f64) - 1023.
}
fn inverse(x: f64) -> f64 {
    x.floor().exp2() * (1. + (x - x.floor())) // not fract(), which is negative below zero
}

impl Table {
    /// Cover densities `rho_lo..rho_hi` and energies `e_lo..e_hi`.
    pub fn build(gas: &Mixture, rho_lo: f64, rho_hi: f64, e_lo: f64, e_hi: f64) -> Self {
        let octave0 = rho_lo.log2().floor() as i64;
        let nl = ((rho_hi.log2().ceil() as i64 - octave0) as usize) * NODES_PER_OCTAVE + 1;
        let de = (e_hi - e_lo) / (N_E - 1) as f64;
        let data = (0..nl)
            .into_par_iter()
            .flat_map_iter(|i| {
                let rho = inverse(octave0 as f64 + i as f64 / NODES_PER_OCTAVE as f64);
                let mut st = gas.at(3000., rho, None);
                let mut row = vec![[0.; 4]; N_E];
                for j in (0..N_E).rev() {
                    st = gas.at_rho_e(rho, e_lo + j as f64 * de, &st);
                    row[j] = [st.p / rho, st.a, st.t, st.s];
                }
                row
            })
            .collect();
        Self { octave0, nl, e0: e_lo, de, data }
    }

    #[inline(always)]
    fn locate(&self, rho: f64, e: f64) -> (usize, [f64; 4]) {
        let x = (pseudo_log2(rho) - self.octave0 as f64) * NODES_PER_OCTAVE as f64;
        let y = (e - self.e0) / self.de;
        let i = (x.max(0.) as usize).min(self.nl - 2);
        let j = (y.max(0.) as usize).min(N_E - 2);
        let (fx, fy) = (x - i as f64, y - j as f64);
        (i * N_E + j, [(1. - fx) * (1. - fy), (1. - fx) * fy, fx * (1. - fy), fx * fy])
    }
    #[inline(always)]
    fn mix(&self, k: usize, w: &[f64; 4], q: usize) -> f64 {
        w[0] * self.data[k][q] + w[1] * self.data[k + 1][q] + w[2] * self.data[k + N_E][q] + w[3] * self.data[k + N_E + 1][q]
    }
    /// Pressure and sound speed.
    #[inline(always)]
    pub fn p_a(&self, rho: f64, e: f64) -> (f64, f64) {
        let (k, w) = self.locate(rho, e);
        (rho * self.mix(k, &w, 0), self.mix(k, &w, 1))
    }
    pub fn t_s(&self, rho: f64, e: f64) -> (f64, f64) {
        let (k, w) = self.locate(rho, e);
        (self.mix(k, &w, 2), self.mix(k, &w, 3))
    }
    /// The lowest density covered.
    pub fn least(&self) -> f64 { (self.octave0 as f64).exp2() }
    /// Whether the table reaches this energy.
    #[inline(always)]
    pub fn holds(&self, e: f64) -> bool { e >= self.e0 && e <= self.e0 + self.de * (N_E - 1) as f64 }
    pub fn covers(&self, rho: f64, e: f64) -> bool {
        let x = (pseudo_log2(rho) - self.octave0 as f64) * NODES_PER_OCTAVE as f64;
        x >= 0. && x <= (self.nl - 1) as f64 && e >= self.e0 && e <= self.e0 + self.de * (N_E - 1) as f64
    }
}

/// The chamber isentrope against ln p: what a reservoir at (p0, h0) can deliver at any lower pressure.
#[derive(Clone)]
pub struct Isentrope {
    pub p0: f64,
    pub h0: f64,
    pub s0: f64,
    dl: f64,
    /// ln rho, u, T, sound speed at ln p = ln p0 - k dl.
    pub nodes: Vec<[f64; 4]>,
    /// Mass flux at the sonic point [kg/(m^2 s)] and the pressure there.
    pub flux: f64,
    pub p_throat: f64,
}

impl Isentrope {
    /// `p_ratio`: the lowest pressure covered, as a fraction of p0.
    pub fn build(gas: &Mixture, chamber: &State, p_ratio: f64) -> Self {
        let n = 1200;
        let dl = -p_ratio.ln() / (n - 1) as f64;
        let mut st = chamber.clone();
        let nodes = (0..n)
            .map(|k| {
                if k > 0 {
                    st = gas.at_p(chamber.p * (-(k as f64) * dl).exp(), chamber.s, false, &st);
                }
                [st.rho.ln(), (2. * (chamber.h - st.h)).max(0.).sqrt(), st.t, st.a]
            })
            .collect();
        let th = crate::rocket1d::throat(gas, chamber);
        Self { p0: chamber.p, h0: chamber.h, s0: chamber.s, dl, nodes, flux: th.rho * (2. * (chamber.h - th.h)).sqrt(), p_throat: th.p }
    }
    /// The lowest pressure covered.
    pub fn lowest(&self) -> f64 { self.p0 * (-self.dl * (self.nodes.len() - 1) as f64).exp() }
    /// (rho, u, T, a) at pressure `p`. Kinetic energy, not speed, is interpolated: it is smooth at rest.
    pub fn at(&self, p: f64) -> (f64, f64, f64, f64) {
        let x = ((self.p0 / p).ln() / self.dl).clamp(0., (self.nodes.len() - 1) as f64);
        let i = (x as usize).min(self.nodes.len() - 2);
        let f = x - i as f64;
        let (a, b) = (&self.nodes[i], &self.nodes[i + 1]);
        let l = |k: usize| a[k] + f * (b[k] - a[k]);
        (l(0).exp(), (a[1] * a[1] + f * (b[1] * b[1] - a[1] * a[1])).sqrt(), l(2), l(3))
    }
    /// Pressure where the one-dimensional area ratio is `eps`, on the subsonic or supersonic branch.
    pub fn p_at_area(&self, eps: f64, supersonic: bool) -> f64 {
        let (mut lo, mut hi) = if supersonic { (self.p0 * (-self.dl * (self.nodes.len() - 1) as f64).exp(), self.p_throat) } else { (self.p_throat, self.p0) };
        for _ in 0..80 {
            let m = (lo * hi).sqrt();
            let (r, u, _, _) = self.at(m);
            let too_wide = self.flux / (r * u).max(1e-300) > eps;
            if too_wide == supersonic { lo = m } else { hi = m }
        }
        (lo * hi).sqrt()
    }
}
