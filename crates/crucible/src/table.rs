//! The working gas as a fast lookup table in density and internal energy, and as a tabulated isentrope.
//!
//! The density axis is the floating-point number's own exponent and leading mantissa bits: a cheap, exactly invertible
//! stand-in for log2(rho). Within one table cell the interpolation is linear in rho and in e.
use crate::equilibrium::{Mixture, State, MAX_EL};
use std::sync::{atomic::{AtomicUsize, Ordering}, Arc, Mutex, OnceLock};

/// Tables already worked out, newest first. A table depends on its key alone, so every grid, every error run and every engine burning the
/// same propellants can use the same one, and the answer does not depend on what was solved before.
pub struct Shelf<K, V> { kept: Mutex<Vec<(K, Arc<OnceLock<Arc<V>>>)>>, room: usize }
impl<K: PartialEq, V> Shelf<K, V> {
    pub const fn new(room: usize) -> Self { Self { kept: Mutex::new(vec![]), room } }
    /// The table for this key; whoever asks first makes it, the others wait. `make` must not use rayon: a waiting rayon thread cannot help.
    pub fn get(&self, key: K, make: impl FnOnce() -> V) -> Arc<V> {
        let slot = {
            let mut v = self.kept.lock().unwrap();
            let one = match v.iter().position(|q| q.0 == key) { Some(k) => v.remove(k), None => (key, Default::default()) };
            let slot = one.1.clone();
            v.insert(0, one);
            v.truncate(self.room);
            slot
        };
        slot.get_or_init(|| Arc::new(make())).clone()
    }
}
/// Rows of a table worked out side by side on threads of their own, as many as the caller's pool has. One table at a time gets them.
pub fn rows<T: Send>(n: usize, row: impl Fn(usize) -> Vec<T> + Sync) -> Vec<T> {
    static BUILDER: Mutex<()> = Mutex::new(());
    let _turn = BUILDER.lock().unwrap_or_else(|e| e.into_inner());
    let next = AtomicUsize::new(0);
    let mut got: Vec<(usize, Vec<T>)> = std::thread::scope(|s| {
        let work = || { let mut mine = vec![]; loop { let i = next.fetch_add(1, Ordering::Relaxed); if i >= n { return mine } mine.push((i, row(i))) } };
        let hands: Vec<_> = (0..rayon::current_num_threads().clamp(1, n.max(1))).map(|_| s.spawn(work)).collect();
        hands.into_iter().flat_map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    });
    got.sort_by_key(|q| q.0);
    got.into_iter().flat_map(|q| q.1).collect()
}
/// The next step up on a ladder with `rungs` rungs to every doubling: nearby ranges then share one table.
pub fn rung_up(x: f64, rungs: f64) -> f64 { ((x.log2() * rungs).ceil() / rungs).exp2() }
/// What tells one mixture from another: its species and its elements per kilogram.
pub type Who = (Vec<String>, [u64; MAX_EL], Option<Vec<u64>>);
pub fn who(gas: &Mixture) -> Who { (gas.species.iter().map(|s| s.name.clone()).collect(), gas.b.map(f64::to_bits), gas.frozen.as_ref().map(|v| v.iter().map(|x| x.to_bits()).collect())) }

/// Where every shared table's iterations begin, whichever engine asks.
pub fn start(gas: &Mixture) -> State { gas.at(3000., 1., None) }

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
        let data = rows(nl, |i| {
                let rho = inverse(octave0 as f64 + i as f64 / NODES_PER_OCTAVE as f64);
                let mut st = gas.at(3000., rho, None);
                let mut row = vec![[0.; 4]; N_E];
                for j in (0..N_E).rev() {
                    st = gas.at_rho_e(rho, e_lo + j as f64 * de, &st);
                    row[j] = [st.p / rho, st.a, st.t, st.s];
                }
                row
            });
        Self { octave0, nl, e0: e_lo, de, data }
    }

    /// The same from the shelf: at least these densities, the energies from the temperature `t_lo` up to at least `e_hi`.
    pub fn shared(gas: &Mixture, rho_lo: f64, rho_hi: f64, t_lo: f64, e_hi: f64, near: &State) -> Arc<Self> {
        static SHELF: Shelf<(Who, [u64; 5]), Table> = Shelf::new(12);
        // The cold end hardly depends on the pressure, but must not either depend on the engine.
        let (lo, hi) = (rho_lo.log2().floor().exp2(), rho_hi.log2().ceil().exp2());
        let t_lo = (1. / rung_up(1. / t_lo, 4.)).max(5.);
        let p = near.p.log2().floor().exp2();
        // Found from a fixed start: from the engine that happens to ask first, its last digits would differ from run to run.
        let e_lo = gas.at_pt(p, t_lo, &start(gas)).e;
        let span = rung_up(e_hi - e_lo, 8.);
        SHELF.get((who(gas), [lo, hi, p, t_lo, span].map(f64::to_bits)), || Self::build(gas, lo, hi, e_lo, e_lo + span))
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
