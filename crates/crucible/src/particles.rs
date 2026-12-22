//! Fast charged particles in a static magnetic field: annihilation products, fusion products. Relativistic, no collisions.
//! Momenta are in MeV/c, masses in MeV, lengths in meters, fields in tesla.
use crate::coils::CoilSet;
use rayon::prelude::*;
use std::f64::consts::PI;

pub const C: f64 = 299_792_458.;
/// Momentum [MeV/c] per tesla-meter for unit charge.
pub const RIGIDITY: f64 = 299.792_458;
pub const PION: f64 = 139.570_39;
pub const MUON: f64 = 105.658_376;
const PION_CTAU: f64 = 7.8045;
const MUON_CTAU: f64 = 658.6384;

/// Reproducible random numbers (SplitMix64): particle k of a run always sees the same stream.
#[derive(Clone)]
pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64, k: u64) -> Self {
        let mut r = Rng(seed ^ k.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        r.next();
        r
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in (0, 1).
    pub fn unit(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    pub fn direction(&mut self) -> [f64; 3] {
        let (c, a) = (2. * self.unit() - 1., 2. * PI * self.unit());
        let s = (1. - c * c).sqrt();
        [s * a.cos(), s * a.sin(), c]
    }
}

/// An axisymmetric magnetic field: [Br, Bz] at (r, z).
pub trait Magnetic: Sync {
    fn at(&self, r: f64, z: f64) -> [f64; 2];
}
impl Magnetic for CoilSet {
    fn at(&self, r: f64, z: f64) -> [f64; 2] {
        let f = self.field(r, z);
        [f[0], f[1]]
    }
}

/// A coil set tabulated for speed inside a box (cubic interpolation), exact outside it.
pub struct FieldMap {
    coils: CoilSet,
    z0: f64,
    h: f64,
    nr: usize,
    nz: usize,
    v: Vec<[f64; 2]>,
}
impl FieldMap {
    pub fn new(coils: CoilSet, r_max: f64, z: (f64, f64), h: f64) -> Self {
        let (nr, nz) = ((r_max / h).ceil() as usize + 3, ((z.1 - z.0) / h).ceil() as usize + 3);
        let z0 = z.0 - h;
        // Row 0 is one step below the axis, where Br is odd and Bz even.
        let v = (0..nr * nz).into_par_iter().map(|k| {
            let (i, j) = (k / nr, k % nr);
            let r = (j as f64 - 1.) * h;
            let f = coils.field(r.abs(), z0 + i as f64 * h);
            [f[0] * r.signum(), f[1]]
        }).collect();
        Self { coils, z0, h, nr, nz, v }
    }
}
impl Magnetic for FieldMap {
    fn at(&self, r: f64, z: f64) -> [f64; 2] {
        let (x, y) = ((z - self.z0) / self.h, r / self.h + 1.);
        let (i, j) = (x.floor(), y.floor());
        if i < 1. || i + 2. >= self.nz as f64 || j + 2. >= self.nr as f64 { return self.coils.at(r, z) }
        let w = |t: f64| [-t * (t - 1.) * (t - 2.) / 6., (t + 1.) * (t - 1.) * (t - 2.) / 2., -(t + 1.) * t * (t - 2.) / 2., (t + 1.) * t * (t - 1.) / 6.];
        let (a, b) = (w(x - i), w(y - j));
        let (i, j) = (i as usize - 1, j as usize - 1);
        let mut s = [0.; 2];
        for (m, a) in a.iter().enumerate() {
            for (n, b) in b.iter().enumerate() {
                let f = self.v[(i + m) * self.nr + j + n];
                s[0] += a * b * f[0];
                s[1] += a * b * f[1];
            }
        }
        s
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Particle {
    pub x: [f64; 3],
    pub p: [f64; 3],
    pub mass: f64,
    pub charge: f64,
}
impl Particle {
    pub fn energy(&self) -> f64 {
        (norm2(self.p) + self.mass * self.mass).sqrt()
    }
}
fn norm2(a: [f64; 3]) -> f64 {
    a[0] * a[0] + a[1] * a[1] + a[2] * a[2]
}

/// What stops a particle being followed at a given place.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fate {
    /// Gone for good, with this momentum.
    Escaped,
    /// Struck the engine and gave it everything.
    Absorbed,
    /// Still bouncing when the path limit was reached.
    Trapped,
}
pub struct Rules<'a> {
    pub field: &'a dyn Magnetic,
    /// Says, for (r, z), whether a particle has left or hit something.
    pub end: &'a (dyn Fn(f64, f64) -> Option<Fate> + Sync),
    /// Longest step where there is no field [m].
    pub stride: f64,
    /// Largest turn of the momentum per step [rad].
    pub turn: f64,
    pub path_limit: f64,
    pub decay: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct End {
    pub fate: Fate,
    pub last: Particle,
    /// Momentum [MeV/c] and energy [MeV] carried off by neutrinos on the way.
    pub neutrinos: [f64; 3],
    pub neutrino_energy: f64,
    pub path: f64,
}

/// Turn `p` about the field direction by the angle the field gives over a path `ds`.
fn turn(p: [f64; 3], b: [f64; 3], charge: f64, ds: f64) -> [f64; 3] {
    let bm = norm2(b).sqrt();
    if bm == 0. { return p }
    let n = [b[0] / bm, b[1] / bm, b[2] / bm];
    // dp/ds = q p x B / |p|
    let a = -charge * RIGIDITY * bm * ds / norm2(p).sqrt();
    let (s, c) = a.sin_cos();
    let d = (p[0] * n[0] + p[1] * n[1] + p[2] * n[2]) * (1. - c);
    let x = [n[1] * p[2] - n[2] * p[1], n[2] * p[0] - n[0] * p[2], n[0] * p[1] - n[1] * p[0]];
    std::array::from_fn(|k| p[k] * c + x[k] * s + n[k] * d)
}

/// Two-body decay at rest into a light particle of momentum `q`, boosted: the charged daughter's momentum and the neutrino's.
fn pion_decay(p: &Particle, rng: &mut Rng) -> (Particle, [f64; 3]) {
    let q = (PION * PION - MUON * MUON) / (2. * PION);
    let d = rng.direction().map(|v| v * q);
    let boost = |v: [f64; 3], e: f64| {
        let (g, m) = (p.energy() / p.mass, p.mass);
        let u = p.p.map(|x| x / m);
        let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        std::array::from_fn(|k| v[k] + u[k] * (dot / (g + 1.) + e))
    };
    let muon = boost(d, (q * q + MUON * MUON).sqrt());
    (Particle { p: muon, mass: MUON, ..*p }, boost(d.map(|v| -v), q))
}

/// Follow one particle until it escapes, is absorbed, or runs out of path.
pub fn follow(a: Particle, w: &Rules, rng: &mut Rng) -> End { follow_seen(a, w, rng, &mut |_| {}) }
/// The same, telling every place it passes.
pub fn follow_seen(mut a: Particle, w: &Rules, rng: &mut Rng, seen: &mut dyn FnMut([f64; 3])) -> End {
    let (mut nu, mut nu_e) = ([0.; 3], 0.);
    let mut path = 0.;
    let ctau = |m: f64| if m == PION { PION_CTAU } else if m == MUON { MUON_CTAU } else { f64::INFINITY };
    // Path to decay, in the laboratory: c tau p / m times an exponential deviate.
    let draw = |a: &Particle, rng: &mut Rng| if w.decay && a.mass == PION { -rng.unit().ln() * ctau(a.mass) * norm2(a.p).sqrt() / a.mass } else { f64::INFINITY };
    let mut life = draw(&a, rng);
    let bvec = |x: [f64; 3]| {
        let r = x[0].hypot(x[1]);
        let f = w.field.at(r, x[2]);
        if r > 0. { [f[0] * x[0] / r, f[0] * x[1] / r, f[1]] } else { [0., 0., f[1]] }
    };
    let mut b_here = norm2(bvec(a.x)).sqrt();
    while path < w.path_limit {
        let pm = norm2(a.p).sqrt();
        let mut ds = w.stride.min(w.turn * pm / (RIGIDITY * a.charge.abs() * b_here).max(1e-300));
        let decays = life <= ds;
        if decays { ds = life }
        let mid: [f64; 3] = std::array::from_fn(|k| a.x[k] + 0.5 * ds * a.p[k] / pm);
        let b = bvec(mid);
        a.p = turn(a.p, b, a.charge, ds);
        a.x = std::array::from_fn(|k| mid[k] + 0.5 * ds * a.p[k] / pm);
        b_here = norm2(b).sqrt();
        path += ds;
        life -= ds;
        seen(a.x);
        if let Some(fate) = (w.end)(a.x[0].hypot(a.x[1]), a.x[2]) {
            return End { fate, last: a, neutrinos: nu, neutrino_energy: nu_e, path };
        }
        if decays {
            let (m, n) = pion_decay(&a, rng);
            nu_e += norm2(n).sqrt();
            a = m;
            nu = std::array::from_fn(|k| nu[k] + n[k]);
            life = draw(&a, rng);
        }
    }
    End { fate: Fate::Trapped, last: a, neutrinos: nu, neutrino_energy: nu_e, path }
}

/// Follow many particles in parallel; particle k comes from `source(k, rng)`.
pub fn follow_all(n: usize, seed: u64, source: &(dyn Fn(usize, &mut Rng) -> Particle + Sync), w: &Rules) -> Vec<(Particle, End)> {
    (0..n).into_par_iter().map(|k| {
        let mut rng = Rng::new(seed, k as u64);
        let a = source(k, &mut rng);
        (a, follow(a, w, &mut rng))
    }).collect()
}
