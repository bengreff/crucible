//! A magnetized plasma as a medium for the flow solver: one fluid, perfectly conducting, in the field of the engine's coils.
//!
//! The field is split into the coils' own, which is known and does not change, and what the plasma's currents add to it (Tanaka 1994).
//! Only the added part is solved for, so a thin plasma in a strong field loses no accuracy. The added field is kept free of sources
//! by a cleaning wave (Dedner and others 2002). Fluxes: HLLD (Miyoshi and Kusano 2005).
//!
//! **Left out so far:** resistance, separate ion and electron temperatures, the Hall effect, conduction along the field, and anything
//! that lets a real plasma let go of the field lines other than its own inertia.
use crate::{coils::MU0, flow::Medium, mesh::*};

/// Density, speeds along z and r, internal energy per mass, speed around the axis, the plasma's own field along z, r and around the
/// axis [T], and the cleaning potential.
pub type W9 = [f64; 9];

pub struct Plasma {
    /// Ratio of specific heats: 5/3 for bare particles.
    pub gamma: f64,
    /// The coils' field (z, r) at every face and in every cell [T].
    pub at_face: Vec<[f64; 2]>,
    pub at_cell: Vec<[f64; 2]>,
    /// Speed of the cleaning wave: at least the fastest physical one [m/s], and the length over which it dies out [m].
    pub cleaning: f64,
    pub fading: f64,
}

impl Plasma {
    /// `field(z, r)`: the coils' field as (z, r) components.
    pub fn new(m: &Mesh, gamma: f64, cleaning: f64, field: &dyn Fn(f64, f64) -> [f64; 2]) -> Self {
        let size = m.nodes.iter().map(|n| n[1]).fold(0., f64::max);
        Self { gamma, at_face: m.faces.iter().map(|f| field(f.mid[0], f.mid[1])).collect(), at_cell: m.centers.iter().map(|c| field(c[0], c[1])).collect(), cleaning, fading: 0.2 * size }
    }
    pub fn pressure(&self, w: &W9) -> f64 { (self.gamma - 1.) * w[0] * w[3] }
    /// Speed of the fast wave along `n`, in the whole field `b`.
    fn fast(&self, w: &W9, b: [f64; 3], n: [f64; 2]) -> f64 {
        let a2 = self.gamma * self.pressure(w) / w[0];
        let k = 1. / (MU0 * w[0]);
        let (b2, bn) = ((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) * k, (b[0] * n[0] + b[1] * n[1]).powi(2) * k);
        (0.5 * (a2 + b2 + ((a2 + b2).powi(2) - 4. * a2 * bn).max(0.).sqrt())).sqrt()
    }
    /// The flux at a perfectly conducting wall or the axis, or into a reservoir, is found with `flux` against a mirrored or a given state.
    ///
    /// Force of the plasma on the coils per volume is minus what the field does to the plasma; this is the field's stress on a face:
    /// momentum flux of one state on its own.
    pub fn physical(&self, w: &W9, n: [f64; 2], face: usize) -> W9 { self.one(w, self.at_face[face], n) }
    fn one(&self, w: &W9, b0: [f64; 2], n: [f64; 2]) -> W9 {
        let (b, p) = ([w[5], w[6], w[7]], self.pressure(w));
        let v = [w[1], w[2], w[4]];
        let u0 = [b0[0], b0[1], 0.];
        let dot = |x: [f64; 3], y: [f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        let nn = [n[0], n[1], 0.];
        let (vn, bn, b0n) = (dot(v, nn), dot(b, nn), dot(u0, nn));
        let pm = p + (0.5 * dot(b, b) + dot(b, u0)) / MU0;
        let whole = [b[0] + u0[0], b[1] + u0[1], b[2]];
        let tn = bn + b0n;
        let m = |k: usize| w[0] * vn * v[k] + pm * nn[k] - (tn * b[k] + bn * u0[k]) / MU0;
        let e = w[0] * (w[3] + 0.5 * dot(v, v)) + 0.5 * dot(b, b) / MU0;
        let en = (e + pm) * vn - (dot(v, b) * bn + dot(v, b) * b0n) / MU0;
        let f = |k: usize| vn * whole[k] - tn * v[k];
        [w[0] * vn, m(0), m(1), en, m(2), f(0) + w[8] * n[0], f(1) + w[8] * n[1], f(2), self.cleaning * self.cleaning * bn]
    }
}

impl Medium<9> for Plasma {
    fn conserved(&self, w: &W9) -> W9 {
        let e = w[0] * (w[3] + 0.5 * (w[1] * w[1] + w[2] * w[2] + w[4] * w[4])) + 0.5 * (w[5] * w[5] + w[6] * w[6] + w[7] * w[7]) / MU0;
        [w[0], w[0] * w[1], w[0] * w[2], e, w[0] * w[4], w[5], w[6], w[7], w[8]]
    }
    fn primitive(&self, u: &W9) -> W9 {
        let v = [u[1] / u[0], u[2] / u[0], u[4] / u[0]];
        let e = (u[3] - 0.5 * (u[5] * u[5] + u[6] * u[6] + u[7] * u[7]) / MU0) / u[0] - 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        [u[0], v[0], v[1], e, v[2], u[5], u[6], u[7], u[8]]
    }
    fn speed(&self, w: &W9, n: [f64; 2], face: usize) -> f64 {
        let b0 = self.at_face[face];
        ((w[1] * n[0] + w[2] * n[1]).abs() + self.fast(w, [w[5] + b0[0], w[6] + b0[1], w[7]], n)).max(self.cleaning)
    }
    fn wave(&self, w: &W9, cell: usize) -> f64 {
        let b0 = self.at_cell[cell];
        let b = [w[5] + b0[0], w[6] + b0[1], w[7]];
        (self.gamma * self.pressure(w) / w[0] + (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / (MU0 * w[0])).sqrt()
    }
    /// A perfectly conducting wall: neither plasma nor the plasma's own field passes through it.
    fn mirror(&self, w: &W9, n: [f64; 2]) -> W9 {
        let (vn, bn) = (w[1] * n[0] + w[2] * n[1], w[5] * n[0] + w[6] * n[1]);
        [w[0], w[1] - 2. * vn * n[0], w[2] - 2. * vn * n[1], w[3], w[4], w[5] - 2. * bn * n[0], w[6] - 2. * bn * n[1], w[7], w[8]]
    }
    fn across_axis(&self, w: &W9) -> W9 { let mut o = self.mirror(w, [0., 1.]); o[4] = -w[4]; o[7] = -w[7]; o }
    fn ring(&self, w: &W9, cell: usize) -> W9 {
        let b0 = self.at_cell[cell];
        let (b, p) = ([w[5], w[6], w[7]], self.pressure(w));
        let pm = p + (0.5 * (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) + b[0] * b0[0] + b[1] * b0[1]) / MU0;
        let br = b[1] + b0[1];
        let mut o = [0.; 9];
        o[2] = w[0] * w[4] * w[4] + pm - b[2] * b[2] / MU0;
        o[4] = -w[0] * w[2] * w[4] + br * b[2] / MU0;
        o[6] = w[8];
        o[7] = w[2] * b[2] - w[4] * br;
        o
    }
    fn source(&self, w: &W9, _: usize) -> W9 { let mut o = [0.; 9]; o[8] = -w[8] * self.cleaning / self.fading; o }
    fn admissible(&self, w: &W9) -> bool { w[0] > 0. && w[3] > 0. }
    fn room(&self, w: &W9) -> f64 { w[3] }
    fn scale(&self, q: usize) -> f64 { match q { 4 => 1e3, 5..=7 => 1e-3, 8 => 1e-3 * self.cleaning, _ => 1. } }

    fn flux(&self, l: &W9, r: &W9, n: [f64; 2], face: usize) -> W9 {
        let b0 = self.at_face[face];
        let g = self.gamma;
        // The field across the face and its cleaning potential have their own two waves, solved exactly first.
        let across = |w: &W9| w[5] * n[0] + w[6] * n[1];
        let c = self.cleaning;
        let bn1 = 0.5 * (across(l) + across(r)) - 0.5 * (r[8] - l[8]) / c;
        let psi = 0.5 * (l[8] + r[8]) - 0.5 * c * (across(r) - across(l));
        let (b0n, b0t) = (b0[0] * n[0] + b0[1] * n[1], b0[1] * n[0] - b0[0] * n[1]);
        let bn = bn1 + b0n;
        // The rest in the face's own frame, with the whole field: density, speed across, along and around, field along and around, pressure.
        let k = 1. / MU0;
        let turn = |w: &W9| -> [f64; 7] { [w[0], w[1] * n[0] + w[2] * n[1], w[2] * n[0] - w[1] * n[1], w[4], w[6] * n[0] - w[5] * n[1] + b0t, w[7], self.pressure(w)] };
        let (a, b) = (turn(l), turn(r));
        let b2 = |s: &[f64; 7]| (bn * bn + s[4] * s[4] + s[5] * s[5]) * k;
        let fast = |s: &[f64; 7]| { let (a2, x) = (g * s[6] / s[0], b2(s) / s[0]); (0.5 * (a2 + x + ((a2 + x).powi(2) - 4. * a2 * bn * bn * k / s[0]).max(0.).sqrt())).sqrt() };
        let cons = |s: &[f64; 7]| -> [f64; 7] { [s[0], s[0] * s[1], s[0] * s[2], s[0] * s[3], s[4], s[5], s[6] / (g - 1.) + 0.5 * s[0] * (s[1] * s[1] + s[2] * s[2] + s[3] * s[3]) + 0.5 * b2(s)] };
        let phys = |s: &[f64; 7], u: &[f64; 7]| -> [f64; 7] {
            let pt = s[6] + 0.5 * b2(s);
            let vb = s[1] * bn + s[2] * s[4] + s[3] * s[5];
            [u[1], u[1] * s[1] + pt - bn * bn * k, u[1] * s[2] - bn * s[4] * k, u[1] * s[3] - bn * s[5] * k, s[4] * s[1] - bn * s[2], s[5] * s[1] - bn * s[3], (u[6] + pt) * s[1] - bn * vb * k]
        };
        let (ul, ur) = (cons(&a), cons(&b));
        let cf = fast(&a).max(fast(&b));
        let (sl, sr) = (a[1].min(b[1]) - cf, a[1].max(b[1]) + cf);
        let f = if sl >= 0. { phys(&a, &ul) } else if sr <= 0. { phys(&b, &ur) } else {
            let (pl, pr) = (a[6] + 0.5 * b2(&a), b[6] + 0.5 * b2(&b));
            let (dl, dr) = (a[0] * (sl - a[1]), b[0] * (sr - b[1]));
            let sm = (dr * b[1] - dl * a[1] - pr + pl) / (dr - dl);
            let pt = (dr * pl - dl * pr + dl * dr * (b[1] - a[1])) / (dr - dl);
            // State behind each outer wave.
            let star = |s: &[f64; 7], u: &[f64; 7], sk: f64, p: f64| -> ([f64; 7], [f64; 7]) {
                let rho = s[0] * (sk - s[1]) / (sk - sm);
                let q = s[0] * (sk - s[1]) * (sk - sm) - bn * bn * k;
                let (mut vt, mut vq, mut bt, mut bq) = (s[2], s[3], s[4], s[5]);
                if q.abs() > 1e-8 * (s[0] * (sk - s[1]).powi(2)).abs() {
                    let c1 = bn * (sm - s[1]) / q * k;
                    let c2 = (s[0] * (sk - s[1]).powi(2) - bn * bn * k) / q;
                    (vt, vq, bt, bq) = (s[2] - s[4] * c1, s[3] - s[5] * c1, s[4] * c2, s[5] * c2);
                }
                let (vb, wb) = (s[1] * bn + s[2] * s[4] + s[3] * s[5], sm * bn + vt * bt + vq * bq);
                let e = ((sk - s[1]) * u[6] - p * s[1] + pt * sm + bn * (vb - wb) * k) / (sk - sm);
                ([rho, sm, vt, vq, bt, bq, 0.], [rho, rho * sm, rho * vt, rho * vq, bt, bq, e])
            };
            let ((wl, xl), (wr, xr)) = (star(&a, &ul, sl, pl), star(&b, &ur, sr, pr));
            let (ql, qr) = (wl[0].sqrt(), wr[0].sqrt());
            let (al, ar) = (sm - bn.abs() / (MU0.sqrt() * ql), sm + bn.abs() / (MU0.sqrt() * qr));
            let plus = |f: [f64; 7], s: f64, x: &[f64; 7], y: &[f64; 7]| -> [f64; 7] { std::array::from_fn(|q| f[q] + s * (x[q] - y[q])) };
            // Between the two rotating waves.
            let inner = |left: bool| -> [f64; 7] {
                let sg = bn.signum();
                let d = ql + qr;
                let mean = |i: usize| (ql * wl[i] + qr * wr[i] + (wr[i + 2] - wl[i + 2]) * sg / MU0.sqrt()) / d;
                let field = |i: usize| (ql * wr[i] + qr * wl[i] + ql * qr * (wr[i - 2] - wl[i - 2]) * sg * MU0.sqrt()) / d;
                let (vt, vq, bt, bq) = (mean(2), mean(3), field(4), field(5));
                let (w, x, q) = if left { (&wl, &xl, ql) } else { (&wr, &xr, qr) };
                let was = w[1] * bn + w[2] * w[4] + w[3] * w[5];
                let now = sm * bn + vt * bt + vq * bq;
                let e = x[6] + if left { -1. } else { 1. } * q / MU0.sqrt() * (was - now) * sg;
                [w[0], w[0] * sm, w[0] * vt, w[0] * vq, bt, bq, e]
            };
            if sm >= 0. {
                let f1 = plus(phys(&a, &ul), sl, &xl, &ul);
                if al >= 0. { f1 } else { plus(f1, al, &inner(true), &xl) }
            } else {
                let f1 = plus(phys(&b, &ur), sr, &xr, &ur);
                if ar <= 0. { f1 } else { plus(f1, ar, &inner(false), &xr) }
            }
        };
        // Back to the added field: take out the stress of the coils' own, which pushes on nothing.
        let s0 = 0.5 * (b0n * b0n + b0t * b0t) * k;
        let (fm, ft) = (f[1] - s0 + b0n * b0n * k, f[2] + b0n * b0t * k);
        // Field fluxes along the face; across it only the cleaning wave acts.
        let en = f[6] - b0t * f[4] * k;
        let mut o = [f[0], fm * n[0] - ft * n[1], fm * n[1] + ft * n[0], en, f[3], 0., 0., f[5], c * c * bn1];
        o[5] = -f[4] * n[1] + psi * n[0];
        o[6] = f[4] * n[0] + psi * n[1];
        o
    }
}
