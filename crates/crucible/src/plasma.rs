//! A magnetized plasma as a medium for the flow solver: one fluid, perfectly conducting, in the field of the engine's coils.
//!
//! The field is split into the coils' own, which is known and does not change, and what the plasma's currents add to it (Tanaka 1994).
//! Only the added part is solved for, so a thin plasma in a strong field loses no accuracy. The added field is kept free of sources
//! by a cleaning wave (Dedner and others 2002), and what sources remain are kept from pushing plasma along the field (Powell's terms, 1994). Fluxes: all seven waves kept apart (Roe's method with the eigenvectors of Stone and others
//! 2008). The cheaper HLLD smears sound running along a strong field at the speed of the magnetic waves, which in a thin plasma ruins the
//! very expansion a magnetic nozzle lives on: Mach 3.53 instead of 4.03 in the test.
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
    /// The same with the coils' flux function (flux through the circle over 2 pi) as well: each face then carries exactly the flux between its
    /// ends, so the coils' field has no false sources on the grid either.
    pub fn with_flux(m: &Mesh, gamma: f64, cleaning: f64, field: &dyn Fn(f64, f64) -> [f64; 2], flux: &dyn Fn(f64, f64) -> f64) -> Self {
        let mut p = Self::new(m, gamma, cleaning, field);
        for (f, b) in m.faces.iter().zip(&mut p.at_face) {
            if f.s <= 0. || m.planar { continue }
            let half = 0.5 * f.s / f.mid[1];
            let at = |k: f64| flux(f.mid[0] - k * half * f.n[1], (f.mid[1] + k * half * f.n[0]).max(0.));
            let more = (at(1.) - at(-1.)) / f.s - (b[0] * f.n[0] + b[1] * f.n[1]);
            *b = [b[0] + more * f.n[0], b[1] + more * f.n[1]];
        }
        p
    }
    pub fn pressure(&self, w: &W9) -> f64 { (self.gamma - 1.) * w[0] * w[3] }
    /// Speed of the fast wave along `n`, in the whole field `b`.
    fn fast(&self, w: &W9, b: [f64; 3], n: [f64; 2]) -> f64 {
        let a2 = self.gamma * self.pressure(w) / w[0];
        let k = 1. / (MU0 * w[0]);
        let (b2, bn) = ((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) * k, (b[0] * n[0] + b[1] * n[1]).powi(2) * k);
        (0.5 * (a2 + b2 + ((a2 + b2).powi(2) - 4. * a2 * bn).max(0.).sqrt())).sqrt()
    }
    /// The flux through an open end into empty space, where the plasma carries no field of its own. The magnetic waves outrun the plasma
    /// there, so the outside always has a say. Plasma leaves along the coils' field, never slower than sound, and none comes back.
    pub fn open(&self, w: &W9, f: &Face) -> W9 {
        let mut o = *w;
        for q in 5..9 { o[q] = 0. }
        let b = self.at_face[f.number as usize];
        let size = (b[0] * b[0] + b[1] * b[1]).sqrt();
        let out = if b[0] * f.n[0] + b[1] * f.n[1] < 0. { -1. } else { 1. };
        if size > 0. {
            let e = [out * b[0] / size, out * b[1] / size];
            let along = w[1] * e[0] + w[2] * e[1];
            // A side that runs along the field lets nothing through, whichever way rounding tips it.
            let across = ((b[0] * f.n[0] + b[1] * f.n[1]).abs() / size * 10.).min(1.);
            let more = across * ((self.gamma * self.pressure(w) / w[0]).sqrt() - along).max(0.);
            (o[1], o[2]) = (w[1] + more * e[0], w[2] + more * e[1]);
        }
        self.flux(w, &o, f.n, f.number as usize)
    }
    /// The flux of one state on its own through a boundary face.
    pub fn physical_at(&self, w: &W9, f: &Face) -> W9 { self.one(w, self.at_face[f.number as usize], f.n) }
    /// The flux at a perfectly conducting wall or on the axis.
    pub fn physical_wall(&self, w: &W9, f: &Face) -> W9 { self.flux(w, &if f.side == Side::Axis { self.across_axis(w) } else { self.mirror(w, f.n) }, f.n, f.number as usize) }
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
    /// The cleaning flux through a face is the plasma's field through it times the cleaning speed squared, so a cell's sum of them is its
    /// false source of field. Powell's terms take back the force, work and field that such a source would cause.
    fn tied(&self, w: &W9, cell: usize) -> W9 {
        let b0 = self.at_cell[cell];
        let k = -1. / (self.cleaning * self.cleaning);
        let m = k / MU0;
        [0., m * (w[5] + b0[0]), m * (w[6] + b0[1]), m * (w[1] * w[5] + w[2] * w[6] + w[4] * w[7]), m * w[7], k * w[1], k * w[2], k * w[4], 0.]
    }
    const TIED: Option<usize> = Some(8);
    fn admissible(&self, w: &W9) -> bool { w[0] > 0. && w[3] > 0. }
    fn room(&self, w: &W9) -> f64 { w[3] }
    /// Measured against the speed of sound, which in a strong field is far below that of the magnetic waves.
    fn allowed(&self, w: &W9, d: &W9, _: usize) -> f64 {
        let a = (self.gamma * self.pressure(w) / w[0]).sqrt();
        let v = (d[1] * d[1] + d[2] * d[2] + d[4] * d[4]).sqrt();
        (0.3 * w[0] / d[0].abs().max(1e-300)).min(0.3 * w[3] / d[3].abs().max(1e-300)).min(0.5 * a / v.max(1e-300)).min(1.)
    }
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
        let phys = |s: &[f64; 7]| -> [f64; 7] {
            let pt = s[6] + 0.5 * b2(s);
            let vb = s[1] * bn + s[2] * s[4] + s[3] * s[5];
            let e = s[6] / (g - 1.) + 0.5 * s[0] * (s[1] * s[1] + s[2] * s[2] + s[3] * s[3]) + 0.5 * b2(s);
            let m = s[0] * s[1];
            [m, m * s[1] + pt - bn * bn * k, m * s[2] - bn * s[4] * k, m * s[3] - bn * s[5] * k, s[4] * s[1] - bn * s[2], s[5] * s[1] - bn * s[3], (e + pt) * s[1] - bn * vb * k]
        };
        let (fl, fr) = (phys(&a), phys(&b));
        let mid: [f64; 7] = std::array::from_fn(|q| 0.5 * (a[q] + b[q]));
        let jump: [f64; 7] = std::array::from_fn(|q| b[q] - a[q]);
        let (speeds, right, left) = waves(&mid, bn, g);
        let (sl, sr) = (waves(&a, bn, g).0, waves(&b, bn, g).0);
        // What each wave carries, in the plain variables, times its speed.
        let mut d = [0.; 7];
        for i in 0..7 {
            let strength: f64 = (0..7).map(|q| left[i][q] * jump[q]).sum();
            // Where a wave fans out through standing still, it must still spread (Harten and Hyman 1983).
            let (s, open) = (speeds[i].abs(), (speeds[i] - sl[i]).max(sr[i] - speeds[i]).max(0.));
            let s = if i != 1 && i != 3 && i != 5 && s < open { 0.5 * (s * s / open + open) } else { s };
            for q in 0..7 { d[q] += s * strength * right[i][q] }
        }
        // The same in conserved amounts: mass, momenta, field, energy.
        let v = [mid[1], mid[2], mid[3]];
        let dm: [f64; 3] = std::array::from_fn(|q| d[0] * v[q] + mid[0] * d[q + 1]);
        let de = d[6] / (g - 1.) + 0.5 * d[0] * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) + mid[0] * (v[0] * d[1] + v[1] * d[2] + v[2] * d[3]) + (mid[4] * d[4] + mid[5] * d[5]) * k;
        let spread = [d[0], dm[0], dm[1], dm[2], d[4], d[5], de];
        let f: [f64; 7] = std::array::from_fn(|q| 0.5 * (fl[q] + fr[q] - spread[q]));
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

/// The seven waves of a magnetized gas crossing a face: speeds, and the right and left eigenvectors of the plain variables density, speed
/// across, along and around, field along and around, pressure. Order: fast, Alfven, slow, resting, slow, Alfven, fast.
pub fn waves(s: &[f64; 7], bn: f64, g: f64) -> ([f64; 7], [[f64; 7]; 7], [[f64; 7]; 7]) {
    let [rho, vn, _, _, bt, bq, p] = *s;
    let q = (MU0 * rho).sqrt();
    let (x, t2, a2) = (bn / q, (bt * bt + bq * bq) / (q * q), g * p / rho);
    let (sum, a) = (a2 + x * x + t2, a2.sqrt());
    // Difference of the two squared speeds, written so that it cannot lose digits.
    let diff = ((a2 - x * x - t2).powi(2) + 4. * a2 * t2).sqrt();
    let f2 = 0.5 * (sum + diff);
    let s2 = a2 * x * x / f2;
    let (cf, cs) = (f2.sqrt(), s2.sqrt());
    let (af, as_) = if diff <= 1e-14 * sum { (1., 0.) } else { (((a2 - s2) / diff).clamp(0., 1.).sqrt(), ((f2 - a2) / diff).clamp(0., 1.).sqrt()) };
    let t = (bt * bt + bq * bq).sqrt();
    let (y, z) = if t > 1e-12 * bn.abs() && t > 0. { (bt / t, bq / t) } else { (std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2) };
    let sg = if bn < 0. { -1. } else { 1. };
    let h = rho.sqrt();
    let (cff, css, qf, qs) = (cf * af, cs * as_, cf * af * sg, cs * as_ * sg);
    // Fields are measured in tesla here and in units of sqrt(mu0) in the paper.
    let m = MU0.sqrt();
    let (bf, bs) = (a * af * h * m, a * as_ * h * m);
    let r = [
        [rho * af, -cff, qs * y, qs * z, bs * y, bs * z, rho * a2 * af],
        [0., 0., -z, y, -z * sg * h * m, y * sg * h * m, 0.],
        [rho * as_, -css, -qf * y, -qf * z, -bf * y, -bf * z, rho * a2 * as_],
        [1., 0., 0., 0., 0., 0., 0.],
        [rho * as_, css, qf * y, qf * z, -bf * y, -bf * z, rho * a2 * as_],
        [0., 0., z, -y, -z * sg * h * m, y * sg * h * m, 0.],
        [rho * af, cff, -qs * y, -qs * z, bs * y, bs * z, rho * a2 * af],
    ];
    let n = 0.5 / a2;
    let (ef, es) = (n * a * af / (h * m), n * a * as_ / (h * m));
    let hb = 0.5 * sg / (h * m);
    let l = [
        [0., -n * cff, n * qs * y, n * qs * z, es * y, es * z, n * af / rho],
        [0., 0., -0.5 * z, 0.5 * y, -z * hb, y * hb, 0.],
        [0., -n * css, -n * qf * y, -n * qf * z, -ef * y, -ef * z, n * as_ / rho],
        [1., 0., 0., 0., 0., 0., -1. / a2],
        [0., n * css, n * qf * y, n * qf * z, -ef * y, -ef * z, n * as_ / rho],
        [0., 0., 0.5 * z, -0.5 * y, -z * hb, y * hb, 0.],
        [0., n * cff, -n * qs * y, -n * qs * z, es * y, es * z, n * af / rho],
    ];
    ([vn - cf, vn - x.abs(), vn - cs, vn, vn + cs, vn + x.abs(), vn + cf], r, l)
}
