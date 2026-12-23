//! The one flow solver: any medium, on any mesh, to its steady state.
//!
//! Finite volumes with second-order reconstruction along the grid lines (van Albada) and an implicit march (lower-upper
//! symmetric Gauss-Seidel, Yoon and Jameson 1988) in which every cell takes its own time step. The scheme conserves exactly,
//! so the thrust found on the walls equals the thrust carried by the exhaust.
//!
//! What flows is a `Medium`: a hot gas here, a magnetized plasma in `plasma.rs`. What surrounds it is a rule for boundary faces.
use crate::{mesh::*, table::{Isentrope, Table}};
use rayon::prelude::*;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};

/// A medium described by `N` numbers per cell. `w` holds the primitive ones (density first, then velocity along z and r),
/// `u` the conserved ones per volume.
pub trait Medium<const N: usize>: Sync {
    fn conserved(&self, w: &[f64; N]) -> [f64; N];
    fn primitive(&self, u: &[f64; N]) -> [f64; N];
    /// Numerical flux from `l` to `r` through face number `face` with unit normal `n`.
    fn flux(&self, l: &[f64; N], r: &[f64; N], n: [f64; 2], face: usize) -> [f64; N];
    /// Fastest signal across a face: speed of the flow plus its fastest wave.
    fn speed(&self, w: &[f64; N], n: [f64; 2], face: usize) -> f64;
    /// The speed a cell's velocity is measured against: that of its fastest wave.
    fn wave(&self, w: &[f64; N], cell: usize) -> f64;
    /// The state seen in a mirror standing on a face with normal `n`: a solid wall.
    fn mirror(&self, w: &[f64; N], n: [f64; 2]) -> [f64; N];
    /// The state on the far side of the axis of symmetry.
    fn across_axis(&self, w: &[f64; N]) -> [f64; N] { self.mirror(w, [0., 1.]) }
    /// Extra terms of an axisymmetric ring, per area in the (z, r) plane: the pressure on its sides, for one.
    fn ring(&self, w: &[f64; N], cell: usize) -> [f64; N];
    /// Sources per volume.
    fn source(&self, _w: &[f64; N], _cell: usize) -> [f64; N] { [0.; N] }
    /// What a cell gains per unit of quantity `TIED` flowing out of it, beyond the fluxes themselves; nothing for a plain gas.
    fn tied(&self, _w: &[f64; N], _cell: usize) -> [f64; N] { [0.; N] }
    const TIED: Option<usize> = None;
    fn admissible(&self, w: &[f64; N]) -> bool;
    /// How far number 3 (the internal energy) may fall before the medium's data end.
    fn room(&self, _w: &[f64; N]) -> f64 { f64::MAX }
    /// A typical size for number `q`, for when it is zero.
    fn scale(&self, _q: usize) -> f64 { 1. }
    /// Share of the change `d` that one step may make in a cell's state `w`.
    fn allowed(&self, w: &[f64; N], d: &[f64; N], cell: usize) -> f64 {
        let a = self.wave(w, cell);
        (0.3 * w[0] / d[0].abs().max(1e-300)).min(0.5 * a / (d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-300)).min(1.)
    }
}

/// The flux through a face on the edge of the mesh, given the state extrapolated to the face and the cell's own state.
pub type Boundary<'a, const N: usize> = Box<dyn Fn(&Face, &[f64; N], &[f64; N]) -> [f64; N] + Sync + 'a>;

pub struct Flow<'a, const N: usize, M: Medium<N>> {
    pub mesh: Mesh,
    pub medium: &'a M,
    pub edge: Boundary<'a, N>,
    pub w: Vec<[f64; N]>,
    pub first_order: bool,
    /// Largest step, in units of the time a signal takes to cross a cell. At 1000 some flows on fine grids circled their answer near the axis of
    /// a wide chamber: a nuclear engine at 48 cells came out 0.02 to 0.11% off or did not settle. From 100 to 300 all 19 engines tried settle
    /// on the same numbers, in fewer steps.
    pub cfl: f64,
    /// Passes over the grid for each step's equations. Two do for a gas; a plasma in a strong field, whose magnetic waves are far faster
    /// than its sound, needs about 20 to settle at all.
    pub sweeps: usize,
    warm: bool,
    /// Every cell touches only the next ones in its row and column of one block, numbered row by row.
    in_rows: bool,
    fx: Vec<[f64; N]>,
    lam: Vec<f64>,
    res: Vec<[f64; N]>,
    /// Answers of each face's flux to its left and right cell, and the inverted diagonal of each cell.
    jl: Vec<[[f64; N]; N]>,
    jr: Vec<[[f64; N]; N]>,
    inv: Vec<[[f64; N]; N]>,
}

fn inverse<const N: usize>(mut a: [[f64; N]; N]) -> [[f64; N]; N] {
    let mut o = [[0.; N]; N];
    for (k, r) in o.iter_mut().enumerate() { r[k] = 1. }
    for c in 0..N {
        let p = (c..N).max_by(|x, y| a[*x][c].abs().total_cmp(&a[*y][c].abs())).unwrap();
        a.swap(c, p);
        o.swap(c, p);
        let d = 1. / a[c][c];
        for q in 0..N { a[c][q] *= d; o[c][q] *= d }
        let (ra, ro) = (a[c], o[c]);
        for r in 0..N {
            let f = a[r][c];
            if r == c || f == 0. { continue }
            for q in 0..N { a[r][q] -= f * ra[q]; o[r][q] -= f * ro[q] }
        }
    }
    o
}

#[inline(always)]
fn limited(a: f64, b: f64) -> f64 {
    let s = a * b;
    if s <= 0. { 0. } else { s * (a + b) / (a * a + b * b) }
}

#[derive(Clone, Copy, Debug)]
pub struct Settled {
    pub steps: usize,
    /// Last change per check of the watched totals, and the mass that goes in without coming out, as shares.
    pub change: f64,
    pub converged: bool,
}

impl<'a, const N: usize, M: Medium<N>> Flow<'a, N, M> {
    pub fn new(mesh: Mesh, medium: &'a M, edge: Boundary<'a, N>, w: Vec<[f64; N]>) -> Self {
        let (nf, nc) = (mesh.faces.len(), mesh.cells.len());
        assert_eq!(w.len(), nc);
        let nj = mesh.nj as u32;
        let in_rows = mesh.ni * mesh.nj == nc && mesh.faces.iter().filter(|f| f.r < AXIS).all(|f| { let (a, b) = (f.l.min(f.r), f.l.max(f.r)); b - a == nj || (b - a == 1 && a / nj == b / nj) });
        Self { mesh, medium, edge, w, first_order: false, cfl: 200., sweeps: 2, warm: false, in_rows, jl: vec![], jr: vec![], inv: vec![], fx: vec![[0.; N]; nf], lam: vec![0.; nf], res: vec![[0.; N]; nc] }
    }
    /// Take over another solution of (nearly) the same engine, by interpolation between cell centers along and across the flow.
    pub fn restart_from<const K: usize, O: Medium<K>>(&mut self, other: &Flow<K, O>) {
        let mids = |t: &[f64]| t.windows(2).map(|q| 0.5 * (q[0] + q[1])).collect::<Vec<_>>();
        let (a, b) = (&self.mesh, &other.mesh);
        let find = |to: &[f64], from: &[f64]| -> Vec<(usize, f64)> {
            to.iter().map(|x| { let k = from.partition_point(|y| y < x).clamp(1, from.len() - 1); (k - 1, ((x - from[k - 1]) / (from[k] - from[k - 1])).clamp(0., 1.)) }).collect()
        };
        let (ti, ej) = (find(&mids(&a.t), &mids(&b.t)), find(&mids(&a.eta), &mids(&b.eta)));
        for (i, (i0, f)) in ti.iter().enumerate() {
            for (j, (j0, g)) in ej.iter().enumerate() {
                for q in 0..N.min(K) {
                    let at = |i: usize, j: usize| other.w[i * b.nj + j][q];
                    self.w[i * a.nj + j][q] = (1. - f) * ((1. - g) * at(*i0, *j0) + g * at(*i0, j0 + 1)) + f * ((1. - g) * at(i0 + 1, *j0) + g * at(i0 + 1, j0 + 1));
                }
            }
        }
        self.warm = true;
    }
    /// The states on the two sides of an inner face, or the inner one at a boundary face.
    #[inline(always)]
    fn sides(&self, f: &Face) -> ([f64; N], [f64; N]) {
        let c = &self.w[f.l as usize];
        let far = |k: u32, own: &[f64; N]| -> Option<[f64; N]> { match k { NONE => None, AXIS => Some(self.medium.across_axis(own)), k => Some(self.w[k as usize]) } };
        if self.first_order { return (*c, if f.r == NONE { *c } else { self.w[f.r as usize] }) }
        let build = |own: &[f64; N], back: Option<[f64; N]>, ahead: Option<&[f64; N]>, db: f64, da: f64, reach: f64| -> [f64; N] {
            let mut d = [0.; N];
            for q in 0..N {
                d[q] = reach * match (&back, ahead) {
                    (Some(b), Some(a)) => limited((own[q] - b[q]) / db, (a[q] - own[q]) / da),
                    (Some(b), None) => (own[q] - b[q]) / db,
                    (None, Some(a)) => (a[q] - own[q]) / da,
                    _ => 0.,
                };
            }
            // Around a sharp lip the density falls many times over between cells: shorten the slope smoothly where it would
            // reach past 40% of the cell's own value, or out of the medium's range.
            let mut k = (0.4 * own[0] / d[0].abs().max(1e-300)).min(1.);
            let room = self.medium.room(own);
            if d[3] < 0. { k = k.min(-0.9 * room / d[3]) }
            for q in 0..N { d[q] = own[q] + k * d[q] }
            d
        };
        if f.r == NONE && matches!(f.side, Side::Free | Side::Jet) { return (*c, *c) }
        if f.r == NONE {
            let l = build(c, far(f.ll, c), None, f.d[0], 1., f.d[1]);
            return (l, l);
        }
        let e = &self.w[f.r as usize];
        let gap = f.d[1] + f.d[2];
        (build(c, far(f.ll, c), Some(e), f.d[0], gap, f.d[1]), build(e, far(f.rr, e), Some(c), f.d[3], gap, f.d[2]))
    }
    /// Flux through face `k`, from its left cell outward.
    #[inline(always)]
    pub fn face_flux(&self, k: usize) -> [f64; N] {
        let f = &self.mesh.faces[k];
        if f.s == 0. { return [0.; N] }
        let (l, r) = self.sides(f);
        if f.r == NONE { (self.edge)(f, &l, &self.w[f.l as usize]) } else { self.medium.flux(&l, &r, f.n, k) }
    }
    /// What a cell gains on its own: the ring terms and the sources.
    #[inline(always)]
    fn made(&self, c: usize, w: &[f64; N]) -> [f64; N] {
        let m = &self.mesh;
        let mut o = self.medium.source(w, c);
        for x in &mut o { *x *= m.vol[c] }
        if !m.planar { let r = self.medium.ring(w, c); for q in 0..N { o[q] += r[q] * m.plan[c] } }
        o
    }
    /// What each cell is gaining: the residual, per time.
    fn residual(&mut self, par: bool) {
        let mut fx = std::mem::take(&mut self.fx);
        let mut res = std::mem::take(&mut self.res);
        let mut lam = std::mem::take(&mut self.lam);
        let me = &*self;
        let m = &me.mesh;
        let grain = if par { 2048 } else { usize::MAX };
        fx.par_iter_mut().zip(lam.par_iter_mut()).enumerate().with_min_len(grain).for_each(|(k, (x, y))| {
            let f = &m.faces[k];
            *x = me.face_flux(k);
            let a = me.medium.speed(&me.w[f.l as usize], f.n, k);
            *y = f.s * if f.r == NONE { a } else { a.max(me.medium.speed(&me.w[f.r as usize], f.n, k)) };
        });
        res.par_iter_mut().enumerate().with_min_len(grain).for_each(|(c, o)| {
            let made = me.made(c, &me.w[c]);
            *o = made;
            for k in m.of[c] {
                let f = &m.faces[k as usize];
                let s = if f.l as usize == c { -f.s } else { f.s };
                for q in 0..N { o[q] += s * fx[k as usize][q] }
            }
            if let Some(row) = M::TIED {
                let t = me.medium.tied(&me.w[c], c);
                let gone = made[row] - o[row];
                for q in 0..N { o[q] += t[q] * gone }
            }
        });
        (self.fx, self.res, self.lam) = (fx, res, lam);
    }
    /// How every flux answers to a small change in the cells beside it, by differencing the first-order scheme.
    fn linearize(&mut self, cfl: f64, par: bool) {
        let mut left = std::mem::take(&mut self.jl);
        let mut right = std::mem::take(&mut self.jr);
        let mut inv = std::mem::take(&mut self.inv);
        let zero = [[0.; N]; N];
        left.resize(self.mesh.faces.len(), zero);
        right.resize(self.mesh.faces.len(), zero);
        inv.resize(self.mesh.cells.len(), zero);
        let me = &*self;
        let m = &me.mesh;
        let grain = if par { 512 } else { usize::MAX };
        let bump = |w: &[f64; N], q: usize, c: usize| -> ([f64; N], f64) {
            // Velocities are measured against the fastest wave, everything else against itself.
            let scale = if (1..3).contains(&q) { me.medium.wave(w, c) } else { w[q].abs().max(me.medium.scale(q)) };
            let h = 1e-6 * scale;
            let mut o = *w;
            o[q] += h;
            (o, h)
        };
        left.par_iter_mut().zip(right.par_iter_mut()).enumerate().with_min_len(grain).for_each(|(k, (jl, jr))| {
            let f = &m.faces[k];
            if f.s == 0. { return }
            let l = &me.w[f.l as usize];
            if f.r == NONE {
                let base = (me.edge)(f, l, l);
                for q in 0..N {
                    let (o, h) = bump(l, q, f.l as usize);
                    let x = (me.edge)(f, &o, &o);
                    for p in 0..N { jl[p][q] = f.s * (x[p] - base[p]) / h }
                }
                return;
            }
            let r = &me.w[f.r as usize];
            let base = me.medium.flux(l, r, f.n, k);
            for q in 0..N {
                let (o, h) = bump(l, q, f.l as usize);
                let x = me.medium.flux(&o, r, f.n, k);
                let (y, g) = bump(r, q, f.r as usize);
                let z = me.medium.flux(l, &y, f.n, k);
                for p in 0..N { jl[p][q] = f.s * (x[p] - base[p]) / h; jr[p][q] = f.s * (z[p] - base[p]) / g }
            }
        });
        inv.par_iter_mut().enumerate().with_min_len(grain).for_each(|(c, inv)| {
            let w = &me.w[c];
            let (u, made) = (me.medium.conserved(w), me.made(c, w));
            // A cell still gaining or losing mass takes a shorter step: without this, what it carries per mass can run away.
            let rate = 0.5 * m.of[c].iter().map(|k| me.lam[*k as usize]).sum::<f64>() / cfl + 2. * me.res[c][0].abs() / w[0];
            let tie = M::TIED.map(|_| me.medium.tied(w, c));
            let mut d = zero;
            for q in 0..N {
                let (o, h) = bump(w, q, c);
                let (a, b) = (me.medium.conserved(&o), me.made(c, &o));
                for p in 0..N { d[p][q] = rate * (a[p] - u[p]) / h - (b[p] - made[p]) / h }
            }
            for k in m.of[c] {
                let f = &m.faces[k as usize];
                if f.s == 0. { continue }
                let mine = f.l as usize == c;
                let j = if mine { &left[k as usize] } else { &right[k as usize] };
                let sg = if mine { 1. } else { -1. };
                for p in 0..N { for q in 0..N { d[p][q] += sg * j[p][q] } }
                if let (Some(t), Some(row)) = (&tie, M::TIED) { for p in 0..N { for q in 0..N { d[p][q] -= sg * t[p] * j[row][q] } } }
            }
            *inv = inverse(d);
        });
        (self.jl, self.jr, self.inv) = (left, right, inv);
    }
    /// The change of cell `c` that balances it, given its neighbors' changes.
    #[inline(always)]
    fn relax(&self, c: usize, change: impl Fn(usize) -> [f64; N]) -> [f64; N] {
        let m = &self.mesh;
        let mut rhs = self.res[c];
        let tie = M::TIED.map(|_| self.medium.tied(&self.w[c], c));
        for k in m.of[c] {
            let f = &m.faces[k as usize];
            if f.r == NONE || f.s == 0. { continue }
            let mine = f.l as usize == c;
            let d = change(if mine { f.r } else { f.l } as usize);
            let (j, sg) = if mine { (&self.jr[k as usize], 1.) } else { (&self.jl[k as usize], -1.) };
            for p in 0..N { for q in 0..N { rhs[p] -= sg * j[p][q] * d[q] } }
            if let (Some(t), Some(row)) = (&tie, M::TIED) { let x: f64 = (0..N).map(|q| j[row][q] * d[q]).sum(); for p in 0..N { rhs[p] += sg * t[p] * x } }
        }
        let i = &self.inv[c];
        std::array::from_fn(|p| (0..N).map(|q| i[p][q] * rhs[q]).sum())
    }
    /// The sweeps on several cores, with the very numbers one core gives. A cell needs the new values of the cells before it, along the flow
    /// and across it, so tiles along a diagonal can be done side by side once the diagonal before is finished. (Blocks that see each other's
    /// last values are simpler, but took up to three times the steps, and the answer hung on the number of cores.)
    fn sweep_in_tiles(&self, dw: &mut [[f64; N]], sweeps: usize) {
        let (ni, nj) = (self.mesh.ni, self.mesh.nj);
        let (long, wide) = (24, 12);
        let (a, b) = (ni.div_ceil(long), nj.div_ceil(wide));
        let now: Vec<[AtomicU64; N]> = dw.iter().map(|d| std::array::from_fn(|q| AtomicU64::new(d[q].to_bits()))).collect();
        let get = |o: usize| -> [f64; N] { std::array::from_fn(|q| f64::from_bits(now[o][q].load(Relaxed))) };
        let one = |c: usize| { let d = self.relax(c, get); for q in 0..N { now[c][q].store(d[q].to_bits(), Relaxed) } };
        for sweep in 0..2 * sweeps {
            let back = sweep % 2 == 1;
            for d in 0..a + b - 1 {
                let d = if back { a + b - 2 - d } else { d };
                (d.saturating_sub(a - 1)..d.min(b - 1) + 1).into_par_iter().with_max_len(1).for_each(|y| {
                    let x = d - y;
                    let (rows, across) = (x * long..((x + 1) * long).min(ni), y * wide..((y + 1) * wide).min(nj));
                    if back { for i in rows.rev() { for j in across.clone().rev() { one(i * nj + j) } } } else { for i in rows { for j in across.clone() { one(i * nj + j) } } }
                });
            }
        }
        for (d, n) in dw.iter_mut().zip(now) { *d = n.map(|x| f64::from_bits(x.into_inner())) }
    }
    /// One implicit step: the linearized balance solved by a few sweeps with and against the flow. Returns the root-mean-square
    /// relative imbalance of mass per cell crossing time.
    pub fn step(&mut self, cfl: f64, fresh: bool, sweeps: usize, par: bool) -> f64 {
        self.residual(par);
        if fresh || self.inv.is_empty() { self.linearize(cfl, par) }
        let m = &self.mesh;
        let nc = m.cells.len();
        let mut dw = vec![[0.; N]; nc];
        if par && self.in_rows && nc > 2000 && rayon::current_num_threads() > 1 { self.sweep_in_tiles(&mut dw, sweeps) } else {
            for sweep in 0..2 * sweeps {
                let mut one = |c: usize| dw[c] = self.relax(c, |o| dw[o]);
                if sweep % 2 == 0 { (0..nc).for_each(&mut one) } else { (0..nc).rev().for_each(&mut one) }
            }
        }
        let mut sum = 0.;
        for c in 0..nc {
            let w = self.w[c];
            let flow = 0.5 * m.of[c].iter().map(|k| self.lam[*k as usize]).sum::<f64>();
            sum += (self.res[c][0] / (flow * w[0])).powi(2);
            let d = &dw[c];
            let mut k = self.medium.allowed(&w, d, c);
            for _ in 0..12 {
                let n: [f64; N] = std::array::from_fn(|q| w[q] + k * d[q]);
                if n.iter().all(|x| x.is_finite()) && self.medium.admissible(&n) { self.w[c] = n; break }
                k *= 0.4;
            }
        }
        (sum / nc as f64).sqrt()
    }
    /// The longest time step an explicit march may take, times `cfl`.
    pub fn longest_step(&self, cfl: f64) -> f64 {
        let m = &self.mesh;
        (0..self.w.len()).map(|c| m.vol[c] / (0.5 * m.of[c].iter().map(|k| { let f = &m.faces[*k as usize]; f.s * self.medium.speed(&self.w[c], f.n, *k as usize) }).sum::<f64>())).fold(f64::MAX, f64::min) * cfl
    }
    /// One step of `dt` in real time, the same for every cell, second order (Heun): for what happens in a pulse, not at rest.
    pub fn advance(&mut self, dt: f64, par: bool) {
        let start: Vec<[f64; N]> = self.w.iter().map(|w| self.medium.conserved(w)).collect();
        for half in [false, true] {
            self.residual(par);
            for c in 0..self.w.len() {
                let u = self.medium.conserved(&self.w[c]);
                let n: [f64; N] = std::array::from_fn(|q| { let x = u[q] + dt / self.mesh.vol[c] * self.res[c][q]; if half { 0.5 * (start[c][q] + x) } else { x } });
                self.w[c] = self.medium.primitive(&n);
            }
        }
    }
    /// Sum of the flux through all boundary faces of one kind, over the full circle (positive outward).
    pub fn through(&self, side: Side) -> [f64; N] {
        let mut t = [0.; N];
        for (k, f) in self.mesh.faces.iter().enumerate().filter(|(_, f)| f.side == side) {
            let x = self.face_flux(k);
            for q in 0..N { t[q] += x[q] * f.s * self.mesh.turn() }
        }
        t
    }
    /// Skip the first-order start next time: the field is already close.
    pub fn keep_going(&mut self) { self.warm = true }
    /// March to rest: `watch` gives totals that must stop changing, each checked against its own size.
    pub fn settle(&mut self, tol: f64, max_steps: usize, par: bool, stop: Option<&AtomicBool>, watch: &dyn Fn(&Self) -> Vec<f64>) -> Settled {
        let mut last: Vec<f64> = vec![];
        let (every, sweeps) = (3, self.sweeps);
        let (mut calm, mut change, mut top) = (0, f64::MAX, self.cfl);
        let mut best = f64::MAX;
        for s in 1..=max_steps {
            self.first_order = !self.warm && s <= 20;
            let ramp = if self.warm { 20. * 1.3f64.powi(s as i32) } else if s <= 20 { 1. * 1.3f64.powi(s as i32) } else { 5. * 1.3f64.powi(s as i32 - 20) };
            let r = self.step(ramp.min(top), s % every == 0 || s <= 60, sweeps, par);
            if !r.is_finite() { return Settled { steps: s, change: f64::NAN, converged: false } }
            // At every step: on a fine grid ten of them take a second or more.
            if stop.is_some_and(|x| x.load(Relaxed)) { return Settled { steps: s, change, converged: false } }
            if s % 10 == 0 {
                let t = watch(self);
                let mass: f64 = [Side::Inlet, Side::Exit, Side::Free, Side::Jet].iter().map(|k| self.through(*k)[0]).sum();
                let scale = self.through(Side::Inlet)[0].abs();
                change = if last.is_empty() { f64::MAX } else { t.iter().zip(&last).map(|(a, b)| ((a - b) / a.abs().max(1e-300)).abs()).fold(0., f64::max) }.max((mass / scale).abs());
                if std::env::var_os("CRUCIBLE_TRACE").is_some() && s % 10 == 0 { eprintln!("  {} cells, step {s}: rms {r:.1e}, change {change:.1e}, mass {:.1e}, cfl {:.0}", self.w.len(), mass / scale, ramp.min(top)) }
                last = t;
                if std::env::var_os("CRUCIBLE_WORST").is_some() && s % 100 == 0 {
                    let mut v: Vec<(f64, usize)> = (0..self.w.len()).map(|c| { let g = 0.5 * self.mesh.of[c].iter().map(|k| self.lam[*k as usize]).sum::<f64>(); (self.res[c][0].abs() / (g * self.w[c][0]), c) }).collect();
                    v.sort_by(|a, b| b.0.total_cmp(&a.0));
                    for (r, c) in &v[..6] { eprintln!("    cell {} {} at {:.4?}: {r:.1e} {:.4?}", c / self.mesh.nj.max(1), c % self.mesh.nj.max(1), self.mesh.centers[*c], self.w[*c]) }
                }
                // A step too long for the limiter can circle the answer without reaching it: shorten it when progress stalls.
                if s % 60 == 0 { if change > 0.7 * best && top > 2. { top *= 0.5 } best = best.min(change); }
                calm = if change < tol && s > 30 { calm + 1 } else { 0 };
                if calm >= 2 { return Settled { steps: s, change, converged: true } }
            }
        }
        Settled { steps: max_steps, change, converged: false }
    }
}

/// A hot gas in local equilibrium: density, speeds along z and r, internal energy, and the share that came from the surroundings.
pub struct HotGas<'a> { pub table: &'a Table }
pub type W5 = [f64; 5];
impl Medium<5> for HotGas<'_> {
    #[inline(always)]
    fn conserved(&self, w: &W5) -> W5 { [w[0], w[0] * w[1], w[0] * w[2], w[0] * (w[3] + 0.5 * (w[1] * w[1] + w[2] * w[2])), w[0] * w[4]] }
    #[inline(always)]
    fn primitive(&self, u: &W5) -> W5 { let (a, b) = (u[1] / u[0], u[2] / u[0]); [u[0], a, b, u[3] / u[0] - 0.5 * (a * a + b * b), u[4] / u[0]] }
    #[inline(always)]
    fn wave(&self, w: &W5, _: usize) -> f64 { self.table.p_a(w[0], w[3]).1 }
    #[inline(always)]
    fn speed(&self, w: &W5, n: [f64; 2], _: usize) -> f64 { (w[1] * n[0] + w[2] * n[1]).abs() + self.table.p_a(w[0], w[3]).1 }
    #[inline(always)]
    fn mirror(&self, w: &W5, n: [f64; 2]) -> W5 { let un = w[1] * n[0] + w[2] * n[1]; [w[0], w[1] - 2. * un * n[0], w[2] - 2. * un * n[1], w[3], w[4]] }
    #[inline(always)]
    fn ring(&self, w: &W5, _: usize) -> W5 { [0., 0., self.table.p_a(w[0], w[3]).0, 0., 0.] }
    #[inline(always)]
    fn admissible(&self, w: &W5) -> bool { w[0] > 0. && self.table.holds(w[3]) }
    #[inline(always)]
    fn room(&self, w: &W5) -> f64 { (w[3] - self.table.e0).max(0.) }
    /// HLLC (Toro, Spruce and Speares 1994).
    #[inline(always)]
    fn flux(&self, l: &W5, r: &W5, n: [f64; 2], _: usize) -> W5 {
        let ((pl, al), (pr, ar)) = (self.table.p_a(l[0], l[3]), self.table.p_a(r[0], r[3]));
        let (ul, ur) = (l[1] * n[0] + l[2] * n[1], r[1] * n[0] + r[2] * n[1]);
        let (um, am) = (0.5 * (ul + ur), 0.5 * (al + ar));
        let (sl, sr) = ((ul - al).min(um - am), (ur + ar).max(um + am));
        let (ml, mr) = (l[0] * (sl - ul), r[0] * (sr - ur));
        let sm = (pr - pl + ml * ul - mr * ur) / (ml - mr);
        let (w, u, p, s, left) = if sm >= 0. { (l, ul, pl, sl, true) } else { (r, ur, pr, sr, false) };
        let en = w[0] * (w[3] + 0.5 * (w[1] * w[1] + w[2] * w[2]));
        let m = w[0] * u;
        let mut f = [m, m * w[1] + p * n[0], m * w[2] + p * n[1], (en + p) * u, 0.];
        if (left && s < 0.) || (!left && s > 0.) {
            let c = w[0] * (s - u) / (s - sm);
            let d = sm - u;
            f[0] += s * (c - w[0]);
            f[1] += s * (c * (w[1] + d * n[0]) - w[0] * w[1]);
            f[2] += s * (c * (w[2] + d * n[1]) - w[0] * w[2]);
            f[3] += s * (c * (en / w[0] + d * (sm + p / (w[0] * (s - u)))) - en);
        }
        f[4] = f[0] * if f[0] >= 0. { l[4] } else { r[4] };
        f
    }
}

impl HotGas<'_> {
    /// The flux of one state on its own.
    #[inline(always)]
    fn physical(&self, w: &W5, n: [f64; 2]) -> W5 {
        let (p, _) = self.table.p_a(w[0], w[3]);
        let un = w[1] * n[0] + w[2] * n[1];
        let m = w[0] * un;
        [m, m * w[1] + p * n[0], m * w[2] + p * n[1], m * (w[3] + 0.5 * (w[1] * w[1] + w[2] * w[2])) + p * un, m * w[4]]
    }
}

/// What a gas engine is surrounded by: a reservoir upstream, solid walls, and gas at rest at a set pressure outside.
pub fn surroundings<'a>(gas: &'a HotGas<'a>, res: &'a Isentrope, outside: W5) -> Boundary<'a, 5> {
    Box::new(move |f, w, cell| match f.side {
        Side::Body | Side::Shell | Side::Axis => gas.flux(w, &gas.mirror(w, f.n), f.n, 0),
        Side::Inlet => {
            let (rho, u, p) = arriving(gas, res, cell, f.n);
            [-rho * u, rho * u * u * f.n[0] + p * f.n[0], rho * u * u * f.n[1] + p * f.n[1], -rho * u * res.h0, 0.]
        }
        Side::Jet => gas.physical(&released(gas, w, f.n, gas.table.p_a(outside[0], outside[3]).0), f.n),
        Side::Exit => {
            // Faster than sound nothing can be felt from outside; slower, the outside pressure takes over in proportion.
            let (p, a) = gas.table.p_a(w[0], w[3]);
            let m = (w[1] * f.n[0] + w[2] * f.n[1]) / a;
            if m >= 1. { return gas.physical(w, f.n) }
            let out = gas.table.p_a(outside[0], outside[3]).0;
            gas.physical(&released(gas, w, f.n, out + (p - out) * m.max(0.).powi(2)), f.n)
        }
        _ => gas.flux(w, &outside, f.n, 0),
    })
}

/// The state at a free edge held at pressure `p`: reached from the cell's own by a sound wave moving outward.
pub fn released(gas: &HotGas, w: &W5, n: [f64; 2], p: f64) -> W5 {
    let (q, a) = gas.table.p_a(w[0], w[3]);
    // Along an isentrope d rho = dp / a^2 and d e = p d rho / rho^2, integrated with a constant exponent.
    let g = a * a * w[0] / q;
    let x = (p / q).clamp(0.05, 20.);
    let rho = w[0] * x.powf(1. / g);
    let e = w[3] + q / w[0] * (x.powf((g - 1.) / g) - 1.) / (g - 1.);
    let du = 2. * a / (g - 1.) * (1. - x.powf((g - 1.) / (2. * g)));
    [rho, w[1] + du * n[0], w[2] + du * n[1], e.max(gas.table.e0), w[4]]
}

/// Move the free edge of `region` (its outer rail after point `lip`) to where the gas beside it is heading. Returns the largest
/// change of direction, in radians. `first` is the region as first guessed: the jet may not leave its scale by more than ten times.
pub fn follow_jet(f: &mut Flow<5, HotGas>, region: &mut crate::region::Region, first: &crate::region::Region, lip: usize, p: f64, relax: f64) -> f64 {
    let last = region.outer.len() - 1;
    let heads: Vec<(f64, f64)> = f.mesh.faces.iter().filter(|q| q.side == Side::Jet).map(|q| {
        let w = released(f.medium, &f.w[q.l as usize], q.n, p);
        let i = q.l as usize / f.mesh.nj;
        (0.5 * (f.mesh.t[i] + f.mesh.t[i + 1]) * last as f64, w[2].atan2(w[1]))
    }).collect();
    if heads.len() < 2 { return 0. } // no free edge worth moving
    let mut worst = 0f64;
    let old = region.outer.clone();
    for k in lip..last {
        let x = k as f64 + 0.5;
        let j = heads.partition_point(|h| h.0 < x).clamp(1, heads.len() - 1);
        let (a, b) = (heads[j - 1], heads[j]);
        let want = a.1 + ((x - a.0) / (b.0 - a.0)).clamp(0., 1.) * (b.1 - a.1);
        let d = [old[k + 1][0] - old[k][0], old[k + 1][1] - old[k][1]];
        let now = d[1].atan2(d[0]);
        worst = worst.max((want - now).abs());
        let th = now + relax * (want - now);
        // Each edge point slides along its own grid line, which keeps the lines from crossing.
        let (t, from, body) = ([th.cos(), th.sin()], region.outer[k], region.inner[k + 1]);
        let q = [old[k + 1][0] - body[0], old[k + 1][1] - body[1]];
        let l = (q[0] * q[0] + q[1] * q[1]).sqrt();
        let q = [q[0] / l, q[1] / l];
        let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
        let w = cross([from[0] - body[0], from[1] - body[1]], t) / cross(q, t);
        let was = { let (a, b) = (first.inner[k + 1], first.outer[k + 1]); ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt() };
        let w = if w.is_finite() { w.clamp(0.5 * l, 2. * l).clamp(0.1 * was, 10. * was) } else { l };
        region.outer[k + 1] = [body[0] + w * q[0], body[1] + w * q[1]];
    }
    region.fit(&mut f.mesh);
    worst
}

/// Reservoir inflow: the state lies on the chamber isentrope and on the sound wave leaving the first cell, p_b - p = rho a (u_b - u).
/// Taking the cell's pressure alone would overreact by 1/Mach and oscillate. Returns density, speed inward and pressure.
pub fn arriving(gas: &HotGas, res: &Isentrope, c: &W5, n: [f64; 2]) -> (f64, f64, f64) {
    let (p, a) = gas.table.p_a(c[0], c[3]);
    let inward = -(c[1] * n[0] + c[2] * n[1]);
    let z = c[0] * a;
    let (mut lo, mut hi) = (0.5 * res.p0, res.p0);
    let mut x = p.clamp(lo, res.p0 * (1. - 1e-6));
    let mut out = (c[0], 0., x);
    for _ in 0..30 {
        let (rho, u, _, _) = res.at(x);
        out = (rho, u, x);
        let f = x - p - z * (u - inward);
        if f > 0. { hi = x } else { lo = x }
        if f.abs() < 1e-11 * res.p0 { break }
        let k = x - f / (1. + z / (rho * u.max(1e-6)));
        x = if k > lo && k < hi { k } else { 0.5 * (lo + hi) };
    }
    out
}
