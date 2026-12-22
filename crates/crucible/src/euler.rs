//! Steady axisymmetric flow of the working gas through the engine, without friction.
//!
//! Finite volumes on a wall-fitted grid, second-order reconstruction (van Albada), HLLC fluxes, two-stage local time stepping.
//! The scheme conserves mass, momentum and energy exactly, so thrust from the exit plane equals thrust from the walls.
use crate::{contour::Contour, table::Isentrope, table::Table};
use rayon::prelude::*;
use std::f64::consts::PI;

pub type V4 = [f64; 4];

#[derive(Clone)]
pub struct Grid {
    pub nz: usize,
    pub nr: usize,
    pub z: Vec<f64>,
    pub rw: Vec<f64>,
}

impl Grid {
    /// `nr` cells across; planes spaced in proportion to the local radius, `aspect` cell widths long, with one plane at the throat.
    pub fn new(c: &Contour, nr: usize, aspect: f64) -> Self {
        let (z0, zt, z1) = (c.inlet().0, c.throat().0, c.exit().0);
        let side = |a: f64, b: f64| {
            let m = 4000;
            let mut acc = vec![0.; m + 1];
            for k in 0..m {
                let z = a + (b - a) * (k as f64 + 0.5) / m as f64;
                acc[k + 1] = acc[k] + (b - a) / m as f64 / c.radius(z);
            }
            let n = ((acc[m] * nr as f64 / aspect).ceil() as usize).max(4);
            (0..=n)
                .map(|i| {
                    let t = acc[m] * i as f64 / n as f64;
                    let k = acc.partition_point(|x| *x < t).clamp(1, m);
                    a + (b - a) * (k as f64 - 1. + (t - acc[k - 1]) / (acc[k] - acc[k - 1])) / m as f64
                })
                .collect::<Vec<_>>()
        };
        let mut z = side(z0, zt);
        z.pop();
        z.extend(side(zt, z1));
        let rw: Vec<f64> = z.iter().map(|z| c.radius(*z)).collect();
        Self { nz: z.len() - 1, nr, z, rw }
    }
    /// Radius of grid line j at plane i.
    #[inline(always)]
    pub fn r(&self, i: usize, j: usize) -> f64 {
        self.rw[i] * j as f64 / self.nr as f64
    }
    pub fn center(&self, i: usize, j: usize) -> (f64, f64) {
        (0.5 * (self.z[i] + self.z[i + 1]), 0.25 * (self.r(i, j) + self.r(i, j + 1) + self.r(i + 1, j) + self.r(i + 1, j + 1)))
    }
}

pub struct Flow<'a> {
    pub grid: Grid,
    pub gas: &'a Table,
    pub res: &'a Isentrope,
    /// rho, u_z, u_r, e per cell; index i * nr + j.
    pub w: Vec<V4>,
    pa: Vec<[f64; 2]>,
    work: Work,
    /// Set while the start-up transient is washed out.
    pub first_order: bool,
    /// Started from another solution, so no first-order start-up is needed.
    warm: bool,
}
#[derive(Default)]
struct Work {
    sz: Vec<V4>,
    sr: Vec<V4>,
    fz: Vec<V4>,
    w0: Vec<V4>,
    out: Vec<V4>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Totals {
    pub mdot: f64,
    /// Vacuum thrust from the exit plane [N].
    pub thrust: f64,
    /// Area-mean static pressure at the inlet plane [Pa].
    pub p_inlet: f64,
    pub mdot_in: f64,
}

#[inline(always)]
fn limited(a: f64, b: f64) -> f64 {
    let s = a * b;
    if s <= 0. { 0. } else { s * (a + b) / (a * a + b * b) }
}
#[inline(always)]
fn face(g: &Table, c: &V4, s: &V4, h: f64) -> V4 {
    let f = [c[0] + h * s[0], c[1] + h * s[1], c[2] + h * s[2], c[3] + h * s[3]];
    // Extrapolating past half the cell's density, or out of the gas table, falls back to the cell's own value.
    if f[0] < 0.5 * c[0] || f[0] > 2. * c[0] || f[3] < g.e0 { *c } else { f }
}

/// HLLC flux through a face with unit normal (nx, ny).
#[inline(always)]
fn hllc(g: &Table, l: &V4, r: &V4, nx: f64, ny: f64) -> V4 {
    let (pl, al) = g.p_a(l[0], l[3]);
    let (pr, ar) = g.p_a(r[0], r[3]);
    let (ul, ur) = (l[1] * nx + l[2] * ny, r[1] * nx + r[2] * ny);
    let (um, am) = (0.5 * (ul + ur), 0.5 * (al + ar));
    let sl = (ul - al).min(um - am);
    let sr = (ur + ar).max(um + am);
    let ml = l[0] * (sl - ul);
    let mr = r[0] * (sr - ur);
    let sm = (pr - pl + ml * ul - mr * ur) / (ml - mr);
    let (w, u, p, s, left) = if sm >= 0. { (l, ul, pl, sl, true) } else { (r, ur, pr, sr, false) };
    let en = w[0] * (w[3] + 0.5 * (w[1] * w[1] + w[2] * w[2]));
    let m = w[0] * u;
    let mut f = [m, m * w[1] + p * nx, m * w[2] + p * ny, (en + p) * u];
    if (left && s < 0.) || (!left && s > 0.) {
        let c = w[0] * (s - u) / (s - sm);
        let d = sm - u;
        f[0] += s * (c - w[0]);
        f[1] += s * (c * (w[1] + d * nx) - w[0] * w[1]);
        f[2] += s * (c * (w[2] + d * ny) - w[0] * w[2]);
        f[3] += s * (c * (en / w[0] + d * (sm + p / (w[0] * (s - u)))) - en);
    }
    f
}

impl<'a> Flow<'a> {
    pub fn new(grid: Grid, gas: &'a Table, res: &'a Isentrope) -> Self {
        let (nz, nr) = (grid.nz, grid.nr);
        let rt = grid.rw.iter().copied().fold(f64::MAX, f64::min);
        let it = (0..=nz).find(|i| grid.rw[*i] == rt).unwrap();
        let mut w = Vec::with_capacity(nz * nr);
        for i in 0..nz {
            let rm = 0.5 * (grid.rw[i] + grid.rw[i + 1]);
            let p = res.p_at_area((rm / rt).powi(2).max(1.0001), i >= it);
            let (rho, u, _, _) = res.at(p);
            let slope = (grid.rw[i + 1] - grid.rw[i]) / (grid.z[i + 1] - grid.z[i]);
            for j in 0..nr {
                let sl = slope * (j as f64 + 0.5) / nr as f64;
                let uz = u / (1. + sl * sl).sqrt();
                w.push([rho, uz, uz * sl, res.h0 - 0.5 * u * u - p / rho]);
            }
        }
        let mut f = Self { first_order: false, warm: false, pa: vec![[0.; 2]; w.len()], work: Work { sz: vec![[0.; 4]; w.len()], sr: vec![[0.; 4]; w.len()], fz: vec![[0.; 4]; (nz + 1) * nr], w0: w.clone(), out: Vec::new() }, w, grid, gas, res };
        f.refresh(0..nz);
        f
    }
    /// Start from another solution on any grid of (nearly) the same engine, by bilinear interpolation between cell centers.
    pub fn restart_from(&mut self, other: &Flow) {
        let (g, o) = (&self.grid, &other.grid);
        let zc = |g: &Grid, i: usize| 0.5 * (g.z[i] + g.z[i + 1]);
        let mut i0 = 0;
        for i in 0..g.nz {
            let z = zc(g, i);
            while i0 + 2 < o.nz && zc(o, i0 + 1) < z {
                i0 += 1;
            }
            let fz = ((z - zc(o, i0)) / (zc(o, i0 + 1) - zc(o, i0))).clamp(0., 1.);
            for j in 0..g.nr {
                let y = (j as f64 + 0.5) / g.nr as f64 * o.nr as f64 - 0.5;
                let j0 = (y.max(0.) as usize).min(o.nr - 2);
                let fr = (y - j0 as f64).clamp(0., 1.);
                for q in 0..4 {
                    let at = |i: usize, j: usize| other.w[i * o.nr + j][q];
                    self.w[i * g.nr + j][q] = (1. - fz) * ((1. - fr) * at(i0, j0) + fr * at(i0, j0 + 1)) + fz * ((1. - fr) * at(i0 + 1, j0) + fr * at(i0 + 1, j0 + 1));
                }
            }
        }
        self.warm = true;
        self.refresh(0..self.grid.nz);
    }
    fn refresh(&mut self, planes: std::ops::Range<usize>) {
        let nr = self.grid.nr;
        for k in planes.start * nr..planes.end * nr {
            let (p, a) = self.gas.p_a(self.w[k][0], self.w[k][3]);
            self.pa[k] = [p, a];
        }
    }

    /// Reservoir inflow: the boundary state lies on the chamber isentrope and on the outgoing sound wave from the first cell,
    /// p_b - p = rho a (u_b - u). Taking the cell's pressure alone would overreact by 1/Mach and oscillate.
    fn inlet_state(&self, j: usize) -> (f64, f64, f64) {
        let c = &self.w[j];
        let [p, a] = self.pa[j];
        let z = c[0] * a;
        let (mut lo, mut hi) = (0.5 * self.res.p0, self.res.p0);
        let mut x = p.clamp(lo, self.res.p0 * (1. - 1e-6));
        let mut out = (c[0], 0., x);
        for _ in 0..30 {
            let (rho, u, _, _) = self.res.at(x);
            out = (rho, u, x);
            let f = x - p - z * (u - c[1]);
            if f > 0. { hi = x } else { lo = x }
            if f.abs() < 1e-11 * self.res.p0 {
                break;
            }
            let n = x - f / (1. + z / (rho * u.max(1e-6)));
            x = if n > lo && n < hi { n } else { 0.5 * (lo + hi) };
        }
        out
    }
    fn inlet_flux(&self, j: usize) -> V4 {
        let (rho, u, p) = self.inlet_state(j);
        [rho * u, rho * u * u + p, 0., rho * u * self.res.h0]
    }
    #[inline(always)]
    pub fn exit_flux(&self, j: usize) -> V4 {
        let (nr, nz) = (self.grid.nr, self.grid.nz);
        let (c, b) = (&self.w[(nz - 1) * nr + j], &self.w[(nz - 2) * nr + j]);
        let (hc, hb) = (self.grid.z[nz] - self.grid.z[nz - 1], self.grid.z[nz - 1] - self.grid.z[nz - 2]);
        let x = hc / (hc + hb);
        let f = [c[0] + x * (c[0] - b[0]), c[1] + x * (c[1] - b[1]), c[2] + x * (c[2] - b[2]), c[3] + x * (c[3] - b[3])];
        let f = if f[0] > 0.5 * c[0] && f[3] > self.gas.e0 { f } else { *c };
        hllc(self.gas, &f, &f, 1., 0.)
    }

    /// One stage on planes `lo..hi`: w <- blend * w0 + (1 - blend) * (w + dt R). Planes outside are held.
    fn stage(&mut self, lo: usize, hi: usize, cfl: f64, blend: f64, par: bool) {
        let first_order = self.first_order;
        let (nz, nr) = (self.grid.nz, self.grid.nr);
        let mut work = std::mem::take(&mut self.work);
        let me = &*self;
        let (g, w) = (&me.grid, &me.w);
        let threads = if par { 4 } else { usize::MAX };
        let (s0, s1) = (lo.saturating_sub(1), (hi + 1).min(nz));
        work.sz[s0 * nr..s1 * nr].par_chunks_mut(nr).zip(work.sr[s0 * nr..s1 * nr].par_chunks_mut(nr)).enumerate().with_min_len(threads).for_each(|(q, (sz, sr))| {
            let i = s0 + q;
            for j in 0..nr {
                if first_order {
                    (sz[j], sr[j]) = ([0.; 4], [0.; 4]);
                    continue;
                }
                let c = &w[i * nr + j];
                if i == 0 || i == nz - 1 {
                    sz[j] = [0.; 4];
                } else {
                    let (a, b) = (&w[(i - 1) * nr + j], &w[(i + 1) * nr + j]);
                    for k in 0..4 {
                        sz[j][k] = limited(c[k] - a[k], b[k] - c[k]);
                    }
                }
                let mut a = if j == 0 { *c } else { w[i * nr + j - 1] };
                if j == 0 {
                    a[2] = -c[2];
                }
                if j == nr - 1 {
                    for k in 0..4 {
                        sr[j][k] = c[k] - a[k];
                    }
                } else {
                    let b = &w[i * nr + j + 1];
                    for k in 0..4 {
                        sr[j][k] = limited(c[k] - a[k], b[k] - c[k]);
                    }
                }
            }
        });
        let (sz, sr) = (&work.sz, &work.sr);
        work.fz[lo * nr..(hi + 1) * nr].par_chunks_mut(nr).enumerate().with_min_len(threads).for_each(|(q, f)| {
            let i = lo + q;
            for j in 0..nr {
                f[j] = if i == 0 {
                    me.inlet_flux(j)
                } else if i == nz {
                    me.exit_flux(j)
                } else {
                    // Distances from each cell center to the shared plane, so stretched grids stay second order.
                    let (a, b) = ((i - 1) * nr + j, i * nr + j);
                    hllc(me.gas, &face(me.gas, &w[a], &sz[a], 0.5), &face(me.gas, &w[b], &sz[b], -0.5), 1., 0.)
                };
            }
        });
        let fz = &work.fz;
        let w0 = &work.w0;
        let mut out = std::mem::take(&mut work.out);
        out.resize((hi - lo) * nr, [0.; 4]);
        out.par_chunks_mut(nr).enumerate().with_min_len(threads).for_each(|(q, o)| {
            let i = lo + q;
            let dz = g.z[i + 1] - g.z[i];
            let (ra, rb) = (g.rw[i] / nr as f64, g.rw[i + 1] / nr as f64);
            let mut below = [0.; 4]; // flux * area through grid line j (zero on the axis)
            for j in 0..nr {
                let k = i * nr + j;
                let c = &me.w[k];
                let (b0, b1, t0, t1) = (ra * j as f64, rb * j as f64, ra * (j + 1) as f64, rb * (j + 1) as f64);
                let (dr, l) = (t1 - t0, (dz * dz + (t1 - t0) * (t1 - t0)).sqrt());
                let (nx, ny) = (-dr / l, dz / l);
                let inside = face(me.gas, c, &sr[k], 0.5);
                let f = if j == nr - 1 {
                    let un = inside[1] * nx + inside[2] * ny;
                    let mirror = [inside[0], inside[1] - 2. * un * nx, inside[2] - 2. * un * ny, inside[3]];
                    hllc(me.gas, &inside, &mirror, nx, ny)
                } else {
                    hllc(me.gas, &inside, &face(me.gas, &me.w[k + 1], &sr[k + 1], -0.5), nx, ny)
                };
                let at = l * 0.5 * (t0 + t1);
                let above = [f[0] * at, f[1] * at, f[2] * at, f[3] * at];
                let (a0, a1) = (0.5 * (t0 * t0 - b0 * b0), 0.5 * (t1 * t1 - b1 * b1));
                let vol = dz * ((t0 * t0 + t0 * t1 + t1 * t1) - (b0 * b0 + b0 * b1 + b1 * b1)) / 6.;
                let plan = dz * 0.5 * ((t0 + t1) - (b0 + b1));
                let [p, a] = me.pa[k];
                let (l0, l1) = (&fz[k], &fz[k + nr]);
                let slope = (t1 - t0) / dz;
                let dt = cfl / ((c[1].abs() + a) / dz + ((c[2] - c[1] * slope).abs() + a * (1. + slope * slope).sqrt()) / (0.5 * ((t0 + t1) - (b0 + b1))));
                let cons = |q: &V4| [q[0], q[0] * q[1], q[0] * q[2], q[0] * (q[3] + 0.5 * (q[1] * q[1] + q[2] * q[2]))];
                let (u, u0) = (cons(c), cons(&w0[k]));
                let mut n = [0.; 4];
                for m in 0..4 {
                    let mut res = a0 * l0[m] - a1 * l1[m] + below[m] - above[m];
                    if m == 2 {
                        res += p * plan;
                    }
                    n[m] = blend * u0[m] + (1. - blend) * (u[m] + dt / vol * res);
                }
                let (v, x) = (n[1] / n[0], n[2] / n[0]);
                o[j] = [n[0], v, x, n[3] / n[0] - 0.5 * (v * v + x * x)];
                below = above;
            }
        });
        self.w[lo * nr..hi * nr].copy_from_slice(&out);
        let gas = self.gas;
        self.pa[lo * nr..hi * nr].par_chunks_mut(nr).zip(out.par_chunks(nr)).with_min_len(threads).for_each(|(pa, o)| {
            for j in 0..nr {
                let (p, a) = gas.p_a(o[j][0], o[j][3]);
                pa[j] = [p, a];
            }
        });
        work.out = out;
        self.work = work;
    }

    /// One two-stage step on planes lo..hi. Returns the largest relative density change.
    pub fn step(&mut self, lo: usize, hi: usize, cfl: f64, par: bool) -> f64 {
        let nr = self.grid.nr;
        self.work.w0[lo * nr..hi * nr].copy_from_slice(&self.w[lo * nr..hi * nr]);
        self.stage(lo, hi, cfl, 0., par);
        self.stage(lo, hi, cfl, 0.5, par);
        let mut big: f64 = 0.;
        for k in lo * nr..hi * nr {
            big = big.max((self.w[k][0] / self.work.w0[k][0] - 1.).abs());
        }
        big
    }

    pub fn totals(&self) -> Totals {
        let (g, nr) = (&self.grid, self.grid.nr);
        let mut t = Totals::default();
        let mut area = 0.;
        for j in 0..nr {
            let a0 = PI * (g.r(0, j + 1).powi(2) - g.r(0, j).powi(2));
            let a1 = PI * (g.r(g.nz, j + 1).powi(2) - g.r(g.nz, j).powi(2));
            let (i, e) = (self.inlet_flux(j), self.exit_flux(j));
            t.mdot_in += a0 * i[0];
            t.p_inlet += a0 * self.inlet_state(j).2;
            area += a0;
            t.mdot += a1 * e[0];
            t.thrust += a1 * e[1];
        }
        t.p_inlet /= area;
        t
    }

    /// March to steady state. Returns (steps, final relative change in thrust and mass flow per 100 steps, converged).
    pub fn solve(&mut self, tol: f64, max_steps: usize, par: bool, stop: Option<&std::sync::atomic::AtomicBool>) -> (usize, f64, bool) {
        let mut last = Totals { thrust: 1., mdot: 1., ..Default::default() };
        let mut change = f64::MAX;
        let mut calm = 0;
        let mut cut = 1.;
        let block = 100;
        for s in 1..=max_steps {
            self.first_order = !self.warm && s <= 300;
            let cfl = if s <= 100 { 0.4 } else { 0.8 * cut };
            self.step(0, self.grid.nz, cfl, par);
            if s % block == 0 {
                if stop.is_some_and(|x| x.load(std::sync::atomic::Ordering::Relaxed)) { return (s, change, false) }
                let t = self.totals();
                let still = (t.thrust / last.thrust - 1.).abs().max((t.mdot / last.mdot - 1.).abs());
                change = still.max((t.mdot / t.mdot_in - 1.).abs());
                // Two ways of never settling, both cured by a shorter step: at rest without mass balancing (the step's two stages cancel
                // each other in some cell without either being zero), and a small endless wobble. Both come from very cold cells.
                if change >= tol && cut > 0.15 && (still < 0.01 * tol || (s >= 8000 && s % 4000 == 0)) { cut *= 0.6; }
                if std::env::var_os("CRUCIBLE_TRACE").is_some() && s > 3000 && s % 1000 == 0 {
                    eprintln!("  nr {} step {s}: thrust {:+.1e}, flow {:+.1e}, out over in {:+.1e}", self.grid.nr, t.thrust / last.thrust - 1., t.mdot / last.mdot - 1., t.mdot / t.mdot_in - 1.);
                }
                last = t;
                calm = if change < tol { calm + 1 } else { 0 };
                if calm >= 2 {
                    return (s, change, true);
                }
                if !change.is_finite() {
                    return (s, change, false);
                }
            }
        }
        (max_steps, change, false)
    }
    pub fn pressure(&self, i: usize, j: usize) -> f64 {
        self.pa[i * self.grid.nr + j][0]
    }
}
