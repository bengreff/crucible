//! The space the gas flows through, between an inner and an outer edge.
//!
//! A bell is the space between the axis and one wall. A plug nozzle is the space between the plug and the shroud, and past the
//! shroud's lip between the plug and the open surroundings. Both are the same thing to the solver: two rails and what each is.
use crate::{contour::Contour, mesh::*};

#[derive(Clone, Debug)]
pub struct Region {
    /// Matching points along the inner and outer edge, densely sampled from inlet to exit.
    pub inner: Vec<[f64; 2]>,
    pub outer: Vec<[f64; 2]>,
    /// What lies beyond each edge between points k and k + 1.
    pub sides: Vec<[Side; 2]>,
    /// Points where a grid line must stand: the throat, a lip, a corner. First and last included.
    pub pins: Vec<usize>,
    pub throat: usize,
    pub planar: bool,
}

impl Region {
    /// The inside of a conventional chamber and nozzle.
    pub fn bell(c: &Contour) -> Self {
        let zt = c.throat().0;
        let mut at: Vec<f64> = vec![];
        for (a, b) in [(c.inlet().0, zt), (zt, c.exit().0)] {
            if !at.is_empty() { at.pop(); }
            at.extend((0..=2000).map(|k| a + (b - a) * k as f64 / 2000.));
        }
        let n = at.len();
        Self { inner: at.iter().map(|z| [*z, 0.]).collect(), outer: at.iter().map(|z| [*z, c.radius(*z)]).collect(), sides: vec![[Side::Axis, Side::Shell]; n - 1], pins: vec![0, 2000, n - 1], throat: 2000, planar: false }
    }
    /// Area of the ring between the edges at point `k`, measured square to the flow there [m^2].
    pub fn area(&self, k: usize) -> f64 {
        let (a, b) = (self.inner[k], self.outer[k]);
        let l = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
        if self.planar { l } else { std::f64::consts::PI * l * (a[1] + b[1]) }
    }
    /// Stations for a mesh `nj` cells across, each `aspect` cell widths long, as positions among the sampled points.
    fn stations(&self, nj: usize, aspect: f64) -> Vec<f64> {
        let step = |k: usize| {
            let d = |r: &[[f64; 2]]| ((r[k + 1][0] - r[k][0]).powi(2) + (r[k + 1][1] - r[k][1]).powi(2)).sqrt();
            let w = |k: usize| ((self.inner[k][0] - self.outer[k][0]).powi(2) + (self.inner[k][1] - self.outer[k][1]).powi(2)).sqrt();
            0.5 * (d(&self.inner) + d(&self.outer)) / (0.5 * (w(k) + w(k + 1)))
        };
        // Pins too close together for a cell of ordinary length between them count as one.
        let span = |a: usize, b: usize| (a..b).map(step).sum::<f64>() * nj as f64 / aspect;
        let mut pins = vec![0];
        let last = *self.pins.last().unwrap();
        for p in &self.pins[1..] { if *p == last || (span(*pins.last().unwrap(), *p) > 0.7 && span(*p, last) > 0.7) { pins.push(*p) } }
        let mut out = vec![0.];
        for q in pins.windows(2) {
            let mut acc = vec![0.];
            for k in q[0]..q[1] { acc.push(acc.last().unwrap() + step(k)) }
            let all = *acc.last().unwrap();
            // A passage that all but closes would ask for cells without end.
            assert!(all.is_finite() && all / aspect < 60., "the passage closes up: {:.0} widths long", all);
            let n = ((all * nj as f64 / aspect).ceil() as usize).max(if pins.len() < 4 { 4 } else { 1 });
            for i in 1..=n {
                let x = all * i as f64 / n as f64;
                let k = acc.partition_point(|y| *y < x).clamp(1, acc.len() - 1);
                out.push(if i == n { q[1] as f64 } else { q[0] as f64 + k as f64 - 1. + (x - acc[k - 1]) / (acc[k] - acc[k - 1]) });
            }
        }
        out
    }
    /// Cut the region into cells, `nj` across.
    pub fn mesh(&self, nj: usize, aspect: f64) -> Mesh { self.mesh_on(&self.stations(nj, aspect), nj) }
    /// The same with the stations given, so that a slightly changed region gets cell for cell the same mesh.
    pub fn mesh_like(&self, other: &Mesh) -> Mesh {
        let last = (self.inner.len() - 1) as f64;
        self.mesh_on(&other.t.iter().map(|t| t * last).collect::<Vec<_>>(), other.nj)
    }
    /// The edges at stations `st`, given as positions among the sampled points.
    fn rails(&self, st: &[f64]) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        let last = self.inner.len() - 1;
        let at = |r: &[[f64; 2]], x: f64| { let k = (x as usize).min(last - 1); let f = x - k as f64; [r[k][0] + f * (r[k + 1][0] - r[k][0]), r[k][1] + f * (r[k + 1][1] - r[k][1])] };
        st.iter().map(|x| (at(&self.inner, *x), at(&self.outer, *x))).unzip()
    }
    fn mesh_on(&self, st: &[f64], nj: usize) -> Mesh {
        let last = self.inner.len() - 1;
        let (a, b) = self.rails(st);
        let eta: Vec<f64> = (0..=nj).map(|j| j as f64 / nj as f64).collect();
        let side = |w: usize, i: usize| self.sides[((0.5 * (st[i] + st[i + 1])) as usize).min(last - 1)][w];
        Mesh::between(&a, &b, &eta, st.iter().map(|x| x / last as f64).collect(), self.planar, &side)
    }
    /// Fit an existing mesh to this region.
    pub fn fit(&self, m: &mut Mesh) {
        let last = (self.inner.len() - 1) as f64;
        let (a, b) = self.rails(&m.t.iter().map(|t| t * last).collect::<Vec<_>>());
        m.stretch(&a, &b);
    }
    /// The region left to the flow when each solid edge carries a layer of displacement thickness `d(t)`, t being the station's
    /// place from 0 at the inlet to 1 at the exit. Points move along the grid lines, so meshes on the two regions match.
    pub fn displaced(&self, inner: &dyn Fn(f64) -> f64, outer: &dyn Fn(f64) -> f64) -> Region {
        let n = self.inner.len();
        let mut o = self.clone();
        for k in 0..n {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
            let t = k as f64 / (n - 1) as f64;
            let line = [self.outer[k][0] - self.inner[k][0], self.outer[k][1] - self.inner[k][1]];
            let len = (line[0] * line[0] + line[1] * line[1]).sqrt();
            let along = [line[0] / len, line[1] / len];
            let shift = |rail: &[[f64; 2]], out: &mut Vec<[f64; 2]>, d: f64, sign: f64| {
                let e = [rail[b][0] - rail[a][0], rail[b][1] - rail[a][1]];
                let l = (e[0] * e[0] + e[1] * e[1]).sqrt();
                // How squarely the grid line meets the edge.
                let square = ((e[0] * along[1] - e[1] * along[0]) / l).abs().max(0.3);
                let m = sign * (d / square).min(0.3 * len);
                out[k] = [rail[k][0] + m * along[0], rail[k][1] + m * along[1]];
            };
            let side = self.sides[k.min(n - 2)];
            if side[0] != Side::Axis {
                // Around a thin body the layer piles up outward, and where a cold wall makes it denser than the flow the body shrinks, at most
                // to the axis.
                let (e, r) = ([self.inner[b][0] - self.inner[a][0], self.inner[b][1] - self.inner[a][1]], self.inner[k][1]);
                let c = (e[0] / (e[0] * e[0] + e[1] * e[1]).sqrt()).max(0.05);
                let to = (r * r + 2. * inner(t) * c).max((1e-4 * self.outer[k][1]).powi(2)).sqrt();
                shift(&self.inner, &mut o.inner, (to - r) / c, 1.);
                o.inner[k][1] = o.inner[k][1].max(1e-4 * self.outer[k][1]);
            }
            shift(&self.outer, &mut o.outer, outer(t), -1.);
        }
        o
    }
    /// Area the engine closes off, seen along the axis: what the surroundings push on [m^2].
    pub fn closing_area(&self) -> f64 {
        let r = |k: usize, i: usize| self.sides[i][k];
        let mut lip = self.outer.len() - 1;
        while lip > 0 && matches!(r(1, lip - 1), Side::Free | Side::Jet) { lip -= 1 }
        if self.planar { self.outer[lip][1] } else { std::f64::consts::PI * self.outer[lip][1].powi(2) }
    }
    /// Radius of the flat end of a cut-off body, zero for a full point or a bell.
    pub fn base_radius(&self) -> f64 { if self.sides.last().unwrap()[0] == Side::Body { self.inner.last().unwrap()[1] } else { 0. } }
}

fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] { [a[0] - b[0], a[1] - b[1]] }
fn len(a: [f64; 2]) -> f64 { (a[0] * a[0] + a[1] * a[1]).sqrt() }

/// Points evenly spaced along a chain of straight lines.
pub fn even(p: &[[f64; 2]], n: usize) -> Vec<[f64; 2]> {
    let mut s = vec![0.];
    for q in p.windows(2) { s.push(s.last().unwrap() + len(sub(q[1], q[0]))) }
    let all = *s.last().unwrap();
    (0..=n).map(|i| {
        let x = all * i as f64 / n as f64;
        let k = s.partition_point(|y| *y < x).clamp(1, s.len() - 1);
        let f = (x - s[k - 1]) / (s[k] - s[k - 1]).max(1e-300);
        let (a, b) = (p[k - 1], p[k]);
        [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])]
    }).collect()
}
/// A chain of straight lines with its inner corners replaced by arcs of radius `r`, smaller where a side is too short to hold them.
pub fn rounded(p: &[[f64; 2]], r: f64) -> Vec<[f64; 2]> {
    let mut o = vec![p[0]];
    for q in p.windows(3) {
        let (u, v) = (sub(q[1], q[0]), sub(q[2], q[1]));
        let (lu, lv) = (len(u), len(v));
        let turn = (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]);
        let cut = (r * (0.5 * turn.abs()).tan()).min(0.45 * lu).min(0.45 * lv);
        let (a, b) = ([q[1][0] - u[0] / lu * cut, q[1][1] - u[1] / lu * cut], [q[1][0] + v[0] / lv * cut, q[1][1] + v[1] / lv * cut]);
        // A conic through both ends, tangent to both sides: an arc to within a hair for the turns met here.
        let w = (0.5 * turn).cos();
        for k in 0..=24 {
            let t = k as f64 / 24.;
            let (x, y, z) = ((1. - t) * (1. - t), 2. * w * t * (1. - t), t * t);
            o.push(std::array::from_fn(|i| (x * a[i] + y * q[1][i] + z * b[i]) / (x + y + z)));
        }
    }
    o.push(*p.last().unwrap());
    o
}
/// Match an inner and an outer wall, both given from upstream to downstream, into the duct between them up to the outer wall's end
/// (its lip). Each connecting line meets both walls at the same angle. Returns the matching points, where the passage is narrowest,
/// and what is left of the inner wall beyond the lip.
pub fn duct(inner: &[[f64; 2]], outer: &[[f64; 2]]) -> (Vec<[f64; 2]>, Vec<[f64; 2]>, usize, Vec<[f64; 2]>) {
    let n = 4000;
    let (a, b) = (even(inner, n), even(outer, n));
    let way = |p: &[[f64; 2]], k: usize| { let (i, j) = (k.saturating_sub(12), (k + 12).min(n)); let d = sub(p[j], p[i]); let l = len(d); [d[0] / l, d[1] / l] };
    let skew = |i: usize, k: usize| { let d = sub(b[k], a[i]); let l = len(d); let (s, t) = (way(&a, i), way(&b, k)); (d[0] * (s[0] + t[0]) + d[1] * (s[1] + t[1])) / l };
    // At the lip: the nearest place where the angles match, searched outward from the closest point.
    let near = (0..=n).min_by(|x, y| len(sub(b[n], a[*x])).total_cmp(&len(sub(b[n], a[*y])))).unwrap();
    let start = (0..n).filter(|i| skew(*i, n) >= 0. && skew(i + 1, n) < 0.).min_by_key(|i| i.abs_diff(near)).unwrap_or(near);
    let mut pairs = vec![(start, n)];
    let mut i = start;
    for k in (0..n).rev() {
        while i > 0 && skew(i, k) < 0. { i -= 1 }
        if i == 0 { break }
        pairs.push((i, k));
    }
    pairs.reverse();
    // The match can stand still and then jump at a bend: smooth it, keeping both ends.
    let mut s: Vec<f64> = pairs.iter().map(|p| p.0 as f64).collect();
    for _ in 0..400 { let o = s.clone(); for k in 1..s.len() - 1 { s[k] = 0.25 * o[k - 1] + 0.5 * o[k] + 0.25 * o[k + 1] } }
    let on = |x: f64| { let k = (x as usize).min(n - 1); let f = x - k as f64; [a[k][0] + f * (a[k + 1][0] - a[k][0]), a[k][1] + f * (a[k + 1][1] - a[k][1])] };
    let x: Vec<[f64; 2]> = s.iter().map(|x| on(*x)).collect();
    let y: Vec<[f64; 2]> = pairs.iter().map(|p| b[p.1]).collect();
    let gap = |k: usize| len(sub(y[k], x[k])) * (x[k][1] + y[k][1]);
    let throat = (0..x.len()).min_by(|p, q| gap(*p).total_cmp(&gap(*q))).unwrap();
    let beyond = std::iter::once(*x.last().unwrap()).chain(a[start + 1..].iter().copied()).collect();
    (x, y, throat, beyond)
}
