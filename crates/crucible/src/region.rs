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
        let mut out = vec![0.];
        for q in self.pins.windows(2) {
            let mut acc = vec![0.];
            for k in q[0]..q[1] { acc.push(acc.last().unwrap() + step(k)) }
            let all = *acc.last().unwrap();
            let n = ((all * nj as f64 / aspect).ceil() as usize).max(4);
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
            if side[0] != Side::Axis { shift(&self.inner, &mut o.inner, inner(t), 1.) }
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
