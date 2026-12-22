//! Any flow region as a mesh of four-sided cells.
//!
//! The solver sees only cells and the faces between them, so nothing in it knows whether the region is a bell, an annular
//! plug nozzle or a magnetic coil's bore. Each face remembers the two cells on either side of it along its grid line, which is
//! what a second-order scheme needs.
use std::collections::HashMap;

/// "No cell there", and "mirror of the cell itself across the axis".
pub const NONE: u32 = u32::MAX;
pub const AXIS: u32 = u32::MAX - 1;

/// What lies on the far side of a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Side {
    /// Another cell.
    Cell,
    /// Gas (or plasma) enters here from a reservoir.
    Inlet,
    /// The flow leaves here: the defined boundary of the calculation.
    Exit,
    /// The axis of symmetry (no area).
    Axis,
    /// A solid wall on the inner side (a plug, spike or pintle) and on the outer side (chamber and nozzle).
    Body,
    Shell,
    /// Open to the surroundings: gas may leave anywhere, outside gas may enter.
    Free,
    /// The edge of a free jet: held at the outside pressure, and moved until no gas crosses it.
    Jet,
}

#[derive(Clone, Copy, Debug)]
pub struct Face {
    pub l: u32,
    pub r: u32,
    /// The next cells along the grid line, behind `l` and behind `r`.
    pub ll: u32,
    pub rr: u32,
    /// Unit normal from l to r, as (z, r).
    pub n: [f64; 2],
    /// Area per radian around the axis, or per unit depth when planar.
    pub s: f64,
    pub side: Side,
    pub mid: [f64; 2],
    /// Distances: ll to l, l to the face, the face to r, r to rr.
    pub d: [f64; 4],
    /// Its place in the mesh's list.
    pub number: u32,
}

#[derive(Clone, Debug)]
pub struct Mesh {
    /// Cells along the flow and across it, when the mesh is one block (cell index i * nj + j, node index i * (nj + 1) + j).
    pub ni: usize,
    pub nj: usize,
    pub planar: bool,
    pub nodes: Vec<[f64; 2]>,
    pub cells: Vec<[u32; 4]>,
    pub faces: Vec<Face>,
    /// The four faces of each cell, and each face's edge number in its two cells.
    pub of: Vec<[u32; 4]>,
    at: Vec<[u8; 2]>,
    pub centers: Vec<[f64; 2]>,
    /// Volume per radian (or per unit depth), and area in the (z, r) plane.
    pub vol: Vec<f64>,
    pub plan: Vec<f64>,
    /// Position of each station along the flow, 0 to 1: the same place in every refinement of one engine.
    pub t: Vec<f64>,
    /// Share of the way across, 0 to 1, of each grid line.
    pub eta: Vec<f64>,
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

impl Mesh {
    fn ladder(inner: &[[f64; 2]], outer: &[[f64; 2]], eta: &[f64]) -> Vec<[f64; 2]> {
        inner.iter().zip(outer).flat_map(|(a, b)| eta.iter().map(move |e| [a[0] + e * (b[0] - a[0]), a[1] + e * (b[1] - a[1])])).collect()
    }
    /// The same block between moved rails.
    pub fn stretch(&mut self, inner: &[[f64; 2]], outer: &[[f64; 2]]) { let n = Self::ladder(inner, outer, &self.eta); self.reshape(n) }
    /// One block between two rails: station i runs from `inner[i]` to `outer[i]`, cut at the shares `eta`. `side(which, i)` names
    /// what lies beyond the edge between stations i and i + 1: `which` is 0 for the inner rail and 1 for the outer.
    pub fn between(inner: &[[f64; 2]], outer: &[[f64; 2]], eta: &[f64], t: Vec<f64>, planar: bool, side: &dyn Fn(usize, usize) -> Side) -> Self {
        let (ni, nj) = (inner.len() - 1, eta.len() - 1);
        let nodes = Self::ladder(inner, outer, eta);
        let id = |i: usize, j: usize| (i * (nj + 1) + j) as u32;
        // Counterclockwise in the (z, r) plane: back, right... that is, along the flow, outward, back, inward.
        let cells: Vec<[u32; 4]> = (0..ni).flat_map(|i| (0..nj).map(move |j| [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)])).collect();
        let edge = |a: u32, b: u32| {
            let (ia, ib) = (a as usize / (nj + 1), b as usize / (nj + 1));
            if ia == ib { if ia == 0 { Side::Inlet } else { Side::Exit } } else { side(if (a as usize).is_multiple_of(nj + 1) { 0 } else { 1 }, ia.min(ib)) }
        };
        let mut m = Self::new(nodes, cells, planar, &edge);
        (m.ni, m.nj, m.t, m.eta) = (ni, nj, t, eta.to_vec());
        m
    }
    /// Any set of four-sided cells (nodes counterclockwise); `edge(a, b)` names the side beyond an edge that only one cell has.
    pub fn new(nodes: Vec<[f64; 2]>, cells: Vec<[u32; 4]>, planar: bool, edge: &dyn Fn(u32, u32) -> Side) -> Self {
        // Faces, with the edge number each one has in its two cells.
        let mut seen: HashMap<(u32, u32), usize> = HashMap::with_capacity(2 * cells.len());
        let mut faces: Vec<Face> = Vec::with_capacity(2 * cells.len());
        let mut of = vec![[0u32; 4]; cells.len()];
        let mut at: Vec<[u8; 2]> = Vec::with_capacity(2 * cells.len());
        for (k, c) in cells.iter().enumerate() {
            for e in 0..4 {
                let (a, b) = (c[e], c[(e + 1) % 4]);
                let key = (a.min(b), a.max(b));
                if let Some(f) = seen.get(&key) {
                    faces[*f].r = k as u32;
                    faces[*f].side = Side::Cell;
                    at[*f][1] = e as u8;
                    of[k][e] = *f as u32;
                    continue;
                }
                seen.insert(key, faces.len());
                of[k][e] = faces.len() as u32;
                at.push([e as u8, 0]);
                faces.push(Face { l: k as u32, r: NONE, ll: NONE, rr: NONE, n: [0.; 2], s: 0., side: edge(a, b), mid: [0.; 2], d: [0.; 4], number: faces.len() as u32 });
            }
        }
        // The cell beyond `k`, going straight away from its edge `e`.
        let beyond = |faces: &[Face], k: u32, e: u8| {
            let f = &faces[of[k as usize][(e as usize + 2) % 4] as usize];
            match f.side { Side::Cell => if f.l == k { f.r } else { f.l }, Side::Axis => AXIS, _ => NONE }
        };
        for f in 0..faces.len() {
            faces[f].ll = beyond(&faces, faces[f].l, at[f][0]);
            if faces[f].r != NONE { faces[f].rr = beyond(&faces, faces[f].r, at[f][1]) }
        }
        let mut m = Self { ni: 0, nj: 0, planar, nodes: vec![], cells, faces, of, at, centers: vec![], vol: vec![], plan: vec![], t: vec![], eta: vec![] };
        m.reshape(nodes);
        m
    }
    /// Move the nodes, keeping what is joined to what.
    pub fn reshape(&mut self, nodes: Vec<[f64; 2]>) {
        self.nodes = nodes;
        let p = |k: u32| self.nodes[k as usize];
        (self.centers, self.vol, self.plan) = (vec![], vec![], vec![]);
        for c in &self.cells {
            let (mut a, mut cz, mut cr) = (0., 0., 0.);
            for k in 0..4 {
                let (q, w) = (p(c[k]), p(c[(k + 1) % 4]));
                let x = q[0] * w[1] - w[0] * q[1];
                a += 0.5 * x;
                cz += (q[0] + w[0]) * x / 6.;
                cr += (q[1] + w[1]) * x / 6.;
            }
            assert!(a > 0., "a mesh cell is folded over at {:?}", p(c[0]));
            self.centers.push([cz / a, cr / a]);
            self.plan.push(a);
            self.vol.push(if self.planar { a } else { cr });
        }
        for f in 0..self.faces.len() {
            let (x, e) = (self.faces[f], self.at[f]);
            let c = self.cells[x.l as usize];
            let (q, w) = (p(c[e[0] as usize]), p(c[(e[0] as usize + 1) % 4]));
            let len = dist(q, w);
            let mid = [0.5 * (q[0] + w[0]), 0.5 * (q[1] + w[1])];
            // Where the grid line goes on to, behind cell k seen from its edge e.
            let far = |k: u32, e: u8, o: u32| match o {
                AXIS => { let c = self.centers[k as usize]; [c[0], -c[1]] }
                NONE => { let c = self.cells[k as usize]; let (a, b) = (p(c[(e as usize + 2) % 4]), p(c[(e as usize + 3) % 4])); [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])] }
                o => self.centers[o as usize],
            };
            let cl = self.centers[x.l as usize];
            let mut d = [dist(far(x.l, e[0], x.ll), cl), dist(cl, mid), 0., 0.];
            if x.r != NONE { let cr = self.centers[x.r as usize]; (d[2], d[3]) = (dist(mid, cr), dist(cr, far(x.r, e[1], x.rr))) }
            let y = &mut self.faces[f];
            y.n = if len > 0. { [(w[1] - q[1]) / len, (q[0] - w[0]) / len] } else { [0., 0.] };
            y.s = if self.planar { len } else { len * mid[1] };
            (y.mid, y.d) = (mid, d);
        }
    }
    /// The full circle, or unit depth: turns per-radian sums into totals.
    pub fn turn(&self) -> f64 {
        if self.planar { 1. } else { 2. * std::f64::consts::PI }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// A closed surface has no net area vector, except the ring term that the pressure on its sides balances.
    #[test]
    fn cells_close() {
        let a: Vec<[f64; 2]> = (0..=6).map(|i| [i as f64 * 0.3, 0.2 + 0.05 * (i as f64).sin()]).collect();
        let b: Vec<[f64; 2]> = (0..=6).map(|i| [i as f64 * 0.32 + 0.1, 1. + 0.1 * (i as f64).cos()]).collect();
        let eta: Vec<f64> = (0..=5).map(|j| (j as f64 / 5.).powf(1.2)).collect();
        for planar in [false, true] {
            let m = Mesh::between(&a, &b, &eta, vec![], planar, &|w, _| if w == 0 { Side::Body } else { Side::Shell });
            assert_eq!(m.faces.len(), 6 * 5 * 2 + 6 + 5);
            for k in 0..m.cells.len() {
                let mut sum = [0.; 2];
                for f in m.of[k] {
                    let f = &m.faces[f as usize];
                    let sg = if f.l as usize == k { 1. } else { -1. };
                    sum = [sum[0] + sg * f.n[0] * f.s, sum[1] + sg * f.n[1] * f.s];
                }
                assert!(sum[0].abs() < 1e-14 && (sum[1] - if planar { 0. } else { m.plan[k] }).abs() < 1e-14, "{sum:?}");
            }
            // Pappus: the volume between the rails, by the divergence theorem over the outside alone.
            let v: f64 = m.faces.iter().filter(|f| f.side != Side::Cell).map(|f| f.s * f.n[0] * f.mid[0]).sum::<f64>();
            let total: f64 = m.vol.iter().sum();
            assert!((v / total - 1.).abs() < 0.02, "{v} {total}");
        }
    }
}
