//! The engine in three dimensions: the solved 2-D section spun around the axis, cut open, colored by any quantity.
use bevy::{asset::RenderAssetUsages, mesh::{Indices, PrimitiveTopology}, prelude::*};
use crucible::engine::{Field, Outcome};
use std::f32::consts::PI;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Shown { Temperature, Mach, Pressure, Speed }
impl Shown {
    pub const ALL: [Shown; 4] = [Shown::Temperature, Shown::Mach, Shown::Pressure, Shown::Speed];
    pub fn name(self) -> &'static str {
        match self { Shown::Temperature => "Temperature (K)", Shown::Mach => "Mach number", Shown::Pressure => "Pressure (bar, log scale)", Shown::Speed => "Speed (m/s)" }
    }
    pub fn of(self, c: &[f64; 6]) -> f64 {
        match self { Shown::Temperature => c[4], Shown::Mach => c[5], Shown::Pressure => (c[3] / 1e5).max(1e-6).log10(), Shown::Speed => c[1].hypot(c[2]) }
    }
    pub fn label(self, v: f64) -> String {
        match self { Shown::Pressure => { let p = 10f64.powf(v); if p >= 10. { format!("{p:.0}") } else { format!("{p:.2}") } } Shown::Mach => format!("{v:.1}"), _ => format!("{v:.0}") }
    }
    pub fn range(self, f: &Field) -> (f64, f64) {
        let (a, b) = f.cells.iter().map(|c| self.of(c)).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
        (a, b.max(a + 1e-9))
    }
}

/// Dark violet through red to pale yellow, evenly spaced in lightness (sampled from the inferno map).
const MAP: [[f32; 3]; 9] = [[0.001, 0.000, 0.014], [0.122, 0.047, 0.283], [0.317, 0.071, 0.485], [0.513, 0.148, 0.508], [0.716, 0.215, 0.475], [0.903, 0.320, 0.388], [0.982, 0.534, 0.260], [0.990, 0.770, 0.300], [0.988, 0.998, 0.645]];
pub fn color(x: f64) -> [f32; 3] {
    let y = (x.clamp(0., 1.) * 8.) as f32;
    let i = (y as usize).min(7);
    let f = y - i as f32;
    std::array::from_fn(|k| MAP[i][k] + f * (MAP[i + 1][k] - MAP[i][k]))
}
fn linear(c: [f32; 3]) -> [f32; 4] {
    let l = Color::srgb(c[0], c[1], c[2]).to_linear();
    [l.red, l.green, l.blue, 1.]
}

/// The opening faces the camera: this many radians of wall are removed, centered on +z.
const CUT: f32 = 1.9;
/// Scene units per meter, and the axial center, so every engine fills the view.
pub fn scale(f: &Field) -> (f32, f64) {
    let l = f.z[f.nz] - f.z[0];
    let r = f.rw.iter().copied().fold(0., f64::max);
    ((6. / l.max(2.4 * r)) as f32, 0.5 * (f.z[0] + f.z[f.nz]))
}
fn on(a: f32, x: f32, r: f32) -> [f32; 3] {
    [x, r * a.cos(), r * a.sin()]
}
fn mesh(pos: Vec<[f32; 3]>, nor: Vec<[f32; 3]>, col: Vec<[f32; 4]>, idx: Vec<u32>) -> Mesh {
    Mesh::new(PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD)
        .with_inserted_attribute(Mesh::ATTRIBUTE_POSITION, pos)
        .with_inserted_attribute(Mesh::ATTRIBUTE_NORMAL, nor)
        .with_inserted_attribute(Mesh::ATTRIBUTE_COLOR, col)
        .with_inserted_indices(Indices::U32(idx))
}

/// Inner and outer wall with thickness, over the part of the circle that is not cut away.
pub fn wall(o: &Outcome) -> Mesh {
    let f = &o.field;
    let (s, zc) = scale(f);
    let t = 0.035 * f.rw.iter().copied().fold(0., f64::max) as f32 * s;
    let (a0, a1) = (PI / 2. + CUT / 2., PI / 2. + 2. * PI - CUT / 2.);
    let m = 72;
    let (mut p, mut n, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    let q_max = o.layer.iter().map(|l| l.q).fold(1e-9, f64::max);
    for side in 0..2 {
        let base = p.len() as u32;
        for i in 0..=f.nz {
            let (a, b) = (i.saturating_sub(1), (i + 1).min(f.nz));
            let slope = ((f.rw[b] - f.rw[a]) / (f.z[b] - f.z[a])) as f32;
            let l = (1. + slope * slope).sqrt();
            // The outside is bare metal; the inside glows with the heat the wall receives.
            let q = if o.layer.is_empty() { 0. } else { (o.layer[i.min(f.nz - 1)].q / q_max).max(0.) };
            let shade = if side == 0 { let k = color(0.25 + 0.6 * q); [0.55 * k[0] + 0.1, 0.55 * k[1] + 0.1, 0.55 * k[2] + 0.1] } else { [0.42, 0.44, 0.47] };
            for k in 0..=m {
                let a = a0 + (a1 - a0) * k as f32 / m as f32;
                let r = f.rw[i] as f32 * s + side as f32 * t;
                p.push(on(a, (f.z[i] - zc) as f32 * s, r));
                let g = if side == 0 { -1. } else { 1. };
                n.push([-slope / l * g, a.cos() / l * g, a.sin() / l * g]);
                c.push(linear(shade));
            }
        }
        let w = m as u32 + 1;
        for i in 0..f.nz as u32 { for k in 0..m as u32 { let q = base + i * w + k; ix.extend([q, q + 1, q + w, q + 1, q + w + 1, q + w]); } }
    }
    // Close the two cut edges and the rims so the wall reads as solid.
    for a in [a0, a1] {
        let base = p.len() as u32;
        for i in 0..=f.nz { for k in 0..2 { p.push(on(a, (f.z[i] - zc) as f32 * s, f.rw[i] as f32 * s + k as f32 * t)); n.push([0., -a.sin(), a.cos()]); c.push(linear([0.62, 0.64, 0.68])); } }
        for i in 0..f.nz as u32 { let q = base + 2 * i; ix.extend([q, q + 1, q + 2, q + 1, q + 3, q + 2]); }
    }
    mesh(p, n, c, ix)
}

/// The solved field on the two cut faces.
pub fn section(f: &Field, shown: Shown) -> Mesh {
    let (s, zc) = scale(f);
    let (lo, hi) = shown.range(f);
    // Values at grid corners, averaged from the cells around them, so the picture is smooth but adds nothing.
    let nr = f.nr;
    let corner = |i: usize, j: usize| {
        let (mut v, mut w) = (0., 0.);
        for (di, dj) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            if i + di >= 1 && i + di <= f.nz && j + dj >= 1 && j + dj <= nr { v += shown.of(&f.cells[(i + di - 1) * nr + j + dj - 1]); w += 1.; }
        }
        v / w
    };
    let (mut p, mut n, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    for a in [PI / 2. + CUT / 2., PI / 2. - CUT / 2.] {
        let base = p.len() as u32;
        for i in 0..=f.nz { for j in 0..=nr {
            p.push(on(a, (f.z[i] - zc) as f32 * s, (f.rw[i] * j as f64 / nr as f64) as f32 * s));
            n.push([0., 0., 1.]);
            c.push(linear(color((corner(i, j) - lo) / (hi - lo))));
        } }
        let w = nr as u32 + 1;
        for i in 0..f.nz as u32 { for j in 0..nr as u32 { let q = base + i * w + j; ix.extend([q, q + 1, q + w, q + 1, q + w + 1, q + w]); } }
    }
    mesh(p, n, c, ix)
}

/// Tracers carried by the solved velocity on the cut faces.
#[derive(Resource, Default)]
pub struct Tracers { pub at: Vec<(f64, f64, bool)>, pub seed: u32 }
impl Tracers {
    fn rand(&mut self) -> f64 { self.seed = self.seed.wrapping_mul(1664525).wrapping_add(1013904223); self.seed as f64 / u32::MAX as f64 }
    pub fn reset(&mut self, f: &Field) {
        self.seed = 7;
        self.at = (0..260).map(|k| { let z = f.z[0] + (f.z[f.nz] - f.z[0]) * self.rand(); (z, self.rand().sqrt(), k % 2 == 0) }).collect();
    }
    pub fn step(&mut self, f: &Field, dt: f64, gizmos: &mut Gizmos) {
        let (s, zc) = scale(f);
        let u_max = f.cells.iter().map(|c| c[1]).fold(1., f64::max);
        let length = f.z[f.nz] - f.z[0];
        for k in 0..self.at.len() {
            let (z, q, up) = self.at[k];
            let i = f.z.partition_point(|x| *x <= z).clamp(1, f.nz) - 1;
            let c = &f.cells[i * f.nr + ((q * f.nr as f64) as usize).min(f.nr - 1)];
            // Shown at a fixed fraction of the exit speed: one crossing takes a few seconds, and relative speeds are true.
            let next = z + c[1] / u_max * length * 0.45 * dt;
            let r = |z: f64| { let i = f.z.partition_point(|x| *x <= z).clamp(1, f.nz); let t = (z - f.z[i - 1]) / (f.z[i] - f.z[i - 1]); (f.rw[i - 1] + t * (f.rw[i] - f.rw[i - 1])) * q };
            let a = if up { PI / 2. + CUT / 2. - 0.012 } else { PI / 2. - CUT / 2. + 0.012 };
            let tail = (z - c[1] / u_max * length * 0.02).max(f.z[0]);
            let e = |z: f64| Vec3::from(on(a, (z - zc) as f32 * s, r(z) as f32 * s));
            gizmos.line(e(tail), e(z), Color::srgba(1., 1., 1., 0.55));
            self.at[k] = if next < f.z[f.nz] { (next, q, up) } else { (f.z[0], self.rand().sqrt(), up) };
        }
    }
}
