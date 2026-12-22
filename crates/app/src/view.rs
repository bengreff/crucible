//! Drawing the solved flow: flat, or spun around the axis and cut open.
use bevy::{asset::{embedded_asset, RenderAssetUsages}, mesh::{Indices, PrimitiveTopology}, prelude::*, render::render_resource::{AsBindGroup, Extent3d, ShaderType, TextureDimension, TextureFormat}, shader::ShaderRef};
use crucible::engine::Outcome;
use std::{f32::consts::PI, sync::Arc};

/// The grid a picture lives on: planes, wall radius, and ring edges as a share of it.
#[derive(Debug, Default, PartialEq)]
pub struct Net { pub z: Vec<f64>, pub rw: Vec<f64>, pub s: Vec<f64> }
/// One picture of the flow, whichever solver made it. Cells as `crucible_live::Snapshot`.
#[derive(Clone, Debug)]
pub struct Frame { pub net: Arc<Net>, pub cells: Arc<Vec<[f32; 12]>> }
impl Frame {
    pub fn steady(o: &Outcome) -> Self {
        let f = &o.field;
        let cells = f.cells.iter().map(|c| { let v = c[1].hypot(c[2]); [c[0], c[1], c[2], c[3], 0., 0., 0., 0., c[4], if c[5] > 0. { v / c[5] } else { 1. }, 0., 0.].map(|v| v as f32) }).collect();
        Frame { net: Arc::new(Net { z: f.z.clone(), rw: f.rw.clone(), s: (0..=f.nr).map(|j| j as f64 / f.nr as f64).collect() }), cells: Arc::new(cells) }
    }
    pub fn nz(&self) -> usize { self.net.z.len() - 1 }
    pub fn nr(&self) -> usize { self.net.s.len() - 1 }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Shown { Schlieren, Temperature, Mach, Pressure, Speed, Mixture, Air }
impl Shown {
    pub const ALL: [Shown; 7] = [Shown::Schlieren, Shown::Temperature, Shown::Mach, Shown::Pressure, Shown::Speed, Shown::Mixture, Shown::Air];
    pub fn name(self) -> &'static str {
        match self { Shown::Schlieren => "Shocks (density gradient)", Shown::Temperature => "Temperature (K)", Shown::Mach => "Mach number", Shown::Pressure => "Pressure (bar, log scale)", Shown::Speed => "Speed (m/s)", Shown::Mixture => "Mixture (% fuel)", Shown::Air => "Outside air (%)" }
    }
    pub fn of(self, c: &[f32; 12]) -> f32 {
        let v = c[1].hypot(c[2]);
        match self { Shown::Schlieren | Shown::Temperature => c[8], Shown::Mach => v / c[9], Shown::Pressure => (c[3] / 1e5).max(1e-6).log10(), Shown::Speed => v, Shown::Mixture => 100. * c[5], Shown::Air => 100. * c[6] }
    }
    pub fn label(self, v: f32) -> String {
        match self { Shown::Pressure => { let p = 10f32.powf(v); if p >= 10. { format!("{p:.0}") } else { format!("{p:.2}") } } Shown::Mach | Shown::Mixture => format!("{v:.1}"), _ => format!("{v:.0}") }
    }
    /// The range that leaves out half a percent at each end, so one stray cell does not wash out the picture.
    pub fn range(self, f: &Frame) -> (f32, f32) {
        let step = (f.cells.len() / 20000).max(1);
        let mut v: Vec<f32> = f.cells.iter().step_by(step).map(|c| self.of(c)).filter(|v| v.is_finite()).collect();
        if v.is_empty() { return (0., 1.) }
        v.sort_by(f32::total_cmp);
        let (a, b) = (v[v.len() / 200], v[v.len() - 1 - v.len() / 200]);
        (a, b.max(a + 1e-6 + 1e-4 * a.abs()))
    }
}

/// The same color scale as the shader's, for the legend.
const MAP: [[f32; 3]; 9] = [[0.001, 0.000, 0.014], [0.122, 0.047, 0.283], [0.317, 0.071, 0.485], [0.513, 0.148, 0.508], [0.716, 0.215, 0.475], [0.903, 0.320, 0.388], [0.982, 0.534, 0.260], [0.990, 0.770, 0.300], [0.988, 0.998, 0.645]];
pub fn color(x: f32) -> [f32; 3] {
    let y = x.clamp(0., 1.) * 8.;
    let i = (y as usize).min(7);
    let f = y - i as f32;
    std::array::from_fn(|k| MAP[i][k] + f * (MAP[i + 1][k] - MAP[i][k]))
}

#[derive(Clone, Copy, Default, Debug, ShaderType, Reflect)]
pub struct Look { pub lo: f32, pub hi: f32, pub gain: f32, pub schlieren: f32 }
#[derive(Asset, AsBindGroup, Reflect, Debug, Clone)]
pub struct FlowMaterial {
    #[uniform(0)]
    pub look: Look,
    #[texture(1, sample_type = "float", filterable = false)]
    pub cells: Handle<Image>,
}
impl Material for FlowMaterial {
    fn vertex_shader() -> ShaderRef { "embedded://crucible_app/flow.wgsl".into() }
    fn fragment_shader() -> ShaderRef { "embedded://crucible_app/flow.wgsl".into() }
    fn specialize(_: &bevy::pbr::MaterialPipeline, d: &mut bevy::render::render_resource::RenderPipelineDescriptor, layout: &bevy::mesh::MeshVertexBufferLayoutRef, _: bevy::pbr::MaterialPipelineKey<Self>) -> Result<(), bevy::render::render_resource::SpecializedMeshPipelineError> {
        d.primitive.cull_mode = None;
        d.vertex.buffers = vec![layout.0.get_layout(&[Mesh::ATTRIBUTE_POSITION.at_shader_location(0), Mesh::ATTRIBUTE_UV_0.at_shader_location(2), Mesh::ATTRIBUTE_COLOR.at_shader_location(5)])?];
        Ok(())
    }
}
pub struct FlowPlugin;
impl Plugin for FlowPlugin {
    fn build(&self, app: &mut App) {
        embedded_asset!(app, "flow.wgsl");
        app.add_plugins(MaterialPlugin::<FlowMaterial>::default());
    }
}
pub fn image(f: &Frame, shown: Shown) -> Image {
    let (nz, nr) = (f.nz(), f.nr());
    let mut d = vec![0u8; 8 * nz * nr];
    for (i, plane) in f.cells.chunks_exact(nr).enumerate() {
        for (j, c) in plane.iter().enumerate() {
            let k = 8 * (j * nz + i);
            d[k..k + 4].copy_from_slice(&shown.of(c).to_le_bytes());
            d[k + 4..k + 8].copy_from_slice(&c[0].max(1e-12).ln().to_le_bytes());
        }
    }
    Image::new(Extent3d { width: nz as u32, height: nr as u32, depth_or_array_layers: 1 }, TextureDimension::D2, d, TextureFormat::Rg32Float, RenderAssetUsages::RENDER_WORLD)
}
/// A gain that shows weak waves and strong shocks together: from the typical density gradient of the picture itself.
pub fn gain(f: &Frame) -> f32 {
    let (nz, nr) = (f.nz(), f.nr());
    let step = (nz * nr / 20000).max(1);
    let l = |k: usize| f.cells[k][0].max(1e-12).ln();
    let mut v: Vec<f32> = (nr..(nz - 1) * nr).step_by(step).filter(|k| k % nr + 1 < nr && k % nr > 0).map(|k| {
        let (i, j) = (k / nr, k % nr);
        let (dz, dr) = (f.net.z[i + 1] - f.net.z[i], (f.net.s[j + 1] - f.net.s[j]) * f.net.rw[i]);
        ((l(k + nr) - l(k - nr)) / (2. * dz as f32)).hypot((l(k + 1) - l(k - 1)) / (2. * dr as f32))
    }).filter(|v| v.is_finite()).collect();
    if v.is_empty() { return 1. }
    v.sort_by(f32::total_cmp);
    0.9 / v[v.len() * 85 / 100].max(1e-6)
}

/// The opening faces the camera: this many radians of wall are removed, centered on +z.
const CUT: f32 = 1.9;
/// Scene units per meter, and the axial center, so every engine fills the view.
pub fn scale(n: &Net) -> (f32, f64) {
    let (a, b) = (n.z[0], n.z[n.z.len() - 1]);
    let r = n.rw.iter().copied().fold(0., f64::max);
    ((6. / (b - a).max(2.4 * r)) as f32, 0.5 * (a + b))
}
fn on(a: f32, x: f32, r: f32) -> [f32; 3] { [x, r * a.cos(), r * a.sin()] }
fn mesh(pos: Vec<[f32; 3]>, nor: Vec<[f32; 3]>, col: Vec<[f32; 4]>, idx: Vec<u32>) -> Mesh {
    Mesh::new(PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD).with_inserted_attribute(Mesh::ATTRIBUTE_POSITION, pos).with_inserted_attribute(Mesh::ATTRIBUTE_NORMAL, nor).with_inserted_attribute(Mesh::ATTRIBUTE_COLOR, col).with_inserted_indices(Indices::U32(idx))
}
fn linear(c: [f32; 3]) -> [f32; 4] { let l = Color::srgb(c[0], c[1], c[2]).to_linear(); [l.red, l.green, l.blue, 1.] }
/// Angles of the two cut faces: straight up and down when flat.
fn faces(flat: bool) -> [f32; 2] { if flat { [0., PI] } else { [PI / 2. + CUT / 2., PI / 2. - CUT / 2.] } }
fn thickness(n: &Net) -> f32 { 0.035 * n.rw.iter().copied().fold(0., f64::max) as f32 * scale(n).0 }

/// The wall: a shell with the front cut away, or just its two edges when flat.
pub fn wall(n: &Net, flat: bool) -> Mesh {
    let nz = n.z.len() - 1;
    let (s, zc) = scale(n);
    let t = thickness(n);
    let x = |i: usize| (n.z[i] - zc) as f32 * s;
    let (mut p, mut q, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    let [a1, a0] = faces(flat);
    if !flat {
        let (a0, a1, m) = (a1, a0 + 2. * PI, 72);
        for side in 0..2 {
            let base = p.len() as u32;
            for i in 0..=nz {
                let (a, b) = (i.saturating_sub(1), (i + 1).min(nz));
                let slope = ((n.rw[b] - n.rw[a]) / (n.z[b] - n.z[a])) as f32;
                let l = (1. + slope * slope).sqrt();
                for k in 0..=m {
                    let a = a0 + (a1 - a0) * k as f32 / m as f32;
                    let g = if side == 0 { -1. } else { 1. };
                    p.push(on(a, x(i), n.rw[i] as f32 * s + side as f32 * t));
                    q.push([-slope / l * g, a.cos() / l * g, a.sin() / l * g]);
                    c.push(linear([0.42, 0.44, 0.47]));
                }
            }
            let w = m as u32 + 1;
            for i in 0..nz as u32 { for k in 0..m as u32 { let v = base + i * w + k; ix.extend([v, v + 1, v + w, v + 1, v + w + 1, v + w]); } }
        }
    }
    for a in [a0, a1] {
        // The metal's cut edge, and the injector plate closing the front.
        let base = p.len() as u32;
        for i in 0..=nz { for k in 0..2 { p.push(on(a, x(i), n.rw[i] as f32 * s + k as f32 * t)); q.push([0., -a.sin(), a.cos()]); c.push(linear([0.34, 0.36, 0.41])); } }
        for i in 0..nz as u32 { let v = base + 2 * i; ix.extend([v, v + 1, v + 2, v + 1, v + 3, v + 2]); }
        let base = p.len() as u32;
        for (xx, r) in [(x(0) - t, 0.), (x(0), 0.), (x(0) - t, n.rw[0] as f32 * s + t), (x(0), n.rw[0] as f32 * s + t)] { p.push(on(a, xx, r)); q.push([0., -a.sin(), a.cos()]); c.push(linear([0.34, 0.36, 0.41])); }
        ix.extend([base, base + 1, base + 2, base + 1, base + 3, base + 2]);
    }
    mesh(p, q, c, ix)
}

/// The two cut faces, carrying each point's place in the grid and the grid's local spacing.
pub fn section(n: &Net, flat: bool) -> Mesh {
    let (nz, nr) = (n.z.len() - 1, n.s.len() - 1);
    let (s, zc) = scale(n);
    let (mut p, mut uv, mut m, mut nor, mut ix) = (vec![], vec![], vec![], vec![], vec![]);
    // Fewer rows than rings are enough: position and grid place are both nearly straight between them.
    let rows: Vec<usize> = (0..=nr).step_by((nr / 64).max(1)).chain([nr]).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    for a in faces(flat) {
        let base = p.len() as u32;
        for i in 0..=nz {
            let (l, h) = (i.saturating_sub(1), (i + 1).min(nz));
            let dz = (n.z[h] - n.z[l]) / (h - l) as f64;
            let slope = (n.rw[h] - n.rw[l]) / (n.z[h] - n.z[l]);
            for j in &rows {
                let (k, g) = (j.saturating_sub(1), (j + 1).min(nr));
                let ds = (n.s[g] - n.s[k]) / (g - k) as f64;
                p.push(on(a, (n.z[i] - zc) as f32 * s, (n.rw[i] * n.s[*j]) as f32 * s));
                uv.push([i as f32, *j as f32]);
                nor.push([0., 0., 1.]);
                m.push([(1. / dz) as f32, (-n.s[*j] * slope / (n.rw[i] * ds)) as f32, (1. / (n.rw[i] * ds)) as f32, 0.]);
            }
        }
        let w = rows.len() as u32;
        for i in 0..nz as u32 { for j in 0..w - 1 { let v = base + i * w + j; ix.extend([v, v + 1, v + w, v + 1, v + w + 1, v + w]); } }
    }
    mesh(p, nor, m, ix).with_inserted_attribute(Mesh::ATTRIBUTE_UV_0, uv)
}

/// Tracers carried by the solved velocity on the cut faces.
#[derive(Resource, Default)]
pub struct Tracers { pub at: Vec<(f64, f64, bool)>, pub seed: u32 }
impl Tracers {
    fn rand(&mut self) -> f64 { self.seed = self.seed.wrapping_mul(1664525).wrapping_add(1013904223); self.seed as f64 / u32::MAX as f64 }
    pub fn reset(&mut self, n: &Net) {
        self.seed = 7;
        self.at = (0..260).map(|k| { let z = n.z[0] + (n.z[n.z.len() - 1] - n.z[0]) * self.rand(); (z, self.rand().sqrt(), k % 2 == 0) }).collect();
    }
    pub fn step(&mut self, f: &Frame, flat: bool, dt: f64, gizmos: &mut Gizmos) {
        let n = &f.net;
        let (nz, nr) = (f.nz(), f.nr());
        let (s, zc) = scale(n);
        let u_max = f.cells.iter().step_by(17).map(|c| c[1] as f64).fold(1., f64::max);
        let length = n.z[nz] - n.z[0];
        let ang = faces(flat);
        let lift = if flat { 0. } else { 0.012 };
        for k in 0..self.at.len() {
            let (z, q, up) = self.at[k];
            let i = n.z.partition_point(|x| *x <= z).clamp(1, nz) - 1;
            let j = n.s.partition_point(|x| *x <= q).clamp(1, nr) - 1;
            let u = f.cells[i * nr + j][1] as f64;
            // Shown at a fixed fraction of the exit speed: one crossing takes a few seconds, and relative speeds are true.
            let next = z + u / u_max * length * 0.45 * dt;
            let r = |z: f64| { let i = n.z.partition_point(|x| *x <= z).clamp(1, nz); let t = (z - n.z[i - 1]) / (n.z[i] - n.z[i - 1]); (n.rw[i - 1] + t * (n.rw[i] - n.rw[i - 1])) * q };
            let a = if up { ang[0] - lift } else { ang[1] + lift };
            let tail = (z - u / u_max * length * 0.02).clamp(n.z[0], n.z[nz]);
            let e = |z: f64| { let mut v = Vec3::from(on(a, (z - zc) as f32 * s, r(z) as f32 * s)); if flat { v.z = 0.01; } v };
            gizmos.line(e(tail), e(z), Color::srgba(1., 1., 1., 0.5));
            self.at[k] = if next < n.z[nz] && next > n.z[0] { (next, q, up) } else { (n.z[0], self.rand().sqrt(), up) };
        }
    }
}
