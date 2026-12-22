//! Drawing the solved flow: flat, or spun around the axis and cut open.
use bevy::{asset::{embedded_asset, RenderAssetUsages}, mesh::{Indices, PrimitiveTopology}, prelude::*, render::render_resource::{AsBindGroup, Extent3d, ShaderType, TextureDimension, TextureFormat}, shader::ShaderRef};
use crucible::engine::Outcome;
use std::{f32::consts::PI, sync::Arc};

/// The grid a picture lives on: the corners of its cells as (z, r) in meters, `nr + 1` to a line across the flow, from the inner edge out.
#[derive(Debug, Default, PartialEq)]
pub struct Net { pub nz: usize, pub nr: usize, pub at: Vec<[f64; 2]>, /** Whether the inner and the outer edge are metal, cell by cell. */ pub solid: [Vec<bool>; 2] }
impl Net {
    /// One wall around an axis: planes, wall radius, and ring edges as a share of it.
    pub fn round(z: &[f64], rw: &[f64], s: &[f64]) -> Self {
        let nz = z.len() - 1;
        Net { nz, nr: s.len() - 1, at: z.iter().zip(rw).flat_map(|(z, r)| s.iter().map(move |s| [*z, r * s])).collect(), solid: [vec![false; nz], vec![true; nz]] }
    }
    pub fn node(&self, i: usize, j: usize) -> [f64; 2] { self.at[i * (self.nr + 1) + j] }
    /// A point of the grid by its place in it, counted in cells.
    fn place(&self, x: f64, y: f64) -> [f64; 2] {
        let (i, j) = ((x.max(0.) as usize).min(self.nz - 1), (y.max(0.) as usize).min(self.nr - 1));
        let (f, g) = (x - i as f64, y - j as f64);
        let c = [self.node(i, j), self.node(i + 1, j), self.node(i, j + 1), self.node(i + 1, j + 1)];
        std::array::from_fn(|k| (1. - g) * ((1. - f) * c[0][k] + f * c[1][k]) + g * ((1. - f) * c[2][k] + f * c[3][k]))
    }
    /// How the place in the grid changes along z and r there: [di/dz, di/dr, dj/dz, dj/dr], from the corners `d` cells either side.
    fn slopes(&self, i: usize, j: usize) -> [f64; 4] {
        let (a, b, c, d) = (i.saturating_sub(1), (i + 1).min(self.nz), j.saturating_sub(1), (j + 1).min(self.nr));
        let (l, r, u, v) = (self.node(a, j), self.node(b, j), self.node(i, c), self.node(i, d));
        let along: [f64; 2] = std::array::from_fn(|k| (r[k] - l[k]) / (b - a) as f64);
        let over: [f64; 2] = std::array::from_fn(|k| (v[k] - u[k]) / (d - c) as f64);
        let det = along[0] * over[1] - along[1] * over[0];
        [over[1] / det, -over[0] / det, -along[1] / det, along[0] / det]
    }
    /// The cell that holds a point.
    pub fn find(&self, z: f64, r: f64) -> Option<(usize, usize)> {
        (0..self.nz).flat_map(|i| (0..self.nr).map(move |j| (i, j))).find(|(i, j)| {
            let c = [self.node(*i, *j), self.node(i + 1, *j), self.node(i + 1, j + 1), self.node(*i, j + 1)];
            (0..4).all(|k| { let (a, b) = (c[k], c[(k + 1) % 4]); (b[0] - a[0]) * (r - a[1]) - (b[1] - a[1]) * (z - a[0]) >= 0. })
        })
    }
    pub fn top(&self) -> f64 { self.at.iter().map(|q| q[1]).fold(0., f64::max) }
    fn ends(&self) -> (f64, f64) { self.at.iter().fold((f64::MAX, f64::MIN), |(a, b), q| (a.min(q[0]), b.max(q[0]))) }
}
/// One picture of the flow, whichever solver made it. Cells as `crucible_live::Snapshot`.
#[derive(Clone, Debug)]
pub struct Frame { pub net: Arc<Net>, pub cells: Arc<Vec<[f32; 12]>> }
impl Frame {
    /// The steady solver's flow at this outside pressure [Pa], which only a plug nozzle's inside knows about.
    pub fn steady(o: &Outcome, ambient: f64) -> Self {
        let f = o.picture(ambient);
        let cells = f.cells.iter().map(|c| { let v = c[1].hypot(c[2]); [c[0], c[1], c[2], c[3], 0., 0., 0., 0., c[4], if c[5] > 0. { v / c[5] } else { 1. }, 0., 0.].map(|v| v as f32) }).collect();
        Frame { net: Arc::new(Net { nz: f.nz, nr: f.nr, at: f.nodes.clone(), solid: f.solid.clone() }), cells: Arc::new(cells) }
    }
    pub fn nz(&self) -> usize { self.net.nz }
    pub fn nr(&self) -> usize { self.net.nr }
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
    let l = |k: usize| f.cells[k][0].max(1e-12).ln() as f64;
    let mut v: Vec<f64> = (nr..(nz - 1) * nr).step_by(step).filter(|k| k % nr + 1 < nr && k % nr > 0).map(|k| {
        let m = f.net.slopes(k / nr, k % nr);
        let (di, dj) = (0.5 * (l(k + nr) - l(k - nr)), 0.5 * (l(k + 1) - l(k - 1)));
        (di * m[0] + dj * m[2]).hypot(di * m[1] + dj * m[3])
    }).filter(|v| v.is_finite()).collect();
    if v.is_empty() { return 1. }
    v.sort_by(f64::total_cmp);
    (0.9 / v[v.len() * 85 / 100].max(1e-6)) as f32
}

/// The opening faces the camera: this many radians of wall are removed, centered on +z.
const CUT: f32 = 1.9;
/// Scene units per meter, and the axial center, so every engine fills the view.
pub fn scale(n: &Net) -> (f32, f64) {
    let (a, b) = n.ends();
    ((6. / (b - a).max(2.4 * n.top())) as f32, 0.5 * (a + b))
}
fn on(a: f32, x: f32, r: f32) -> [f32; 3] { [x, r * a.cos(), r * a.sin()] }
fn mesh(pos: Vec<[f32; 3]>, nor: Vec<[f32; 3]>, col: Vec<[f32; 4]>, idx: Vec<u32>) -> Mesh {
    Mesh::new(PrimitiveTopology::TriangleList, RenderAssetUsages::RENDER_WORLD).with_inserted_attribute(Mesh::ATTRIBUTE_POSITION, pos).with_inserted_attribute(Mesh::ATTRIBUTE_NORMAL, nor).with_inserted_attribute(Mesh::ATTRIBUTE_COLOR, col).with_inserted_indices(Indices::U32(idx))
}
fn linear(c: [f32; 3]) -> [f32; 4] { let l = Color::srgb(c[0], c[1], c[2]).to_linear(); [l.red, l.green, l.blue, 1.] }
/// Angles of the two cut faces: straight up and down when flat.
fn faces(flat: bool) -> [f32; 2] { if flat { [0., PI] } else { [PI / 2. + CUT / 2., PI / 2. - CUT / 2.] } }
fn thickness(n: &Net) -> f64 { 0.035 * n.top() }

/// The metal: shells with the front cut away, or just their edges when flat, a filled spike if there is one, and the injector plate.
pub fn wall(n: &Net, flat: bool) -> Mesh {
    let (s, zc) = scale(n);
    let t = thickness(n);
    let point = |a: f32, q: [f64; 2]| on(a, (q[0] - zc) as f32 * s, q[1] as f32 * s);
    let (mut p, mut q, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    let [a1, a0] = faces(flat);
    let edge = linear([0.34, 0.36, 0.41]);
    // Corners along an edge that is metal, and the direction out of the flow at each.
    let line = |w: usize| -> Vec<([f64; 2], [f64; 2])> {
        let Some(last) = n.solid[w].iter().rposition(|x| *x) else { return vec![] };
        let first = n.solid[w].iter().position(|x| *x).unwrap();
        let at = |i: usize| n.node(i, if w == 0 { 0 } else { n.nr });
        (first..=last + 1).map(|i| {
            let (a, b) = (at(i.max(first + 1) - 1), at((i + 1).min(last + 1)));
            let l = (b[0] - a[0]).hypot(b[1] - a[1]);
            let g = if w == 0 { -1. } else { 1. };
            (at(i), [-(b[1] - a[1]) / l * g, (b[0] - a[0]) / l * g])
        }).collect()
    };
    let (body, shell) = (line(0), line(1));
    // Surfaces of revolution: the shell's two sides, and the spike's one.
    if !flat {
        let (a0, a1, m) = (a1, a0 + 2. * PI, 72);
        for (v, off, g) in [(&shell, 0., -1.), (&shell, t, 1.), (&body, 0., -1.)] {
            if v.is_empty() { continue }
            let base = p.len() as u32;
            for (x, o) in v {
                for k in 0..=m {
                    let a = a0 + (a1 - a0) * k as f32 / m as f32;
                    p.push(point(a, [x[0] + off * o[0], x[1] + off * o[1]]));
                    q.push([(g * o[0]) as f32, a.cos() * (g * o[1]) as f32, a.sin() * (g * o[1]) as f32]);
                    c.push(linear([0.42, 0.44, 0.47]));
                }
            }
            let w = m as u32 + 1;
            for i in 0..v.len() as u32 - 1 { for k in 0..m as u32 { let v = base + i * w + k; ix.extend([v, v + 1, v + w, v + 1, v + w + 1, v + w]); } }
        }
    }
    for a in [a0, a1] {
        let mut strip = |v: Vec<[[f64; 2]; 2]>| {
            let base = p.len() as u32;
            for i in 0..v.len() as u32 {
                for x in v[i as usize] { p.push(point(a, x)); q.push([0., -a.sin(), a.cos()]); c.push(edge); }
                if i > 0 { let v = base + 2 * (i - 1); ix.extend([v, v + 1, v + 2, v + 1, v + 3, v + 2]); }
            }
        };
        // The shell's cut edge; the spike, solid down to the axis; the injector plate closing the front.
        strip(shell.iter().map(|(x, o)| [*x, [x[0] + t * o[0], x[1] + t * o[1]]]).collect());
        strip(body.iter().map(|(x, _)| [[x[0], 0.], *x]).collect());
        let (low, high) = (n.node(0, 0), n.node(0, n.nr));
        let l = (high[0] - low[0]).hypot(high[1] - low[1]);
        let (up, back) = ([(high[0] - low[0]) / l * t, (high[1] - low[1]) / l * t], [-(high[1] - low[1]) / l * t, (high[0] - low[0]) / l * t]);
        let foot = if body.is_empty() { low } else { [low[0], 0.] };
        let top = [high[0] + up[0], high[1] + up[1]];
        strip(vec![[foot, [foot[0] + back[0], foot[1] + back[1]]], [top, [top[0] + back[0], top[1] + back[1]]]]);
    }
    mesh(p, q, c, ix)
}

/// The two cut faces, carrying each point's place in the grid and the grid's local spacing.
pub fn section(n: &Net, flat: bool) -> Mesh {
    let (nz, nr) = (n.nz, n.nr);
    let (s, zc) = scale(n);
    let (mut p, mut uv, mut m, mut nor, mut ix) = (vec![], vec![], vec![], vec![], vec![]);
    // Fewer rows than rings are enough: position and grid place are both nearly straight between them.
    let rows: Vec<usize> = (0..=nr).step_by((nr / 64).max(1)).chain([nr]).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    for a in faces(flat) {
        let base = p.len() as u32;
        for i in 0..=nz {
            for j in &rows {
                let x = n.node(i, *j);
                p.push(on(a, (x[0] - zc) as f32 * s, x[1] as f32 * s));
                uv.push([i as f32, *j as f32]);
                nor.push([0., 0., 1.]);
                let d = n.slopes(i, *j);
                m.push([d[0] as f32, d[2] as f32, d[3] as f32, d[1] as f32]);
            }
        }
        let w = rows.len() as u32;
        for i in 0..nz as u32 { for j in 0..w - 1 { let v = base + i * w + j; ix.extend([v, v + 1, v + w, v + 1, v + w + 1, v + w]); } }
    }
    mesh(p, nor, m, ix).with_inserted_attribute(Mesh::ATTRIBUTE_UV_0, uv)
}

/// Tracers carried by the solved velocity on the cut faces: their places in the grid, counted in cells, and which face they are on.
#[derive(Resource, Default)]
pub struct Tracers { pub at: Vec<(f64, f64, bool)>, pub seed: u32 }
impl Tracers {
    fn rand(&mut self) -> f64 { self.seed = self.seed.wrapping_mul(1664525).wrapping_add(1013904223); self.seed as f64 / u32::MAX as f64 }
    /// A place across the flow at line `i`, even over the area.
    fn across(&mut self, n: &Net, i: usize) -> f64 {
        let r = |j: usize| n.node(i, j)[1].powi(2);
        let want = r(0) + self.rand() * (r(n.nr) - r(0));
        let j = (1..n.nr).find(|j| r(*j) > want).unwrap_or(n.nr);
        j as f64 - 1. + ((want - r(j - 1)) / (r(j) - r(j - 1))).clamp(0., 1.)
    }
    pub fn reset(&mut self, n: &Net) {
        self.seed = 7;
        let mid = |i: usize| n.node(i, n.nr / 2)[0];
        let (a, b) = (mid(0), mid(n.nz));
        self.at = (0..260).map(|k| { let z = a + (b - a) * self.rand(); let i = (0..n.nz).position(|i| mid(i + 1) > z).unwrap_or(n.nz - 1); (i as f64 + self.rand(), self.across(n, i), k % 2 == 0) }).collect();
    }
    pub fn step(&mut self, f: &Frame, flat: bool, dt: f64, gizmos: &mut Gizmos) {
        let n = f.net.clone();
        let (s, zc) = scale(&n);
        let u_max = f.cells.iter().step_by(17).map(|c| c[1].hypot(c[2]) as f64).fold(1., f64::max);
        let (a, b) = n.ends();
        let ang = faces(flat);
        let lift = if flat { 0. } else { 0.012 };
        for k in 0..self.at.len() {
            let (x, y, up) = self.at[k];
            let (i, j) = ((x as usize).min(n.nz - 1), (y as usize).min(n.nr - 1));
            let c = &f.cells[i * n.nr + j];
            // Shown at a fixed fraction of the exit speed: one crossing takes a few seconds, and relative speeds are true.
            let v = [c[1] as f64 / u_max * (b - a), c[2] as f64 / u_max * (b - a)];
            let m = n.slopes(i, j);
            // At most two cells a frame, so that nothing jumps through a wall.
            let go = |p: f64, q: f64| (0.45 * dt * (p * v[0] + q * v[1])).clamp(-2., 2.);
            let next = (x + go(m[0], m[1]), (y + go(m[2], m[3])).clamp(0.02, n.nr as f64 - 0.02));
            let here = n.place(x, y);
            let tail = [here[0] - 0.02 * v[0], (here[1] - 0.02 * v[1]).max(0.)];
            let e = |q: [f64; 2]| { let mut v = Vec3::from(on(if up { ang[0] - lift } else { ang[1] + lift }, (q[0] - zc) as f32 * s, q[1] as f32 * s)); if flat { v.z = 0.01; } v };
            if x > 0.5 { gizmos.line(e(tail), e(here), Color::srgba(1., 1., 1., 0.5)); }
            self.at[k] = if next.0 < n.nz as f64 && next.0 >= 0. { (next.0, next.1, up) } else { (0., self.across(&n, 0), up) };
        }
    }
}
