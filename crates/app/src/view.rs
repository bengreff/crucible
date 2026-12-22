//! Drawing the solved flow: flat, or spun around the axis and cut open.
use bevy::{asset::{embedded_asset, RenderAssetUsages}, mesh::{Indices, PrimitiveTopology}, prelude::*, render::render_resource::{AsBindGroup, Extent3d, ShaderType, TextureDimension, TextureFormat}, shader::ShaderRef};
use crate::figure::Raster;
use crucible::case::{Answer, Path, PathKind};
use crate::{case::{people, plain}, figure::Hue};
use std::{f32::consts::PI, sync::Arc};

/// The grid a picture lives on: the corners of its cells as (z, r) in meters, `nr + 1` to a line across the flow, from the inner edge out.
#[derive(Debug, Default, PartialEq)]
pub struct Net { pub nz: usize, pub nr: usize, pub at: Vec<[f64; 2]>, /** Whether the inner and the outer edge are metal, cell by cell. */ pub solid: [Vec<bool>; 2], /** Coils as boxes: center (z, r), length and width. */ pub coils: Vec<[f64; 4]>, /** Whether nothing closes the front end. */ pub open: bool, /** How far everything drawn reaches along the axis and out from it. */ pub reach: [f64; 3] }
impl Net {
    /// One wall around an axis: planes, wall radius, and ring edges as a share of it.
    pub fn round(z: &[f64], rw: &[f64], s: &[f64]) -> Self {
        let nz = z.len() - 1;
        Net { nz, nr: s.len() - 1, at: z.iter().zip(rw).flat_map(|(z, r)| s.iter().map(move |s| [*z, r * s])).collect(), solid: [vec![false; nz], vec![true; nz]], ..Default::default() }.measured(&[])
    }
    fn measured(mut self, lines: &[Path]) -> Self {
        // Field lines run on for ever: they count only where there is nothing else to frame the picture.
        let boxes = self.coils.iter().flat_map(|c| [[c[0] - 0.5 * c[2], c[1] + 0.5 * c[3]], [c[0] + 0.5 * c[2], c[1] + 0.5 * c[3]]]);
        let tracks = lines.iter().filter(|_| self.at.is_empty()).flat_map(|l| &l.at).copied();
        self.reach = self.at.iter().copied().chain(boxes).chain(tracks).fold([f64::MAX, f64::MIN, 1e-9], |a, q| [a[0].min(q[0]), a[1].max(q[0]), a[2].max(q[1])]);
        if self.reach[1] <= self.reach[0] { self.reach = [0., 1., 0.5]; }
        self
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
    pub fn top(&self) -> f64 { self.reach[2] }
    pub fn ends(&self) -> (f64, f64) { (self.reach[0], self.reach[1]) }
    fn walled(&self) -> bool { self.solid.iter().flatten().any(|s| *s) }
}
/// One quantity over the cells of a picture, in the unit it is shown in.
#[derive(Clone, Debug)]
pub struct Layer { pub key: &'static str, pub name: &'static str, pub unit: &'static str, pub log: bool, pub values: Vec<f32> }
impl Layer {
    pub fn title(&self) -> String { if self.unit.is_empty() { self.name.into() } else { format!("{} ({})", self.name, self.unit) } }
    /// Where a value stands on the color scale.
    fn drawn(&self, v: f32) -> f32 { if self.log { v.max(1e-20).log10() } else { v } }
    /// A place on the color scale in words.
    pub fn label(&self, v: f32) -> String { short(if self.log { 10f64.powf(v as f64) } else { v as f64 }) }
}
/// Three digits, for reading at a glance.
pub fn short(v: f64) -> String { if v == 0. || !v.is_finite() { return format!("{v:.0}") } let d = 10f64.powf(v.abs().log10().floor() - 2.); plain(if v.abs() >= 100. { v.round() } else { (v / d).round() * d }) }
/// Not a layer of its own but the density's gradient, as a schlieren photograph shows it.
pub const SHOCKS: &str = "shocks";
/// One picture of the flow, whichever solver made it: named quantities over the cells, and the velocity that carries the tracers.
#[derive(Clone, Debug)]
pub struct Frame { pub net: Arc<Net>, pub layers: Arc<Vec<Layer>>, pub velocity: Arc<Vec<[f32; 2]>>, pub lines: Arc<Vec<Path>> }
impl Frame {
    pub fn of(o: &Answer, outside: f64) -> Self {
        let v = &o.view(outside);
        let layers = v.layers.iter().map(|l| { let (f, unit) = people(l.unit); Layer { key: l.key, name: l.name, unit, log: l.log, values: l.values.iter().map(|x| (f * x) as f32).collect() } }).collect();
        let net = Net { nz: v.nz, nr: v.nr, at: v.nodes.clone(), solid: v.solid.clone(), coils: v.coils.clone(), open: o.gas().is_none(), reach: [0.; 3] }.measured(&v.lines);
        Frame { net: Arc::new(net), layers: Arc::new(layers), velocity: Arc::new(v.velocity.iter().map(|c| [c[0] as f32, c[1] as f32]).collect()), lines: Arc::new(v.lines.clone()) }
    }
    /// The resolved flow's cells, as `crucible_live::Snapshot` lays them out.
    pub fn resolved(net: Arc<Net>, cells: &[[f32; 12]]) -> Self {
        let of = |g: &dyn Fn(&[f32; 12]) -> f32| cells.iter().map(g).collect::<Vec<f32>>();
        let mut layers = gas(of(&|c| c[8]), of(&|c| c[1].hypot(c[2]) / c[9]), of(&|c| c[3] / 1e5), of(&|c| c[1].hypot(c[2])), of(&|c| c[0]));
        for (k, key, name) in [(5, "mixture", "Fuel in the gas"), (6, "air", "Outside air")] { if cells.iter().any(|c| c[k] > 1e-4) { layers.push(Layer { key, name, unit: "%", log: false, values: of(&|c| 100. * c[k]) }); } }
        Frame { net, layers: Arc::new(layers), velocity: Arc::new(cells.iter().map(|c| [c[1], c[2]]).collect()), lines: Arc::default() }
    }
    pub fn nz(&self) -> usize { self.net.nz }
    pub fn nr(&self) -> usize { self.net.nr }
    pub fn layer(&self, key: &str) -> Option<&Layer> { self.layers.iter().find(|l| l.key == key) }
    /// What can be shown: key and name.
    pub fn choices(&self) -> Vec<(&'static str, String)> { self.layer("density").map(|_| (SHOCKS, "Shocks (density gradient)".to_string())).into_iter().chain(self.layers.iter().map(|l| (l.key, l.title()))).collect() }
    /// The ends of the color scale. They leave out half a percent at each end, so one stray cell does not wash out the picture.
    pub fn range(&self, key: &str) -> (f32, f32) {
        let Some(l) = self.layer(key) else { return (0., 1.) };
        let step = (l.values.len() / 20000).max(1);
        let mut v: Vec<f32> = l.values.iter().step_by(step).map(|v| l.drawn(*v)).filter(|v| v.is_finite()).collect();
        if v.is_empty() { return (0., 1.) }
        v.sort_by(f32::total_cmp);
        let (a, b) = (v[v.len() / 200], v[v.len() - 1 - v.len() / 200]);
        (a, b.max(a + 1e-6 + 1e-4 * a.abs()))
    }
}
fn gas(t: Vec<f32>, mach: Vec<f32>, p: Vec<f32>, v: Vec<f32>, rho: Vec<f32>) -> Vec<Layer> {
    [("temperature", "Temperature", "K", false, t), ("mach", "Mach number", "", false, mach), ("pressure", "Pressure", "bar", true, p), ("speed", "Speed", "m/s", false, v), ("density", "Density", "kg/m3", true, rho)].into_iter().map(|(key, name, unit, log, values)| Layer { key, name, unit, log, values }).collect()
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
/// Two numbers per cell for the shader: the quantity as drawn, and the density's logarithm.
fn pairs(f: &Frame, key: &str) -> Vec<[f32; 2]> {
    let (l, d) = (f.layer(key), f.layer("density"));
    (0..f.nz() * f.nr()).map(|k| [l.map_or(0., |l| l.drawn(l.values[k])), d.map_or(0., |d| d.values[k].max(1e-20).ln())]).collect()
}
pub fn image(f: &Frame, key: &str) -> Image {
    let (nz, nr) = (f.nz(), f.nr());
    let v = pairs(f, key);
    let mut d = Vec::with_capacity(8 * nz * nr);
    for j in 0..nr { for i in 0..nz { for x in v[i * nr + j] { d.extend(x.to_le_bytes()); } } }
    Image::new(Extent3d { width: nz as u32, height: nr as u32, depth_or_array_layers: 1 }, TextureDimension::D2, d, TextureFormat::Rg32Float, RenderAssetUsages::RENDER_WORLD)
}
/// A gain that shows weak waves and strong shocks together: from the typical density gradient of the picture itself.
pub fn gain(f: &Frame) -> f32 {
    if f.nz() < 3 || f.nr() < 3 { return 1. }
    let Some(d) = f.layer("density") else { return 1. };
    let (nz, nr) = (f.nz(), f.nr());
    let step = (nz * nr / 20000).max(1);
    let l = |k: usize| d.values[k].max(1e-20).ln() as f64;
    let mut v: Vec<f64> = (nr..(nz - 1) * nr).step_by(step).filter(|k| k % nr + 1 < nr && k % nr > 0).map(|k| {
        let m = f.net.slopes(k / nr, k % nr);
        let (di, dj) = (0.5 * (l(k + nr) - l(k - nr)), 0.5 * (l(k + 1) - l(k - 1)));
        (di * m[0] + dj * m[2]).hypot(di * m[1] + dj * m[3])
    }).filter(|v| v.is_finite()).collect();
    if v.is_empty() { return 1. }
    v.sort_by(f64::total_cmp);
    (0.9 / v[v.len() * 85 / 100].max(1e-6)) as f32
}
/// The shader's picture worked out on the processor, for figures: the part `[z from, z to, r from, r to]` on `w` by `h` points, both sides
/// of the axis, clear where there is no gas.
pub fn raster(f: &Frame, key: &str, [z0, z1, r0, r1]: [f64; 4], w: usize, h: usize) -> Raster {
    use rayon::prelude::*;
    let (n, nr, nz) = (&f.net, f.nr() as i64, f.nz() as i64);
    let (kx, ky) = (w as f64 / (z1 - z0), h as f64 / (r1 - r0));
    // Which place in the grid each point of the picture shows.
    let mut place = vec![[f32::NAN; 2]; w * h];
    for side in [1., -1.] { for i in 0..n.nz { for j in 0..n.nr {
        let at = |a: usize, b: usize| { let q = n.node(i + a, j + b); [(q[0] - z0) * kx - 0.5, (r1 - side * q[1]) * ky - 0.5] };
        let c = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, b)| (at(a, b), [(i + a) as f64, (j + b) as f64]));
        for t in [[c[0], c[1], c[2]], [c[0], c[2], c[3]]] {
            let [a, b, d] = t.map(|q| q.0);
            let det = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]);
            if det.abs() < 1e-12 { continue }
            let span = |k: usize, most: usize| { let (l, m) = (a[k].min(b[k]).min(d[k]), a[k].max(b[k]).max(d[k])); (l.ceil().max(0.) as usize, (m.floor() + 1.).clamp(0., most as f64) as usize) };
            let ((x0, x1), (y0, y1)) = (span(0, w), span(1, h));
            for y in y0..y1 { for x in x0..x1 {
                let (px, py) = (x as f64 - a[0], y as f64 - a[1]);
                let u = (px * (d[1] - a[1]) - py * (d[0] - a[0])) / det;
                let v = (py * (b[0] - a[0]) - px * (b[1] - a[1])) / det;
                if u < -1e-6 || v < -1e-6 || u + v > 1. + 1e-6 { continue }
                place[y * w + x] = std::array::from_fn(|k| (t[0].1[k] + u * (t[1].1[k] - t[0].1[k]) + v * (t[2].1[k] - t[0].1[k])) as f32);
            } }
        }
    } } }
    let (v, (lo, hi), gain) = (pairs(f, key), f.range(key), gain(f));
    let weights = |t: f32| { let s = 1. - t; [s * s * s, 3. * t * t * t - 6. * t * t + 4., 3. * s * s * s - 6. * s * s + 4., t * t * t].map(|x| x / 6.) };
    let slopes = |t: f32| { let s = 1. - t; [-s * s, 3. * t * t - 4. * t, -3. * s * s + 4. * s, t * t].map(|x| x / 2.) };
    let rgba = place.par_iter().flat_map_iter(|q| {
        if q[0].is_nan() { return [0u8; 4] }
        let (p, r) = (q[0] - 0.5, q[1] - 0.5);
        let (b, c) = (p.floor(), r.floor());
        let (wx, wy, sx, sy) = (weights(p - b), weights(r - c), slopes(p - b), slopes(r - c));
        let (mut x, mut gi, mut gj) = (0., 0., 0.);
        for m in 0..4 { for k in 0..4 {
            let mut j = c as i64 + k as i64 - 1;
            if j < 0 { j = -1 - j; }
            let i = (b as i64 + m as i64 - 1).clamp(0, nz - 1);
            let e = v[(i * nr + j.min(nr - 1)) as usize];
            x += wx[m] * wy[k] * e[0];
            gi += sx[m] * wy[k] * e[1];
            gj += wx[m] * sy[k] * e[1];
        } }
        let c = if key == SHOCKS {
            let m = n.slopes((q[0] as usize).min(n.nz - 1), (q[1] as usize).min(n.nr - 1)).map(|v| v as f32);
            ice(1. - (-gain * (gi * m[0] + gj * m[2]).hypot(gi * m[1] + gj * m[3])).exp())
        } else { color((x - lo) / (hi - lo).max(1e-9)) };
        [(c[0] * 255.).round() as u8, (c[1] * 255.).round() as u8, (c[2] * 255.).round() as u8, 255]
    }).collect();
    Raster { w, h, rgba }
}
fn ice(x: f32) -> [f32; 3] {
    let (lo, mid, hi) = ([0.016, 0.047, 0.11], [0.204, 0.431, 0.647], [1.; 3]);
    let mix = |a: [f32; 3], b: [f32; 3], t: f32| std::array::from_fn(|k| a[k] + t * (b[k] - a[k]));
    if x < 0.6 { mix(lo, mid, x / 0.6) } else { mix(mid, hi, (x - 0.6) / 0.4) }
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
pub fn thickness(n: &Net) -> f64 { 0.035 * n.top() }
/// Corners along an edge of the grid that is metal (0 the inner, 1 the outer), and the direction out of the flow at each.
fn edge(n: &Net, w: usize) -> Vec<([f64; 2], [f64; 2])> {
    let Some(last) = n.solid[w].iter().rposition(|x| *x) else { return vec![] };
    let first = n.solid[w].iter().position(|x| *x).unwrap();
    let at = |i: usize| n.node(i, if w == 0 { 0 } else { n.nr });
    (first..=last + 1).map(|i| {
        let (a, b) = (at(i.max(first + 1) - 1), at((i + 1).min(last + 1)));
        let l = (b[0] - a[0]).hypot(b[1] - a[1]);
        let g = if w == 0 { -1. } else { 1. };
        (at(i), [-(b[1] - a[1]) / l * g, (b[0] - a[0]) / l * g])
    }).collect()
}
/// The injector plate closing the front: foot, foot behind, top behind, top.
fn plate(n: &Net) -> [[f64; 2]; 4] {
    let t = thickness(n);
    let (low, high) = (n.node(0, 0), n.node(0, n.nr));
    let l = (high[0] - low[0]).hypot(high[1] - low[1]);
    let (up, back) = ([(high[0] - low[0]) / l * t, (high[1] - low[1]) / l * t], [-(high[1] - low[1]) / l * t, (high[0] - low[0]) / l * t]);
    let foot = if n.solid[0].iter().any(|s| *s) { [low[0], 0.] } else { low };
    let top = [high[0] + up[0], high[1] + up[1]];
    [foot, [foot[0] + back[0], foot[1] + back[1]], [top[0] + back[0], top[1] + back[1]], top]
}
pub const COPPER: [u8; 3] = [184, 115, 66];
/// How thick a line of each kind is drawn, and in what color.
pub fn ink(k: PathKind) -> (f32, Hue) { match k { PathKind::Field => (0.9, Hue::Rgb([90, 150, 215])), PathKind::Particle => (0.7, Hue::Rgb([225, 140, 60])), PathKind::Edge => (1., Hue::Quiet) } }
/// The coils: copper rings with the front cut away, or just their sections when flat.
pub fn coils(n: &Net, flat: bool) -> Option<Mesh> {
    if n.coils.is_empty() { return None }
    let (s, zc) = scale(n);
    let (mut p, mut q, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    let hue = linear(COPPER.map(|c| c as f32 / 255.));
    let [a1, a0] = faces(flat);
    for k in &n.coils {
        let at = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]].map(|e: [f64; 2]| [((k[0] + 0.5 * e[0] * k[2] - zc) as f32) * s, ((k[1] + 0.5 * e[1] * k[3]) as f32) * s]);
        for a in [a0, a1] { let b = p.len() as u32; for x in at { p.push(on(a, x[0], x[1])); q.push([0., -a.sin(), a.cos()]); c.push(hue); } ix.extend([b, b + 1, b + 2, b, b + 2, b + 3]); }
        if flat { continue }
        for (e, m) in [(0, [0., -1.]), (1, [1., 0.]), (2, [0., 1.]), (3, [-1., 0f32])] {
            let (x, y) = (at[e], at[(e + 1) % 4]);
            let base = p.len() as u32;
            for j in 0..=72 { let a = a1 + (a0 + 2. * PI - a1) * j as f32 / 72.; for v in [x, y] { p.push(on(a, v[0], v[1])); q.push([m[0], m[1] * a.cos(), m[1] * a.sin()]); c.push(hue); } }
            for j in 0..72 { let v = base + 2 * j; ix.extend([v, v + 1, v + 2, v + 1, v + 3, v + 2]); }
        }
    }
    Some(mesh(p, q, c, ix))
}
/// Field lines and tracks, on both halves of the picture.
pub fn lines(f: &Frame, flat: bool, gizmos: &mut Gizmos) {
    let (s, zc) = scale(&f.net);
    let ang = faces(flat);
    for l in f.lines.iter() {
        let c = ink(l.kind).1.rgb(false);
        let hue = Color::srgba_u8(c[0], c[1], c[2], 190);
        for (a, lift) in [(ang[0], -0.008), (ang[1], 0.008)] { gizmos.linestrip(l.at.iter().map(|q| { let mut v = Vec3::from(on(if flat { a } else { a + lift }, (q[0] - zc) as f32 * s, q[1] as f32 * s)); if flat { v.z = 0.01; } v }), hue); }
    }
}
/// The metal cut open, above the axis, as outlines: shell, spike and injector plate.
pub fn metal(n: &Net) -> Vec<Vec<[f64; 2]>> {
    let t = thickness(n);
    let (body, shell) = (edge(n, 0), edge(n, 1));
    let mut out = vec![];
    if !shell.is_empty() { out.push(shell.iter().map(|(x, _)| *x).chain(shell.iter().rev().map(|(x, o)| [x[0] + t * o[0], x[1] + t * o[1]])).collect()); }
    if let (Some(a), Some(b)) = (body.first(), body.last()) { out.push([[a.0[0], 0.]].into_iter().chain(body.iter().map(|b| b.0)).chain([[b.0[0], 0.]]).collect()); }
    if n.walled() && !n.open { out.push(plate(n).to_vec()); }
    out
}

/// The metal: shells with the front cut away, or just their edges when flat, a filled spike if there is one, and the injector plate.
pub fn wall(n: &Net, flat: bool) -> Mesh {
    let (s, zc) = scale(n);
    let t = thickness(n);
    let point = |a: f32, q: [f64; 2]| on(a, (q[0] - zc) as f32 * s, q[1] as f32 * s);
    let (mut p, mut q, mut c, mut ix) = (vec![], vec![], vec![], vec![]);
    let [a1, a0] = faces(flat);
    let cut = linear([0.34, 0.36, 0.41]);
    let (body, shell) = (edge(n, 0), edge(n, 1));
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
                for x in v[i as usize] { p.push(point(a, x)); q.push([0., -a.sin(), a.cos()]); c.push(cut); }
                if i > 0 { let v = base + 2 * (i - 1); ix.extend([v, v + 1, v + 2, v + 1, v + 3, v + 2]); }
            }
        };
        // The shell's cut edge; the spike, solid down to the axis; the injector plate closing the front.
        strip(shell.iter().map(|(x, o)| [*x, [x[0] + t * o[0], x[1] + t * o[1]]]).collect());
        strip(body.iter().map(|(x, _)| [[x[0], 0.], *x]).collect());
        if n.walled() && !n.open { let [a, b, c, d] = plate(n); strip(vec![[a, b], [d, c]]); }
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
        self.at.clear();
        if n.nz == 0 { return }
        self.seed = 7;
        let mid = |i: usize| n.node(i, n.nr / 2)[0];
        let (a, b) = (mid(0), mid(n.nz));
        self.at = (0..260).map(|k| { let z = a + (b - a) * self.rand(); let i = (0..n.nz).position(|i| mid(i + 1) > z).unwrap_or(n.nz - 1); (i as f64 + self.rand(), self.across(n, i), k % 2 == 0) }).collect();
    }
    pub fn step(&mut self, f: &Frame, flat: bool, dt: f64, gizmos: &mut Gizmos) {
        let n = f.net.clone();
        let (s, zc) = scale(&n);
        let u_max = f.velocity.iter().step_by(17).map(|c| c[0].hypot(c[1]) as f64).fold(1., f64::max);
        let (a, b) = n.ends();
        let ang = faces(flat);
        let lift = if flat { 0. } else { 0.012 };
        for k in 0..self.at.len() {
            let (x, y, up) = self.at[k];
            let (i, j) = ((x as usize).min(n.nz - 1), (y as usize).min(n.nr - 1));
            let c = f.velocity[i * n.nr + j];
            // Shown at a fixed fraction of the exit speed: one crossing takes a few seconds, and relative speeds are true.
            let v = [c[0] as f64 / u_max * (b - a), c[1] as f64 / u_max * (b - a)];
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
