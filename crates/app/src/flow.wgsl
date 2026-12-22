// The flow on a cut face: smooth interpolation of the solver's own cells, colored by a quantity or by the density gradient
// (what a schlieren photograph shows).
#import bevy_pbr::mesh_functions::{get_world_from_local, mesh_position_local_to_clip}

struct Look { lo: f32, hi: f32, gain: f32, schlieren: f32 };
@group(#{MATERIAL_BIND_GROUP}) @binding(0) var<uniform> look: Look;
@group(#{MATERIAL_BIND_GROUP}) @binding(1) var cells: texture_2d<f32>;   // [quantity, ln density]

struct Vertex {
  @builtin(instance_index) instance: u32,
  @location(0) position: vec3f,
  @location(2) uv: vec2f,        // place in the grid: plane index, ring index
  @location(5) metric: vec4f,    // d(plane)/dz, d(ring)/dz, d(ring)/dr, d(plane)/dr
};
struct Out { @builtin(position) clip: vec4f, @location(0) uv: vec2f, @location(1) metric: vec4f };

@vertex
fn vertex(v: Vertex) -> Out {
  return Out(mesh_position_local_to_clip(get_world_from_local(v.instance), vec4f(v.position, 1.0)), v.uv, v.metric);
}
fn cell(i: i32, j: i32) -> vec2f {
  let n = vec2i(textureDimensions(cells));
  var r = j;
  if (r < 0) { r = -1 - r; }
  return textureLoad(cells, vec2i(clamp(i, 0, n.x - 1), min(r, n.y - 1)), 0).xy;
}
fn weights(t: f32) -> vec4f { let s = 1.0 - t; return vec4f(s * s * s, 3.0 * t * t * t - 6.0 * t * t + 4.0, 3.0 * s * s * s - 6.0 * s * s + 4.0, t * t * t) / 6.0; }
fn slopes(t: f32) -> vec4f { let s = 1.0 - t; return vec4f(-s * s, 3.0 * t * t - 4.0 * t, -3.0 * s * s + 4.0 * s, t * t) / 2.0; }

fn heat(x: f32) -> vec3f {
  var m = array<vec3f, 9>(vec3f(0.001, 0.0, 0.014), vec3f(0.122, 0.047, 0.283), vec3f(0.317, 0.071, 0.485), vec3f(0.513, 0.148, 0.508), vec3f(0.716, 0.215, 0.475), vec3f(0.903, 0.32, 0.388), vec3f(0.982, 0.534, 0.26), vec3f(0.99, 0.77, 0.3), vec3f(0.988, 0.998, 0.645));
  let y = clamp(x, 0.0, 1.0) * 8.0; let i = min(u32(y), 7u);
  return mix(m[i], m[i + 1u], y - f32(i));
}
fn ice(x: f32) -> vec3f {
  let lo = vec3f(0.016, 0.047, 0.11); let mid = vec3f(0.204, 0.431, 0.647); let hi = vec3f(1.0);
  if (x < 0.6) { return mix(lo, mid, x / 0.6); }
  return mix(mid, hi, (x - 0.6) / 0.4);
}
fn linear(c: vec3f) -> vec3f { return select(pow((c + 0.055) / 1.055, vec3f(2.4)), c / 12.92, c <= vec3f(0.04045)); }

@fragment
fn fragment(o: Out) -> @location(0) vec4f {
  let p = o.uv - 0.5; let b = floor(p); let f = p - b;
  let wx = weights(f.x); let wy = weights(f.y); let sx = slopes(f.x); let sy = slopes(f.y);
  var v = 0.0; var gi = 0.0; var gj = 0.0;
  for (var m = 0; m < 4; m++) { for (var n = 0; n < 4; n++) {
    let c = cell(i32(b.x) + m - 1, i32(b.y) + n - 1);
    v += wx[m] * wy[n] * c.x;
    gi += sx[m] * wy[n] * c.y; gj += wx[m] * sy[n] * c.y;
  } }
  if (look.schlieren > 0.5) {
    let g = vec2f(gi * o.metric.x + gj * o.metric.y, gi * o.metric.w + gj * o.metric.z);
    return vec4f(linear(ice(1.0 - exp(-look.gain * length(g)))), 1.0);
  }
  return vec4f(linear(heat((v - look.lo) / max(look.hi - look.lo, 1e-9))), 1.0);
}
