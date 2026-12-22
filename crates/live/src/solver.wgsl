// Time-accurate axisymmetric flow of a burning, mixing gas in a wall-fitted grid.
// Finite volumes; fifth-order WENO-Z reconstruction; HLLC fluxes with HLL at grid-aligned shocks; three-stage SSP Runge-Kutta.
// Conserved per cell: [rho, rho u, rho v, E] [rho Z, rho phi, rho nu, -]. Z is the fuel share of the propellant, phi the share of
// outside air, nu the Spalart-Allmaras working viscosity. Faces carry their pressure apart from the rest, and each cell uses it
// relative to its own, so a gas at rest stays exactly at rest in single precision.
struct Par {
  nz: u32, nr: u32, nt: u32, nd: u32,          // cells; table nodes in T and log2 rho
  nf: u32, stage: u32, flags: u32, pad: u32,   // table nodes in Z; Runge-Kutta stage; bit 0 friction, 1 turbulence model, 2 local time step
  t0: f32, dt_t: f32, d0: f32, dd: f32,        // table origin and spacing
  cfl: f32, p_air: f32, t_air: f32, dp_inj: f32,
  p_feed: f32, ramp: f32, r_gas_air: f32, e_shift: f32,
};
@group(0) @binding(0) var<uniform> P: Par;
@group(0) @binding(1) var<storage, read_write> Uold: array<vec4f>;
@group(0) @binding(2) var<storage, read_write> U: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> W: array<vec4f>;   // [rho,u,v,p] [rho e, Z, phi, nu] [T, a, mu, h]
@group(0) @binding(4) var<storage, read_write> Fz: array<vec4f>;  // [mass, z mom, r mom, energy] [Z, phi, nu, p]
@group(0) @binding(5) var<storage, read_write> Fr: array<vec4f>;
@group(0) @binding(6) var<storage, read> geo: array<vec4f>;       // [volume, z-face area, r-face area z, r-face area r]
@group(0) @binding(7) var<storage, read> eos: array<vec4f>;       // [R, e, a^2, mu] by Z, log2 rho, T
@group(0) @binding(8) var<storage, read> aux: array<vec4f>;       // air [R,e,a^2,mu] by T; then per plane [wall T, cos, sin, wall distance scale]; then Z nodes
@group(0) @binding(9) var<storage, read> src: array<vec4f>;       // per cell: kg/s of propellant, its Z, its enthalpy, wall-distance fraction
struct Clock { dt: f32, time: f32, steps: f32, carry: f32, fastest: array<atomic<u32>, 64> };
@group(0) @binding(10) var<storage, read_write> clock: Clock;     // the fastest rate is gathered in 64 separate slots

fn at(i: i32, j: i32) -> u32 { return u32(i) * P.nr + u32(j); }
fn g(i: i32, j: i32) -> vec4f { return geo[u32(i) * (P.nr + 1u) + u32(j)]; }
fn wall(i: i32) -> vec4f { return aux[P.nt + u32(i)]; }
fn znode(k: u32) -> f32 { return aux[P.nt + P.nz + k].x; }

// ---- gas properties ----
struct Place { k: u32, wz: f32, d: u32, wd: f32 };
fn place(rho: f32, z: f32) -> Place {
  var a = 0u; var b = P.nf - 1u;
  loop { if (b - a <= 1u) { break; } let m = (a + b) / 2u; if (znode(m) <= z) { a = m; } else { b = m; } }
  let za = znode(a);
  let wz = clamp((z - za) / (znode(a + 1u) - za), 0.0, 1.0);
  let x = clamp((log2(rho) - P.d0) / P.dd, 0.0, f32(P.nd - 1u) - 1e-3);
  return Place(a, wz, u32(x), fract(x));
}
fn node(q: Place, t: u32) -> vec4f {
  let s = q.k * P.nd + q.d;
  let a = mix(eos[s * P.nt + t], eos[(s + 1u) * P.nt + t], q.wd);
  let b = mix(eos[(s + P.nd) * P.nt + t], eos[(s + P.nd + 1u) * P.nt + t], q.wd);
  return mix(a, b, q.wz);
}
fn props(q: Place, phi: f32, t: f32) -> vec4f {
  let x = clamp((t - P.t0) / P.dt_t, 0.0, f32(P.nt - 1u) - 1e-3);
  let n = u32(x); let f = x - f32(n);
  return mix(mix(node(q, n), node(q, n + 1u), f), mix(aux[n], aux[n + 1u], f), phi);
}
// Temperature from internal energy: Newton on the table's own straight pieces.
fn solve_t(q: Place, phi: f32, e: f32, guess: f32) -> f32 {
  var x = clamp((guess - P.t0) / P.dt_t, 0.0, f32(P.nt - 1u) - 1e-3);
  for (var it = 0; it < 8; it++) {
    let n = u32(x);
    let a = mix(node(q, n).y, aux[n].y, phi); let b = mix(node(q, n + 1u).y, aux[n + 1u].y, phi);
    let y = clamp(f32(n) + (e - a) / max(b - a, 1.0), 0.0, f32(P.nt - 1u) - 1e-3);
    let same = u32(y) == n;
    x = y;
    if (same) { break; }
  }
  return P.t0 + x * P.dt_t;
}

@compute @workgroup_size(64)
fn primitives(@builtin(global_invocation_id) id: vec3u) {
  let c = id.x + id.y * 4194240u;
  if (c >= P.nz * P.nr) { return; }
  let a = U[2u * c]; let b = U[2u * c + 1u];
  let rho = max(a.x, 1e-7);
  let u = a.y / rho; let v = a.z / rho;
  let z = clamp(b.x / rho, 0.0, 1.0); let phi = clamp(b.y / rho, 0.0, 1.0);
  let e = a.w / rho - 0.5 * (u * u + v * v);
  let q = place(rho, z);
  let t = solve_t(q, phi, e, W[3u * c + 2u].x);
  let k = props(q, phi, t);
  let p = rho * k.x * t;
  W[3u * c] = vec4f(rho, u, v, p);
  W[3u * c + 1u] = vec4f(rho * k.y, z, phi, max(b.z / rho, 0.0));
  W[3u * c + 2u] = vec4f(t, sqrt(k.z), k.w, k.y + k.x * t);
  if (P.stage == 0u) {
    let m = rate(i32(c / P.nr), i32(c % P.nr), W[3u * c], W[3u * c + 2u], W[3u * c + 1u].w);
    atomicMax(&clock.fastest[c % 64u], bitcast<u32>(m));
  }
}

// ---- the grid's edges ----
struct Cell { a: vec4f, b: vec4f };
fn exit_ghost(c: Cell, j: i32) -> Cell {
  let k = at(i32(P.nz) - 1, j);
  let s = W[3u * k + 2u];
  if (c.a.y >= s.y) { return c; }
  var o = c;
  if (c.a.y > 0.0) {
    // Subsonic outflow: outside pressure, the gas's own entropy.
    let r = pow(max(P.p_air, 1.0) / c.a.w, c.a.w / (c.a.x * s.y * s.y));
    o.a.x = c.a.x * r; o.a.w = max(P.p_air, 1.0);
    o.b.x = o.a.x * (c.b.x / c.a.x + 0.5 * (c.a.w + o.a.w) * (1.0 / c.a.x - 1.0 / o.a.x));
    return o;
  }
  // Air drawn in from rest outside.
  let u = min(c.a.y, 0.0);
  let rho = max(P.p_air, 1.0) / (P.r_gas_air * P.t_air);
  let p = max(max(P.p_air, 1.0) - 0.5 * rho * u * u, 0.5 * P.p_air);
  let n = (P.t_air - P.t0) / P.dt_t;
  let e = mix(aux[u32(n)].y, aux[u32(n) + 1u].y, fract(n));
  return Cell(vec4f(rho, u, 0.0, p), vec4f(rho * e, c.b.y, 1.0, 3e-5));
}
fn cell_z(i: i32, j: i32) -> Cell {
  var k = i; var s = 1.0;
  if (i < 0) { k = -1 - i; s = -1.0; }
  let last = i32(P.nz) - 1;
  k = min(k, last);
  let c = at(k, j);
  var o = Cell(W[3u * c], W[3u * c + 1u]);
  o.a.y *= s;
  if (i > last) { o = exit_ghost(o, j); }
  return o;
}
fn cell_r(i: i32, j: i32) -> Cell {
  var k = j;
  if (j < 0) { k = -1 - j; }
  let nr = i32(P.nr);
  if (j >= nr) { k = 2 * nr - 1 - j; }
  let c = at(i, k);
  var o = Cell(W[3u * c], W[3u * c + 1u]);
  if (j < 0) { o.a.z = -o.a.z; }
  if (j >= nr) {
    let w = wall(i); // normal pointing out of the gas: (-sin, cos)
    let vn = -w.z * o.a.y + w.y * o.a.z;
    o.a.y += 2.0 * vn * w.z; o.a.z -= 2.0 * vn * w.y;
  }
  return o;
}

// ---- reconstruction and fluxes ----
fn weno(a: vec4f, b: vec4f, c: vec4f, d: vec4f, e: vec4f) -> vec4f {
  let s0 = 1.0833333 * pow2(a - 2.0 * b + c) + 0.25 * pow2(a - 4.0 * b + 3.0 * c);
  let s1 = 1.0833333 * pow2(b - 2.0 * c + d) + 0.25 * pow2(b - d);
  let s2 = 1.0833333 * pow2(c - 2.0 * d + e) + 0.25 * pow2(3.0 * c - 4.0 * d + e);
  let eps = 1e-9 * c * c + vec4f(1e-20);
  let tau = abs(s0 - s2);
  // Beside a value of exactly zero the ratio passes what single precision can square; far below that it already decides alone.
  let most = vec4f(1e9);
  let w0 = 0.1 * (1.0 + pow2(min(tau / (s0 + eps), most)));
  let w1 = 0.6 * (1.0 + pow2(min(tau / (s1 + eps), most)));
  let w2 = 0.3 * (1.0 + pow2(min(tau / (s2 + eps), most)));
  return (w0 * (2.0 * a - 7.0 * b + 11.0 * c) + w1 * (-b + 5.0 * c + 2.0 * d) + w2 * (2.0 * c + 5.0 * d - e)) / (6.0 * (w0 + w1 + w2));
}
fn pow2(x: vec4f) -> vec4f { return x * x; }
struct Flux { a: vec4f, b: vec4f };
fn safe(f: vec4f, fb: vec4f, c: Cell) -> Cell {
  // Back to the cell's own value where the reconstruction strays too far from it.
  let bad = f.x < 0.2 * c.a.x || f.w < 0.2 * c.a.w || f.x > 5.0 * c.a.x || f.w > 5.0 * c.a.w;
  if (bad) { return c; }
  return Cell(f, vec4f(fb.x, clamp(fb.yz, vec2f(0.0), vec2f(1.0)), max(fb.w, 0.0)));
}
fn riemann(L: Cell, R: Cell, al: f32, ar: f32, n: vec2f, rough: f32) -> Flux {
  let ul = dot(L.a.yz, n); let ur = dot(R.a.yz, n);
  let rl = sqrt(L.a.x); let rr = sqrt(R.a.x);
  let um = (rl * ul + rr * ur) / (rl + rr); let am = (rl * al + rr * ar) / (rl + rr);
  let sl = min(ul - al, um - am); let sr = max(ur + ar, um + am);
  let el = L.b.x + 0.5 * L.a.x * dot(L.a.yz, L.a.yz); let er = R.b.x + 0.5 * R.a.x * dot(R.a.yz, R.a.yz);
  if (sl >= 0.0) { return Flux(vec4f(L.a.x * ul * vec3f(1.0, L.a.yz), ul * (el + L.a.w)), vec4f(L.a.x * ul * L.b.yzw, L.a.w)); }
  if (sr <= 0.0) { return Flux(vec4f(R.a.x * ur * vec3f(1.0, R.a.yz), ur * (er + R.a.w)), vec4f(R.a.x * ur * R.b.yzw, R.a.w)); }
  let ml = L.a.x * (sl - ul); let mr = R.a.x * (sr - ur);
  let sm = (R.a.w - L.a.w + ml * ul - mr * ur) / (ml - mr);
  let ps = max(L.a.w + ml * (sm - ul), 0.0);
  var f: Flux;
  if (sm >= 0.0) {
    let rs = ml / (sl - sm);
    let es = ((sl - ul) * el - L.a.w * ul + ps * sm) / (sl - sm);
    f = Flux(vec4f(rs * sm * vec3f(1.0, L.a.yz + (sm - ul) * n), sm * (es + ps)), vec4f(rs * sm * L.b.yzw, ps));
  } else {
    let rs = mr / (sr - sm);
    let es = ((sr - ur) * er - R.a.w * ur + ps * sm) / (sr - sm);
    f = Flux(vec4f(rs * sm * vec3f(1.0, R.a.yz + (sm - ur) * n), sm * (es + ps)), vec4f(rs * sm * R.b.yzw, ps));
  }
  if (rough > 0.0) {
    let d = 1.0 / (sr - sl);
    let q = sl * sr;
    let ha = d * (sr * L.a.x * ul * vec3f(1.0, L.a.yz) - sl * R.a.x * ur * vec3f(1.0, R.a.yz) + q * (R.a.x * vec3f(1.0, R.a.yz) - L.a.x * vec3f(1.0, L.a.yz)));
    let he = d * (sr * ul * (el + L.a.w) - sl * ur * (er + R.a.w) + q * (er - el));
    let hb = d * (sr * L.a.x * ul * L.b.yzw - sl * R.a.x * ur * R.b.yzw + q * (R.a.x * R.b.yzw - L.a.x * L.b.yzw));
    let hp = d * (sr * L.a.w - sl * R.a.w);
    f = Flux(mix(f.a, vec4f(ha, he), rough), mix(f.b, vec4f(hb, hp), rough));
  }
  return f;
}
fn jump(p: f32, q: f32) -> f32 { return clamp(4.0 * abs(p - q) / min(p, q) - 1.0, 0.0, 1.0); }
fn sound(c: Cell, w: Cell, a: f32) -> f32 { return a * sqrt(max(c.a.w * w.a.x / (c.a.x * w.a.w), 1e-3)); }

fn eddy(nu: f32, rho: f32, mu: f32) -> f32 {
  let x = rho * nu / mu; let x3 = x * x * x;
  return rho * nu * x3 / (x3 + 357.911);
}
// Friction, heat and mixing across a face, from the difference of the two cells over the distance between them.
fn viscous(f: Flux, L: Cell, R: Cell, sl: vec4f, sr: vec4f, dist: f32, n: vec2f) -> Flux {
  if ((P.flags & 1u) == 0u) { return f; }
  let mu = 0.5 * (sl.z + sr.z);
  let rho = 0.5 * (L.a.x + R.a.x); let nu = 0.5 * (L.b.w + R.b.w);
  let mt = select(0.0, eddy(nu, rho, mu), (P.flags & 2u) != 0u);
  let dv = (R.a.yz - L.a.yz) / dist;
  let tau = (mu + mt) * (dv + n * dot(dv, n) / 3.0);
  let dh = (sr.w - sl.w) / dist;
  let dy = (R.b.yz - L.b.yz) / dist;
  let q = (mu / 0.7 + mt / 0.9) * dh;
  var o = f;
  o.a.y -= tau.x; o.a.z -= tau.y;
  o.a.w -= dot(tau, 0.5 * (L.a.yz + R.a.yz)) + q;
  o.b.x -= (mu / 0.7 + mt / 0.9) * dy.x; o.b.y -= (mu / 0.7 + mt / 0.9) * dy.y;
  if ((P.flags & 2u) != 0u) { o.b.z -= (mu + rho * nu) * 1.5 * (R.b.w - L.b.w) / dist; }
  return o;
}

@compute @workgroup_size(8, 8)
fn fluxes(@builtin(global_invocation_id) id: vec3u) {
  if (id.x <= P.nz && id.y < P.nr) { flux_z(i32(id.x), i32(id.y)); }
  if (id.x < P.nz && id.y <= P.nr) { flux_r(i32(id.x), i32(id.y)); }
  if (id.x + id.y == 0u) {
    if (P.stage == 0u) {
      var m = 1e-9;
      for (var k = 0u; k < 64u; k++) { m = max(m, bitcast<f32>(atomicLoad(&clock.fastest[k]))); }
      let dt = P.cfl / m;
      // The part of the time that single precision drops is carried along.
      let y = dt + clock.carry; let t = clock.time + y;
      clock.carry = y - (t - clock.time);
      clock.dt = dt; clock.time = t; clock.steps += 1.0;
    }
    if (P.stage == 1u) { for (var k = 0u; k < 64u; k++) { atomicStore(&clock.fastest[k], 0u); } }
  }
}
fn flux_z(i: i32, j: i32) {
  let c0 = cell_z(i - 3, j); let c1 = cell_z(i - 2, j); let c2 = cell_z(i - 1, j);
  let c3 = cell_z(i, j); let c4 = cell_z(i + 1, j); let c5 = cell_z(i + 2, j);
  let L = safe(weno(c0.a, c1.a, c2.a, c3.a, c4.a), weno(c0.b, c1.b, c2.b, c3.b, c4.b), c2);
  let R = safe(weno(c5.a, c4.a, c3.a, c2.a, c1.a), weno(c5.b, c4.b, c3.b, c2.b, c1.b), c3);
  let last = i32(P.nz) - 1;
  let kl = at(clamp(i - 1, 0, last), j); let kr = at(clamp(i, 0, last), j);
  let sl = W[3u * kl + 2u]; let sr = W[3u * kr + 2u];
  // A shock lying across the radial direction beside this face calls for the more diffusive flux here.
  let ju = min(j + 1, i32(P.nr) - 1); let jd = max(j - 1, 0);
  let m = clamp(i, 0, last);
  let rough = max(jump(W[3u * at(m, ju)].w, W[3u * at(m, j)].w), jump(W[3u * at(m, jd)].w, W[3u * at(m, j)].w));
  var f = riemann(L, R, sound(L, c2, sl.y), sound(R, c3, sr.y), vec2f(1.0, 0.0), rough);
  if (i == 0) { f = Flux(vec4f(0.0), vec4f(0.0, 0.0, 0.0, f.b.w)); }
  else if (i <= last) { f = viscous(f, c2, c3, sl, sr, 0.5 * (g(i - 1, j).x + g(i, j).x) / g(i, j).y, vec2f(1.0, 0.0)); }
  let k = 2u * (u32(i) * P.nr + u32(j));
  let area = g(i, j).y;
  Fz[k] = f.a * area; Fz[k + 1u] = vec4f(f.b.xyz * area, f.b.w);
}

// Shear stress and heat flux at the wall from the first cell, by the law of the wall.
fn wall_layer(i: i32, c: Cell, s: vec4f, y: f32) -> vec3f {
  let w = wall(i);
  let ut = w.y * c.a.y + w.z * c.a.z;
  let u = abs(ut) + 1e-3;
  let q = place(c.a.x, c.b.y);
  let k = props(q, c.b.z, w.x);
  let rho = c.a.w / (k.x * w.x); let nu = k.w / rho;
  let hw = k.y + k.x * w.x;
  let haw = s.w + 0.45 * u * u;
  // Van Driest's transformation of the speed for the density change through the layer.
  let ratio = clamp(rho / c.a.x, 0.1, 20.0);
  let uq = u * 2.0 / (1.0 + sqrt(ratio));
  var us = sqrt(nu * uq / y);
  for (var it = 0; it < 6; it++) {
    let yp = max(y * us / nu, 1e-3);
    let up = 2.439 * log(1.0 + 0.41 * yp) + 7.8 * (1.0 - exp(-yp / 11.0) - yp / 11.0 * exp(-0.33 * yp));
    us = 0.5 * us + 0.5 * uq / max(up, 1e-3);
  }
  let tau = rho * us * us;
  let heat = 1.25 * tau * (haw - hw) / u;
  return vec3f(tau * sign(ut), heat, us);
}

fn flux_r(i: i32, j: i32) {
  let k = 2u * (u32(i) * (P.nr + 1u) + u32(j));
  if (j == 0) { Fr[k] = vec4f(0.0); Fr[k + 1u] = vec4f(0.0, 0.0, 0.0, W[3u * at(i, 0)].w); return; }
  let c0 = cell_r(i, j - 3); let c1 = cell_r(i, j - 2); let c2 = cell_r(i, j - 1);
  let c3 = cell_r(i, j); let c4 = cell_r(i, j + 1); let c5 = cell_r(i, j + 2);
  let L = safe(weno(c0.a, c1.a, c2.a, c3.a, c4.a), weno(c0.b, c1.b, c2.b, c3.b, c4.b), c2);
  let R = safe(weno(c5.a, c4.a, c3.a, c2.a, c1.a), weno(c5.b, c4.b, c3.b, c2.b, c1.b), c3);
  let nr = i32(P.nr);
  let kl = at(i, j - 1); let kr = at(i, min(j, nr - 1));
  let sl = W[3u * kl + 2u]; let sr = W[3u * kr + 2u];
  let q = g(i, j);
  let area = length(q.zw); let n = q.zw / area;
  let iu = min(i + 1, i32(P.nz) - 1); let id_ = max(i - 1, 0);
  let m = min(j, nr - 1);
  let rough = max(jump(W[3u * at(iu, m)].w, W[3u * at(i, m)].w), jump(W[3u * at(id_, m)].w, W[3u * at(i, m)].w));
  var f = riemann(L, R, sound(L, c2, sl.y), sound(R, c3, sr.y), n, rough);
  if (j == nr) {
    f = Flux(vec4f(0.0), vec4f(0.0, 0.0, 0.0, f.b.w));
    if ((P.flags & 1u) != 0u) {
      let w = wall(i);
      let t = wall_layer(i, c2, sl, 0.5 * g(i, j - 1).x / area);
      f.a = vec4f(0.0, t.x * w.y, t.x * w.z, t.y);
    }
  } else {
    f = viscous(f, c2, c3, sl, sr, 0.5 * (g(i, j - 1).x + g(i, j).x) / area, n);
  }
  Fr[k] = f.a * area; Fr[k + 1u] = vec4f(f.b.xyz * area, f.b.w);
}

// ---- time ----
fn rate(i: i32, j: i32, a: vec4f, s: vec4f, nu: f32) -> f32 {
  let q = g(i, j); let o = g(i, j + 1).zw;
  let ar = 0.5 * (q.zw + o);
  var mu = s.z;
  if ((P.flags & 2u) != 0u) { mu += a.x * nu; }
  let wide = max(q.y, length(ar));
  let visc = select(0.0, 6.0 * mu / a.x * wide * wide / q.x, (P.flags & 1u) != 0u);
  return (abs(a.y) * q.y + abs(dot(a.yz, ar)) + s.y * (q.y + length(ar)) + visc) / q.x;
}
@compute @workgroup_size(8, 8)
fn advance(@builtin(global_invocation_id) id: vec3u) {
  let i = i32(id.x); let j = i32(id.y);
  if (id.x >= P.nz || id.y >= P.nr) { return; }
  let c = at(i, j);
  let q = g(i, j); let zr = g(i + 1, j); let o = g(i, j + 1);
  let vol = q.x;
  let kz = 2u * c; let kz1 = 2u * at(i + 1, j);
  let kr = 2u * (u32(i) * (P.nr + 1u) + u32(j)); let kr1 = kr + 2u;
  let p = W[3u * c].w;
  var da = Fz[kz] - Fz[kz1] + Fr[kr] - Fr[kr1];
  var db = Fz[kz + 1u] - Fz[kz1 + 1u] + Fr[kr + 1u] - Fr[kr1 + 1u];
  let pz0 = Fz[kz + 1u].w - p; let pz1 = Fz[kz1 + 1u].w - p;
  let pr0 = Fr[kr + 1u].w - p; let pr1 = Fr[kr1 + 1u].w - p;
  da.y += pz0 * q.y - pz1 * zr.y + pr0 * q.z - pr1 * o.z;
  da.z += pr0 * q.w - pr1 * o.w;
  // Propellant: each ring's injector responds to the pressure it feels at the face.
  let s = src[c];
  if (s.x > 0.0) {
    let face = W[3u * at(0, j)].w;
    let open = clamp(clock.time / max(P.ramp, 1e-9), 0.0, 1.0);
    let m = s.x * open * sqrt(max(P.p_feed - face, 0.0) / P.dp_inj);
    da.x += m; da.w += m * s.z; db.x += m * s.y;
    db.z += m * 3e-5;
  }
  if ((P.flags & 2u) != 0u) { db.z += vol * turbulence(i, j); }
  var dt = clock.dt;
  if ((P.flags & 4u) != 0u) {
    // Its own pace, but never faster than its fastest neighbor allows: still air beside a jet is filled at the jet's speed.
    var m = 0.0;
    for (var k = 0; k < 5; k++) {
      let ni = clamp(i + select(0, 2 * k - 1, k < 2), 0, i32(P.nz) - 1);
      let nj = clamp(j + select(0, 2 * k - 5, k == 2 || k == 3), 0, i32(P.nr) - 1);
      let n = at(ni, nj);
      m = max(m, rate(i, j, W[3u * n], W[3u * n + 2u], W[3u * n + 1u].w));
    }
    dt = P.cfl / m;
  }
  let k = dt / vol;
  if (P.stage == 0u) { Uold[2u * c] = U[2u * c]; Uold[2u * c + 1u] = U[2u * c + 1u]; }
  let old_a = Uold[2u * c]; let old_b = Uold[2u * c + 1u];
  var na = U[2u * c] + k * da; var nb = U[2u * c + 1u] + k * db;
  if (P.stage == 1u) { na = 0.75 * old_a + 0.25 * na; nb = 0.75 * old_b + 0.25 * nb; }
  if (P.stage == 2u) { na = (old_a + 2.0 * na) / 3.0; nb = (old_b + 2.0 * nb) / 3.0; }
  // A cell the scheme would empty keeps its last state instead.
  let ke = 0.5 * dot(na.yz, na.yz) / max(na.x, 1e-20);
  if (!(na.x > 1e-7) || !(na.w - ke > -1e30)) { na = old_a; nb = old_b; }
  nb = vec4f(clamp(nb.x, 0.0, na.x), clamp(nb.y, 0.0, na.x), max(nb.z, 0.0), 0.0);
  if ((P.flags & 3u) == 3u && id.y == P.nr - 1u) {
    // The cell at the wall sits in the logarithmic layer, where the working viscosity is kappa u_tau y.
    let y = 0.5 * vol / length(o.zw);
    let w = wall_layer(i, Cell(W[3u * c], W[3u * c + 1u]), W[3u * c + 2u], y);
    nb.z = na.x * 0.41 * w.z * y;
  }
  U[2u * c] = na; U[2u * c + 1u] = nb;
}
// Spalart-Allmaras production, destruction and the gradient-squared term [kg/(m s^2)].
fn turbulence(i: i32, j: i32) -> f32 {
  let c = at(i, j);
  let a = W[3u * c]; let b = W[3u * c + 1u]; let s = W[3u * c + 2u];
  let q = g(i, j);
  let dz = q.x / q.y;
  let up = cell_r(i, j + 1); let dn = cell_r(i, j - 1);
  let o = 0.5 * (q.zw + g(i, j + 1).zw); let ar = length(o);
  let dr = q.x / ar; let n = o / ar;
  let e = cell_z(i + 1, j); let w = cell_z(i - 1, j);
  // Derivatives along the grid's z lines include the wall's slope through the normal n.
  let vr = (up.a.yz - dn.a.yz) / (2.0 * dr); let vz = (e.a.yz - w.a.yz) / (2.0 * dz);
  let vort = abs((vr.y * n.x + vz.y * n.y * n.y) - vr.x * n.y);
  let d = max(src[c].w * wall(i).w, 1e-7);
  let nu = s.z / a.x; let x = b.w / nu; let x3 = x * x * x;
  let fv1 = x3 / (x3 + 357.911); let fv2 = 1.0 - x / (1.0 + x * fv1);
  let kd = 1.0 / (0.1681 * d * d);
  let st = max(vort + b.w * kd * fv2, 0.3 * vort + 1e-3);
  let r = min(b.w * kd / st, 10.0);
  let gg = r + 0.3 * (pow(r, 6.0) - r);
  let g6 = pow(gg, 6.0);
  let fw = gg * pow(65.0 / (g6 + 64.0), 0.16666667);
  let dn2 = pow((up.b.w - dn.b.w) / (2.0 * dr), 2.0) + pow((e.b.w - w.b.w) / (2.0 * dz), 2.0);
  return a.x * (0.1355 * st * b.w - 3.239 * fw * (b.w / d) * (b.w / d) + 0.933 * dn2);
}
