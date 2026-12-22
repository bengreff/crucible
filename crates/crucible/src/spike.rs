//! Plug nozzles ("aerospikes"): an annular throat around a central spike, with the open surroundings as the outer wall.
//!
//! The ideal spike follows Angelino's construction (AIAA Journal 2, 1964): the gas turns around the lip in straight sound waves,
//! one per Mach number, and the spike is the streamline that closes off the engine's flow on each of them. Here it is worked out
//! with the engine's own burned gas instead of a constant ratio of specific heats.
use crate::{flow::W5, mesh::*, region::Region, table::{Isentrope, Table}};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Profile {
    #[default]
    Ideal,
    /// A straight cone from the throat at this angle to the axis.
    Cone { half_deg: f64 },
    /// Radii at 20, 40, 60 and 80% of the length, over the radius where the spike starts.
    Drawn { radii: [f64; 4] },
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spike {
    /// Share of the full spike's length that is kept: 1 ends in a point, less leaves a flat base.
    pub length: f64,
    /// How steeply the gas heads for the axis as it leaves the lip. Left out: what the ideal spike asks for, at most 45 degrees;
    /// what is left of the expansion then happens inside, before the lip.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tilt_deg: Option<f64>,
    #[serde(default)]
    pub profile: Profile,
}

/// The expansion of this gas by turning: (Mach number, turning angle [rad], mass flux) along the isentrope from the throat on.
pub struct Fan { m: Vec<f64>, nu: Vec<f64>, flux: Vec<f64>, p: Vec<f64> }
impl Fan {
    pub fn new(i: &Isentrope) -> Self {
        let n = 4000;
        let end = i.lowest() * 1.0001;
        let (mut m, mut nu, mut flux, mut ps) = (vec![1.], vec![0.], vec![i.flux], vec![i.p_throat]);
        let mut last = i.at(i.p_throat).1;
        for k in 1..=n {
            let p = i.p_throat * (end / i.p_throat).powf(k as f64 / n as f64);
            let (rho, u, _, a) = i.at(p);
            let x = (u / a).max(1.);
            let f = |x: f64| (x * x - 1.).max(0.).sqrt();
            nu.push(nu[k - 1] + 0.5 * (f(x) + f(m[k - 1])) * 2. * (u - last) / (u + last));
            last = u;
            m.push(x);
            flux.push(rho * u);
            ps.push(p);
        }
        Self { m, nu, flux, p: ps }
    }
    fn find(v: &[f64], x: f64) -> (usize, f64) {
        let k = v.partition_point(|y| *y < x).clamp(1, v.len() - 1);
        (k - 1, ((x - v[k - 1]) / (v[k] - v[k - 1])).clamp(0., 1.))
    }
    fn at(v: &[f64], q: (usize, f64)) -> f64 { v[q.0] + q.1 * (v[q.0 + 1] - v[q.0]) }
    /// Mach number, mass flux and pressure after turning by `nu`.
    pub fn turned(&self, nu: f64) -> (f64, f64, f64) { let q = Self::find(&self.nu, nu); (Self::at(&self.m, q), Self::at(&self.flux, q), Self::at(&self.p, q)) }
    /// Mass flux at pressure `p`.
    pub fn flux_at(&self, p: f64) -> f64 { let k = self.p.partition_point(|x| *x > p).clamp(1, self.p.len() - 1); let f = ((self.p[k - 1] - p) / (self.p[k - 1] - self.p[k])).clamp(0., 1.); self.flux[k - 1] + f * (self.flux[k] - self.flux[k - 1]) }
    /// Turning needed for the one-dimensional area ratio `eps`.
    pub fn angle_for(&self, eps: f64) -> f64 {
        let f: Vec<f64> = self.flux.iter().map(|x| self.flux[0] / x).collect();
        Self::at(&self.nu, Self::find(&f, eps))
    }
    /// The pressure on the straight sound wave leaving the lip at `ray` below the axis, when the gas is parallel to the axis at `nu_e`.
    pub fn on_ray(&self, ray: f64, nu_e: f64) -> (f64, f64) {
        let (mut lo, mut hi) = (0., *self.nu.last().unwrap());
        for _ in 0..50 {
            let nu = 0.5 * (lo + hi);
            let m = self.turned(nu).0;
            if nu_e - nu + (1. / m).asin() > ray { lo = nu } else { hi = nu }
        }
        let (_, _, p) = self.turned(lo);
        (p, nu_e - lo)
    }
}

/// A spike engine worked out in space, and what the solver needs for its first guess.
pub struct Built { pub region: Region, pub fan: Fan, pub nu_e: f64, pub lip: usize, pub open: bool }

impl Spike {
    /// `throat`: throat area [m^2]; `eps`: area inside the lip over it; `contraction`: chamber area over it; `cylinder`: straight
    /// annular chamber, in throat radii of a round throat of equal area. `ambient`: outside pressure [Pa].
    pub fn build(&self, isen: &Isentrope, throat: f64, eps: f64, contraction: f64, cylinder: f64, ambient: f64) -> Built {
        let fan = Fan::new(isen);
        let nu_e = fan.angle_for(eps);
        let tilt = self.tilt_deg.map_or(nu_e.min(45f64.to_radians()), |d| d.to_radians());
        // Expansion before the lip: the turning that the outside part does not do.
        let nu_i = (nu_e - tilt).max(0.);
        let (m_i, flux_i, _) = fan.turned(nu_i);
        let (rl, mdot) = ((throat * eps / PI).sqrt(), isen.flux * throat);
        // The spike's wall where the wave of Mach number `m` from the lip meets it.
        let wall = |nu: f64| {
            let (m, flux, _) = fan.turned(nu);
            let mu = (1. / m).asin();
            let ray = nu_e - nu + mu;
            let r = (rl * rl - mdot * ray.sin() / (PI * flux * mu.sin())).max(0.).sqrt();
            [(rl - r) / ray.tan(), r]
        };
        // Width of the opening at the lip, square to the flow, and inside it back to the throat.
        let width = |area: f64, r_out: f64| { let c = tilt.cos(); if c < 1e-6 { area / (2. * PI * r_out) } else { (r_out - (r_out * r_out - area * c / PI).max(0.).sqrt()) / c } };
        let dir = |a: f64| ([a.cos(), -a.sin()], [a.sin(), a.cos()]);
        let (along, across) = dir(tilt);
        let w_i = width(throat * isen.flux / flux_i, rl);
        let mut mid = [0. - 0.5 * w_i * across[0], rl - 0.5 * w_i * across[1]];
        let start = [mid[0] - 0.5 * w_i * across[0], mid[1] - 0.5 * w_i * across[1]];
        // Centerline from the throat upstream: straight, then an arc to the axis direction, then the chamber.
        let mut inside: Vec<([f64; 2], [f64; 2], f64)> = vec![]; // point, outward normal, width
        let n = 600;
        if m_i > 1.0001 {
            let w_t = width(throat, mid[1] + 0.5 * w_i * across[1]);
            let l = (w_i - w_t).max(0.02 * w_i) / (2. * 12f64.to_radians().tan());
            for k in 0..n {
                let x = k as f64 / n as f64; // from the lip back to the throat
                let c = [mid[0] - x * l * along[0], mid[1] - x * l * along[1]];
                // A rounded start at the throat, straight after it.
                let y = 1. - x;
                let g = if y < 0.3 { y * y / 0.6 } else { y - 0.15 } / 0.85;
                let a = throat + g * (throat * isen.flux / flux_i - throat);
                inside.push((c, across, a / (2. * PI * c[1])));
            }
            mid = [mid[0] - l * along[0], mid[1] - l * along[1]];
        }
        let w_t = throat / (2. * PI * mid[1]);
        let w_c = contraction * w_t;
        let (straight, bend) = (0.8 * w_c.max(2. * w_t), 1.1 * w_c + w_t);
        let narrow = straight + bend * tilt * 0.6 + 0.5 * w_c;
        let total = straight + bend * tilt + 0.5 * w_c + cylinder * (throat / PI).sqrt();
        let (mut c, mut a, mut x) = (mid, tilt, 0.);
        let steps = 3000;
        let h = total / steps as f64;
        for k in 0..=steps {
            let (t, q) = dir(a);
            let y = (x / narrow).min(1.);
            let g = y * y * (3. - 2. * y);
            inside.push((c, q, throat * (1. + (contraction - 1.) * g) / (2. * PI * c[1])));
            if k == steps { break }
            c = [c[0] - h * t[0], c[1] - h * t[1]];
            x += h;
            if x > straight { a = (a - h / bend).max(0.) }
        }
        inside.reverse();
        let lip = inside.len() - 1;
        let throat_at = steps;
        let mut inner: Vec<[f64; 2]> = inside.iter().map(|(c, q, w)| [c[0] - 0.5 * w * q[0], c[1] - 0.5 * w * q[1]]).collect();
        let mut outer: Vec<[f64; 2]> = inside.iter().map(|(c, q, w)| [c[0] + 0.5 * w * q[0], c[1] + 0.5 * w * q[1]]).collect();
        // Close the last station exactly on the lip and the spike's shoulder.
        (inner[lip], outer[lip]) = (start, [0., rl]);
        // The spike beyond the lip.
        let full = match self.profile {
            Profile::Ideal => {
                let mut v = vec![start];
                for k in 1..=2000 { let q = wall(nu_i + (nu_e - nu_i) * k as f64 / 2000.); if q[0] > v.last().unwrap()[0] { v.push(q) } }
                v
            }
            Profile::Cone { half_deg } => { let l = start[1] / half_deg.to_radians().tan(); (0..=2000).map(|k| { let f = k as f64 / 2000.; [start[0] + f * l, start[1] * (1. - f)] }).collect() }
            Profile::Drawn { radii } => {
                let l = wall(nu_e)[0] - start[0];
                let y: Vec<f64> = std::iter::once(1.).chain(radii).chain([0.]).map(|r| r * start[1]).collect();
                let f = crate::contour::spline(0.2, &y, -tilt.tan() * l);
                (0..=2000).map(|k| { let x = k as f64 / 2000.; [start[0] + x * l, f(x).max(0.)] }).collect()
            }
        };
        let z_end = start[0] + self.length.clamp(0.05, 1.) * (full.last().unwrap()[0] - start[0]);
        let cut: Vec<[f64; 2]> = {
            let k = full.partition_point(|q| q[0] < z_end).min(full.len() - 1);
            let (a, b) = (full[k - 1], full[k]);
            let f = ((z_end - a[0]) / (b[0] - a[0])).clamp(0., 1.);
            full[..k].iter().copied().chain([[z_end, a[1] + f * (b[1] - a[1])]]).collect()
        };
        assemble(inner, outer, throat_at, &cut, isen, throat, fan, nu_e, ambient)
    }
}

/// Join a duct (matching inner and outer points from inlet to lip) to the body beyond the lip and to the edge of the jet.
#[allow(clippy::too_many_arguments)]
pub fn assemble(mut inner: Vec<[f64; 2]>, mut outer: Vec<[f64; 2]>, throat_at: usize, cut: &[[f64; 2]], isen: &Isentrope, throat: f64, fan: Fan, nu_e: f64, ambient: f64) -> Built {
    let lip = outer.len() - 1;
    let (zl, rl, mdot, z_end) = (outer[lip][0], outer[lip][1], isen.flux * throat, cut.last().unwrap()[0]);
    // Outside pressure sets how far the jet spreads at the lip. In thin air it leaves through an open side at most 20 degrees outward of
    // the axis: every straight line from the lip is a wave of the fan there, crossed at the speed of sound, so nothing beyond it is felt
    // on the spike. The line stops where the tabulated expansion does. Otherwise the
    // outer edge is the jet's own, first guessed at the width the flow needs at that pressure, then moved by the solver.
    let spread = fan.nu[fan.p.partition_point(|p| *p > ambient).min(fan.p.len() - 1)] - nu_e;
    let open = spread > 20f64.to_radians() || ambient <= *fan.p.last().unwrap();
    let last = (*fan.nu.last().unwrap(), *fan.m.last().unwrap());
    let side = (last.0 - nu_e - (1. / last.1).asin()).min(20f64.to_radians());
    let w_lip = ((outer[lip][0] - inner[lip][0]).powi(2) + (outer[lip][1] - inner[lip][1]).powi(2)).sqrt();
    let lip_line = [(outer[lip][0] - inner[lip][0]) / w_lip, (outer[lip][1] - inner[lip][1]) / w_lip];
    let m = 2000;
    let arc: Vec<f64> = cut.windows(2).scan(0., |s, q| { *s += ((q[1][0] - q[0][0]).powi(2) + (q[1][1] - q[0][1]).powi(2)).sqrt(); Some(*s) }).collect();
    let all = *arc.last().unwrap();
    let point = |x: f64| {
        let i = arc.partition_point(|y| *y < x).min(arc.len() - 1);
        let before = if i == 0 { 0. } else { arc[i - 1] };
        let g = ((x - before) / (arc[i] - before)).clamp(0., 1.);
        [cut[i][0] + g * (cut[i + 1][0] - cut[i][0]), cut[i][1] + g * (cut[i + 1][1] - cut[i][1])]
    };
    for k in 1..=m {
        // Finer near the lip, where everything turns.
        let f = (k as f64 / m as f64).powf(1.6);
        let x = f * all;
        let at = point(x);
        // The body's direction over a stretch of it, not from point to point: grid lines square to every small bend would cross.
        let half = 0.05 * all.min(10. * x);
        let (u, v) = (point(x - half), point((x + half).min(all)));
        inner.push(at);
        outer.push(if open { [zl + f * (z_end - zl), rl + side.tan() * f * (z_end - zl)] } else {
            let l = ((v[0] - u[0]).powi(2) + (v[1] - u[1]).powi(2)).sqrt();
            let q = [-(v[1] - u[1]) / l, (v[0] - u[0]) / l];
            // Swing smoothly from the lip's own line to the square one.
            let b = (-x / w_lip).exp();
            let q = [q[0] + b * (lip_line[0] - q[0]), q[1] + b * (lip_line[1] - q[1])];
            let n = (q[0] * q[0] + q[1] * q[1]).sqrt();
            let q = [q[0] / n, q[1] / n];
            // The ring square to the spike must pass the flow at the pressure it has there.
            let (wall_p, _) = fan.on_ray((rl - at[1]).atan2(at[0] - zl), nu_e);
            let area = mdot / fan.flux_at(wall_p.max(ambient));
            let c = q[1].max(1e-3);
            let w = ((at[1] * at[1] + area * c / PI).sqrt() - at[1]) / c;
            let w = w + (w_lip - w) * b;
            [at[0] + w * q[0], at[1] + w * q[1]]
        });
    }
    let last = inner.len() - 1;
    let sides = (0..last).map(|k| if k < lip { [Side::Body, Side::Shell] } else { [Side::Body, if open { Side::Free } else { Side::Jet }] }).collect();
    let mut pins = vec![0, throat_at, lip, last];
    pins.dedup();
    Built { region: Region { inner, outer, sides, pins, throat: throat_at, planar: false }, fan, nu_e, lip, open }
}

/// The same from walls given point by point: see `engine::Plug::Walls`.
pub fn given(inner: &[[f64; 2]], outer: &[[f64; 2]], throat_at: usize, beyond: &[[f64; 2]], isen: &Isentrope, ambient: f64) -> Built {
    let duct = Region { inner: inner.to_vec(), outer: outer.to_vec(), sides: vec![[Side::Body, Side::Shell]; inner.len() - 1], pins: vec![], throat: throat_at, planar: false };
    let fan = Fan::new(isen);
    let (n, throat) = (inner.len() - 1, duct.area(throat_at));
    // How far the gas has turned out by the lip, and which way it leaves: square to the opening.
    let nu = if n > throat_at { fan.angle_for((duct.area(n) / throat).max(1.)) } else { 0. };
    let d = [outer[n][0] - inner[n][0], outer[n][1] - inner[n][1]];
    let tilt = d[0].atan2(d[1]);
    assemble(inner.to_vec(), outer.to_vec(), throat_at, beyond, isen, throat, fan, nu + tilt, ambient)
}

/// A first guess for the solver: one-dimensional flow inside, the ideal turning about the lip outside.
pub fn first_guess(m: &Mesh, b: &Built, isen: &Isentrope, table: &Table, ambient: f64) -> Vec<W5> {
    let r = &b.region;
    let last = (r.inner.len() - 1) as f64;
    let lip = r.outer[b.lip];
    (0..m.cells.len()).map(|k| {
        let i = k / m.nj;
        let q = 0.5 * (m.t[i] + m.t[i + 1]) * last;
        let c = m.centers[k];
        let state = |p: f64, th: f64| { let (rho, u, _, _) = isen.at(p); [rho, u * th.cos(), u * th.sin(), (isen.h0 - 0.5 * u * u - p / rho).max(table.e0), 0.] };
        if q < b.lip as f64 {
            let n = m.cells[k].map(|n| m.nodes[n as usize]);
            let d = [n[1][0] + n[2][0] - n[0][0] - n[3][0], n[1][1] + n[2][1] - n[0][1] - n[3][1]];
            state(isen.p_at_area((r.area(q as usize) / r.area(r.throat)).max(1.0001), q > r.throat as f64), d[1].atan2(d[0]))
        } else {
            let (p, turn) = b.fan.on_ray((lip[1] - c[1]).atan2(c[0] - lip[0]), b.nu_e);
            state(p.max(ambient), -turn)
        }
    }).collect()
}
