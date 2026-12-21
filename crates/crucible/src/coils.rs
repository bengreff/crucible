//! Magnetic field of circular coils sharing the engine's axis, exact for thin loops (complete elliptic integrals).
//! A thick winding is a grid of loops placed by Gauss-Legendre quadrature, so the field is right outside the winding itself.
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

pub const MU0: f64 = 1.256_637_061_27e-6;

/// Complete elliptic integrals K and E of parameter m = k^2, by the arithmetic-geometric mean.
pub fn elliptic(m: f64) -> (f64, f64) {
    let (mut a, mut b) = (1., (1. - m).sqrt());
    let (mut sum, mut p) = (m / 2., 1.);
    for _ in 0..40 {
        let c = 0.5 * (a - b);
        if c.abs() < 1e-16 * a { break }
        (a, b) = (0.5 * (a + b), (a * b).sqrt());
        p *= 2.;
        sum += 0.5 * p * c * c;
    }
    let k = PI / (2. * a);
    (k, k * (1. - sum))
}

/// A rectangular winding: mean radius, axial center, radial and axial thickness [m], and total current times turns [A].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Coil {
    pub radius: f64,
    pub z: f64,
    pub width: f64,
    pub length: f64,
    pub amp_turns: f64,
}

/// One thin loop: Br, Bz and the flux function psi = r A_phi (flux through the circle over 2 pi) per ampere.
fn loop_field(a: f64, dz: f64, r: f64) -> [f64; 3] {
    let k0 = MU0 / (2. * PI);
    let s2 = (a + r) * (a + r) + dz * dz;
    if r < 1e-7 * a {
        let bz = MU0 * a * a / (2. * (a * a + dz * dz).powf(1.5));
        return [0.5 * r * 3. * dz * bz / (a * a + dz * dz), bz, 0.5 * bz * r * r];
    }
    let m = 4. * a * r / s2;
    let (k, e) = elliptic(m);
    let s = s2.sqrt();
    let d2 = (a - r) * (a - r) + dz * dz;
    let bz = k0 / s * (k + (a * a - r * r - dz * dz) / d2 * e);
    // The bracket cancels near the axis; its series is used there.
    let br = if m < 1e-4 { 1.5 * MU0 * a * a * r * dz / (2. * (a * a + dz * dz + r * r).powf(2.5)) } else { k0 * dz / (r * s) * (-k + (a * a + r * r + dz * dz) / d2 * e) };
    let psi = if m < 1e-4 { MU0 * a * a * r * r / (4. * (a * a + dz * dz + r * r).powf(1.5)) } else { k0 * 0.5 * s * ((2. - m) * k - 2. * e) };
    [br, bz, psi]
}

/// Loops standing in for a set of coils.
#[derive(Clone, Debug, Default)]
pub struct CoilSet {
    /// radius, z, amperes
    pub loops: Vec<[f64; 3]>,
}
const GAUSS4: [(f64, f64); 4] = [(-0.861_136_311_594_052_6, 0.347_854_845_137_453_85), (-0.339_981_043_584_856_26, 0.652_145_154_862_546_2), (0.339_981_043_584_856_26, 0.652_145_154_862_546_2), (0.861_136_311_594_052_6, 0.347_854_845_137_453_85)];

impl CoilSet {
    pub fn new(coils: &[Coil]) -> Self {
        let mut loops = vec![];
        for c in coils {
            // Panels no longer than half the radius, four points in each.
            let nz = (c.length / (0.5 * c.radius)).ceil().max(1.) as usize;
            let nr = if c.width > 0. { 4 } else { 1 };
            for p in 0..nz {
                for (x, w) in GAUSS4 {
                    let z = c.z + c.length * ((p as f64 + 0.5 + 0.5 * x) / nz as f64 - 0.5);
                    for (y, v) in GAUSS4.iter().take(nr) {
                        let (r, v) = if nr == 1 { (c.radius, 2.) } else { (c.radius + 0.5 * c.width * y, *v) };
                        loops.push([r, z, c.amp_turns * w / 2. / nz as f64 * v / 2.]);
                    }
                }
            }
        }
        Self { loops }
    }
    /// Br, Bz [T] and psi [Wb/rad] at (r, z).
    pub fn field(&self, r: f64, z: f64) -> [f64; 3] {
        self.loops.iter().fold([0.; 3], |s, l| {
            let f = loop_field(l[0], z - l[1], r);
            [s[0] + l[2] * f[0], s[1] + l[2] * f[1], s[2] + l[2] * f[2]]
        })
    }
}
