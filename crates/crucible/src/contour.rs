//! The engine's inner shape: wall radius (and, for a plug or centerbody, inner radius) along the axis.
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// A densely sampled contour. The throat is at z = 0.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Contour {
    pub z: Vec<f64>,
    pub r: Vec<f64>,
}

/// The parameters of a conventional thrust chamber. Angles in degrees, lengths in units of the throat radius unless noted.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Chamber {
    /// Throat radius [m].
    pub rt: f64,
    pub contraction: f64,
    pub expansion: f64,
    /// Length of the cylindrical part / rt.
    pub cylinder: f64,
    pub converge_deg: f64,
    /// Wall radii of curvature: chamber corner, throat upstream, throat downstream.
    pub r_corner: f64,
    pub r_up: f64,
    pub r_down: f64,
    pub nozzle: Nozzle,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub enum Nozzle {
    Cone { half_deg: f64 },
    /// A parabola-like curve leaving the throat arc at `start_deg` and reaching the exit at `end_deg`.
    /// `length` is a fraction of the 15 degree cone's.
    Bell { start_deg: f64, end_deg: f64, length: f64 },
}

impl Chamber {
    pub fn contour(&self) -> Contour {
        let (rt, rad) = (self.rt, PI / 180.);
        let rc = rt * self.contraction.sqrt();
        let re = rt * self.expansion.sqrt();
        let al = self.converge_deg * rad;
        let (ru, rd) = (self.r_up * rt, self.r_down * rt);
        // The corner arc shrinks if the contraction is too small to hold both arcs.
        let room = (rc - rt) / (1. - al.cos());
        let (ru, rk) = if ru + self.r_corner * rt > 0.98 * room { let s = 0.98 * room / (ru + self.r_corner * rt); (ru * s, self.r_corner * rt * s) } else { (ru, self.r_corner * rt) };
        let (z1, r1) = (-ru * al.sin(), rt + ru * (1. - al.cos()));
        let rb = rc - rk * (1. - al.cos());
        let zb = z1 - (rb - r1) / al.tan();
        let zc = zb - rk * al.sin();
        let za = zc - self.cylinder * rt;
        let mut pts: Vec<(f64, f64)> = Vec::new();
        let n = 400;
        let seg = |a: f64, b: f64, f: &dyn Fn(f64) -> f64, pts: &mut Vec<(f64, f64)>| {
            for k in 0..n {
                let z = a + (b - a) * k as f64 / n as f64;
                pts.push((z, f(z)));
            }
        };
        if zc > za {
            seg(za, zc, &|_| rc, &mut pts);
        }
        seg(zc, zb, &|z| rc - rk + (rk * rk - (z - zc).powi(2)).max(0.).sqrt(), &mut pts);
        seg(zb, z1, &|z| rb - (z - zb) * al.tan(), &mut pts);
        seg(z1, 0., &|z| rt + ru - (ru * ru - z * z).max(0.).sqrt(), &mut pts);
        let arc = |z: f64| rt + rd - (rd * rd - z * z).max(0.).sqrt();
        match self.nozzle {
            Nozzle::Cone { half_deg } => {
                let th = half_deg * rad;
                let (z2, r2) = (rd * th.sin(), rt + rd * (1. - th.cos()));
                let ze = z2 + (re - r2) / th.tan();
                seg(0., z2, &arc, &mut pts);
                seg(z2, ze, &|z| r2 + (z - z2) * th.tan(), &mut pts);
                pts.push((ze, re));
            }
            Nozzle::Bell { start_deg, end_deg, length } => {
                let (tn, te) = (start_deg * rad, end_deg * rad);
                let (z2, r2) = (rd * tn.sin(), rt + rd * (1. - tn.cos()));
                let ze = length * ((re - rt) + 1.5 * rt * (1. / (15. * rad).cos() - 1.)) / (15. * rad).tan();
                // Control point where the two end tangents meet.
                let zq = (re - r2 + z2 * tn.tan() - ze * te.tan()) / (tn.tan() - te.tan());
                let rq = r2 + (zq - z2) * tn.tan();
                seg(0., z2, &arc, &mut pts);
                for k in 0..=3 * n {
                    let t = k as f64 / (3 * n) as f64;
                    let q = |a: f64, b: f64, c: f64| (1. - t) * (1. - t) * a + 2. * t * (1. - t) * b + t * t * c;
                    pts.push((q(z2, zq, ze), q(r2, rq, re)));
                }
            }
        }
        Contour { z: pts.iter().map(|p| p.0).collect(), r: pts.iter().map(|p| p.1).collect() }
    }
}

impl Contour {
    /// Wall radius at `z`, by monotone interpolation between the dense samples.
    pub fn radius(&self, z: f64) -> f64 {
        let k = self.z.partition_point(|x| *x <= z).clamp(1, self.z.len() - 1);
        let f = ((z - self.z[k - 1]) / (self.z[k] - self.z[k - 1])).clamp(0., 1.);
        self.r[k - 1] + f * (self.r[k] - self.r[k - 1])
    }
    pub fn throat(&self) -> (f64, f64) {
        let k = (0..self.r.len()).min_by(|a, b| self.r[*a].total_cmp(&self.r[*b])).unwrap();
        (self.z[k], self.r[k])
    }
    pub fn inlet(&self) -> (f64, f64) {
        (self.z[0], self.r[0])
    }
    pub fn exit(&self) -> (f64, f64) {
        (*self.z.last().unwrap(), *self.r.last().unwrap())
    }
    pub fn expansion(&self) -> f64 {
        (self.exit().1 / self.throat().1).powi(2)
    }
    pub fn contraction(&self) -> f64 {
        (self.inlet().1 / self.throat().1).powi(2)
    }
    /// The same wall moved inward by `d(z)` along its normal, as seen by the flow outside a boundary layer.
    pub fn displaced(&self, d: &dyn Fn(f64) -> f64) -> Contour {
        let n = self.z.len();
        let r = (0..n)
            .map(|k| {
                let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
                let slope = (self.r[b] - self.r[a]) / (self.z[b] - self.z[a]);
                self.r[k] - d(self.z[k]) * (1. + slope * slope).sqrt()
            })
            .collect();
        Contour { z: self.z.clone(), r }
    }
}
