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
#[derive(Clone, Debug, Serialize, Deserialize)]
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
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Nozzle {
    Cone { half_deg: f64 },
    /// A parabola-like curve leaving the throat arc at `start_deg` and reaching the exit at `end_deg`.
    /// `length` is a fraction of the 15 degree cone's.
    Bell { start_deg: f64, end_deg: f64, length: f64 },
    /// A wall drawn by hand: the angle leaving the throat arc, the length as for a bell, and the wall radius (in throat
    /// radii) at 20, 40, 60 and 80% of the way to the exit, joined by a curve of continuous curvature.
    Drawn { start_deg: f64, length: f64, radii: [f64; 4] },
    /// A wall given as measured points: distance from the throat and radius, in throat radii, and how far the wall may pass from them.
    /// It ends at the chamber's area ratio: cut there, or carried on straight to it from the last point.
    /// If the first point lies ahead of the throat, the points are the chamber's wall too.
    Points { wall: Vec<[f64; 2]>, error: f64 },
}

/// The smoothest curve (least bending) whose RMS distance from the points is `error`, as knots, values and second derivatives.
/// With no error it passes through all of them.
pub struct Smooth { x: Vec<f64>, y: Vec<f64>, m: Vec<f64> }
impl Smooth {
    pub fn through(p: &[[f64; 2]], error: f64) -> Self {
        let n = p.len();
        let (x, y): (Vec<f64>, Vec<f64>) = p.iter().map(|q| (q[0], q[1])).unzip();
        if n < 3 { return Self { m: vec![0.; n], x, y } }
        let h: Vec<f64> = x.windows(2).map(|q| q[1] - q[0]).collect();
        // Reinsch's smoothing spline: (R + a Q'Q) m = Q'y and values y - a Q m, with R and Q of the natural cubic spline.
        let q = |k: usize| [1. / h[k], -1. / h[k] - 1. / h[k + 1], 1. / h[k + 1]];
        let solve = |a: f64| -> (Vec<f64>, Vec<f64>) {
            let k = n - 2;
            // Five-banded symmetric system, factored as L D L'.
            let (mut d, mut e, mut f) = (vec![0.; k], vec![0.; k], vec![0.; k]);
            let mut m: Vec<f64> = (0..k).map(|i| { let q = q(i); q[0] * y[i] + q[1] * y[i + 1] + q[2] * y[i + 2] }).collect();
            for i in 0..k {
                let qi = q(i);
                let dd = (h[i] + h[i + 1]) / 3. + a * qi.iter().map(|v| v * v).sum::<f64>();
                let up = if i + 1 < k { let o = q(i + 1); h[i + 1] / 6. + a * (qi[1] * o[0] + qi[2] * o[1]) } else { 0. };
                let up2 = if i + 2 < k { a * qi[2] * q(i + 2)[0] } else { 0. };
                let (l1, l2) = (if i > 0 { e[i - 1] } else { 0. }, if i > 1 { f[i - 2] } else { 0. });
                let (d1, d2) = (if i > 0 { d[i - 1] } else { 0. }, if i > 1 { d[i - 2] } else { 0. });
                d[i] = dd - l1 * l1 * d1 - l2 * l2 * d2;
                e[i] = (up - if i > 0 { l1 * d1 * f[i - 1] } else { 0. }) / d[i];
                f[i] = up2 / d[i];
                m[i] -= if i > 0 { l1 * m[i - 1] } else { 0. } + if i > 1 { l2 * m[i - 2] } else { 0. };
            }
            for i in (0..k).rev() {
                m[i] = m[i] / d[i] - if i + 1 < k { e[i] * m[i + 1] } else { 0. } - if i + 2 < k { f[i] * m[i + 2] } else { 0. };
            }
            let mut v = y.clone();
            for i in 0..k { let q = q(i); for j in 0..3 { v[i + j] -= a * q[j] * m[i] } }
            m.insert(0, 0.);
            m.push(0.);
            (v, m)
        };
        let off = |v: &[f64]| (v.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / n as f64).sqrt();
        let (mut lo, mut hi) = (-40f64, 25f64);
        let mut a = 0.;
        if error > 0. {
            for _ in 0..80 { let m = 0.5 * (lo + hi); if off(&solve(m.exp()).0) < error { lo = m } else { hi = m } }
            a = lo.exp();
        }
        let (v, m) = solve(a);
        Self { x, y: v, m }
    }
    /// Value and slope at `x`; beyond the ends the curve goes on straight.
    pub fn at(&self, x: f64) -> (f64, f64) {
        let n = self.x.len();
        let k = self.x.partition_point(|q| *q <= x).clamp(1, n - 1);
        let c = x.clamp(self.x[0], self.x[n - 1]);
        let h = self.x[k] - self.x[k - 1];
        let (a, b) = ((self.x[k] - c) / h, (c - self.x[k - 1]) / h);
        let (ma, mb) = (self.m[k - 1], self.m[k]);
        let y = a * self.y[k - 1] + b * self.y[k] + h * h / 6. * ((a * a * a - a) * ma + (b * b * b - b) * mb);
        let s = (self.y[k] - self.y[k - 1]) / h + h / 6. * ((3. * b * b - 1.) * mb - (3. * a * a - 1.) * ma);
        (y + s * (x - c), s)
    }
}
/// What is wrong with a list of wall points, if anything.
pub fn fault(wall: &[[f64; 2]]) -> Option<String> {
    if wall.len() < 4 { return Some(format!("a wall needs at least 4 points, this one has {}", wall.len())) }
    if let Some(k) = (1..wall.len()).find(|k| !(wall[*k][0] > wall[*k - 1][0])) { return Some(format!("wall points must run from the chamber to the exit; point {} does not lie past the one before it", k + 1)) }
    if let Some(k) = wall.iter().position(|q| !(q[1] >= 0.97 && q[1].is_finite())) { return Some(format!("wall point {} has radius {}: radii are in throat radii, so none is below 1", k + 1, wall[k][1])) }
    if wall[wall.len() - 1][1] < 1.01 || wall[wall.len() - 1][0] <= 0. { return Some("the wall points end before the nozzle widens".into()) }
    None
}

/// Cubic spline through evenly spaced knots, with a given slope at the first and no curvature at the last.
pub fn spline(h: f64, y: &[f64], slope: f64) -> impl Fn(f64) -> f64 + '_ {
    let n = y.len();
    let (mut c, mut m) = (vec![0.; n], vec![0.; n]);
    (c[0], m[0]) = (0.5, 3. / h * ((y[1] - y[0]) / h - slope));
    for k in 1..n - 1 {
        let w = 1. / (4. - c[k - 1]);
        c[k] = w;
        m[k] = w * (6. / (h * h) * (y[k + 1] - 2. * y[k] + y[k - 1]) - m[k - 1]);
    }
    m[n - 1] = 0.;
    for k in (0..n - 1).rev() {
        m[k] -= c[k] * m[k + 1];
    }
    move |x| {
        let k = ((x / h) as usize).min(n - 2);
        let (b, a) = (x / h - k as f64, 1. + k as f64 - x / h);
        a * y[k] + b * y[k + 1] + h * h / 6. * ((a * a * a - a) * m[k] + (b * b * b - b) * m[k + 1])
    }
}

/// Length of the 15 degree cone that bell lengths are measured against.
fn cone_length(rt: f64, re: f64) -> f64 {
    let a = 15f64.to_radians();
    ((re - rt) + 1.5 * rt * (1. / a.cos() - 1.)) / a.tan()
}

impl Chamber {
    /// This chamber with its nozzle turned into a drawn one of the same shape, ready to be edited.
    pub fn drawn(&self) -> Nozzle {
        let c = self.contour();
        let start_deg = match self.nozzle {
            Nozzle::Cone { half_deg } => half_deg,
            Nozzle::Bell { start_deg, .. } => start_deg,
            Nozzle::Drawn { .. } => return self.nozzle.clone(),
            Nozzle::Points { .. } => (1..c.z.len()).filter(|k| c.z[*k] > 0.).map(|k| ((c.r[k] - c.r[k - 1]) / (c.z[k] - c.z[k - 1])).atan().to_degrees()).fold(0., f64::max),
        };
        let (z2, ze) = (self.r_down * self.rt * start_deg.to_radians().sin(), c.exit().0);
        Nozzle::Drawn { start_deg, length: ze / cone_length(self.rt, c.exit().1), radii: [0.2, 0.4, 0.6, 0.8].map(|f| c.radius(z2 + f * (ze - z2)) / self.rt) }
    }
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
        if let Nozzle::Points { wall, error } = &self.nozzle { if wall[0][0] < -0.02 { return whole(wall, *error, rt, self.expansion) } }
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
        match &self.nozzle {
            Nozzle::Points { wall, error } => {
                // A first point in the throat itself: mirrored there, so that the wall leaves it level.
                let level = wall[0][0] < 0.02;
                let mut p: Vec<[f64; 2]> = if level { wall.iter().skip(1).take(6).rev().map(|q| [-q[0], q[1]]).collect() } else { vec![] };
                p.extend(wall);
                let f = Smooth::through(&p, *error);
                let mut from = 0.;
                if !level {
                    // The throat's arc is left where the easiest bend to the first point begins.
                    let x = wall[0][0];
                    let (y, s) = f.at(x);
                    let r = self.r_down;
                    let bend = |a: f64| { let (h, k, t) = (x - r * a.sin(), y - 1. - r * (1. - a.cos()), a.tan()); let c = [6. * k / (h * h) - (4. * t + 2. * s) / h, (2. * t + 4. * s) / h - 6. * k / (h * h)]; c[0].abs().max(c[1].abs()) };
                    let most = (x / r).min(1.).asin().min(1.3);
                    let a = (1..400).map(|k| most * k as f64 / 401.).min_by(|a, b| bend(*a).total_cmp(&bend(*b))).unwrap();
                    let (x0, y0, t, h) = (r * a.sin(), 1. + r * (1. - a.cos()), a.tan(), x - r * a.sin());
                    seg(0., rt * x0, &arc, &mut pts);
                    seg(rt * x0, rt * x, &|z| { let u = (z / rt - x0) / h; let v = 1. - u; rt * (y0 * v * v * (1. + 2. * u) + y * u * u * (3. - 2. * u) + h * u * v * (t * v - s * u)) }, &mut pts);
                    from = x;
                }
                finish(&f, from, rt, self.expansion, &mut pts);
            }
            Nozzle::Cone { half_deg } => {
                let half_deg = *half_deg;
                let th = half_deg * rad;
                let (z2, r2) = (rd * th.sin(), rt + rd * (1. - th.cos()));
                let ze = z2 + (re - r2) / th.tan();
                seg(0., z2, &arc, &mut pts);
                seg(z2, ze, &|z| r2 + (z - z2) * th.tan(), &mut pts);
                pts.push((ze, re));
            }
            Nozzle::Bell { start_deg, end_deg, length } => {
                let (start_deg, end_deg, length) = (*start_deg, *end_deg, *length);
                let (tn, te) = (start_deg * rad, end_deg * rad);
                let (z2, r2) = (rd * tn.sin(), rt + rd * (1. - tn.cos()));
                let ze = length * cone_length(rt, re);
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
            Nozzle::Drawn { start_deg, length, radii } => {
                let (start_deg, length) = (*start_deg, *length);
                let tn = start_deg * rad;
                let (z2, r2) = (rd * tn.sin(), rt + rd * (1. - tn.cos()));
                let ze = length * cone_length(rt, re);
                let y: Vec<f64> = [r2].into_iter().chain(radii.map(|r| r * rt)).chain([re]).collect();
                let f = spline((ze - z2) / 5., &y, tn.tan());
                seg(0., z2, &arc, &mut pts);
                for k in 0..=3 * n {
                    let x = (ze - z2) * k as f64 / (3 * n) as f64;
                    pts.push((z2 + x, f(x).max(rt)));
                }
            }
        }
        Contour { z: pts.iter().map(|p| p.0).collect(), r: pts.iter().map(|p| p.1).collect() }
    }
}

/// The wall from `from` throat radii on to where its area ratio is `expansion`.
fn finish(f: &Smooth, from: f64, rt: f64, expansion: f64, pts: &mut Vec<(f64, f64)>) {
    let last = *f.x.last().unwrap();
    let end = expansion.sqrt();
    let mut stop = last;
    // Past the last point the wall goes on straight, but no farther than its own length again.
    if f.at(last).0 < end { let (y, s) = f.at(last); stop = if s > 0. { last + ((end - y) / s).min(last) } else { last } } else {
        let (mut lo, mut hi) = (from.max(0.), last);
        for _ in 0..60 { let m = 0.5 * (lo + hi); if f.at(m).0 < end { lo = m } else { hi = m } }
        stop = stop.min(hi);
    }
    for k in 0..=1200 { let x = from + (stop - from) * k as f64 / 1200.; pts.push((rt * x, rt * f.at(x).0.max(1.))) }
}
/// Chamber and nozzle, both from points. The narrowest place is the throat: put at zero and at the given radius.
fn whole(wall: &[[f64; 2]], error: f64, rt: f64, expansion: f64) -> Contour {
    let f = Smooth::through(wall, error);
    let (a, b) = (wall[0][0], wall[wall.len() - 1][0]);
    let (x, y) = (0..=4000).map(|k| a + (b - a) * k as f64 / 4000.).map(|x| (x, f.at(x).0)).min_by(|p, q| p.1.total_cmp(&q.1)).unwrap();
    let g = Smooth { x: f.x.iter().map(|v| (v - x) / y).collect(), y: f.y.iter().map(|v| v / y).collect(), m: f.m.iter().map(|v| v * y).collect() };
    let first = g.x[0];
    let mut pts: Vec<(f64, f64)> = (0..1600).map(|k| { let x = first * (1. - k as f64 / 1600.); (rt * x, rt * g.at(x).0.max(1.)) }).collect();
    finish(&g, 0., rt, expansion, &mut pts);
    Contour { z: pts.iter().map(|p| p.0).collect(), r: pts.iter().map(|p| p.1).collect() }
}

impl Contour {
    /// Wall radius at `z`, by monotone interpolation between the dense samples.
    pub fn radius(&self, z: f64) -> f64 {
        let k = self.z.partition_point(|x| *x <= z).clamp(1, self.z.len() - 1);
        let f = ((z - self.z[k - 1]) / (self.z[k] - self.z[k - 1])).clamp(0., 1.);
        self.r[k - 1] + f * (self.r[k] - self.r[k - 1])
    }
    /// What keeps this wall from being a nozzle with its throat of radius `rt` at zero, if anything. Shapes are typed, dragged and tried by the
    /// hundred in searches, and some of them are no shapes at all.
    pub fn fault(&self, rt: f64) -> Option<String> {
        if self.r.iter().chain(&self.z).any(|v| !v.is_finite()) { return Some("these numbers do not give a wall".into()) }
        if self.z.windows(2).any(|q| q[1] < q[0] - 1e-9 * rt) { return Some("the wall folds back on itself".into()) }
        let (z, r) = self.throat();
        if r < 0.995 * rt { return Some(format!("the wall pinches to {:.0}% of the throat's radius {:.1} throat radii {} it", 100. * r / rt, z.abs() / rt, if z > 0. { "after" } else { "before" })) }
        let after = self.z.iter().zip(&self.r).filter(|q| *q.0 > 0.);
        let mut widest = rt;
        for (z, r) in after {
            widest = widest.max(*r);
            if *r < 0.99 * widest { return Some(format!("the wall narrows again {:.1} throat radii after the throat, which would send a shock through the flow", z / rt)) }
        }
        let steepest = self.z.windows(2).zip(self.r.windows(2)).filter(|(z, _)| z[0] > 0. && z[1] > z[0]).map(|(z, r)| ((r[1] - r[0]) / (z[1] - z[0])).atan().to_degrees()).fold(0., f64::max);
        (steepest > 75.).then(|| format!("the wall climbs at {steepest:.0} degrees somewhere, and no flow follows that"))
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
