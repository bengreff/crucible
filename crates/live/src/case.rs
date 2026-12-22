//! From an engine specification to a running case.
use crate::{gas::GasTable, *};
use crucible::{equilibrium::Mixture, rocket1d, spec::*, table::Isentrope};

/// Everything around a `Case` that does not depend on the grid.
pub struct Setup {
    pub case: Case,
    pub gas: GasTable,
    pub isen: Isentrope,
    zt: f64,
    at: f64,
    contour: Contour,
}
impl Setup {
    pub fn new(spec: &Spec) -> Self {
        let contour = spec.chamber().contour();
        let sup = spec.supply();
        let mix = Mixture::new(&sup);
        let p0 = spec.pressure_mpa * 1e6;
        let one = rocket1d::ideal(&mix, p0, sup.h0, contour.expansion(), false);
        let isen = Isentrope::build(&mix, &one.chamber, (one.exit.p / p0 * 0.05).min(1e-3));
        let (zt, rt) = contour.throat();
        let at = PI * rt * rt;
        let mdot = isen.flux * at * 0.99;
        let z = match &spec.feed { Feed::Burned { mixture_ratio, .. } => 1. / (1. + mixture_ratio), Feed::Heated { .. } => 0.5 };
        // Rings of different mixture from the injector, and the gas tabulated over their whole range.
        let burning = spec.burn();
        let tubes: Vec<(f64, f64)> = burning.as_ref().map_or(vec![(1., z)], |b| b.tubes.iter().map(|t| (t.mass, 1. / (1. + t.ratio))).collect());
        let (z_lo, z_hi) = tubes.iter().fold((f64::MAX, f64::MIN), |(a, b), t| (a.min(t.1), b.max(t.1)));
        let zs = if matches!(spec.feed, Feed::Heated { .. }) { vec![0., 1.] } else if z_hi - z_lo < 0.02 * z { vec![z * 0.98, z, z * 1.02] } else { (0..=12).map(|k| z_lo * 0.98 + (z_hi * 1.02 - z_lo * 0.98).min(1. - z_lo) * k as f64 / 12.).map(|v| v.min(0.995)).collect() };
        let line = |z: f64| match &spec.feed {
            Feed::Burned { .. } => { let mut s = spec.clone(); if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = 1. / z - 1.; } s.supply() }
            Feed::Heated { .. } => sup.clone(),
        };
        let gas = GasTable::build(&line, zs, (one.exit.rho * 0.01, one.chamber.rho * 3.), (one.chamber.t * 1.4).min(5900.));
        let (z0, zi) = (contour.inlet().0, zt - (contour.contraction().sqrt() - 1.) * rt);
        let end = z0 + 0.7 * (zi - z0);
        let release = burning.as_ref().map_or_else(|| smooth(z0, end), |b| { let last = b.release.last().map_or(1., |r| r.1).max(1e-6); b.release.iter().map(|r| (r.0, r.1 / last)).collect() });
        let rings = tubes.iter().map(|t| Ring { share: t.0, z: t.1, h: if tubes.len() == 1 { sup.h0 } else { line(t.1).h0 } }).collect();
        let case = Case {
            contour: contour.clone(), planar: false, nr: 64, aspect: 1.5, wall_cell: 0.6, mdot, p_design: p0, dp_inj: 0.2 * p0,
            rings, release, ramp: 2e-4, p_air: 101_325., t_air: 293., wall_t: vec![(0., spec.wall.temperature_k)],
            friction: true, turbulence: true, local_time: false, cfl: 0.8, start: Start::Ignition, air_from: None,
        };
        Self { case, gas, isen, zt, at, contour }
    }
    /// The one-dimensional running engine at z: density, speed, temperature.
    pub fn running(&self, z: f64) -> (f64, f64, f64) {
        let a = PI * self.contour.radius(z).powi(2) / self.at;
        let p = self.isen.p_at_area(a.max(1.0001), z > self.zt);
        let (rho, u, t, _) = self.isen.at(p);
        (rho, u, t)
    }
    /// Where to start a nozzle too large for the outside pressure full of air: well before the flow is expected to leave the wall.
    pub fn detached_from(&self, p_air: f64) -> Option<f64> {
        let ze = self.contour.exit().0;
        let p = |z: f64| self.isen.p_at_area((PI * self.contour.radius(z).powi(2) / self.at).max(1.0001), true);
        if p(ze) > 0.45 * p_air { return None }
        (1..=400).map(|k| self.zt + (ze - self.zt) * k as f64 / 400.).find(|z| p(*z) < 0.8 * p_air)
    }
    pub fn start(&self, gpu: Arc<Gpu>, case: Case) -> Live {
        Live::new(gpu, case, &self.gas, &|z| self.running(z))
    }
}

/// A burning profile that starts and ends gently between two places.
pub fn smooth(a: f64, b: f64) -> Vec<(f64, f64)> {
    (0..=40).map(|k| k as f64 / 40.).map(|x| (a + (b - a) * x, x * x * (3. - 2. * x))).collect()
}
