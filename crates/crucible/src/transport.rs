//! Viscosity and heat conduction of the gas mixture: NASA's species fits (CEA's trans.inp), Wilke's mixing rule for viscosity
//! and its Mason-Saxena counterpart for conductivity.
use crate::{
    equilibrium::{Mixture, State},
    thermo::{library, Fit},
    RU,
};

fn fit(f: &[Fit], t: f64) -> f64 {
    let t = t.clamp(f[0].lo, f[f.len() - 1].hi);
    let k = f.iter().position(|x| t <= x.hi).unwrap_or(f.len() - 1);
    let c = &f[k].c;
    (c[0] * t.ln() + c[1] / t + c[2] / (t * t) + c[3]).exp()
}

/// Dynamic viscosity [Pa s] and frozen Prandtl number. Species without data (traces such as HO2) are left out of the average.
pub fn viscosity_prandtl(gas: &Mixture, s: &State) -> (f64, f64) {
    let lib = &library().transport;
    let mut v: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(12); // mole number, molar mass, mu, lambda
    let mut cp = 0.;
    let mut kept = 0.;
    for (sp, n) in gas.species.iter().zip(&s.n) {
        if *n < 1e-7 * s.n_tot {
            continue;
        }
        if let Some(f) = lib.get(&sp.name) {
            v.push((*n, sp.mw, 1e-7 * fit(&f.v, s.t), 1e-4 * fit(&f.c, s.t)));
            cp += n * sp.props(s.t)[0] * RU;
            kept += n * sp.mw * 1e-3;
        }
    }
    let (mut mu, mut la) = (0., 0.);
    for a in &v {
        let mut d = 0.;
        for b in &v {
            let q = 1. + (a.2 / b.2).sqrt() * (b.1 / a.1).powf(0.25);
            d += b.0 * q * q / (8. * (1. + a.1 / b.1)).sqrt();
        }
        mu += a.0 * a.2 / d;
        la += a.0 * a.3 / d;
    }
    (mu, mu * cp / kept / la)
}
