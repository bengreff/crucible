//! Standard design choices for filling in an engine's unprinted shape: the same rule for every engine.
use crate::{contour::*, equilibrium::Mixture, thermo::*, RU};
use std::f64::consts::PI;

/// Rao's thrust-optimized bell: wall angles at the start and end, against area ratio, for 60, 80 and 90% length.
const EPS: [f64; 8] = [4., 5., 10., 20., 30., 40., 50., 100.];
const RAO: [(f64, [f64; 8], [f64; 8]); 3] = [
    (0.6, [26.5, 28.0, 32.0, 35.0, 36.2, 37.1, 38.0, 40.0], [20.5, 20.5, 16.0, 14.5, 14.0, 13.5, 13.0, 11.2]),
    (0.8, [21.5, 23.0, 26.3, 28.8, 30.0, 31.0, 31.5, 33.5], [14.0, 13.0, 11.0, 9.0, 8.5, 8.0, 7.5, 7.0]),
    (0.9, [20.0, 21.0, 24.0, 27.0, 28.5, 29.5, 30.2, 32.0], [11.5, 10.5, 8.0, 7.0, 6.5, 6.0, 6.0, 6.0]),
];
/// A bell of the given length fraction with the chart's angles, read between its 60, 80 and 90% lines; outside them, the nearest line's.
pub fn rao_bell(eps: f64, length: f64) -> Nozzle {
    let x = eps.clamp(EPS[0], EPS[7]);
    let k = EPS.partition_point(|e| *e <= x).clamp(1, 7);
    let f = (x / EPS[k - 1]).ln() / (EPS[k] / EPS[k - 1]).ln();
    let at = |row: &(f64, [f64; 8], [f64; 8])| (row.1[k - 1] + f * (row.1[k] - row.1[k - 1]), row.2[k - 1] + f * (row.2[k] - row.2[k - 1]));
    if let Some(r) = RAO.iter().find(|r| (r.0 - length).abs() < 1e-9) { let (start_deg, end_deg) = at(r); return Nozzle::Bell { start_deg, end_deg, length } }
    let i = if length < RAO[1].0 { 0 } else { 1 };
    let g = ((length - RAO[i].0) / (RAO[i + 1].0 - RAO[i].0)).clamp(0., 1.);
    let (a, b) = (at(&RAO[i]), at(&RAO[i + 1]));
    Nozzle::Bell { start_deg: a.0 + g * (b.0 - a.0), end_deg: a.1 + g * (b.1 - a.1), length }
}

/// Contraction ratio against throat diameter [m] (Humble et al.'s fit, secondary source).
pub fn contraction(d_t: f64) -> f64 {
    (8. * (d_t * 100.).powf(-0.6) + 1.25).clamp(1.6, 12.)
}

/// Set the cylinder so that the chamber volume is `l_star` times the throat area, but at least half a chamber diameter long.
pub fn with_l_star(mut c: Chamber, l_star: f64) -> Chamber {
    c.cylinder = 0.;
    let k = c.contour();
    let v: f64 = (1..k.z.len()).filter(|i| k.z[*i] <= 0.).map(|i| (k.z[i] - k.z[i - 1]) * PI * 0.25 * (k.r[i] + k.r[i - 1]).powi(2)).sum();
    let at = PI * c.rt * c.rt;
    c.cylinder = ((l_star * at - v) / (at * c.contraction) / c.rt).max(c.contraction.sqrt());
    c
}

/// Stagnation pressure at the nozzle over injector-face pressure, for heat added in a constant-area chamber (Rayleigh).
pub fn rayleigh(contraction: f64, g: f64) -> f64 {
    let area = |m: f64| (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m;
    let (mut lo, mut hi) = (1e-3, 1.);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if area(m) > contraction { lo = m } else { hi = m }
    }
    let m2 = lo * lo;
    (1. + (g - 1.) * m2 / 2.).powf(g / (g - 1.)) / (1. + g * m2)
}

/// Mix liquid propellants by NASA name: oxidizer at mixture ratio `of` with a fuel blend.
pub fn propellants(ox: &str, fuel: &[(&str, f64)], of: f64) -> Supply {
    let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
    let mut v = vec![s(ox, of)];
    v.extend(fuel.iter().map(|(n, y)| s(n, *y)));
    supply(&v)
}

/// The fuel-rich mixture ratio whose burned gas has temperature `t` at pressure `p` (a gas generator); 0.02 if even that is hotter.
pub fn generator_ratio(ox: &str, fuel: &[(&str, f64)], p: f64, t: f64) -> f64 {
    // Very fuel-rich mixtures cannot even reach 300 K; report them as cold instead of solving for an unphysical state.
    let temp = |of: f64| {
        let s = propellants(ox, fuel, of);
        let g = Mixture::new(&s);
        let warm = g.at_pt(p, 300., &g.at(1500., p / (RU * 1500. * 100.), None));
        if warm.h > s.h0 { 0. } else { g.at_p(p, s.h0, true, &warm).t }
    };
    let (mut lo, mut hi) = (0.02, 0.02);
    if temp(lo) >= t { return lo }
    while temp(hi) < 1500. { hi *= 1.3 }
    for _ in 0..40 {
        let m = 0.5 * (lo + hi);
        if temp(m) < t { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}
