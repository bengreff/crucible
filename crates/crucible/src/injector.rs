//! Injector and burning: from the injector's holes to how much of the propellant has burned, where, and how evenly it was mixed.
//!
//! 1. Drops. Published correlations give the median drop size of each liquid; sizes spread log-normally.
//! 2. Burning. Each drop size is followed down the chamber: it drags along with the gas, heats up and evaporates. Whatever has
//!    evaporated is taken as burned, and speeds up the gas (Priem and Heidmann's idea, NASA TR R-67, solved here drop by drop).
//! 3. Mixing. The spray leaves streaks richer and leaner than the average, described by Rupe's mixing efficiency; they fade downstream.
//!
//! Cold-flow drop sizes do not carry over to a burning chamber: Rocketdyne's own review says every design code needed a multiplier
//! (Ferrenberg, NTRS 19860014169, app. A). Ours are in `TUNED`, fixed on NASA Lewis firings with several chamber lengths
//! (data/calibration/injector_firings.csv; the fit and its scatter are in docs/validation/injector/README.md).
use crate::{contour::Contour, design::propellants, equilibrium::Mixture, rocket1d, transport::viscosity_prandtl, RU};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Element {
    /// Liquid post inside a ring of fast gas.
    ShearCoax,
    /// The same with the liquid spinning, so it leaves as a hollow cone.
    SwirlCoax,
    /// Two jets of the same liquid striking each other.
    LikeDoublet,
    /// One fuel jet striking one oxidizer jet.
    UnlikeDoublet,
    /// Two jets of one liquid striking one of the other.
    Triplet,
    /// Radial jets from a central post striking an annular sheet.
    Pintle,
}

/// Which propellant already arrives as a gas (from cooling channels or a preburner).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GasSide { None, Fuel, Oxidizer }

/// Everything about the injector. Only `element` is required; the rest has defaults a designer would start from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Injector {
    pub element: Element,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub elements: Option<usize>,
    /// Pressure drop across the holes as a share of chamber pressure.
    #[serde(default = "fifth")]
    pub drop_oxidizer: f64,
    #[serde(default = "fifth")]
    pub drop_fuel: f64,
    /// Diameter of each liquid hole or post [mm]; left out, it follows from the flow and the pressure drop.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hole_oxidizer_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hole_fuel_mm: Option<f64>,
    /// Coaxial only: the post stops one bore short of the face.
    #[serde(default)]
    pub recessed: bool,
    /// Share of the fuel laid on the wall as a cooling film.
    #[serde(default)]
    pub film: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oxidizer_k: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fuel_k: Option<f64>,
    #[serde(default = "none")]
    pub gas: GasSide,
    /// Measured mixing efficiency (Rupe's, 0 to 1), when a cold-flow test has given one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mixing: Option<f64>,
}
fn fifth() -> f64 { 0.2 }
fn none() -> GasSide { GasSide::None }
impl Injector {
    pub fn new(element: Element, gas: GasSide) -> Self {
        Self { element, elements: None, drop_oxidizer: 0.2, drop_fuel: 0.2, hole_oxidizer_mm: None, hole_fuel_mm: None, recessed: false, film: 0., oxidizer_k: None, fuel_k: None, gas, mixing: None }
    }
}

/// What a liquid needs to be broken up and evaporated. Values at the boiling point and at `t_ref`; other temperatures follow from
/// the critical point (Rackett density, Watson latent heat, two-point vapor pressure; within 5% of CoolProp for oxygen).
#[derive(Clone, Copy, Debug)]
pub struct Liquid {
    pub molar: f64,
    pub tc: f64,
    pub pc: f64,
    pub tb: f64,
    pub rho_b: f64,
    pub hvap_b: f64,
    /// Heat capacity of the liquid, and of its vapor near the drop [J/(kg K)].
    pub cl: f64,
    pub cpv: f64,
    pub mu: f64,
    pub sigma: f64,
    pub t_ref: f64,
    /// Heat conductivity of the liquid [W/(m K)].
    pub kl: f64,
}
const fn liquid(molar: f64, tc: f64, pc: f64, tb: f64, rho_b: f64, hvap_b: f64, cl: f64, cpv: f64, mu: f64, sigma: f64, t_ref: f64, kl: f64) -> Liquid {
    Liquid { molar, tc, pc, tb, rho_b, hvap_b, cl, cpv, mu, sigma, t_ref, kl }
}
/// From CoolProp 7 (reference equations): the first six. Handbook values from memory, not checked against a source: the rest.
pub const LIQUIDS: [(&str, Liquid); 15] = [
    ("O2(L)", liquid(32.0, 154.6, 5.05e6, 90.2, 1141., 2.13e5, 1950., 960., 1.95e-4, 0.0132, 90., 0.151)),
    ("H2(L)", liquid(2.016, 32.9, 1.29e6, 20.3, 70.8, 4.46e5, 14000., 14000., 1.35e-5, 0.0019, 20., 0.1)),
    ("CH4(L)", liquid(16.04, 190.6, 4.60e6, 111.7, 422., 5.11e5, 4000., 3170., 1.17e-4, 0.0129, 112., 0.185)),
    ("C7H16(L)", liquid(100.2, 541.2, 2.77e6, 371.5, 614., 3.17e5, 2800., 2880., 3.9e-4, 0.0198, 298., 0.123)),
    ("NH3(L)", liquid(17.03, 405.6, 1.14e7, 239.8, 682., 1.37e6, 5000., 2650., 2.5e-4, 0.0341, 240., 0.665)),
    ("C2H5OH(L)", liquid(46.07, 514.7, 6.27e6, 351.6, 736., 8.5e5, 3500., 2360., 1.08e-3, 0.0219, 298., 0.166)),
    // Dodecane with RP-1's own density, viscosity and surface tension.
    ("RP-1", liquid(170., 660., 2.0e6, 489., 640., 2.56e5, 2900., 2860., 1.6e-3, 0.026, 298., 0.115)),
    ("N2O4(L)", liquid(92.0, 431., 1.01e7, 294.3, 1440., 4.14e5, 1600., 1200., 4.2e-4, 0.0265, 293., 0.13)),
    ("CH6N2(L)", liquid(46.07, 585., 8.24e6, 360.7, 815., 8.2e5, 3000., 2300., 7.8e-4, 0.0343, 298., 0.25)),
    ("C2H8N2(L),UDMH", liquid(60.1, 522., 5.4e6, 336., 745., 5.8e5, 2800., 2300., 4.9e-4, 0.0240, 298., 0.16)),
    ("N2H4(L)", liquid(32.05, 653., 1.47e7, 387., 925., 1.25e6, 3200., 2400., 9.0e-4, 0.0667, 298., 0.45)),
    ("JP-10(L)", liquid(136., 698., 3.7e6, 460., 780., 2.9e5, 2300., 2600., 2.7e-3, 0.031, 298., 0.11)),
    ("C3H8(L)", liquid(44.1, 369.9, 4.25e6, 231.0, 581., 4.26e5, 2500., 2700., 2.0e-4, 0.0155, 231., 0.13)),
    ("H2O2(L)", liquid(34.0, 728., 2.2e7, 423., 1290., 1.35e6, 2700., 1900., 1.2e-3, 0.080, 293., 0.5)),
    ("Jet-A(L)", liquid(167., 660., 2.0e6, 480., 640., 2.56e5, 2900., 2860., 1.6e-3, 0.026, 298., 0.115)),
];
impl Liquid {
    pub fn named(name: &str) -> Option<Liquid> {
        let n = if name == "RP-1/alt" { "RP-1" } else { name };
        LIQUIDS.iter().find(|l| l.0 == n).map(|l| l.1)
    }
    /// Mass-weighted blend.
    fn blend(parts: &[(Liquid, f64)]) -> Liquid {
        let s: f64 = parts.iter().map(|p| p.1).sum();
        let m = |f: &dyn Fn(&Liquid) -> f64| parts.iter().map(|p| f(&p.0) * p.1).sum::<f64>() / s;
        Liquid { molar: 1. / m(&|l| 1. / l.molar), tc: m(&|l| l.tc), pc: m(&|l| l.pc), tb: m(&|l| l.tb), rho_b: 1. / m(&|l| 1. / l.rho_b), hvap_b: m(&|l| l.hvap_b), cl: m(&|l| l.cl), cpv: m(&|l| l.cpv), mu: m(&|l| l.mu), sigma: m(&|l| l.sigma), t_ref: m(&|l| l.t_ref), kl: m(&|l| l.kl) }
    }
    fn left(&self, t: f64) -> f64 { (1. - t / self.tc).max(1e-3) }
    pub fn density(&self, t: f64) -> f64 { self.rho_b * 0.27f64.powf(self.left(self.tb).powf(0.2857) - self.left(t).powf(0.2857)) }
    pub fn latent(&self, t: f64) -> f64 { self.hvap_b * (self.left(t) / self.left(self.tb)).powf(0.38) }
    pub fn vapor_pressure(&self, t: f64) -> f64 {
        let b = (self.pc / 101_325.).ln() / (1. / self.tb - 1. / self.tc);
        101_325. * (b * (1. / self.tb - 1. / t)).exp()
    }
    pub fn boiling(&self, p: f64) -> f64 {
        let b = (self.pc / 101_325.).ln() / (1. / self.tb - 1. / self.tc);
        1. / (1. / self.tb - (p / 101_325.).ln() / b)
    }
    pub fn tension(&self, t: f64) -> f64 { self.sigma * (self.left(t) / self.left(self.t_ref)).powf(1.22) }
    pub fn viscosity(&self, t: f64) -> f64 { self.mu * (self.t_ref / t).powf(3.) }
    /// Ingebo's fluid-property factor against the wax the cold-flow drop sizes were measured with (SP-8089, eq. 3).
    fn against_wax(&self, t: f64) -> f64 { (self.viscosity(t) * self.tension(t) / self.density(t) / (4.0e-3 * 0.017 / 764.)).powf(0.25) }
}

/// The propellants by NASA name, with liquid properties looked up unless given.
#[derive(Clone, Debug)]
pub struct Propellants {
    pub oxidizer: String,
    pub fuel: Vec<(String, f64)>,
    pub ratio: f64,
    pub liquid_oxidizer: Option<Liquid>,
    pub liquid_fuel: Option<Liquid>,
}
impl Propellants {
    pub fn new(oxidizer: &str, fuel: &[(&str, f64)], ratio: f64) -> Self {
        let parts: Vec<_> = fuel.iter().filter_map(|(n, y)| Liquid::named(n).or_else(|| Liquid::named(&format!("{n}(L)"))).map(|l| (l, *y))).collect();
        Self { oxidizer: oxidizer.into(), fuel: fuel.iter().map(|(n, y)| (n.to_string(), *y)).collect(), ratio, liquid_oxidizer: Liquid::named(oxidizer).or_else(|| Liquid::named(&format!("{oxidizer}(L)"))), liquid_fuel: (!parts.is_empty()).then(|| Liquid::blend(&parts)) }
    }
}

/// The numbers fitted to firings; everything else is a published correlation or physics.
#[derive(Clone, Copy, Debug)]
pub struct Tuning {
    /// Cold-flow to burning drop size, for coaxial elements, doublets (and pintles) and triplets: three separate correlations.
    pub coax: f64,
    pub impinging: f64,
    pub triplets: f64,
    /// Evaporation of storable propellants (hydrazines, N2O4, peroxide) over plain evaporation: they decompose or react close to the drop.
    pub storables: f64,
    /// Unmixedness falls as (distance / element spacing) to this power, from its cold-flow value at `reach` spacings.
    pub fading: f64,
    pub reach: f64,
    /// Mixing efficiency at that plane for elements with a typical level rather than a correlation.
    pub like: f64,
    pub triplet: f64,
    pub unlike: f64,
    /// Distance before the liquid is broken into drops, in hole diameters.
    pub atomize: f64,
    /// Nusselt number inside a drop: 10 for a still one, 27 for one stirred by the gas (Abramzon and Sirignano 1989, recalled).
    pub inside: f64,
}
pub const TUNED: Tuning = Tuning { coax: 0.25, impinging: 0.83, triplets: 0.21, storables: 7.3, fading: 0.5, reach: 4., like: 0.63, triplet: 0.98, unlike: 0.80, atomize: 10., inside: 27. };
/// Geometric standard deviation of drop sizes: water through a coaxial element (Hersch and Rice, TN D-4172), and impinging
/// heptane jets (derived from Ingebo's mass-median over volume-mean ratio of 1.5, NACA TN 4222).
const SPREAD_COAX: f64 = 2.3;
const SPREAD_IMPINGING: f64 = 1.68;

/// One liquid's spray.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Spray {
    pub propellant: String,
    pub hole_mm: f64,
    pub speed: f64,
    pub weber: f64,
    /// Mass median drop diameter in the burning chamber [microns].
    pub median_um: f64,
    /// Share still liquid at the throat.
    pub left_at_throat: f64,
    /// Chamber pressure is above this liquid's critical pressure: drops turn to gas when they reach the critical temperature.
    pub supercritical: bool,
}
/// A stream of the finished flow: its share of the mass, its mixture ratio, and the radius (share of the chamber's) it fills out to.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Tube {
    pub mass: f64,
    pub ratio: f64,
    pub radius: f64,
    pub film: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Burning {
    /// Share of all propellant burned, against position (throat at 0).
    pub release: Vec<(f64, f64)>,
    pub tubes: Vec<Tube>,
    /// Share of all propellant still liquid at the throat.
    pub unburned_liquid: f64,
    /// Characteristic velocity over the ideal: central, low, high (about one standard deviation of the correlations' scatter).
    pub efficiency: [f64; 3],
    /// The same for vacuum specific impulse at the given area ratio.
    pub isp_efficiency: [f64; 3],
    pub vaporization_efficiency: f64,
    pub mixing_efficiency: f64,
    pub elements: usize,
    pub momentum_ratio: f64,
    pub sprays: Vec<Spray>,
    /// Stagnation pressure at the start of the converging section, and at the throat, over the static pressure at the face.
    pub p0_ratio: f64,
    pub p0_throat_ratio: f64,
    /// Static pressure along the chamber [Pa], face to throat.
    pub pressure: Vec<(f64, f64)>,
    pub notes: Vec<String>,
}

/// Burned gas against its oxidizer mass share.
pub struct Gas {
    y: Vec<f64>,
    /// c*, vacuum Isp, temperature, gas constant times temperature, gamma, viscosity, heat conductivity
    v: Vec<[f64; 7]>,
}
impl Gas {
    pub fn build(p: &Propellants, pc: f64, eps: f64) -> Gas {
        let fuel: Vec<(&str, f64)> = p.fuel.iter().map(|(n, y)| (n.as_str(), *y)).collect();
        let mean = p.ratio / (1. + p.ratio);
        let mut g = Gas { y: vec![], v: vec![] };
        for k in 0..34 {
            // Steps finest around the overall mixture.
            let s = (k as f64 / 33.) * 2. - 1.;
            let q = s.signum() * s.abs().powf(1.4);
            let y = if q < 0. { mean * (1. + 0.96 * q) } else { mean + (0.985 - mean) * q };
            let s = propellants(&p.oxidizer, &fuel, y / (1. - y));
            let m = Mixture::new(&s);
            let warm = m.at_pt(pc, 400., &m.at(1500., pc / (RU * 1500. * 60.), None));
            if warm.h > s.h0 { continue }
            let i = rocket1d::ideal(&m, pc, s.h0, eps, false);
            let c = &i.chamber;
            let (mu, pr) = viscosity_prandtl(&m, c);
            let mass: f64 = m.species.iter().zip(&c.n).map(|(s, n)| n * s.mw * 1e-3).sum();
            let cp: f64 = m.species.iter().zip(&c.n).map(|(s, n)| n * s.props(c.t)[0] * RU).sum::<f64>() / mass;
            g.y.push(y);
            g.v.push([i.cstar, i.isp_vac, c.t, c.p / c.rho, c.rho * c.a * c.a / c.p, mu, mu * cp / pr]);
        }
        g
    }
    /// Beyond the hottest and coldest mixtures that burn, speeds fall linearly to nothing at pure propellant (NACA TN 4219).
    fn at(&self, y: f64) -> [f64; 7] {
        let n = self.y.len();
        let (a, b) = (self.y[0], self.y[n - 1]);
        let x = y.clamp(a, b);
        let k = self.y.partition_point(|v| *v <= x).clamp(1, n - 1);
        let f = (x - self.y[k - 1]) / (self.y[k] - self.y[k - 1]);
        let mut r: [f64; 7] = std::array::from_fn(|j| self.v[k - 1][j] + f * (self.v[k][j] - self.v[k - 1][j]));
        let cut = if y < a { y / a } else if y > b { (1. - y) / (1. - b) } else { 1. };
        r[0] *= cut;
        r[1] *= cut;
        r
    }
}

/// Subsonic Mach number at which the flow function is `q` times its choked value.
fn subsonic(q: f64, g: f64) -> f64 {
    let e = (g + 1.) / (2. * (g - 1.));
    let f = |m: f64| m * ((1. + (g - 1.) / 2. * m * m) * 2. / (g + 1.)).powf(-e);
    let (mut lo, mut hi) = (0., 1.);
    if q >= 1. { return 1. }
    for _ in 0..34 {
        let m = 0.5 * (lo + hi);
        if f(m) < q { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// Drag of a burning drop: Ingebo's 27 Re^-0.84 below Re 80, as TR R-67 uses; Rabin's curve above (recalled).
fn drag(re: f64) -> f64 {
    if re < 80. { 27. * re.max(1e-3).powf(-0.84) } else if re < 1e4 { 0.271 * re.powf(0.217) } else { 2. }
}

/// Surface temperature of an evaporating drop with a cooler core, and Spalding's transfer number. The heat arriving evaporates liquid,
/// warms what leaves from core to surface temperature, and warms the core; the vapor leaving matches the vapor pressure. Above the
/// critical pressure the surface sits at the critical temperature with no latent heat, and only heat sets the rate.
fn surface(l: &Liquid, p: f64, tg: f64, core: f64, molar_gas: f64, inside: f64) -> (f64, f64) {
    let need = |t: f64, b: f64| l.latent(t) * if p > l.pc && t > 0.98 * l.tc { 0. } else { 1. } + (t - core) * (l.cl + inside / (1. + b).ln().max(1e-9));
    let top = 0.99 * l.tc;
    let vapor = |t: f64| {
        let x = (l.vapor_pressure(t) / p).min(0.999);
        let y = x * l.molar / (x * l.molar + (1. - x) * molar_gas);
        y / (1. - y)
    };
    let spare = |t: f64| { let b = vapor(t); l.cpv * (tg - t) - b * need(t, b) };
    if core >= top || spare(top) > 0. {
        let t = top.max(core);
        let mut b: f64 = 5.;
        for _ in 0..6 { b = (0.5 * (b + l.cpv * (tg - t) / need(t, b).max(1e3))).min(200.); }
        return (b, t);
    }
    let (mut lo, mut hi) = (core, top);
    for _ in 0..12 {
        let t = 0.5 * (lo + hi);
        if spare(t) > 0. { lo = t } else { hi = t }
    }
    let t = 0.5 * (lo + hi);
    (vapor(t), t)
}

#[derive(Clone, Copy)]
struct Drop { begin: f64, d2: f64, v: f64, t: f64, d0: f64, share: f64, mass: f64 }
struct Stream { liquid: Option<Liquid>, begin: f64, flow: f64, median: f64, spread: f64, boost: f64, speed: f64, t: f64 }
struct March { z: Vec<f64>, burned: Vec<f64>, left: [f64; 2], p0: Vec<f64>, p: Vec<f64> }

/// Core gas a gaseous cooling film takes up, per unit of wall area, as a fraction of the core's mass flux: for a film as fast as the
/// core, 0.8 and 1.25 times as fast. Lines of Fig. 29 of Rousar and Ewen, NASA CR-135052 (1976), hydrogen, helium and nitrogen films
/// in a firing hydrogen/oxygen chamber, against the core's mixture ratio (2 to 8; held at the ends beyond).
pub fn film_uptake(core_ratio: f64) -> [f64; 3] {
    let x = (core_ratio.clamp(2., 8.) - 2.) / 6.;
    let line = |a: f64, b: f64| a + (b - a) * x;
    [line(0.0213, 0.0150), line(0.0180, 0.0120), line(0.0290, 0.0210)]
}

const CLASSES: usize = 11;
/// Follow both sprays from the face to the throat. `streams` are oxidizer and fuel, flows as shares of the total.
/// `jet`: for coaxial elements, the width of the ring [m] and how many there are; their spray burns inside a jet that is narrower
/// than the chamber and so faster, widening by 0.2 of the distance (a free turbulent jet) until it meets its neighbors.
fn march(c: &Contour, gas: &Gas, s: &[Stream; 2], pc: f64, jet: Option<(f64, f64)>, nu_l: f64) -> March {
    let n = 150;
    let zi = c.inlet().0;
    let z: Vec<f64> = (0..=n).map(|k| zi * (1. - (k as f64 / n as f64).powf(1.35))).collect();
    let at = PI * c.throat().1.powi(2);
    let area: Vec<f64> = z.iter().map(|z| PI * c.radius(*z).powi(2)).collect();
    let mut p0 = vec![pc * 1.02; n + 1];
    let hot = gas.at(s[0].flow);
    let (mut w_t, mut rt_t) = (0.95, gas.at(s[0].flow)[3]);
    let mut out = March { z: z.clone(), burned: vec![0.; n + 1], left: [0.; 2], p0: vec![], p: vec![pc; n + 1] };
    for _pass in 0..4 {
        let mut drops: Vec<(usize, Drop)> = vec![];
        for (k, q) in s.iter().enumerate() {
            if q.liquid.is_none() { continue }
            for i in 0..CLASSES {
                // Equal steps in the normal deviate, weighted by the density there.
                let x = -2.4 + 4.8 * i as f64 / (CLASSES - 1) as f64;
                let d = q.median * q.spread.powf(x);
                // Classes break off at staggered distances over the breakup length (golden-ratio order, so size and place do not go together).
                let begin = zi + q.begin * (0.5 + (i as f64 * 0.618).fract());
                drops.push((k, Drop { begin, d2: d * d, v: q.speed, t: q.t, d0: d, share: (-0.5 * x * x).exp(), mass: 1. }));
            }
        }
        for k in 0..2 {
            let t: f64 = drops.iter().filter(|d| d.0 == k).map(|d| d.1.share).sum();
            drops.iter_mut().filter(|d| d.0 == k).for_each(|d| d.1.share /= t);
        }
        let mut lnp = 0.;
        let mut prev: Option<(f64, f64, f64)> = None;
        let p0_t = p0[n];
        for i in 0..=n {
            let mut left = [0.; 2];
            for (k, d) in &drops { left[*k] += d.share * d.mass; }
            let f = [if s[0].liquid.is_some() { 1. - left[0] } else { 1. }, if s[1].liquid.is_some() { 1. - left[1] } else { 1. }];
            let (o, u_) = (s[0].flow * f[0], s[1].flow * f[1]);
            let w = (o + u_).max(0.01);
            let y = if o + u_ > 1e-6 { o / (o + u_) } else { s[0].flow };
            let g = gas.at(y);
            let (rt0, gam) = (g[3], g[4]);
            let q = (w / w_t) * (rt0 / rt_t).sqrt() * (p0_t / p0[i]) * at / area[i];
            let m = subsonic(q, gam);
            let fac = 1. + (gam - 1.) / 2. * m * m;
            let p = p0[i] * fac.powf(-gam / (gam - 1.));
            // What evaporates burns close to the drop, so a drop sits in burned gas of the overall mixture or hotter, however much
            // unburned gas passes further out (TR R-67 makes the same assumption).
            let e = if g[2] > hot[2] { g } else { hot };
            let tg = e[2] / fac;
            let (rho, u) = (p / (rt0 / fac), m * (gam * rt0 / fac).sqrt());
            // Stagnation pressure falls as mass and heat are added at speed (one-dimensional influence coefficients).
            if let Some((w1, r1, m1)) = prev {
                let mm = 0.25 * (m + m1).powi(2);
                lnp -= 0.5 * gam * mm * ((rt0 / r1).ln() + 2. * (w / w1).ln());
            } else {
                lnp = (gam / (gam - 1.)) * fac.ln();
            }
            prev = Some((w, rt0, m));
            p0[i] = 0.5 * (p0[i] + pc * lnp.exp());
            (out.burned[i], out.p[i]) = (o + u_, p);
            if i == n {
                (w_t, rt_t, out.left) = (w, rt0, [1. - f[0], 1. - f[1]]);
                break;
            }
            let dz = z[i + 1] - z[i];
            let u = jet.map_or(u, |(d, number)| {
                let own = number * PI / 4. * (d + 0.2 * (z[i] - zi)).powi(2);
                (u * (area[i] / own).max(1.)).min(0.8 * (gam * rt0).sqrt())
            });
            for (k, d) in drops.iter_mut() {
                if d.d2 <= 0. || z[i + 1] <= d.begin { continue }
                let l = s[*k].liquid.as_ref().unwrap();
                let mut left = dz.min(z[i + 1] - d.begin);
                // Liquid hotter than its boiling point flashes: on leaving the hole if injected warm, or as pressure falls in the
                // nozzle, which finishes off drops that were near critical (seen by Hersch and Rice).
                if p < l.pc {
                    let boil = l.boiling(p);
                    if d.t > boil + 0.5 {
                        let kept = (-l.cl * (d.t - boil) / l.latent(0.5 * (d.t + boil))).exp();
                        d.mass *= kept;
                        d.d2 *= kept.powf(2. / 3.);
                        d.t = boil;
                    }
                }
                for sub in 0..14 {
                    let dia = d.d2.sqrt();
                    let rl = l.density(d.t);
                    let du = u - d.v;
                    let re = rho * du.abs() * dia / e[5];
                    let nu = 2. + 0.6 * re.sqrt() * 0.86;
                    // Heat crosses a film that is half burned gas, half vapor, and is taken up by vapor.
                    let tf = d.t + (tg - d.t) / 3.;
                    let k_vapor = 0.026 * (30. / l.molar).sqrt() * (tf / 300.).powf(0.9);
                    let film = s[*k].boost * 0.5 * (e[6] * (tf / e[2]).powf(0.8) + k_vapor);
                    let (b, ts) = surface(l, p, tg, d.t, RU * e[2] / e[3] * 1e3, nu_l * l.kl * l.cpv / (film * nu));
                    let k2 = 4. * film / l.cpv * nu * (1. + b).ln() / rl;
                    let dt = (left / d.v.max(1.)).min(if sub < 13 { 0.2 * d.d2 / k2.max(1e-30) } else { f64::MAX });
                    // The core warms toward the surface.
                    d.t = ts - (ts - d.t) * (-dt * 6. * nu_l * l.kl / (rl * l.cl * d.d2)).exp();
                    let shrunk = (1. - dt * k2 / d.d2).max(0.);
                    d.mass *= shrunk.powf(1.5);
                    d.d2 *= shrunk;
                    let a = 0.75 * drag(re) * rho * du.abs() / (rl * dia);
                    let travelled = d.v.max(1.) * dt;
                    d.v = u - du / (1. + a * dt);
                    left -= travelled;
                    if d.mass < 1e-5 || d.d2 < 1e-6 * d.d0 * d.d0 {
                        (d.d2, d.mass) = (0., 0.);
                        break;
                    }
                    if left <= 1e-9 { break }
                }
            }
        }
    }
    out.p0 = p0;
    out
}

/// Straight-line interpolation in log x, held at the ends.
fn chart(pts: &[(f64, f64)], x: f64) -> f64 {
    let k = pts.partition_point(|p| p.0 <= x);
    if k == 0 { return pts[0].1 }
    if k == pts.len() { return pts[k - 1].1 }
    let (a, b) = (pts[k - 1], pts[k]);
    a.1 + (x / a.0).ln() / (b.0 / a.0).ln() * (b.1 - a.1)
}
/// Burick 1972 (NASA CR-120936, NTRS 19720026081), read off fig. 38: median drop over post bore against (Vg - Vl) / (Vl MR).
const COAX_DROPS: [(f64, f64); 6] = [(0.24, 0.28), (1., 0.235), (3., 0.18), (6., 0.135), (10., 0.112), (15., 0.095)];
/// Burick's mixing efficiency against (gas mass flux)^2 / (MR Vl), read off fig. 2 of Hulka and Jones (NTRS 20100034924); lbm^2/(ft^5 s).
const COAX_FLUSH: [(f64, f64); 6] = [(260., 0.59), (700., 0.68), (1500., 0.78), (2500., 0.85), (4000., 0.88), (6500., 0.87)];
const COAX_RECESSED: [(f64, f64); 7] = [(65., 0.58), (275., 0.67), (500., 0.73), (1000., 0.87), (2000., 0.95), (4000., 0.94), (9500., 0.85)];

/// Work out the burning. `pc` is the static pressure at the injector face, `mdot` the total flow, `eps` the nozzle's area ratio.
pub fn burn(inj: &Injector, prop: &Propellants, pc: f64, mdot: f64, c: &Contour, eps: f64) -> Burning {
    burn_with(inj, prop, &Gas::build(prop, pc, eps), pc, mdot, c, &TUNED, true)
}
/// The same with other fitted numbers, for the fit itself.
pub fn burn_with(inj: &Injector, prop: &Propellants, gas: &Gas, pc: f64, mdot: f64, c: &Contour, tuning: &Tuning, band: bool) -> Burning {
    let mut notes: Vec<String> = vec![];
    if inj.elements.is_none() && inj.element != Element::Pintle { notes.push("the number of elements was not given: a rule of thumb set it, and drop size and mixing follow from it".into()); }
    if matches!(inj.element, Element::SwirlCoax | Element::UnlikeDoublet | Element::Pintle) { notes.push("no firing in the calibration set used this element: the efficiency and its band are less certain than for shear coaxial, like doublet and triplet elements".into()); }
    let r = prop.ratio;
    let flow = [r / (1. + r), 1. / (1. + r)];
    // How many elements: a rule of thumb for flow per element (guessed; 0.02 kg/s in a small thruster, 1.5 kg/s in a very large engine).
    let count = inj.elements.unwrap_or_else(|| if inj.element == Element::Pintle { 1 } else { (mdot / (0.045 * mdot.powf(0.45))).round().max(1.) as usize });
    // The pintle's radial jets: about one per 0.1 kg/s, at least 8 (guessed).
    let jets = if inj.element == Element::Pintle { (mdot / 0.1).clamp(8., 60.) } else { count as f64 };
    let coax = matches!(inj.element, Element::ShearCoax | Element::SwirlCoax);
    let drops = [inj.drop_oxidizer, inj.drop_fuel];
    let is_gas = [inj.gas == GasSide::Oxidizer, inj.gas == GasSide::Fuel];
    // A propellant without an entry in `LIQUIDS` is treated as RP-1, and says so.
    let liquids = [(0, prop.liquid_oxidizer), (1, prop.liquid_fuel)].map(|(k, l)| {
        if l.is_none() && !is_gas[k] { notes.push(format!("no liquid properties for {}: RP-1's were used", if k == 0 { &prop.oxidizer } else { &prop.fuel[0].0 })); }
        l.or(if is_gas[k] { None } else { Liquid::named("RP-1") })
    });
    let names = [prop.oxidizer.clone(), prop.fuel[0].0.clone()];
    let given_t = [inj.oxidizer_k, inj.fuel_k];
    let holes_given = [inj.hole_oxidizer_mm, inj.hole_fuel_mm];
    // Holes per element on each side.
    let per = |k: usize| match inj.element { Element::LikeDoublet => 2., Element::Triplet => if k == 0 { 2. } else { 1. }, _ => 1. };
    let (mut speed, mut hole, mut dens, mut temp) = ([0.; 2], [0.; 2], [0.; 2], [0.; 2]);
    for k in 0..2 {
        let w = mdot * flow[k] * if k == 1 { 1. - inj.film } else { 1. };
        if is_gas[k] {
            let molar = liquids[k].map_or(28., |l| l.molar) * 1e-3;
            let t = given_t[k].unwrap_or(290.);
            let g: f64 = 1.35;
            let cp = g / (g - 1.) * RU / molar;
            let v = 0.85 * (2. * cp * t * (1. - (1. + drops[k]).powf(-(g - 1.) / g))).sqrt();
            (speed[k], dens[k], temp[k]) = (v, pc * molar / (RU * t), t);
            if let Some(h) = holes_given[k] {
                // For a coaxial element the "hole" of the gas side is the diameter with the same area as its ring.
                hole[k] = h * 1e-3;
                speed[k] = w / jets / (dens[k] * PI / 4. * hole[k] * hole[k]);
            } else {
                hole[k] = (4. * w / jets / (PI * dens[k] * v)).sqrt();
            }
        } else {
            let l = liquids[k].unwrap();
            let t = given_t[k].unwrap_or(l.t_ref).min(0.95 * l.tc);
            let rho = l.density(t);
            // Holes pass 0.8 of the ideal flow (a typical discharge coefficient), so the mean speed is 0.8 of Bernoulli's.
            let v = 0.8 * (2. * drops[k] * pc / rho).sqrt();
            let number = jets * per(k);
            hole[k] = holes_given[k].map_or_else(|| (4. * w / number / (PI * rho * v)).sqrt(), |h| h * 1e-3);
            speed[k] = w / number / (rho * PI / 4. * hole[k] * hole[k]);
            (dens[k], temp[k]) = (rho, t);
        }
    }
    let momentum_ratio = (flow[1] * speed[1]) / (flow[0] * speed[0]);

    // Drop sizes in still air from cold-flow tests, times the multiplier for a burning chamber.
    let (ft, inch) = (0.3048, 0.0254);
    // Impinging sprays were measured in room air; drops shrink as gas density to the 1/4 power (Ingebo, NACA TN 4222).
    let thick = (pc / gas.at(flow[0])[3] / 1.2).powf(-0.25);
    let mut sprays = vec![];
    let mut median = [0.; 2];
    for k in 0..2 {
        if is_gas[k] { continue }
        let l = liquids[k].unwrap();
        let (v, d, t) = (speed[k], hole[k], temp[k]);
        let other = 1 - k;
        let wax = l.against_wax(t);
        let m = match inj.element {
            Element::ShearCoax if is_gas[other] => {
                let x = (speed[other] - v).max(0.05 * v) / (v * flow[k] / flow[other]);
                if !(0.24..=15.).contains(&x) { notes.push(format!("coaxial velocity parameter {x:.1} is outside the drop-size tests (0.24 to 15)")); }
                tuning.coax * chart(&COAX_DROPS, x) * d * wax
            }
            Element::SwirlCoax | Element::ShearCoax => {
                // Lefebvre's pressure-swirl atomizer (recalled), in the gas the cone sprays into; turned from Sauter to median size.
                let hot = if is_gas[other] { dens[other] } else { pc / gas.at(flow[0])[3] };
                let w = mdot * flow[k] / jets;
                let sauter = 2.25 * (l.tension(t) * l.viscosity(t) * w).powf(0.25) * (drops[k] * pc).powf(-0.5) * hot.powf(-0.25);
                tuning.coax * sauter * (0.5 * SPREAD_COAX.ln().powi(2)).exp()
            }
            // SP-8089 eq. 4: median drop [microns], speed in ft/s, hole in inches, 60 degree impingement, flat velocity profile.
            Element::LikeDoublet => tuning.impinging * thick * 1e-6 * 1.6e5 / (v / ft) * (d / inch).powf(0.57) * wax,
            // SP-8089 eq. 2, used for both sides.
            Element::UnlikeDoublet | Element::Pintle => {
                let pd = dens[k] * v * v / (dens[other] * speed[other].powi(2));
                tuning.impinging * thick * 1e-6 * 2.9e4 * (v / ft).powf(-0.766) * (d / inch).powf(0.293) * pd.powf(0.165) * wax
            }
            // Zajac's triplets (1.7 mm holes, table 2 of the review) with the unlike doublet's hole-size power.
            Element::Triplet => tuning.triplets * thick * 1e-6 * 3.03e4 * (v * 100.).powf(-0.575) * (d / 0.0017).powf(0.293) * wax,
        };
        median[k] = m;
        sprays.push(Spray { propellant: names[k].clone(), hole_mm: d * 1e3, speed: v, weber: dens[k] * v * v * d / l.tension(t), median_um: m * 1e6, left_at_throat: 0., supercritical: pc > l.pc });
        if pc > l.pc { notes.push(format!("{}: chamber pressure is above critical, so drops become gas on reaching {:.0} K; the correlations were measured below critical", names[k], l.tc)); }
    }

    // Mixing efficiency at the reference plane.
    let mix = inj.mixing.unwrap_or_else(|| match inj.element {
        Element::ShearCoax if is_gas[0] || is_gas[1] => {
            let g = if is_gas[1] { 1 } else { 0 };
            let flux = dens[g] * speed[g] / 4.8824;
            let x = flux * flux / (flow[1 - g] / flow[g] * speed[1 - g] / ft);
            let pts: &[(f64, f64)] = if inj.recessed { &COAX_RECESSED } else { &COAX_FLUSH };
            if x < pts[0].0 || x > pts[pts.len() - 1].0 { notes.push(format!("coaxial mixing parameter {x:.0} is outside the tests ({} to {})", pts[0].0, pts[pts.len() - 1].0)); }
            chart(pts, x)
        }
        // Swirl: 94 to 95% with light gas, 88% with dense fuel (Hulka and Jones, NTRS 20100034924).
        Element::SwirlCoax | Element::ShearCoax => if dens[1].min(dens[0]) < 60. { 0.94 } else { 0.88 },
        Element::LikeDoublet => tuning.like,
        Element::Triplet => tuning.triplet,
        Element::UnlikeDoublet | Element::Pintle => {
            // Best when rho v^2 d is equal on both sides (Rupe); falls off as the balance leaves one half.
            let q = |k: usize| dens[k] * speed[k].powi(2) * hole[k];
            let n = q(0) / (q(0) + q(1));
            if inj.element == Element::Pintle { tuning.unlike } else { tuning.unlike - 0.6 * (n - 0.5).abs() }
        }
    }).clamp(0.3, 0.995);
    let length = -c.inlet().0;
    let spacing = 2. * c.inlet().1 / (count as f64).sqrt();
    let fade = (tuning.reach * spacing / length).powf(tuning.fading).min(1.);
    // Rupe: 1 - E = mean |y - Y| / (2 Y (1 - Y)).
    let mean_off = |scale: f64| 2. * flow[0] * flow[1] * (1. - mix) * fade * scale;

    // Tubes: a five-point normal spread of oxidizer share, and the wall film with the core gas it takes up on its way to the throat.
    let film_mass = inj.film * flow[1];
    // Mass of core gas per mass of film: central, least, most. A gas film takes it up at a measured rate per wall area; for a liquid
    // film the old guess stands.
    let taken: [f64; 3] = if film_mass > 0. && is_gas[1] {
        let core_ratio = flow[0] / (flow[1] - film_mass);
        if !(2. ..=8.).contains(&core_ratio) { notes.push(format!("the core burns at a mixture ratio of {core_ratio:.0}; the mixing of cooling films was measured between 2 and 8")); }
        // Wall area over flow area, injector to throat.
        let (a, n) = (c.inlet().0, 400);
        let reach: f64 = (0..n).map(|i| {
            let (z0, z1) = (a * (1. - i as f64 / n as f64), a * (1. - (i + 1) as f64 / n as f64));
            let (r0, r1) = (c.radius(z0), c.radius(z1));
            4. * (z1 - z0).hypot(r1 - r0) / (r0 + r1)
        }).sum();
        film_uptake(core_ratio).map(|k| (k * reach).min(0.9 * (1. - film_mass)) / film_mass)
    } else { [1., 0., 3.] };
    let tubes = |scale: f64, entrain: f64| -> Vec<(f64, f64, bool)> {
        let core = 1. - film_mass * (1. + entrain);
        let y0 = flow[0] / (1. - film_mass);
        let s = mean_off(scale) / 0.798;
        let mut v: Vec<(f64, f64, bool)> = [(-2.857, 0.01126), (-1.3556, 0.22208), (0., 0.53333), (1.3556, 0.22208), (2.857, 0.01126)].iter().map(|(x, w)| (core * w, (y0 + x * s).clamp(0.02, 0.985), false)).collect();
        if film_mass > 0. { v.push((film_mass * (1. + entrain), y0 * entrain / (1. + entrain), true)); }
        v
    };
    let speed_of = |f: [f64; 2], tubes: &[(f64, f64, bool)], j: usize| -> f64 {
        tubes.iter().map(|(w, y, _)| { let (o, u) = (y * f[0], (1. - y) * f[1]); w * (o + u) * gas.at(o / (o + u).max(1e-9))[j] }).sum::<f64>()
    };
    let run = |scale: f64| {
        let s: [Stream; 2] = std::array::from_fn(|k| Stream { liquid: if is_gas[k] { None } else { liquids[k] }, begin: tuning.atomize * hole[k], flow: flow[k], median: median[k] * scale, spread: if coax { SPREAD_COAX } else { SPREAD_IMPINGING }, boost: if names[k].contains("N2") || names[k].contains("H2O2") { tuning.storables } else { 1. }, speed: speed[k], t: temp[k] });
        march(c, gas, &s, pc, coax.then(|| ((hole[0].powi(2) + hole[1].powi(2)).sqrt() * 1.1, jets)), tuning.inside)
    };
    let m = run(1.);
    let ideal = gas.at(flow[0]);
    let done = [1. - m.left[0], 1. - m.left[1]];
    let t = tubes(1., taken[0]);
    let eff = |f: [f64; 2], t: &[(f64, f64, bool)]| [0, 1].map(|j| (speed_of(f, t, j) / ideal[j]).min(1.));
    let central = eff(done, &t);
    // Band: the scatter of the hot-fire fit in drop size, of measured mixing levels, and the range of film mixing.
    let (fine, coarse) = if band { (run(1. / DROP_SCATTER).left, run(DROP_SCATTER).left) } else { (m.left, m.left) };
    let mut lo = [0.; 2];
    let mut hi = [0.; 2];
    let ends = [(eff([1. - coarse[0], 1. - coarse[1]], &t), eff([1. - fine[0], 1. - fine[1]], &t)), (eff(done, &tubes(1. + MIX_SCATTER, taken[0])), eff(done, &tubes(1. - MIX_SCATTER, taken[0]))), (eff(done, &tubes(1., taken[1])), eff(done, &tubes(1., taken[2])))];
    for (a, b) in ends {
        for j in 0..2 {
            lo[j] += (central[j] - a[j].min(b[j])).max(0.).powi(2);
            hi[j] += (a[j].max(b[j]) - central[j]).max(0.).powi(2);
        }
    }
    let band = |j: usize| [central[j], central[j] - lo[j].sqrt(), (central[j] + hi[j].sqrt()).min(1.)];
    let mut k = 0;
    for (side, g) in is_gas.iter().enumerate() {
        if !g { sprays[k].left_at_throat = m.left[side]; k += 1; }
    }
    // Lay the tubes out across the radius by equal-pressure area: the film outside, the core streaks (spread everywhere) from the axis.
    let mut a = 0.;
    let tubes_out = t.iter().map(|(w, y, film)| { a += w; Tube { mass: *w, ratio: y / (1. - y), radius: a.min(1.).sqrt(), film: *film } }).collect();
    let entrance = { let rc = c.inlet().1; m.z.iter().rposition(|z| c.radius(*z) > 0.999 * rc).unwrap_or(0) };
    let whole = [(1., flow[0], false)];
    Burning {
        release: m.z.iter().copied().zip(m.burned.iter().copied()).collect(),
        tubes: tubes_out,
        unburned_liquid: m.left[0] * flow[0] + m.left[1] * flow[1],
        efficiency: band(0),
        isp_efficiency: band(1),
        vaporization_efficiency: (speed_of(done, &whole, 0) / ideal[0]).min(1.),
        mixing_efficiency: 1. - (1. - mix) * fade,
        elements: count,
        momentum_ratio,
        sprays,
        pressure: m.z.iter().copied().zip(m.p.iter().copied()).collect(),
        p0_ratio: m.p0[entrance] / pc,
        p0_throat_ratio: m.p0[m.p0.len() - 1] / pc,
        notes: { if coax && !is_gas[0] && !is_gas[1] { notes.push("a coaxial element with two liquids is outside every correlation used here".into()); } notes },
    }
}
/// One standard deviation of the drop-size multiplier and of the streak strength. Guessed, then checked: with 1% for measurement error the
/// band holds 27 of the 34 firings that burned 90% or more.
pub const DROP_SCATTER: f64 = 1.3;
pub const MIX_SCATTER: f64 = 0.25;
