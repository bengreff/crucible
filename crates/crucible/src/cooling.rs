//! Cooling and walls: how hot the wall gets, what the coolant picks up, and whether the wall survives.
//!
//! The gas side comes in as heat flux against wall temperature at each station (the boundary layer supplies it). Each station is solved
//! as a two-dimensional wall between channels; the coolant is marched along them as a real fluid. Everything else is a published
//! correlation, named where it is used, with its scatter carried into the band. Nothing is fitted to an engine.
use crate::{boundary::{march, Edge, LayerTable, Options, Wall}, coolant::*, ledger::{Band, Source}};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, f64::consts::PI, sync::OnceLock};

const SIGMA: f64 = 5.670_374_419e-8;

// ---------------------------------------------------------------- what the user writes

/// How the wall is kept alive.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Cooling {
    /// The wall is held at this temperature by something not modeled.
    Fixed { temperature_k: f64 },
    /// A coolant runs through channels in the wall.
    Regenerative(Regenerative),
    /// A layer of coolant is laid along the wall, which is itself cooled by `wall`.
    Film(Film),
    /// The wall glows: it radiates its heat away from the outside.
    Radiative { material: String, #[serde(default = "glow")] emissivity: f64, #[serde(default = "thin")] thickness_mm: f64 },
    /// The wall chars and wears away slowly.
    Ablative { material: String, burn_time_s: f64 },
    /// Different cooling along the engine, listed from the injector to the exit.
    Regions(Vec<Region>),
}
fn glow() -> f64 { 0.8 }
fn thin() -> f64 { 0.8 }
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    /// Where this region ends; the last one runs to the exit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub until: Option<Place>,
    pub cooling: Cooling,
}
/// A place along the wall.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Place {
    Injector,
    Throat,
    /// Area over throat area, upstream or downstream of the throat.
    Chamber(f64),
    Nozzle(f64),
    /// Distance from the throat, positive toward the exit.
    ZMm(f64),
}
/// A channel dimension: one value, or values at the chamber, throat and exit (following the wall radius between), or [z mm, value] points.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Size {
    One(f64),
    Ends { chamber: f64, throat: f64, exit: f64 },
    Points(Vec<[f64; 2]>),
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    /// In at the exit end, out at the injector end.
    #[default]
    Counter,
    /// In at the injector end.
    Co,
    /// In at a station: down to the end through every second channel, then back up the whole length.
    Entry(Place),
}
/// Channels in the wall. Anything left out is designed for the user (`Regenerative::complete`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Regenerative {
    pub coolant: String,
    /// Share of that propellant's flow that goes through the channels.
    #[serde(default = "all")]
    pub share: f64,
    /// The flow itself, for a coolant that is not a propellant.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow_kg_s: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inlet_temperature_k: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inlet_pressure_mpa: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub channels: Option<Size>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub width_mm: Option<Size>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub height_mm: Option<Size>,
    /// Metal between the hot gas and the coolant.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_mm: Option<Size>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    /// Equivalent sand roughness of the channels.
    #[serde(default = "milled")]
    pub roughness_um: f64,
    /// Brazed tubes with round crowns instead of milled slots: they carry the coolant's pressure as hoops, not as flat plates.
    #[serde(default)]
    pub tubes: bool,
    #[serde(default)]
    pub direction: Direction,
}
fn all() -> f64 { 1. }
fn milled() -> f64 { 2. }
impl Regenerative {
    /// "Cooled by this propellant", everything else to be designed.
    pub fn with(coolant: &str) -> Self {
        Regenerative { coolant: coolant.into(), share: 1., flow_kg_s: None, inlet_temperature_k: None, inlet_pressure_mpa: None, channels: None, width_mm: None, height_mm: None, wall_mm: None, material: None, roughness_um: milled(), tubes: false, direction: Direction::Counter }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Film {
    pub coolant: String,
    /// Share of that propellant's flow laid along the wall.
    pub fraction: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inlet_temperature_k: Option<f64>,
    #[serde(default = "at_injector")]
    pub slot: Place,
    /// Coolant speed over gas speed at the slot (gas films).
    #[serde(default = "all")]
    pub velocity_ratio: f64,
    /// What cools the wall underneath.
    pub wall: Box<Cooling>,
}
fn at_injector() -> Place { Place::Injector }

// ---------------------------------------------------------------- what the engine supplies

/// The gas at the edge of the wall layer.
#[derive(Clone, Copy, Debug, Default)]
pub struct Gas {
    pub t: f64,
    pub p: f64,
    pub u: f64,
    pub rho: f64,
    pub cp: f64,
    /// Mole fractions of the two gases that radiate.
    pub h2o: f64,
    pub co2: f64,
}
/// One station of the wall.
#[derive(Clone, Debug, Default)]
pub struct Site {
    pub z: f64,
    pub r: f64,
    /// Convective heat flux [W/m^2] at two or more wall temperatures [K], coldest first.
    pub q: Vec<(f64, f64)>,
    pub gas: Gas,
}
impl Site {
    fn conv(&self, t: f64) -> f64 {
        let q = &self.q;
        let i = q.partition_point(|v| v.0 <= t).clamp(1, q.len() - 1);
        let (a, b) = (q[i - 1], q[i]);
        a.1 + (t - a.0) / (b.0 - a.0) * (b.1 - a.1)
    }
    /// Wall temperature that would receive no heat.
    fn adiabatic(&self) -> f64 {
        let (a, b) = (self.q[self.q.len() - 2], self.q[self.q.len() - 1]);
        if b.1 >= a.1 { return self.gas.t.max(b.0) }
        b.0 + b.1 * (b.0 - a.0) / (a.1 - b.1)
    }
}
/// Convective flux at every edge station for several uniform wall temperatures, from the boundary layer: the `q` of each `Site`.
pub fn flux_table(gas: &LayerTable, edge: &[Edge], temperatures: &[f64], opt: Options) -> Vec<Vec<(f64, f64)>> {
    let runs: Vec<Vec<f64>> = temperatures.par_iter().map(|t| {
        let wall: Vec<Wall> = edge.iter().map(|e| Wall::Enthalpy(gas.h_at_t(e.p, *t))).collect();
        march(gas, edge, &wall, opt).iter().map(|s| s.q).collect()
    }).collect();
    // The layer has no thickness at its first stations, so the flux there means nothing: hold the first value past its start.
    let start = |i: usize| i.max(edge.iter().position(|e| e.x > 0.5 * e.r).unwrap_or(0));
    (0..edge.len()).map(|i| temperatures.iter().zip(&runs).map(|(t, q)| (*t, q[start(i)])).collect()).collect()
}
/// The engine around the wall.
#[derive(Clone, Debug, Default)]
pub struct Hot {
    /// Stations from the injector to the exit.
    pub sites: Vec<Site>,
    pub mdot: f64,
    pub p0: f64,
    /// Propellant names and flows [kg/s].
    pub flows: Vec<(String, f64)>,
    /// The flame is sooty and leaves carbon on the wall (kerosene).
    pub soot: bool,
}

// ---------------------------------------------------------------- what comes back

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct WallSite {
    pub z: f64,
    /// Gas side: average around the circumference, and the hottest point (over the middle of a channel or a rib).
    pub t_hot: f64,
    pub t_peak: f64,
    /// Hottest wetted point.
    pub t_cold: f64,
    pub q: f64,
    pub q_radiation: f64,
    pub coolant_t: f64,
    pub coolant_p: f64,
    pub coolant_speed: f64,
    pub coolant_mach: f64,
    pub coolant_film: f64,
    /// Elastic stress in the hot wall over its yield strength: from pressure alone, and with the temperature difference.
    pub pressure_stress: f64,
    pub total_stress: f64,
    pub film_effectiveness: f64,
    /// Depth charred at the end of the burn [m].
    pub char_depth: f64,
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Circuit {
    pub coolant: String,
    /// One of the engine's own propellants, so its heat comes back through the injector.
    pub propellant: bool,
    pub mdot: f64,
    pub t_in: f64,
    pub p_in: f64,
    pub t_out: f64,
    pub p_out: f64,
    /// Heat picked up: per second, and per kilogram of coolant (add this to the propellant's enthalpy at the injector).
    pub heat: f64,
    pub dh: f64,
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Walls {
    pub sites: Vec<WallSite>,
    pub circuits: Vec<Circuit>,
    pub warnings: Vec<String>,
    /// The channels actually used, with every blank filled in.
    pub built: Vec<Regenerative>,
    /// peak_wall_k, coolant_rise_k, pressure_drop_mpa, heat_mw (whichever apply).
    pub bands: BTreeMap<String, Band>,
}

// ---------------------------------------------------------------- materials

#[derive(Clone, Debug, Deserialize)]
pub struct Metal {
    pub name: String,
    pub source: String,
    temperature: Vec<f64>,
    conductivity: Vec<f64>,
    modulus_gpa: Vec<f64>,
    expansion: Vec<f64>,
    yield_mpa: Vec<f64>,
    pub poisson: f64,
    pub density: f64,
    pub melts_at: f64,
    pub limit: f64,
    pub limit_reason: String,
}
#[derive(Clone, Debug, Deserialize)]
struct Ablator {
    name: String,
    correction: f64,
    resin_fraction: f64,
    pyrolyzed_fraction: f64,
    gas_heat_capacity: f64,
    density: f64,
    char_conductivity: f64,
    pyrolysis_heat: f64,
    decomposes_at: f64,
    nozzle_b_m: f64,
    nozzle_decay: f64,
    surface_temperature: f64,
}
#[derive(Deserialize)]
struct Shelf {
    metals: Vec<Metal>,
    ablatives: Vec<Ablator>,
}
fn shelf() -> &'static Shelf {
    static S: OnceLock<Shelf> = OnceLock::new();
    S.get_or_init(|| serde_json::from_str(include_str!("../../../data/materials.json")).expect("data/materials.json"))
}
/// Names of the ablative liners there is data for.
pub fn ablators() -> Vec<String> { shelf().ablatives.iter().map(|a| a.name.clone()).collect() }
pub fn metals() -> impl Iterator<Item = &'static Metal> {
    shelf().metals.iter()
}
fn metal(name: &str) -> Result<&'static Metal, String> {
    metals().find(|m| m.name == name).ok_or_else(|| format!("no wall material called {name}; there are {}", metals().map(|m| m.name.as_str()).collect::<Vec<_>>().join(", ")))
}
impl Metal {
    fn look(&self, v: &[f64], t: f64) -> f64 {
        let i = self.temperature.partition_point(|x| *x <= t).clamp(1, v.len() - 1);
        let f = ((t - self.temperature[i - 1]) / (self.temperature[i] - self.temperature[i - 1])).clamp(0., 1.);
        v[i - 1] + f * (v[i] - v[i - 1])
    }
    pub fn conductivity(&self, t: f64) -> f64 {
        self.look(&self.conductivity, t)
    }
    /// Yield strength [Pa]; falls to nothing between the data's end and melting.
    pub fn strength(&self, t: f64) -> f64 {
        let end = *self.temperature.last().unwrap();
        1e6 * self.look(&self.yield_mpa, t) * if t > end { ((self.melts_at - t) / (self.melts_at - end).max(1.)).clamp(0.01, 1.) } else { 1. }
    }
}

// ---------------------------------------------------------------- correlations

/// Hottel emissivity of water vapor and carbon dioxide, B. Leckner's fit (Combustion and Flame 19, 1972; coefficients from memory).
/// `pa_l` are partial pressures times path [bar cm]. The fit covers 400 to 2,500 K and up to 1,000 bar cm; both are held at the ends.
pub fn emissivity(t: f64, p_bar: f64, h2o: f64, co2: f64, l_cm: f64) -> f64 {
    let th = t.clamp(400., 2500.) / 1000.;
    let one = |x: f64, c: &[[f64; 4]; 3], pe: f64, a: f64, b: f64, e: f64, lm: f64| {
        if x <= 0. { return 0. }
        let pl = (x * p_bar * l_cm).clamp(1e-3, 1000.);
        let l = pl.log10();
        let e0 = (0..3).map(|i| (0..4).map(|j| c[i][j] * th.powi(j as i32)).sum::<f64>() * l.powi(i as i32)).sum::<f64>().exp();
        e0 * (1. - (a - 1.) * (1. - pe) / (a + b - 1. + pe) * (-e * (lm / pl).log10().powi(2)).exp())
    };
    const W: [[f64; 4]; 3] = [[-2.2118, -1.1987, 0.035596, 0.], [0.85667, 0.93048, -0.14391, 0.], [-0.10838, -0.17156, 0.045915, 0.]];
    const D: [[f64; 4]; 3] = [[-3.9893, 2.7669, -2.1081, 0.39163], [1.2710, -1.1090, 1.0195, -0.21897], [-0.23678, 0.19731, -0.19544, 0.044644]];
    let w = one(h2o, &W, p_bar * (1. + 2.56 * h2o / th.sqrt()), if th < 0.75 { 2.144 } else { 1.888 - 2.053 * th.log10() }, 1.1 / th.powf(1.4), 0.5, 13.2 * th * th);
    let d = one(co2, &D, p_bar * (1. + 0.28 * co2), 1. + 0.1 / th.powf(1.45), 0.23, 1.47, if th < 0.7 { 0.054 / (th * th) } else { 0.225 * th * th });
    let (sum, z) = ((h2o + co2) * p_bar * l_cm, h2o / (h2o + co2).max(1e-12));
    let overlap = if sum > 1. && h2o > 0. && co2 > 0. { (z / (10.7 + 101. * z) - 0.0089 * z.powf(10.4)) * sum.min(1000.).log10().powf(2.76) } else { 0. };
    (w + d - overlap).clamp(0., 0.99)
}

/// Friction factor (Darcy), S. E. Haaland 1983; laminar below 2,300.
fn friction(re: f64, rel: f64) -> f64 {
    if re < 2300. { return 64. / re.max(1.) }
    (-1.8 * ((rel / 3.7).powf(1.11) + 6.9 / re).log10()).powi(-2)
}
/// Nusselt number and its 90% scatter, for bulk state `b`, wall state `w` and distance `xd` (in diameters) from the inlet.
fn nusselt(c: &Coolant, p: f64, re: f64, b: &Props, w: &Props, h_b: f64, h_w: f64, xd: f64) -> (f64, f64) {
    let pr = b.prandtl();
    let xd = xd.max(2.);
    if re < 2300. { return (4.36, 0.3) }
    let supercritical = p >= c.p_crit;
    match c.name.as_str() {
        // M. F. Taylor, NASA TN D-4332 (1968), eq. 20: Re 7,500 to 1.4e7, Tw/Tb 1.1 to 27.6, x/D 2 to 252. 87% of 3,674 points within 25%;
        // only 40% near the critical point (below 3.65 MPa and colder than the pseudo-critical temperature).
        "parahydrogen" | "hydrogen" if supercritical || b.t > c.t_crit => (0.023 * re.powf(0.8) * pr.powf(0.4) * (w.t / b.t).max(1.).powf(-(0.57 - 1.59 / xd)), if p < 3.65e6 && b.t < 60. { 0.5 } else { 0.27 }),
        // Spencer and Rousar, NASA CR-135339 (1977), eq. 7: 5 to 35 MPa, bulk 100 to 500 K, wall 125 to 1,000 K. 95% of points within 30%.
        "oxygen" if supercritical => {
            let cpm = if (w.t - b.t).abs() > 1. { ((h_w - h_b) / (w.t - b.t)).max(100.) } else { b.cp };
            (0.0025 * re * pr.powf(0.4) * (b.rho / w.rho).powf(-0.5) * (b.k / w.k).sqrt() * (cpm / b.cp).powf(2. / 3.) * (p / c.p_crit).powf(-0.2) * (1. + 2. / xd), 0.27)
        }
        // Giovanetti, Spadaccini and Szetela, NASA CR-168277 (1983), table XII, note 2: heated tubes with RP-1 and propane, 638 points,
        // 82% within 30%.
        "rp1" => (0.044 * re.powf(0.76) * pr.powf(0.4) * (1. + 2. / xd), 0.36),
        // J. D. Jackson's form of Krasnoshchekov and Protopopov for any fluid above its critical pressure (from memory). The scatter is
        // widened to reach NASA CR-168277's fit of RP-1, propane and natural gas (table XII, note 1), which gives up to 40% more for methane.
        _ if supercritical => {
            let cpm = if (w.t - b.t).abs() > 1. { ((h_w - h_b) / (w.t - b.t)).max(100.) } else { b.cp };
            (0.0183 * re.powf(0.82) * pr.powf(0.5) * (w.rho / b.rho).min(1.).powf(0.3) * (cpm / b.cp).powf(0.4 + if b.t < 1.2 * c.t_crit { 0.2 * (w.t / c.t_crit - 1.).clamp(0., 1.) } else { 0. }) * (1. + 2. / xd), 0.38)
        }
        // V. Gnielinski 1976 for liquids: Re 2,300 to 5e6, Pr 0.5 to 2,000; about 90% of its data within 20%.
        _ => {
            let f = friction(re, 0.) / 8.;
            (f * (re - 1000.) * pr / (1. + 12.7 * f.sqrt() * (pr.powf(2. / 3.) - 1.)) * (1. + xd.powf(-2. / 3.)) * (b.mu / w.mu).clamp(0.2, 5.).powf(0.11), 0.2)
        }
    }
}
/// Burnout heat flux of a subcooled liquid: Hall and Mudawar 2000 (from memory), fitted to 4,860 water points with 14% RMS error.
/// Used for the other liquids through its dimensionless groups.
pub fn burnout(g: f64, d: f64, h: f64, s: &Saturation) -> f64 {
    let lat = s.h_vapor - s.h_liquid;
    let r = s.rho_liquid / s.rho_vapor;
    let we = g * g * d / (s.rho_liquid * s.sigma);
    0.0722 * we.powf(-0.312) * r.powf(-0.644) * (1. - 0.9 * r.powf(0.724) * (h - s.h_liquid) / lat).max(0.) * g * lat
}
/// Carbon deposit left by kerosene flames [m^2 K/W] at area ratio `e`, as (none, central, most).
/// Central: 2.7e-5 at the throat, which is what figures 10 and 12 of NASA TP-2862 (Masters, Armstrong and Price 1988: LOX/RP-1 calorimeters
/// at 4.3 and 13.8 MPa) imply. Most: eight times that, the apparent resistance of its fuel-rich outer zone at 4.1 MPa (figure 11c).
/// The much larger values of Huzel and Huang's figure 4-25 (3.8e-4 at the throat) would not let the fluxes measured there through; only the
/// figure's shape along the chamber is used.
pub fn soot_resistance(e: f64, nozzle: bool) -> [f64; 3] {
    let shape = if nozzle { curve(e, &[(1., 1125.), (2., 1290.), (3., 1430.), (4., 1560.), (5., 1645.), (6., 1750.), (8., 1900.), (10., 2000.), (14., 2070.)]) } else { curve(e, &[(1., 1125.), (1.6, 1670.)]) } / 1125.;
    [0., 2.7e-5 * shape, 2.2e-4 * shape]
}
fn curve(x: f64, t: &[(f64, f64)]) -> f64 {
    let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1);
    t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1)
}

/// The ranges of the correlations, as multipliers on the central model.
#[derive(Clone, Copy, Debug)]
struct Knobs { coolant: f64, friction: f64, radiation: f64, soot: f64, film: f64 }
const CENTRAL: Knobs = Knobs { coolant: 0., friction: 1., radiation: 0., soot: 0., film: 1. };

// ---------------------------------------------------------------- the solver

/// Heat paths through one pitch of the wall, for a unit coolant-side film `h`: a slab of thickness `t` with a uniform flux on top, the
/// channel floor (width `w`) and the rib root (width `b`) drawing different fluxes below, solved by Fourier series, and the rib as a fin.
/// This is the two-dimensional correction to the usual fin formula.
#[derive(Clone, Copy, Debug)]
pub struct Section { pub u: f64, pub floor: f64, pub rib: f64, root: f64, m: f64, len: f64, pub top_mid: f64, pub top_rib: f64, pub floor_flux: f64 }
impl Section {
    /// All results are per degree of (slab's lower mean face minus coolant): `u` the conductance per pitch area; `floor` and `rib` the
    /// floor's and the rib's mean temperature above the coolant; `top_mid` and `top_rib` the hot face's extra temperature over the
    /// channel's middle and the rib's; `floor_flux` the flux into the coolant at the floor.
    pub fn new(h: f64, k: f64, w: f64, b: f64, t: f64, height: f64) -> Self {
        let pitch = w + b;
        let m = (2. * h / (k * b)).sqrt();
        let len = height + 0.5 * w; // the rib also feeds its half of the closed-out top
        let g = (2. * h * k / b).sqrt() * (m * len).tanh();
        let (mut floor, mut mid, mut over) = (0., 0., 0.);
        for n in 1..=16 {
            let a = n as f64 * PI;
            let (l, s) = (2. * a / pitch, (a * w / pitch).sin());
            floor += 2. * s * s / (a * a) / ((l * t).tanh() * k * l);
            let q = 2. * s / a / (k * l * (l * t).sinh());
            mid += q;
            over += if n % 2 == 0 { q } else { -q };
        }
        let (ff, fr) = (floor * pitch / w, floor * pitch / b);
        let d = (h - g) / (1. + h * ff + g * fr);
        let (tf, tr) = (1. - d * ff, 1. + d * fr);
        Section { u: (h * tf * w + g * tr * b) / pitch, floor: tf, rib: tr * (m * len).tanh() / (m * len), root: tr, m, len, top_mid: -d * mid, top_rib: -d * over, floor_flux: h * tf }
    }
    /// The rib's temperature above the coolant a distance `y` out from the channel floor, on the same scale; past the channel's top it is
    /// the outer shell's.
    pub fn rib_at(&self, y: f64) -> f64 {
        self.root * (self.m * (self.len - y).max(0.)).cosh() / (self.m * self.len).cosh()
    }
}

struct Channel { n: f64, w: f64, h: f64, t: f64, split: f64 }
#[derive(Clone, Copy)]
struct Geometry { zt: f64, rt: f64, rc: f64, re: f64 }
impl Geometry {
    fn of(s: &[Site]) -> Self {
        let i = (0..s.len()).min_by(|a, b| s[*a].r.total_cmp(&s[*b].r)).unwrap();
        Geometry { zt: s[i].z, rt: s[i].r, rc: s[0].r, re: s[s.len() - 1].r }
    }
    fn size(&self, v: &Size, z: f64, r: f64) -> f64 {
        match v {
            Size::One(v) => *v,
            Size::Ends { chamber, throat, exit } => {
                let (end, far) = if z < self.zt { (*chamber, self.rc) } else { (*exit, self.re) };
                throat + (end - throat) * ((r - self.rt) / (far - self.rt).max(1e-9)).clamp(0., 1.)
            }
            Size::Points(p) => { let t: Vec<(f64, f64)> = p.iter().map(|q| (q[0] * 1e-3, q[1])).collect(); if t.len() == 1 { t[0].1 } else { curve(z - self.zt, &t) } }
        }
    }
    /// Index of the first station at or past a place.
    fn index(&self, s: &[Site], p: Place) -> usize {
        let e = |x: &Site| (x.r / self.rt).powi(2);
        match p {
            Place::Injector => 0,
            Place::Throat => s.partition_point(|x| x.z < self.zt),
            Place::Chamber(a) => s.iter().position(|x| x.z >= self.zt || e(x) <= a).unwrap_or(0),
            Place::Nozzle(a) => s.iter().position(|x| x.z >= self.zt && e(x) >= a).unwrap_or(s.len()),
            Place::ZMm(z) => s.partition_point(|x| x.z - self.zt < z * 1e-3),
        }
    }
}
/// Signed curvature of the wall [1/m]: positive where the coolant is thrown against the hot side (at the throat).
fn curvature(s: &[Site], i: usize) -> f64 {
    if i == 0 || i + 1 >= s.len() { return 0. }
    let (a, b, c) = (&s[i - 1], &s[i], &s[i + 1]);
    let (d1, d2) = ((b.r - a.r) / (b.z - a.z), (c.r - b.r) / (c.z - b.z));
    let m = 0.5 * (d1 + d2);
    (d2 - d1) / (0.5 * (c.z - a.z)) / (1. + m * m).powf(1.5)
}
fn arcs(s: &[Site]) -> Vec<f64> {
    let half = |i: usize| (s[i + 1].z - s[i].z).hypot(s[i + 1].r - s[i].r) * 0.5;
    (0..s.len()).map(|i| (if i > 0 { half(i - 1) } else { 0. }) + if i + 1 < s.len() { half(i) } else { 0. }).collect()
}

/// Where a falling function crosses zero between `lo` and `hi` (false position, Illinois rule).
fn root(mut lo: f64, mut hi: f64, tol: f64, f: impl Fn(f64) -> f64) -> f64 {
    let (mut a, mut b, mut side) = (f(lo), f(hi), 0);
    if a <= 0. { return lo }
    if b >= 0. { return hi }
    for _ in 0..60 {
        let x = (lo * b - hi * a) / (b - a);
        let y = f(x);
        if y > 0. { if x - lo < tol { return x } lo = x; a = y; if side == 1 { b *= 0.5 } side = 1 }
        else { if hi - x < tol { return x } hi = x; b = y; if side == -1 { a *= 0.5 } side = -1 }
        if hi - lo < tol { break }
    }
    0.5 * (lo + hi)
}

/// The gas side of one station once film, soot and radiation are accounted for.
struct Face<'a> { site: &'a Site, shift: f64, emit: f64, soot: f64 }
impl Face<'_> {
    fn parts(&self, t: f64) -> (f64, f64) {
        let g = self.site.gas.t;
        // The hot gas radiates; the wall (oxidized or sooted, 0.8) returns part of it.
        (self.site.conv(t + self.shift), if self.emit > 0. { 0.9 * SIGMA * (self.emit * g.powi(4) - self.emit * (g / t).powf(0.45).min(2.) * t.powi(4)) } else { 0. })
    }
    /// Total flux and its radiative part at metal temperature `t`, through any carbon layer.
    fn flux(&self, t: f64) -> (f64, f64) {
        let f = |t: f64| { let (a, b) = self.parts(t); a + b };
        let bare = f(t);
        if self.soot <= 0. || bare <= 0. { return (bare, self.parts(t).1) }
        let q = root(0., bare, 1e-6 * bare, |q| f(t + q * self.soot) - q);
        (q, self.parts(t + q * self.soot).1)
    }
}

struct Solver<'a> { hot: &'a Hot, g: Geometry, ds: Vec<f64>, k: Knobs, warn: Vec<String>, out: Vec<WallSite>, circuits: Vec<Circuit>, film_t: Vec<Option<(f64, f64)>>, built: Vec<Regenerative> }

impl<'a> Solver<'a> {
    fn new(hot: &'a Hot, k: Knobs) -> Self {
        let s = &hot.sites;
        Solver { hot, g: Geometry::of(s), ds: arcs(s), k, warn: vec![], out: s.iter().map(|s| WallSite { z: s.z, ..Default::default() }).collect(), circuits: vec![], film_t: vec![None; s.len()], built: vec![] }
    }
    fn say(&mut self, s: String) {
        if !self.warn.contains(&s) { self.warn.push(s) }
    }
    fn face(&self, i: usize) -> Face<'a> {
        let s = &self.hot.sites[i];
        let g = &s.gas;
        let clean = if g.h2o + g.co2 > 0. { emissivity(g.t, g.p / 1e5, g.h2o, g.co2, 0.95 * 200. * s.r) } else { 0. };
        // Soot takes a kerosene flame somewhere between its clean gas and a black body; the middle is used (guessed).
        let (lo, mid, hi) = if self.hot.soot { (clean, 0.5 * (1. + clean), 1.) } else { (0.6 * clean, clean, (1.15 * clean).min(1.)) };
        let emit = if self.k.radiation < 0. { lo } else if self.k.radiation > 0. { hi } else { mid };
        let soot = if self.hot.soot { soot_resistance((s.r / self.g.rt).powi(2), s.z > self.g.zt)[(1. + self.k.soot) as usize] } else { 0. };
        Face { site: s, shift: self.film_t[i].map_or(0., |f| s.adiabatic() - f.0), emit, soot }
    }
    fn flow(&self, name: &str) -> Option<f64> {
        self.hot.flows.iter().find(|f| f.0 == name || Coolant::get(&f.0).ok().zip(Coolant::get(name).ok()).is_some_and(|(a, b)| a.name == b.name)).map(|f| f.1)
    }

    fn run(&mut self, c: &Cooling, a: usize, b: usize) -> Result<(), String> {
        if a >= b { return Ok(()) }
        match c {
            Cooling::Fixed { temperature_k: t } => for i in a..b { let (q, r) = self.face(i).flux(*t); self.put(i, WallSite { t_hot: *t, t_peak: *t, t_cold: *t, q, q_radiation: r, ..Default::default() }); },
            Cooling::Radiative { material, emissivity, thickness_mm } => {
                let m = metal(material)?;
                for i in a..b {
                    let f = self.face(i);
                    let lo = root(100., 5000., 0.01, |t| {
                        let q = f.flux(t).0;
                        q - emissivity * SIGMA * (t - q * thickness_mm * 1e-3 / m.conductivity(t)).max(0.).powi(4)
                    });
                    let (q, r) = f.flux(lo);
                    let cold = lo - q * thickness_mm * 1e-3 / m.conductivity(lo);
                    self.put(i, WallSite { t_hot: lo, t_peak: lo, t_cold: cold, q, q_radiation: r, ..Default::default() });
                    self.stress(i, m, 0., 1., thickness_mm * 1e-3, false);
                }
                self.survives(m, a, b);
            }
            Cooling::Ablative { material, burn_time_s } => {
                let m = shelf().ablatives.iter().find(|m| m.name == *material).ok_or_else(|| format!("no ablative called {material}; there are {}", shelf().ablatives.iter().map(|m| m.name.as_str()).collect::<Vec<_>>().join(", ")))?;
                for i in a..b {
                    let s = &self.hot.sites[i];
                    let (q, r) = self.face(i).flux(m.surface_temperature);
                    // Huzel and Huang, NASA SP-125, eqs. 4-36 and 4-37 (fitted to silica phenolic chambers near 100 psia).
                    let x = m.resin_fraction * m.pyrolyzed_fraction * m.gas_heat_capacity;
                    let taw = self.film_t[i].map_or(s.adiabatic(), |f| f.0).max(m.decomposes_at + 1.);
                    let depth = if s.z <= self.g.zt {
                        m.correction * (2. * m.char_conductivity * burn_time_s / (x * m.density) * (1. + x * (taw - m.decomposes_at) / m.pyrolysis_heat).ln()).sqrt() * (self.hot.p0 / 689_475.7).powf(0.4)
                    } else {
                        m.nozzle_b_m * burn_time_s.sqrt() * (-m.nozzle_decay * (s.r / self.g.rt).powi(2)).exp() * (self.hot.p0 / 689_475.7).powf(0.4)
                    };
                    self.put(i, WallSite { t_hot: m.surface_temperature, t_peak: m.surface_temperature, t_cold: m.decomposes_at, q: q.max(0.), q_radiation: r, char_depth: depth, ..Default::default() });
                }
                if self.hot.p0 > 2.1e6 { self.say("The ablative wall fit comes from chambers near 0.7 MPa; at this pressure the throat would probably also erode, which is not modeled.".into()) }
            }
            Cooling::Film(f) => { self.film(f, a, b)?; self.run(&f.wall, a, b)?; }
            Cooling::Regions(v) => {
                let mut i = a;
                for r in v {
                    let j = r.until.map_or(b, |p| self.g.index(&self.hot.sites, p)).clamp(i, b);
                    self.run(&r.cooling, i, j)?;
                    i = j;
                }
                if i < b { return Err("the last cooling region must run to the exit: leave out its `until`".into()) }
            }
            Cooling::Regenerative(r) => {
                let r = self.complete(r, a, b)?;
                self.channels(&r, a, b, true)?;
                self.built.push(r);
            }
        }
        Ok(())
    }
    fn put(&mut self, i: usize, mut w: WallSite) {
        w.z = self.hot.sites[i].z;
        w.film_effectiveness = self.film_t[i].map_or(0., |f| f.1);
        self.out[i] = w;
    }
    /// Elastic stress in the hot wall (Huzel and Huang, NASA SP-125, eq. 4-34 for rectangular passages) over the yield strength.
    fn stress(&mut self, i: usize, m: &Metal, p: f64, w: f64, t: f64, tubes: bool) {
        let o = &mut self.out[i];
        let mean = 0.5 * (o.t_peak + o.t_cold);
        let bend = if p > 0. { 0.5 * (p - self.hot.sites[i].gas.p).abs() * if tubes { w / t } else { (w / t).powi(2) } } else { 0. };
        let heat = 1e9 * m.look(&m.modulus_gpa, mean) * m.look(&m.expansion, mean) * o.q.max(0.) * t / (2. * (1. - m.poisson) * m.conductivity(mean));
        o.pressure_stress = bend / m.strength(mean);
        o.total_stress = (bend + heat) / m.strength(mean);
    }
    fn survives(&mut self, m: &Metal, a: usize, b: usize) {
        let i = (a..b).max_by(|x, y| self.out[*x].t_peak.total_cmp(&self.out[*y].t_peak)).unwrap();
        let (t, at) = (self.out[i].t_peak, self.place(i));
        let name = m.name.replace('_', " ");
        if t > m.melts_at { self.say(format!("The {name} wall melts {at}: it would reach {t:.0} K and melts at {:.0} K.", m.melts_at)) }
        else if t > m.limit { self.say(format!("The {name} wall is too hot {at}: {t:.0} K against a limit of {:.0} K ({}).", m.limit, m.limit_reason)) }
        let s = self.out[a..b].iter().map(|o| o.pressure_stress).fold(0., f64::max);
        if s > 1. { self.say(format!("The hot wall bursts into the chamber: coolant pressure alone puts {s:.1} times its yield strength on it.")) }
        else if self.out[a..b].iter().any(|o| o.total_stress > 1.) { self.say("The hot wall yields a little on every firing, as most high-pressure chambers do, so it has a limited number of starts.".into()) }
    }
    fn place(&self, i: usize) -> String {
        let s = &self.hot.sites[i];
        let e = (s.r / self.g.rt).powi(2);
        if e < 1.15 { "at the throat".into() } else if s.z < self.g.zt { format!("{:.0} mm upstream of the throat", 1e3 * (self.g.zt - s.z)) } else { format!("in the nozzle at area ratio {e:.1}") }
    }

    /// Film cooling, NASA SP-8124: appendix A for gases, appendix B for liquids. Fills the wall's driving temperature and effectiveness.
    fn film(&mut self, f: &Film, a: usize, b: usize) -> Result<(), String> {
        let c = Coolant::get(&f.coolant)?;
        let wc = f.fraction * self.flow(&f.coolant).ok_or_else(|| format!("{} is not one of this engine's propellants", f.coolant))?;
        let s = &self.hot.sites;
        let i0 = self.g.index(s, f.slot).clamp(a, b - 1);
        let (g0, r0) = (s[i0].gas, s[i0].r);
        let tc = f.inlet_temperature_k.unwrap_or_else(|| inlet_t(c));
        let hc = c.h_at_t(g0.p, tc);
        let cool = c.at(g0.p, hc);
        let sat = c.saturation(g0.p).filter(|s| hc < s.h_liquid);
        let w = self.hot.mdot;
        if wc <= 0. || wc >= w { return Ok(()) }
        // Entrainment multiplier: 3.5 at injection, falling to 1.75 through the converging part, then figure 17.
        let conv = (0..s.len()).take_while(|i| s[*i].r > 0.99 * self.g.rc).last().map_or(s[0].z, |i| s[i].z).max(s[i0].z.min(self.g.zt));
        let mult = |x: &Site| if x.z >= self.g.zt { curve((x.r / self.g.rt).powi(2), &[(1., 1.75), (2., 1.62), (4., 1.28), (6., 1.05), (8., 0.9), (12., 0.67), (16., 0.52), (20., 0.42), (24., 0.36), (28., 0.33)]) } else { 3.5 - 1.75 * ((x.z - conv) / (self.g.zt - conv).max(1e-9)).clamp(0., 1.) };
        let mix = |eta: f64, cpc: f64, t: f64, x: &Site| (eta * cpc * t + (1. - eta) * x.gas.cp * x.adiabatic()) / (eta * cpc + (1. - eta) * x.gas.cp);
        if let Some(v) = sat {
            // Appendix B, in the units its empirical curves were drawn in.
            let ft = 0.3048;
            let sig = v.sigma / 14.5939;
            let xe = 1.3 * (g0.rho * 0.062428 / 32.174).sqrt() * (g0.u / ft) * (g0.t / v.t).powf(0.25) / sig;
            let aa = curve(xe / 1e4, &[(0., 0.), (4., 0.17), (8., 0.36), (12., 0.49), (16., 0.60), (20., 0.71)]).max(1e-4);
            let rough = curve(xe / 1e4, &[(0., 1.), (2., 1.7), (4., 2.3), (8., 3.7), (12., 4.9), (16., 6.), (20., 7.1)]) * (1. + 3. * (sig * xe).max(1e-3).powf(-0.8));
            let blow = g0.cp * (s[i0].adiabatic() - v.t) / (v.h_vapor - hc);
            let st = s[i0].conv(v.t) / (g0.rho * g0.u * g0.cp * (s[i0].adiabatic() - v.t));
            let vap = PI * 2. * r0 / 0.0254 * (g0.rho * g0.u * 0.204816) / 144. * st * blow * rough;
            let len = 0.0254 * (1. + aa * wc / 0.453592 / vap).ln() / aa;
            let start = 1. / (0.6 * blow / (1. + blow)) - 1.;
            let (mut run, mut bar) = (0., 0.);
            let vapor = c.at(g0.p, v.h_vapor * 1.001);
            for i in i0..b {
                run += self.ds[i];
                if run <= len { self.film_t[i] = Some((v.t, 1.)); continue }
                bar += self.ds[i] * r0 / s[i].r;
                let y = (0.04 * self.k.film * bar / r0).min(1.);
                let we = (w - wc) / wc * (2. * y * (1. - start * wc / (w - wc)).max(0.).sqrt() - y * y).max(0.) + start;
                let shape = (0.6 + 0.263 * (we - start)).min(0.758);
                let eta = (1. / (shape * (1. + we))).min(1.);
                self.film_t[i] = Some((mix(eta, vapor.cp, v.t, &s[i]), eta));
            }
            if len < 0.5 * (self.g.zt - s[i0].z) { self.say(format!("The liquid film dries out {:.0} mm after its slot.", 1e3 * len)) }
        } else {
            let vr = f.velocity_ratio.clamp(0.1, 10.);
            let uc = vr * g0.u.max(1.);
            let slot = wc / (2. * PI * r0 * cool.rho * uc);
            let ff = if vr <= 1. { vr.powf(1.5) } else { curve(vr, &[(1., 1.), (1.3, 1.1), (2., 0.72), (3., 0.56), (5., 0.47), (10., 0.42)]) };
            let psi = 0.1 * vr / ((cool.rho / g0.rho).powf(0.15) * (cool.rho * uc * slot / cool.mu).powf(0.25) * ff);
            let mut bar = 0.;
            for i in i0..b {
                bar += self.ds[i] * r0 / s[i].r * mult(&s[i]) * self.k.film;
                let y = (psi * bar / (r0 - slot).max(0.1 * r0)).min(1.);
                let e = (w - wc) / wc * (2. * y - y * y);
                let eta = if e > 1.4 { 1.32 / (1. + e) } else { curve(e.max(1e-9).log10(), &[(-1.22, 1.), (-1., 0.98), (-0.523, 0.9), (-0.222, 0.76), (0., 0.64), (0.146, 0.55)]) };
                self.film_t[i] = Some((mix(eta, cool.cp, tc, &s[i]), eta));
            }
        }
        Ok(())
    }

    /// Fill in whatever the user left open: a copper wall where the flux is high and steel where it is not, channels about 2 mm apart at
    /// the throat, and the tallest channels that keep the wall inside its limits with some margin and spend at least a tenth of the chamber
    /// pressure on cooling it. The coolant must still leave above chamber pressure and below half the speed of sound: where that does
    /// not cool the wall enough, the wall stays too hot and the result says so.
    fn complete(&mut self, r: &Regenerative, a: usize, b: usize) -> Result<Regenerative, String> {
        let c = Coolant::get(&r.coolant)?;
        let mut r = r.clone();
        let s = &self.hot.sites[a..b];
        let peak = (a..b).map(|i| self.face(i).flux(700.).0).fold(0., f64::max);
        r.inlet_temperature_k.get_or_insert(inlet_t(c));
        r.inlet_pressure_mpa.get_or_insert(1.8e-6 * self.hot.p0);
        let name = r.material.get_or_insert(if peak > 8e6 { "grcop_84" } else { "stainless_347" }.into()).clone();
        let m = metal(&name)?;
        let wall = r.wall_mm.get_or_insert(Size::One(if m.conductivity(500.) > 100. { 0.8 } else { 0.4 })).clone();
        let rmin = s.iter().map(|x| x.r).fold(f64::MAX, f64::min);
        let n = r.channels.get_or_insert(Size::One((2e3 * PI * rmin / 2.).round().clamp(12., 600.))).clone();
        if r.width_mm.is_none() {
            // Half the pitch, but never so wide that coolant pressure would use more than a third of the wall's strength.
            let p = r.inlet_pressure_mpa.unwrap() * 1e6;
            r.width_mm = Some(Size::Points(s.iter().step_by((s.len() / 24).max(1)).map(|x| {
                let (t, n) = (self.g.size(&wall, x.z, x.r), self.g.size(&n, x.z, x.r));
                [1e3 * (x.z - self.g.zt), (0.5e3 * 2. * PI * x.r / n).min(t * (2. * 0.33 * m.strength(0.8 * m.limit) / p).sqrt()).max(0.3)]
            }).collect()));
        }
        if r.height_mm.is_none() {
            let shape = |h: f64| Size::Ends { chamber: 1.8 * h, throat: h, exit: 1.8 * h };
            let (mut lo, mut hi) = (0.25f64, 8f64);
            for _ in 0..9 {
                let h = (lo * hi).sqrt();
                r.height_mm = Some(shape(h));
                let (bad, excess, drop) = self.channels(&r, a, b, false)?;
                if !bad && (excess > 0. || drop < 0.1 * self.hot.p0) { hi = h } else { lo = h }
            }
            let h = (hi * 100.).ceil().max(25.) / 100.;
            r.height_mm = Some(shape(h));
            let (bad, excess, _) = self.channels(&r, a, b, false)?;
            let what = r.coolant.trim_end_matches("(L)").to_string();
            if bad { self.say(format!("No channels were found that let {what} through this wall and still leave with enough pressure to inject.")) }
            else if excess > 0. { self.say(format!("Channels alone cannot cool this wall with {what}: even the best design here runs {excess:.0} K over its design temperature. It needs a cooling film, more coolant, a lower chamber pressure or a higher inlet pressure.")) }
        }
        Ok(r)
    }

    /// March the coolant and solve the wall. Returns whether the coolant leaves unfit to inject (below 1.1 times
    /// chamber pressure, or past half the speed of sound on the way), by how much the wall exceeds its
    /// design temperature anywhere (100 K inside the metal's limit, 50 K inside the coolant's coking limit), and the pressure drop.
    fn channels(&mut self, r: &Regenerative, a: usize, b: usize, keep: bool) -> Result<(bool, f64, f64), String> {
        let c = Coolant::get(&r.coolant)?;
        let m = metal(r.material.as_deref().unwrap())?;
        let mdot = match r.flow_kg_s { Some(f) => f, None => r.share * self.flow(&r.coolant).ok_or_else(|| format!("{} is not one of this engine's propellants; give its flow as flow_kg_s", r.coolant))? };
        if mdot <= 0. { return Err("the coolant flow must be positive".into()) }
        let (t_in, p_in) = (r.inlet_temperature_k.unwrap(), 1e6 * r.inlet_pressure_mpa.unwrap());
        let steps: Vec<(usize, f64)> = match r.direction {
            Direction::Counter => (a..b).rev().map(|i| (i, 1.)).collect(),
            Direction::Co => (a..b).map(|i| (i, 1.)).collect(),
            Direction::Entry(p) => { let e = self.g.index(&self.hot.sites, p).clamp(a, b - 1); (e..b).map(|i| (i, 2.)).chain((a..b).rev().map(|i| (i, if i >= e { 2. } else { 1. }))).collect() }
        };
        let mut narrow = false;
        let (hot, geo) = (self.hot, self.g);
        let shape = |i: usize, split: f64, narrow: &mut bool| {
            let s = &hot.sites[i];
            let v = |x: &Option<Size>| geo.size(x.as_ref().unwrap(), s.z, s.r);
            let (n, t) = (v(&r.channels).round().max(1.), 1e-3 * v(&r.wall_mm));
            let pitch = 2. * PI * (s.r + t) / (n * split);
            let mut w = 1e-3 * v(&r.width_mm);
            if w > pitch - 2e-4 { *narrow = true; w = (pitch - 2e-4).max(0.3 * pitch) }
            Channel { n, w, h: 1e-3 * v(&r.height_mm), t, split }
        };
        let h_in = c.h_at_t(p_in, t_in);
        let first = shape(steps[0].0, steps[0].1, &mut narrow);
        let rho_in = c.at(p_in, h_in).rho;
        let u_in = mdot / (first.n * first.w * first.h * rho_in);
        // Half a velocity head lost entering, and the head itself; the outlet's head is not recovered.
        let mut p = p_in - 0.75 * rho_in * u_in * u_in;
        let (mut h0, mut u, mut run, mut guess, mut heat) = (h_in, u_in, 0., 0.5 * (t_in + 600.), 0.);
        let (mut low, mut choked, mut fast, mut excess, mut burnt, mut boiled, mut wettest) = (false, false, false, f64::MIN, None::<usize>, None::<usize>, (0f64, 0usize));
        let floor = c.pressures().0.max(1e4);
        let mut scatter = 0f64;
        for (step, (i, split)) in steps.iter().enumerate() {
            let s = &self.hot.sites[*i];
            let ch = shape(*i, *split, &mut narrow);
            if p <= floor { p = floor; low = true; if !keep { break } }
            let area = ch.n * ch.w * ch.h;
            let g = mdot / area;
            let dh = 2. * ch.w * ch.h / (ch.w + ch.h);
            let face = self.face(*i);
            let ds = self.ds[*i];
            run += ds;
            let kappa = curvature(&self.hot.sites, *i);
            let mut take = 0.;
            let mut wall = WallSite::default();
            let mut bulk = Props::default();
            let mut h_b = h0;
            let mut film = 0.;
            for _ in 0..2 {
                // State at the middle of the station.
                for _ in 0..3 { bulk = c.at(p, h_b); u = g / bulk.rho; h_b = h0 + 0.5 * take / mdot - 0.5 * u * u; }
                let re = g * dh / bulk.mu;
                let sat = c.saturation(p);
                let limit = sat.map(|s| burnout(g, dh, h_b, &s));
                let rel = 1e-6 * r.roughness_um / dh;
                let ff = friction(re, rel) / friction(re, 0.);
                // Roughness: Norris 1970, exponent 0.68 Pr^0.215, not beyond four times smooth friction (from memory).
                let rough = ff.min(4.).powf(0.68 * bulk.prandtl().powf(0.215));
                // Turning flow: (Re (r/R)^2)^(+-1/20). SP-8087 advises crediting the gain only for gas-like coolants.
                let bend = re * (0.25 * dh * kappa).powi(2);
                let turn = if bend > 1. { bend.powf(if kappa > 0. { if p > c.p_crit { 0.05 } else { 0. } } else { -0.05 }) } else { 1. };
                let mut t_wet = guess.max(bulk.t + 1.);
                let mut nb = 0f64;
                for it in 0..60 {
                    let h_w = c.h_at_t(p, t_wet);
                    let (nu, sc) = nusselt(c, p, re, &bulk, &c.at(p, h_w), h_b, h_w, run / dh);
                    scatter = scatter.max(sc);
                    let conv = nu * (1. + self.k.coolant * sc) * bulk.k / dh * rough * turn;
                    film = conv.max(nb);
                    let k = m.conductivity(0.5 * (wall.t_hot.max(t_wet) + t_wet));
                    let sec = Section::new(film, k, ch.w, (2. * PI * (s.r + ch.t) / (ch.n * ch.split) - ch.w).max(1e-5), ch.t, ch.h);
                    // Balance the gas side against the wall and coolant, per unit of cooled area.
                    let phi = s.r / (s.r + ch.t);
                    let r_wall = ch.t / k;
                    // The unknown is the face the gas sees: the carbon layer, where there is one.
                    let path = phi * (1. / sec.u + r_wall) + face.soot;
                    let see = |t: f64| { let (a, b) = face.parts(t); (a + b, b) };
                    let t_face = root(bulk.t, 6000., 0.01, |t| see(t).0 * path - (t - bulk.t));
                    let (q, qr) = see(t_face);
                    let t_hot = t_face - q * face.soot;
                    let base = q * phi / sec.u;
                    let t_floor = bulk.t + base * sec.floor;
                    let mean = bulk.t + base * (ch.w * sec.floor + 2. * ch.h * sec.rib) / (ch.w + 2. * ch.h);
                    wall = WallSite { t_hot, t_peak: t_hot + base * sec.top_mid.max(sec.top_rib), t_cold: t_floor, q, q_radiation: qr, ..Default::default() };
                    let q_floor = base * sec.floor_flux;
                    if let (Some(sat), Some(max)) = (sat, limit) {
                        if h_b < sat.h_liquid && t_floor > sat.t + 1. {
                            if q_floor > max { nb = 0.; if it > 40 { burnt.get_or_insert(*i); } }
                            // Nucleate boiling pins the wall a few degrees above boiling (Thom 1965, water; used for all, as SP-8087 allows).
                            else { let pin = sat.t + 22.65 * (q_floor / 1e6).max(0.).sqrt() * (-p / 8.7e6).exp(); nb = 0.5 * nb + 0.5 * if t_floor > pin || nb > 0. { q_floor / (pin - bulk.t).max(5.) } else { 0. }; }
                        }
                    }
                    let next = 0.5 * (t_wet + mean);
                    let done = (next - t_wet).abs() < 0.05 && (nb == 0. || (film - nb).abs() < 0.01 * film || nb < film);
                    t_wet = next;
                    if done && it > 3 { break }
                }
                guess = t_wet;
                if sat.is_some_and(|s| h_b > s.h_liquid) && !matches!(c.name.as_str(), "parahydrogen" | "hydrogen") { boiled.get_or_insert(*i); }
                take = wall.q * 2. * PI * s.r * ds / split;
                let sp = c.sound(p, h_b);
                wall.coolant_mach = u / sp;
            }
            heat += take;
            h0 += take / mdot;
            // Pressure: friction (Haaland, with Ito's 1959 factor for bends and the usual (Tw/Tb)^-0.1 for heated gas), then acceleration.
            let re = g * dh / bulk.mu;
            let bend = (re * (0.25 * dh * kappa).powi(2)).max(1.).powf(0.05);
            let hotwall = if p > c.p_crit || bulk.t > c.t_crit { (guess / bulk.t).max(1.).powf(-0.1) } else { 1. };
            let drop = self.k.friction * friction(re, 1e-6 * r.roughness_um / dh) * bend * hotwall * ds / dh * g * g / (2. * bulk.rho);
            wall.coolant_t = bulk.t;
            wall.coolant_p = p;
            wall.coolant_speed = u;
            wall.coolant_film = film;
            if wall.coolant_mach > 0.95 { choked = true }
            if wall.coolant_mach > 0.5 { fast = true }
            excess = excess.max(wall.t_peak - m.limit + 100.).max(wall.t_cold - c.wet_limit().map_or(f64::MAX, |l| l.t - 50.));
            if wall.t_cold > wettest.0 { wettest = (wall.t_cold, *i) }
            if keep {
                let old = self.out[*i];
                if *split > 1. && step >= steps.len() - (b - a) && old.t_peak > 0. {
                    // The returning channels lie between the outgoing ones: report the hotter, and the mean flux.
                    let q = 0.5 * (old.q + wall.q);
                    if old.t_peak > wall.t_peak { wall = old }
                    wall.q = q;
                }
                self.put(*i, wall);
                self.stress(*i, m, p, ch.w, ch.t, r.tubes);
            }
            p -= drop;
            if let Some((j, sp)) = steps.get(step + 1) {
                // Speeding up by heating or by a narrower channel costs pressure; the same work is returned when it slows.
                let nx = shape(*j, *sp, &mut narrow);
                let g2 = mdot / (nx.n * nx.w * nx.h);
                let mut u2 = u;
                for _ in 0..3 { let q = c.at((p).max(floor), h0 - 0.5 * u2 * u2); u2 = g2 / q.rho; }
                p -= 0.5 * (bulk.rho + g2 / u2) * 0.5 * (u2 * u2 - u * u);
                if !p.is_finite() { p = floor }
            }
        }
        if keep {
            if p <= floor { p = floor; low = true }
            let t_out = c.at(p, h0).t;
            self.circuits.push(Circuit { coolant: c.name.clone(), propellant: self.flow(&r.coolant).is_some(), mdot, t_in, p_in, t_out, p_out: p, heat, dh: heat / mdot });
            self.survives(m, a, b);
            let name = r.coolant.trim_end_matches("(L)").to_string();
            if narrow { self.say("The channels are wider than the wall has room for somewhere, so they were narrowed there.".into()) }
            if choked { self.say(format!("The {name} coolant chokes: it reaches the speed of sound in the channels. Make them bigger.")) }
            else if self.out[a..b].iter().any(|o| o.coolant_mach > 0.5) { self.say(format!("The {name} coolant passes half the speed of sound, the most NASA SP-8087 allows.")) }
            if low { self.say(format!("The {name} coolant runs out of pressure before it leaves the channels.")) }
            else if p < self.hot.p0 { self.say(format!("The {name} coolant leaves the channels at {:.1} MPa, below the chamber's {:.1} MPa, so it cannot be injected without another pump.", p / 1e6, self.hot.p0 / 1e6)) }
            if let Some(i) = burnt { let at = self.place(i); self.say(format!("Burnout {at}: the heat flux is above what boiling {name} can carry, a vapor blanket forms and the wall fails.")) }
            if let Some(i) = boiled { let at = self.place(i); self.say(format!("The {name} coolant itself starts to boil {at}; the model is rough beyond that point.")) }
            if let Some(l) = c.wet_limit() { if wettest.0 > l.t { let at = self.place(wettest.1); self.say(format!("At the coolant side {at} the wall is {:.0} K; above {:.0} K {} ({}).", wettest.0, l.t, l.what, l.source)) } }
            if t_out > c.t_max { self.say(format!("The {name} coolant leaves hotter than its property data reach ({:.0} K).", c.t_max)) }
        }
        Ok((low || fast || p < 1.1 * self.hot.p0, excess, p_in - p))
    }
}

/// Usual temperature at the start of the channels, a little above the tank's because of the pump.
fn inlet_t(c: &Coolant) -> f64 {
    match c.name.as_str() { "parahydrogen" | "hydrogen" => 28., "oxygen" => 95., "methane" => 118., _ => 298. }
}

fn once(c: &Cooling, hot: &Hot, k: Knobs) -> Result<Walls, String> {
    let mut s = Solver::new(hot, k);
    s.run(c, 0, hot.sites.len())?;
    Ok(Walls { sites: s.out, circuits: s.circuits, warnings: s.warn, built: s.built, bands: BTreeMap::new() })
}
/// Replace every regenerative part by the completed design, so that the band varies the physics and not the design.
fn settle(c: &Cooling, built: &mut std::vec::IntoIter<Regenerative>) -> Cooling {
    match c {
        Cooling::Regenerative(r) => Cooling::Regenerative(built.next().unwrap_or_else(|| r.clone())),
        Cooling::Film(f) => Cooling::Film(Film { wall: Box::new(settle(&f.wall, built)), ..f.clone() }),
        Cooling::Regions(v) => Cooling::Regions(v.iter().map(|r| Region { until: r.until, cooling: settle(&r.cooling, built) }).collect()),
        c => c.clone(),
    }
}
fn check(hot: &Hot) -> Result<(), String> {
    if hot.sites.len() < 3 { return Err("the wall needs at least three stations".into()) }
    if hot.sites.iter().any(|s| s.q.len() < 2) { return Err("each station needs its heat flux at two or more wall temperatures".into()) }
    if hot.sites.windows(2).any(|w| w[1].z <= w[0].z) { return Err("stations must run from the injector to the exit".into()) }
    Ok(())
}

/// Solve the wall, without a band.
pub fn solve(c: &Cooling, hot: &Hot) -> Result<Walls, String> {
    check(hot)?;
    once(c, hot, CENTRAL)
}

/// Solve the wall and vary each correlation to the ends of its published (or stated) range, one at a time.
/// The gas side's own uncertainty is the caller's: repeat with a different flux table.
pub fn assess(c: &Cooling, hot: &Hot) -> Result<Walls, String> {
    let mut w = solve(c, hot)?;
    let fixed = settle(c, &mut w.built.clone().into_iter());
    let vary = |f: &dyn Fn(&mut Knobs, f64)| -> Result<[Walls; 2], String> { let run = |s: f64| { let mut k = CENTRAL; f(&mut k, s); once(&fixed, hot, k) }; Ok([run(-1.)?, run(1.)?]) };
    let mut members = vec![];
    if !w.circuits.is_empty() {
        members.push(("heat transfer to the coolant", vary(&|k, s| k.coolant = s)?));
        members.push(("channel friction", vary(&|k, s| k.friction = 1. + 0.15 * s)?));
    }
    if hot.sites.iter().any(|s| s.gas.h2o + s.gas.co2 > 0.) { members.push(("gas radiation", vary(&|k, s| k.radiation = s)?)) }
    if hot.soot { members.push(("carbon layer on the wall", vary(&|k, s| k.soot = s)?)) }
    if w.sites.iter().any(|s| s.film_effectiveness > 0.) { members.push(("film mixing", vary(&|k, s| k.film = 1. + 0.3 * s)?)) }
    let read = |w: &Walls| -> [f64; 4] { [w.sites.iter().map(|s| s.t_peak).fold(0., f64::max), w.circuits.iter().map(|c| c.t_out - c.t_in).sum(), w.circuits.iter().map(|c| (c.p_in - c.p_out) / 1e6).sum(), w.circuits.iter().map(|c| c.heat / 1e6).sum()] };
    let mid = read(&w);
    for (q, name) in ["peak_wall_k", "coolant_rise_k", "pressure_drop_mpa", "heat_mw"].iter().enumerate() {
        if q > 0 && w.circuits.is_empty() { continue }
        let sources = members.iter().map(|(n, v)| Source { name: n.to_string(), class: "model".into(), low_end: read(&v[0])[q] - mid[q], high_end: read(&v[1])[q] - mid[q] }).collect();
        w.bands.insert(name.to_string(), Band { central: mid[q], sources });
    }
    Ok(w)
}
