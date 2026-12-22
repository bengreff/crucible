//! An engine as a person writes it down: the one input format of the command line, the app and every saved run.
use crate::{contour::*, cooling::Cooling, design::*, engine::{Engine, Plug}, spike::{Profile, Spike}, equilibrium::Mixture, injector::*, rocket1d, thermo::*, RU};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spec {
    pub name: String,
    pub feed: Feed,
    /// Stagnation pressure where the nozzle starts to narrow.
    pub pressure_mpa: f64,
    pub shape: Shape,
    pub wall: WallSpec,
    /// The injector, when it is known: its burning is then computed. Left out, the average of measured injectors of the same class is used.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub injector: Option<Injector>,
    /// Share of the ideal combustion performance delivered (central, low, high), when it has been measured. Overrides both.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub burning: Option<[f64; 3]>,
    /// Plus-or-minus ranges on inputs, in the input's own unit: pressure_mpa, mixture_ratio, temperature_k, throat_radius_mm, wall_k.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub uncertain: BTreeMap<String, f64>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Feed {
    /// Liquid propellants by NASA name; the fuel may be a blend with mass shares.
    Burned { oxidizer: String, fuel: BTreeMap<String, f64>, mixture_ratio: f64 },
    /// A gas heated from outside (a reactor) to this temperature.
    Heated { gas: String, temperature_k: f64 },
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Shape {
    pub throat_radius_mm: f64,
    /// Chamber area and exit area over throat area.
    pub contraction: f64,
    pub expansion: f64,
    /// Straight part of the chamber, and the two throat radii of curvature, in throat radii.
    #[serde(default = "four")]
    pub cylinder: f64,
    #[serde(default = "thirty")]
    pub converge_deg: f64,
    #[serde(default = "up")]
    pub upstream_radius: f64,
    #[serde(default = "down")]
    pub downstream_radius: f64,
    pub nozzle: NozzleSpec,
}
fn four() -> f64 { 4. }
fn thirty() -> f64 { 30. }
fn up() -> f64 { 1.5 }
fn down() -> f64 { 0.382 }
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum NozzleSpec {
    /// Rao's thrust-optimized bell at 0.6, 0.8 or 0.9 of a 15 degree cone's length.
    RaoBell { length: f64 },
    Bell { start_deg: f64, end_deg: f64, length: f64 },
    Cone { half_deg: f64 },
    /// Drawn by hand: wall radii in throat radii at 20, 40, 60 and 80% of the way from the throat arc to the exit.
    Drawn { start_deg: f64, length: f64, radii: [f64; 4] },
    /// A wall given as measured points, each its distance from the throat and its radius, both in throat radii. The wall is cut where its
    /// area ratio reaches `expansion`, or carried on straight to there. Points ahead of the throat (negative distances) replace the
    /// chamber's shape too.
    Points {
        #[serde(deserialize_with = "checked")]
        wall: Vec<[f64; 2]>,
        /// How far the smooth wall may pass from the points (RMS), in throat radii: the error of the measurement. 0 goes through them all,
        /// scatter included, and scatter in a wall makes false waves in the flow.
        #[serde(default)]
        error: f64,
    },
    /// A plug nozzle ("aerospike"): an annular throat around a central spike. `throat_radius_mm` is then the radius of a round throat
    /// of the same area, and `expansion` the area inside the shroud's lip over it.
    Spike {
        /// Share of the full spike's length that is kept; less than 1 leaves a flat base.
        length: f64,
        /// How steeply the gas heads for the axis at the lip. Left out: what the ideal spike asks for, at most 45 degrees.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tilt_deg: Option<f64>,
        #[serde(default)]
        profile: Profile,
    },
}
fn checked<'a, D: serde::Deserializer<'a>>(d: D) -> Result<Vec<[f64; 2]>, D::Error> {
    let wall = Vec::<[f64; 2]>::deserialize(d)?;
    fault(&wall).map_or(Ok(wall), |x| Err(serde::de::Error::custom(x)))
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WallSpec {
    pub temperature_k: f64,
    /// The propellant cools the wall and carries the heat back into the chamber.
    pub regenerative: bool,
    /// How the wall is cooled. When given, its temperature and the heat returned are computed and the two fields above are only a fallback.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cooling: Option<Cooling>,
}

/// Measured combustion efficiency of research injectors by class: 50th, 10th and 90th percentiles, every source weighing the same
/// (data/calibration/injector_cstar_efficiency.csv, tools/injector_classes.py).
// The upper end is not from the engines above: ten firings of a liquid-oxygen and hydrogen injector gave 98.6 to 100.2% of ideal c*
// (NASA TP-1999-208522, docs/validation/hydrogen_lox).
pub const GAS_LIQUID: [f64; 3] = [0.980, 0.978, 1.];
pub const LIQUID_HYDROCARBON: [f64; 3] = [0.967, 0.939, 0.992];
pub const LIQUID_STORABLE: [f64; 3] = [0.941, 0.877, 0.973];

/// RMS error of the injector model against measured firings that burned well.
const SCATTER: f64 = 0.025;
impl Spec {
    /// The injector's sprays, mixing and burning, when an injector is given.
    pub fn burn(&self) -> Option<Burning> {
        let (Some(inj), Feed::Burned { oxidizer, fuel, mixture_ratio }) = (&self.injector, &self.feed) else { return None };
        let list: Vec<(&str, f64)> = fuel.iter().map(|(k, v)| (k.as_str(), *v / fuel.values().sum::<f64>())).collect();
        let (c, p0, sup) = (self.chamber().contour(), self.pressure_mpa * 1e6, self.supply());
        let one = rocket1d::ideal(&Mixture::new(&sup), p0, sup.h0, self.shape.expansion, false);
        let rt = self.shape.throat_radius_mm * 1e-3;
        let mdot = p0 * std::f64::consts::PI * rt * rt / one.cstar;
        // The specification's pressure is at the nozzle's entrance; the face sits a little higher, by the loss the burning causes.
        Some(burn(inj, &Propellants::new(oxidizer, &list, *mixture_ratio), p0 / 0.97, mdot, &c, self.shape.expansion))
    }
    /// Share of the ideal performance the burning delivers: central, and a range meant to hold nine cases in ten.
    pub fn burning_range(&self) -> [f64; 3] {
        if let (None, Some(b)) = (&self.burning, self.burn()) {
            // The injector model quotes about one standard deviation of its own parts. Against the 34 firings that burned 90% or more it
            // was off by 2.5 points RMS (docs/validation/injector), so it is never trusted to better than that.
            let [c, lo, hi] = b.isp_efficiency;
            return [c, (c - 1.64 * (c - lo).max(SCATTER)).max(0.05), (c + 1.64 * (hi - c).max(SCATTER)).min(1.)];
        }
        self.burning.unwrap_or(match &self.feed {
            Feed::Heated { .. } => [1.; 3],
            Feed::Burned { fuel, .. } if fuel.keys().all(|k| k.trim_end_matches("(L)") == "H2") => GAS_LIQUID,
            Feed::Burned { oxidizer, .. } if oxidizer.trim_end_matches("(L)") == "O2" => LIQUID_HYDROCARBON,
            Feed::Burned { .. } => LIQUID_STORABLE,
        })
    }
    pub fn chamber(&self) -> Chamber {
        let s = &self.shape;
        let nozzle = match &s.nozzle {
            &NozzleSpec::RaoBell { length } => rao_bell(s.expansion, length),
            &NozzleSpec::Bell { start_deg, end_deg, length } => Nozzle::Bell { start_deg, end_deg, length },
            &NozzleSpec::Cone { half_deg } => Nozzle::Cone { half_deg },
            &NozzleSpec::Drawn { start_deg, length, radii } => Nozzle::Drawn { start_deg, length, radii },
            NozzleSpec::Points { wall, error } => Nozzle::Points { wall: wall.clone(), error: *error },
            // The injector only needs a chamber of the same areas.
            NozzleSpec::Spike { .. } => Nozzle::Cone { half_deg: 15. },
        };
        Chamber { rt: s.throat_radius_mm * 1e-3, contraction: s.contraction, expansion: s.expansion, cylinder: s.cylinder, converge_deg: s.converge_deg, r_corner: 1., r_up: s.upstream_radius, r_down: s.downstream_radius, nozzle }
    }
    pub fn supply(&self) -> Supply {
        match &self.feed {
            Feed::Burned { oxidizer, fuel, mixture_ratio } => propellants(oxidizer, &fuel.iter().map(|(k, v)| (k.as_str(), *v / fuel.values().sum::<f64>())).collect::<Vec<_>>(), *mixture_ratio),
            Feed::Heated { gas, temperature_k: t } => {
                let p = self.pressure_mpa * 1e6;
                let mut s = supply(&[Stream { name: gas.clone(), mass_fraction: 1., extra_enthalpy: 0. }]);
                let g = Mixture::new(&s);
                s.h0 = g.at_pt(p, *t, &g.at(*t, p / (RU * t * 500.), None)).h;
                s
            }
        }
    }
    pub fn engine(&self) -> Engine {
        // A heated gas's temperature is given at the chamber, after any cooling heat has already been picked up.
        let returned = self.wall.regenerative && matches!(self.feed, Feed::Burned { .. });
        let mut e = Engine::chamber(self.supply(), self.pressure_mpa * 1e6, &self.chamber(), Some(self.wall.temperature_k), returned);
        e.cooling = self.wall.cooling.clone();
        if let NozzleSpec::Spike { length, tilt_deg, profile } = self.shape.nozzle { e.plug = Some(Plug::Ideal(Spike { length, tilt_deg, profile })) }
        e.flows = match &self.feed {
            Feed::Burned { oxidizer, fuel, mixture_ratio: r } => { let all = fuel.values().sum::<f64>(); std::iter::once((oxidizer.clone(), r / (1. + r))).chain(fuel.iter().map(|(n, y)| (n.clone(), y / all / (1. + r)))).collect() }
            Feed::Heated { gas, .. } => vec![(gas.clone(), 1.)],
        };
        e
    }
    /// The same engine with one named input shifted.
    pub fn shifted(&self, input: &str, by: f64) -> Result<Spec, String> {
        let mut s = self.clone();
        match (input, &mut s.feed) {
            ("pressure_mpa", _) => s.pressure_mpa += by,
            ("throat_radius_mm", _) => s.shape.throat_radius_mm += by,
            ("wall_k", _) => s.wall.temperature_k += by,
            ("mixture_ratio", Feed::Burned { mixture_ratio, .. }) => *mixture_ratio += by,
            ("temperature_k", Feed::Heated { temperature_k, .. }) => *temperature_k += by,
            _ => return Err(format!("no input called {input} in this engine")),
        }
        Ok(s)
    }
}
