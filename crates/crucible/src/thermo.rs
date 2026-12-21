//! Species properties from NASA's nine-coefficient fits (data/nasa.json, extracted from CEA's thermo.inp).
use crate::RU;
use serde::Deserialize;
use std::collections::BTreeMap;
use std::sync::OnceLock;

#[derive(Deserialize, Clone, Debug)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
    pub a: [f64; 7],
    pub b: [f64; 2],
}

#[derive(Deserialize, Clone, Debug)]
pub struct Species {
    pub name: String,
    pub elements: BTreeMap<String, f64>,
    /// Molar mass [g/mol].
    pub mw: f64,
    /// Enthalpy of formation at 298.15 K, or for a cryogenic liquid its enthalpy at `t` [J/mol].
    pub hf: f64,
    #[serde(rename = "T")]
    pub t: Option<f64>,
    /// H(298.15 K) - H(0 K) of the gas [J/mol].
    #[serde(default)]
    pub dh0: f64,
    #[serde(default)]
    pub intervals: Vec<Interval>,
}

#[derive(Deserialize, Clone, Debug)]
pub struct Fit {
    pub lo: f64,
    pub hi: f64,
    pub c: [f64; 4],
}
#[derive(Deserialize, Clone, Debug)]
pub struct TransportFit {
    pub v: Vec<Fit>,
    pub c: Vec<Fit>,
}

#[derive(Deserialize)]
pub struct Library {
    pub gas: Vec<Species>,
    pub reactants: Vec<Species>,
    pub transport: BTreeMap<String, TransportFit>,
}

/// The built-in NASA data, parsed once.
pub fn library() -> &'static Library {
    static LIB: OnceLock<Library> = OnceLock::new();
    LIB.get_or_init(|| {
        let mut lib: Library = serde_json::from_str(include_str!("../../../data/nasa.json")).expect("data/nasa.json");
        let extra: Vec<Species> = serde_json::from_str(include_str!("../../../data/propellants_extra.json")).expect("data/propellants_extra.json");
        lib.reactants.extend(extra);
        lib
    })
}

/// Below this temperature the fits are not valid; heat capacity is held constant there.
pub const T_FLOOR: f64 = 200.0;

impl Species {
    fn raw(&self, t: f64) -> [f64; 3] {
        let k = self.intervals.iter().position(|i| t <= i.hi).unwrap_or(self.intervals.len() - 1);
        let Interval { a, b, .. } = &self.intervals[k];
        let (l, t2) = (t.ln(), t * t);
        let cp = a[0] / t2 + a[1] / t + a[2] + t * (a[3] + t * (a[4] + t * (a[5] + t * a[6])));
        let h = -a[0] / t2 + a[1] * l / t + a[2] + t * (a[3] / 2. + t * (a[4] / 3. + t * (a[5] / 4. + t * a[6] / 5.))) + b[0] / t;
        let s = -a[0] / (2. * t2) - a[1] / t + a[2] * l + t * (a[3] + t * (a[4] / 2. + t * (a[5] / 3. + t * a[6] / 4.))) + b[1];
        [cp, h, s]
    }
    /// Dimensionless cp/R, h/(RT), s/R of the ideal gas at 1 bar.
    pub fn props(&self, t: f64) -> [f64; 3] {
        if t >= T_FLOOR {
            return self.raw(t);
        }
        let [cp, h, s] = self.raw(T_FLOOR);
        [cp, (h * T_FLOOR + cp * (t - T_FLOOR)) / t, s + cp * (t / T_FLOOR).ln()]
    }
}

/// One supplied propellant stream: which NASA reactant, its share of the total mass, and its enthalpy offset.
#[derive(Clone, Debug)]
pub struct Stream {
    pub name: String,
    pub mass_fraction: f64,
    /// Added to NASA's tabulated enthalpy [J/kg of this stream], for a warmer or heated supply.
    pub extra_enthalpy: f64,
}

/// What enters the chamber: element abundances [mol/kg] and total enthalpy [J/kg].
#[derive(Clone, Debug)]
pub struct Supply {
    pub elements: Vec<String>,
    pub b: Vec<f64>,
    pub h0: f64,
}

/// Mix streams by mass. A liquid reactant uses NASA's tabulated state; a gas is taken at 298.15 K.
pub fn supply(streams: &[Stream]) -> Supply {
    let lib = library();
    let total: f64 = streams.iter().map(|s| s.mass_fraction).sum();
    let mut el: BTreeMap<String, f64> = BTreeMap::new();
    let mut h0 = 0.;
    for s in streams {
        let sp = lib.reactants.iter().chain(&lib.gas).find(|x| x.name == s.name).unwrap_or_else(|| panic!("unknown propellant {}", s.name));
        let y = s.mass_fraction / total;
        h0 += y * (sp.hf / (sp.mw * 1e-3) + s.extra_enthalpy);
        for (e, n) in &sp.elements {
            *el.entry(e.clone()).or_default() += y * n / (sp.mw * 1e-3);
        }
    }
    el.retain(|_, v| *v > 1e-12);
    Supply { elements: el.keys().cloned().collect(), b: el.values().copied().collect(), h0 }
}

/// Oxidizer and fuel at a mass mixture ratio, both at NASA's reference state.
pub fn biprop(ox: &str, fuel: &str, of: f64) -> Supply {
    supply(&[
        Stream { name: ox.into(), mass_fraction: of / (1. + of), extra_enthalpy: 0. },
        Stream { name: fuel.into(), mass_fraction: 1. / (1. + of), extra_enthalpy: 0. },
    ])
}

/// Enthalpy [J/kg] of a gas species at temperature `t`, for heated or gaseous supplies.
pub fn gas_enthalpy(name: &str, t: f64) -> f64 {
    let sp = library().gas.iter().find(|x| x.name == name).unwrap();
    sp.props(t)[1] * RU * t / (sp.mw * 1e-3)
}
