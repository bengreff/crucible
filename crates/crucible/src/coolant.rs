//! Real-fluid properties of coolants, from tables written by tools/coolant_tables.py (each file names its sources).
//! Supercritical, liquid, boiling and vapor states share one table in pressure and enthalpy; a boiling mixture is homogeneous.
use serde::Deserialize;
use std::{collections::HashMap, sync::{Mutex, OnceLock}};

#[derive(Deserialize)]
struct File {
    name: String,
    source: String,
    t_crit: f64,
    p_crit: f64,
    molar_mass: f64,
    t_min: f64,
    t_max: f64,
    p: Vec<f64>,
    h: Vec<f64>,
    nodes: Vec<Vec<f64>>,
    saturation: Vec<[f64; 10]>,
}

/// State at one point: temperature, density, heat capacity, viscosity, conductivity.
#[derive(Clone, Copy, Debug, Default)]
pub struct Props {
    pub t: f64,
    pub rho: f64,
    pub cp: f64,
    pub mu: f64,
    pub k: f64,
}
impl Props {
    pub fn prandtl(&self) -> f64 {
        self.mu * self.cp / self.k
    }
}
/// The boiling line at one pressure.
#[derive(Clone, Copy, Debug)]
pub struct Saturation {
    pub t: f64,
    pub h_liquid: f64,
    pub h_vapor: f64,
    pub rho_liquid: f64,
    pub rho_vapor: f64,
    pub sigma: f64,
}

/// What the wetted side of the wall must not exceed.
#[derive(Clone, Copy, Debug)]
pub struct WetLimit {
    pub t: f64,
    pub what: &'static str,
    pub source: &'static str,
}

pub struct Coolant {
    pub name: String,
    pub source: String,
    pub t_crit: f64,
    pub p_crit: f64,
    pub molar_mass: f64,
    pub t_min: f64,
    pub t_max: f64,
    p: Vec<f64>,
    h: Vec<f64>,
    /// T, p/rho, cp, mu, k: p/rho is close to linear between nodes.
    d: Vec<[f64; 5]>,
    sat: Vec<[f64; 10]>,
}

macro_rules! files { ($($n:literal),*) => { &[$(($n, include_str!(concat!("../../../data/coolants/", $n, ".json")))),*] } }
const FILES: &[(&str, &str)] = files!("parahydrogen", "hydrogen", "methane", "oxygen", "water", "ethanol", "rp1", "mmh", "udmh", "hydrazine", "a50");

/// The coolant table for a propellant named the way the rest of the program names it, or by its own name.
fn alias(name: &str) -> &str {
    match name {
        "H2(L)" | "H2" => "parahydrogen",
        "CH4(L)" | "CH4" | "LNG" => "methane",
        "O2(L)" | "O2" | "LOX" => "oxygen",
        "H2O(L)" | "H2O" => "water",
        "C2H5OH(L)" => "ethanol",
        "RP-1" | "RP-1/alt" | "Jet-A(L)" => "rp1",
        "CH6N2(L)" => "mmh",
        "C2H8N2(L),UDMH" => "udmh",
        "N2H4(L)" => "hydrazine",
        "Aerozine-50" => "a50",
        n => n,
    }
}

impl Coolant {
    pub fn names() -> impl Iterator<Item = &'static str> {
        FILES.iter().map(|f| f.0)
    }
    /// Tables are read once and kept.
    pub fn get(name: &str) -> Result<&'static Coolant, String> {
        static ALL: OnceLock<Mutex<HashMap<&'static str, &'static Coolant>>> = OnceLock::new();
        let key = alias(name);
        let (id, text) = FILES.iter().find(|f| f.0 == key).ok_or_else(|| format!("no coolant data for {name}; there is data for {}", Self::names().collect::<Vec<_>>().join(", ")))?;
        let mut all = ALL.get_or_init(Default::default).lock().unwrap();
        Ok(all.entry(id).or_insert_with(|| Box::leak(Box::new(Self::read(text)))))
    }
    fn read(text: &str) -> Self {
        let f: File = serde_json::from_str(text).expect("coolant table");
        let nh = f.h.len();
        let d = f.nodes.iter().zip(&f.p).flat_map(|(row, p)| { assert_eq!(row.len(), 5 * nh); row.chunks(5).map(move |q| [q[0], p / q[1], q[2], q[3], q[4]]) }).collect();
        Coolant { name: f.name, source: f.source, t_crit: f.t_crit, p_crit: f.p_crit, molar_mass: f.molar_mass, t_min: f.t_min, t_max: f.t_max, p: f.p, h: f.h, d, sat: f.saturation }
    }
    fn row(&self, p: f64) -> (usize, f64) {
        let i = self.p.partition_point(|x| *x <= p).clamp(1, self.p.len() - 1);
        (i, ((p - self.p[i - 1]) / (self.p[i] - self.p[i - 1])).clamp(0., 1.))
    }
    /// Pressure range of the table [Pa].
    pub fn pressures(&self) -> (f64, f64) {
        (self.p[0], self.p[self.p.len() - 1])
    }
    /// Properties at pressure [Pa] and enthalpy [J/kg] (zero near the freezing point). Held at the table's edges.
    pub fn at(&self, p: f64, h: f64) -> Props {
        let (i, fp) = self.row(p);
        let n = self.h.len();
        let j = self.h.partition_point(|x| *x <= h).clamp(1, n - 1);
        let fh = ((h - self.h[j - 1]) / (self.h[j] - self.h[j - 1])).clamp(0., 1.);
        let mut o = [0.; 5];
        for (q, v) in o.iter_mut().enumerate() {
            let e = |i: usize| self.d[i * n + j - 1][q] + fh * (self.d[i * n + j][q] - self.d[i * n + j - 1][q]);
            *v = e(i - 1) + fp * (e(i) - e(i - 1));
        }
        let mut t = o[0];
        if h > self.h[n - 1] { t += (h - self.h[n - 1]) / o[2]; }
        Props { t, rho: p / o[1], cp: o[2], mu: o[3], k: o[4] }
    }
    /// Enthalpy at pressure and temperature; on the boiling line, the liquid's.
    pub fn h_at_t(&self, p: f64, t: f64) -> f64 {
        let (i, fp) = self.row(p);
        let n = self.h.len();
        let at = |j: usize| self.d[(i - 1) * n + j][0] + fp * (self.d[i * n + j][0] - self.d[(i - 1) * n + j][0]);
        // Temperature rises along the row, and is linear between nodes, so the inverse is exact.
        let (mut lo, mut hi) = (0, n - 1);
        if t >= at(hi) { return self.h[hi] + (t - at(hi)) * self.d[i * n + hi][2] }
        while hi - lo > 1 {
            let m = (lo + hi) / 2;
            if at(m) < t { lo = m } else { hi = m }
        }
        let (a, b) = (at(lo), at(hi));
        let h = self.h[lo] + if b > a { ((t - a) / (b - a)).clamp(0., 1.) } else { 0. } * (self.h[hi] - self.h[lo]);
        match self.saturation(p) { Some(s) if t <= s.t => h.min(s.h_liquid), Some(s) => h.max(s.h_vapor), None => h }
    }
    /// The boiling line at this pressure; none at or above the critical pressure.
    pub fn saturation(&self, p: f64) -> Option<Saturation> {
        let s = &self.sat;
        if s.len() < 2 || p >= s[s.len() - 1][0] * 1.0001 { return None }
        let i = s.partition_point(|q| q[0] <= p).clamp(1, s.len() - 1);
        let f = (p / s[i - 1][0]).ln() / (s[i][0] / s[i - 1][0]).ln();
        let v = |q: usize| s[i - 1][q] + f * (s[i][q] - s[i - 1][q]);
        Some(Saturation { t: v(1), h_liquid: v(2), h_vapor: v(3), rho_liquid: v(4), rho_vapor: 1. / ((1. - f) / s[i - 1][5] + f / s[i][5]), sigma: v(6).max(1e-6) })
    }
    /// Speed of sound from the table's own slopes, consistent with the flow equations it feeds: within about 10%.
    pub fn sound(&self, p: f64, h: f64) -> f64 {
        let (dp, dh) = (0.05 * p, 0.01 * (self.h[self.h.len() - 1] - self.h[0]).min(2e6));
        let rho = self.at(p, h).rho;
        let rp = (self.at(p + dp, h).rho - self.at(p - dp, h).rho) / (2. * dp);
        let rh = (self.at(p, h + dh).rho - self.at(p, (h - dh).max(self.h[0])).rho) / (dh + (h - self.h[0]).min(dh));
        (1. / (rp + rh / rho).max(1e-12)).sqrt()
    }
    /// Published wall-temperature limits on the wetted side: coking, decomposition, detonation.
    pub fn wet_limit(&self) -> Option<WetLimit> {
        let (t, what, source) = match self.name.as_str() {
            "rp1" => (728., "kerosene cokes and leaves an insulating deposit", "NASA SP-8087, section 3.1.1.5.4"),
            "a50" => (589., "Aerozine-50 can detonate", "NASA SP-8087, section 3.1.1.5.4"),
            "mmh" => (561., "MMH starts to decompose", "NASA SP-8124, section 3.5.2"),
            "udmh" => (561., "UDMH starts to decompose", "taken as MMH's, guessed"),
            "hydrazine" => (500., "hydrazine can decompose violently", "guessed"),
            "methane" => (970., "methane starts to coke", "memory"),
            "ethanol" => (650., "ethanol starts to crack", "guessed"),
            _ => return None,
        };
        Some(WetLimit { t, what, source })
    }
}
