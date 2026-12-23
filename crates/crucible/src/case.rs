//! One engine of any family, and its answer, in one form.
//!
//! Everything a person does with an engine (bands, sweeps, maps, audits, comparisons, the window) is written against this file and knows no
//! family by name. A family supplies: its inputs, its assumptions, its causes of uncertainty, a check of what was typed, and `solve`.
//! To add one: a type with those five, an arm in each `match` below, and an example in `engines/`.
use crate::{beam::BeamedCore, gas, ledger::Ledger, magnetic::Thruster, mesh::Side, spec::Spec};
use serde::{de::Error, Deserialize, Deserializer, Serialize, Serializer};
use std::{collections::BTreeMap, sync::atomic::AtomicBool};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Family { Gas, MagneticNozzle, Beam }
/// How much stands behind a family's numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    /// Compared with measurements of real engines.
    Tested,
    /// Compared with exact answers and other programs; no engine test yet.
    Checked,
}
impl Level {
    pub fn name(self) -> &'static str { match self { Level::Tested => "tested on real engines", Level::Checked => "checked, not tested" } }
    pub fn meaning(self) -> &'static str { match self { Level::Tested => "Compared with measured engines; see docs/VALIDATION.md for the misses", Level::Checked => "Compared with exact answers and other programs only. No measured engine stands behind it, so its band covers the causes that are known, not all there may be" } }
}
impl Family {
    pub const ALL: [Family; 3] = [Family::Gas, Family::MagneticNozzle, Family::Beam];
    pub fn key(self) -> &'static str { match self { Family::Gas => "gas", Family::MagneticNozzle => "magnetic_nozzle", Family::Beam => "beamed_core" } }
    pub fn name(self) -> &'static str { match self { Family::Gas => "Hot gas: chemical and nuclear thermal", Family::MagneticNozzle => "Plasma in a magnetic nozzle", Family::Beam => "Antimatter, beamed core" } }
    pub fn level(self) -> Level { match self { Family::Gas => Level::Tested, _ => Level::Checked } }
    /// A working engine to start from.
    pub fn example(self) -> Case { match self { Family::Gas => Case::Gas(gas::example()), Family::MagneticNozzle => Case::MagneticNozzle(Thruster::default()), Family::Beam => Case::Beam(BeamedCore::default()) } }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Case { Gas(Spec), MagneticNozzle(Thruster), Beam(BeamedCore) }
impl From<Spec> for Case { fn from(s: Spec) -> Self { Case::Gas(s) } }
impl From<&Spec> for Case { fn from(s: &Spec) -> Self { Case::Gas(s.clone()) } }
impl From<&Case> for Case { fn from(c: &Case) -> Self { c.clone() } }

/// Calls the same thing on whichever family this is.
macro_rules! each { ($c:expr, $s:ident => $e:expr) => { match $c { Case::Gas($s) => $e, Case::MagneticNozzle($s) => $e, Case::Beam($s) => $e } } }

impl Case {
    pub fn family(&self) -> Family { match self { Case::Gas(_) => Family::Gas, Case::MagneticNozzle(_) => Family::MagneticNozzle, Case::Beam(_) => Family::Beam } }
    pub fn name(&self) -> &str { each!(self, s => &s.name) }
    pub fn rename(&mut self, name: impl Into<String>) { each!(self, s => s.name = name.into()) }
    /// Plus-or-minus ranges on inputs, by key, in the input's own unit.
    pub fn uncertain(&self) -> &BTreeMap<String, f64> { each!(self, s => &s.uncertain) }
    pub fn uncertain_mut(&mut self) -> &mut BTreeMap<String, f64> { each!(self, s => &mut s.uncertain) }
    /// The gas engine inside, for what only gas engines have.
    pub fn gas(&self) -> Option<&Spec> { if let Case::Gas(s) = self { Some(s) } else { None } }
    pub fn gas_mut(&mut self) -> Option<&mut Spec> { if let Case::Gas(s) = self { Some(s) } else { None } }
    /// Read an engine file. A file that does not name its family is a gas engine.
    pub fn read(text: &str) -> Result<Case, String> {
        let v: serde_json::Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        // Straight from the text where possible, so that a mistake is reported with its line.
        if v.get("family").is_none() { return serde_json::from_str::<Spec>(text).map(Case::Gas).map_err(|e| e.to_string()) }
        serde_json::from_value(v).map_err(|e| e.to_string())
    }

    /// The numbers of this engine that can be varied.
    pub fn inputs(&self) -> impl Iterator<Item = &'static Input> + '_ { self.all_inputs().iter().filter(|i| i.get(self).is_some()) }
    fn all_inputs(&self) -> &'static [Input] { match self { Case::Gas(_) => gas::INPUTS, Case::MagneticNozzle(_) => crate::magnetic::INPUTS, Case::Beam(_) => crate::beam::INPUTS } }
    pub fn input(&self, key: &str) -> Option<&'static Input> { self.inputs().find(|i| i.key == key) }
    /// The same engine with one input shifted.
    pub fn shifted(&self, key: &str, by: f64) -> Result<Case, String> {
        let i = self.input(key).ok_or_else(|| format!("no input called {key} in this engine"))?;
        let mut c = self.clone();
        i.set(&mut c, i.get(self).unwrap() + by);
        Ok(c)
    }
    /// Every modeling assumption of this family, in the order an audit puts them back, from the textbook case to the best model.
    pub fn items(&self) -> &'static [Item] { match self { Case::Gas(_) => gas::ITEMS, Case::MagneticNozzle(_) => crate::magnetic::ITEMS, Case::Beam(_) => crate::beam::ITEMS } }
    /// Whether this can be an engine at all, and whether a model here covers it; if not, why, in plain words.
    pub fn check(&self) -> Result<(), String> {
        for (k, d) in self.uncertain() {
            let Some(i) = self.input(k) else { return Err(format!("the uncertain input \"{k}\" is not one of this engine's: {}", self.inputs().map(|i| i.key).collect::<Vec<_>>().join(", "))) };
            if !(*d >= 0. && d.is_finite()) { return Err(format!("the range on {k} must be a number, zero or more")) }
            let v = i.get(self).unwrap();
            if v >= i.limits.0 && v <= i.limits.1 && (v - d < i.limits.0 || v + d > i.limits.1) { return Err(format!("the range on {}, {} give or take {}, reaches past what it can be: {} to {} {}", i.name.to_lowercase(), plain(v), plain(*d), plain(i.limits.0), plain(i.limits.1), i.unit)) }
        }
        match self { Case::Gas(s) => gas::check(s), Case::MagneticNozzle(s) => s.check(), Case::Beam(s) => s.check() }
    }
    /// What could move the answer, under these assumptions. The grid is not among them: whoever solves takes care of that.
    pub fn causes(&self, a: &Assumptions) -> Vec<Cause> {
        let mut v = match self { Case::Gas(s) => gas::causes(s, a), Case::MagneticNozzle(s) => s.causes(a), Case::Beam(s) => s.causes(a) };
        for (k, d) in self.uncertain() {
            let (Some(i), Ok(lo), Ok(hi)) = (self.input(k), self.shifted(k, -d), self.shifted(k, *d)) else { continue };
            v.push(Cause { key: k.clone(), name: i.name.to_lowercase(), class: "input", ends: vec![End::Case(Box::new(lo)), End::Case(Box::new(hi))], optional: false, shared: Some(Shared { key: format!("{} +- {d} {}", plain(i.get(self).unwrap()), i.unit), why: "the same value and range in both".into() }) });
        }
        v
    }
    pub fn solve(&self, a: &Assumptions, s: &Solve) -> Answer { match self { Case::Gas(c) => gas::solve(c, a, s), Case::MagneticNozzle(c) => c.solve(a, s), Case::Beam(c) => c.solve(a, s) } }
    /// Whether changing this constant needs no solve of its own, because `quick` can tell from the central answer.
    pub fn derived(&self, model: &str) -> bool { match self { Case::Gas(_) => gas::derived(model), Case::MagneticNozzle(_) => crate::magnetic::derived(model), Case::Beam(_) => false } }
    /// The numbers with one of the model's own constants changed, where that follows from an answer already there.
    pub fn quick(&self, a: &Answer, model: &str, value: f64) -> Option<Numbers> { match self { Case::Gas(_) => gas::quick(a, model, value), Case::MagneticNozzle(_) => crate::magnetic::quick(a, model, value), Case::Beam(_) => None } }
    /// Whether an end that may not apply (`Cause::optional`) does, judged by the central answer.
    pub fn applies(&self, a: &Answer, model: &str) -> bool { match self { Case::Gas(_) => gas::applies(a, model), _ => true } }
}
impl Serialize for Case {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        struct Tagged<'a, T> { family: &'static str, #[serde(flatten)] of: &'a T }
        let family = self.family().key();
        match self { Case::Gas(c) => c.serialize(s), Case::MagneticNozzle(c) => Tagged { family, of: c }.serialize(s), Case::Beam(c) => Tagged { family, of: c }.serialize(s) }
    }
}
impl<'de> Deserialize<'de> for Case {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let mut v = serde_json::Value::deserialize(d)?;
        let family = v.as_object_mut().and_then(|o| o.remove("family"));
        let wrong = |e: serde_json::Error| D::Error::custom(e);
        match family.as_ref().map(|f| f.as_str().unwrap_or("?")) {
            None | Some("gas") => serde_json::from_value(v).map(Case::Gas).map_err(wrong),
            Some("magnetic_nozzle") => serde_json::from_value(v).map(Case::MagneticNozzle).map_err(wrong),
            Some("beamed_core") => serde_json::from_value(v).map(Case::Beam).map_err(wrong),
            Some(f) => Err(D::Error::custom(format!("no engine family called {f}; there are {}", Family::ALL.map(|f| f.key()).join(", ")))),
        }
    }
}

/// An input of an engine that a run can vary. `get` gives None where the engine has no such thing.
pub struct Input { pub key: &'static str, pub name: &'static str, pub unit: &'static str, pub limits: (f64, f64), /** Factors on its own value that make a sweep worth looking at. */ pub span: (f64, f64), pub get: fn(&Case) -> Option<f64>, pub set: fn(&mut Case, f64) }
impl Input {
    pub fn get(&self, c: &Case) -> Option<f64> { (self.get)(c) }
    pub fn set(&self, c: &mut Case, v: f64) { (self.set)(c, v) }
    /// Whether it spans sizes so different that a logarithmic scale suits it.
    pub fn log(&self) -> bool { self.limits.0 > 0. && self.limits.1 / self.limits.0 >= 50. }
    pub fn label(&self) -> String { if self.unit.is_empty() { self.name.into() } else { format!("{} ({})", self.name, self.unit) } }
    /// A range worth looking at around the engine's own value.
    pub fn range(&self, c: &Case) -> Option<(f64, f64)> {
        let v = self.get(c)?;
        let tidy = |x: f64| { let d = 10f64.powf(x.abs().max(1e-9).log10().floor() - 1.); (x / d).round() * d };
        Some((tidy((v * self.span.0).clamp(self.limits.0, self.limits.1)), tidy((v * self.span.1).clamp(self.limits.0, self.limits.1))))
    }
}
/// One line of a family's table of inputs: `get` and `set` see that family's own type.
#[macro_export]
macro_rules! input {
    ($family:ident, $key:literal, $name:literal, $unit:literal, $limits:expr, $span:expr, $get:expr, $set:expr) => {
        $crate::case::Input {
            key: $key, name: $name, unit: $unit, limits: $limits, span: $span,
            get: |c| if let $crate::case::Case::$family(s) = c { let f: fn(&_) -> Option<f64> = $get; f(s) } else { None },
            set: |c, v| if let $crate::case::Case::$family(s) = c { let f: fn(&mut _, f64) = $set; f(s, v) },
        }
    };
}
/// The unit people read an SI value in, and what to multiply by. For fields and curves; `QUANTITIES` carry their own.
pub fn shown(unit: &'static str) -> (f64, &'static str) { match unit { "Pa" => (1e-5, "bar"), "W/m2" => (1e-6, "MW/m2"), u => (1., u) } }
/// A number with as many digits as its size deserves, and no trailing zeros.
pub fn plain(v: f64) -> String {
    if v != 0. && !(1e-4..1e7).contains(&v.abs()) {
        let t = format!("{v:.3e}");
        let (m, e) = t.split_once('e').unwrap_or((&t, "0"));
        return format!("{}e{e}", m.trim_end_matches('0').trim_end_matches('.'))
    }
    let d = (3 - v.abs().max(1e-12).log10().floor() as i32).clamp(0, 7) as usize;
    let t = format!("{v:.d$}");
    if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').into() } else { t }
}

/// A number no finer than its uncertainty `width` justifies: a tenth of it, thousands set apart.
pub fn rounded(v: f64, width: f64) -> String {
    let w = if width > 0. && width.is_finite() { width } else { v.abs() * 1e-3 };
    let place = (w.max(1e-12).log10().floor() as i32 - 1).clamp(-6, 12);
    if place < 0 { return format!("{v:.*}", (-place) as usize) }
    let step = 10f64.powi(place);
    let t = format!("{:.0}", (v / step).round() * step);
    let (sign, d) = t.strip_prefix('-').map_or(("", t.as_str()), |d| ("-", d));
    let mut o = String::new();
    for (k, c) in d.chars().enumerate() { if k > 0 && (d.len() - k) % 3 == 0 && d.len() > 4 { o.push(','); } o.push(c); }
    if o == "0" { o } else { format!("{sign}{o}") }
}

// ---- What is taken for granted ----

pub struct Choice { pub key: &'static str, pub name: &'static str, pub meaning: &'static str }
/// One assumption as a person sees it. Choice 0 is the best model here.
pub struct Item {
    pub key: &'static str,
    pub name: &'static str,
    pub choices: &'static [Choice],
    /// The choice a textbook, a quick tool or the family's usual study makes.
    pub textbook: usize,
    /// Whether it can change anything for this engine.
    pub matters: fn(&Case) -> bool,
}
/// The simplifications in force: item by choice. Empty is the best model, so files from before an assumption existed still read correctly.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash, Serialize)]
#[serde(transparent)]
pub struct Assumptions(BTreeMap<String, String>);
impl<'de> Deserialize<'de> for Assumptions {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let m = BTreeMap::<String, String>::deserialize(d)?;
        let all = || gas::ITEMS.iter().chain(crate::magnetic::ITEMS).chain(crate::beam::ITEMS);
        let mut o = Self::default();
        for (k, v) in m {
            if !all().any(|i| i.key == k) { return Err(D::Error::custom(format!("no assumption called {k}"))) }
            let Some(n) = all().filter(|i| i.key == k).find_map(|i| i.choices.iter().position(|c| c.key == v)) else { return Err(D::Error::custom(format!("{k} cannot be {v}"))) };
            if n > 0 { o.0.insert(k, v); }
        }
        Ok(o)
    }
}
impl Assumptions {
    pub fn is_best(&self) -> bool { self.0.is_empty() }
    pub fn get(&self, i: &Item) -> usize { self.0.get(i.key).and_then(|v| i.choices.iter().position(|c| c.key == v)).unwrap_or(0) }
    pub fn set(&mut self, i: &Item, k: usize) { if k == 0 { self.0.remove(i.key); } else if let Some(c) = i.choices.get(k) { self.0.insert(i.key.into(), c.key.into()); } }
    /// With one item set by name. Panics on a name that does not exist: for code, not for what people type.
    pub fn with(mut self, c: &Case, item: &str, choice: &str) -> Self {
        let i = c.items().iter().find(|i| i.key == item).unwrap_or_else(|| panic!("no assumption {item}"));
        self.set(i, i.choices.iter().position(|c| c.key == choice).unwrap_or_else(|| panic!("no choice {choice}")));
        self
    }
    /// Whether `item` is set to `choice`.
    pub fn is(&self, item: &str, choice: &str) -> bool { self.0.get(item).is_some_and(|v| v == choice) }
    pub fn textbook(c: &Case) -> Self { let mut a = Self::default(); for i in c.items() { a.set(i, i.textbook); } a }
    /// The simplifications in force, in words; empty for the full model.
    pub fn simplified(&self, c: &Case) -> Vec<String> { c.items().iter().filter(|i| self.get(i) > 0).map(|i| format!("{}: {}", i.name.to_lowercase(), i.choices[self.get(i)].name)).collect() }
    /// From the textbook case to these assumptions, one step at a time: what each step puts back, and the assumptions after it.
    pub fn ladder(&self, c: &Case) -> Vec<(String, Self)> {
        let mut a = Self::textbook(c);
        let mut out = vec![("Textbook case".to_string(), a.clone())];
        for i in c.items().iter().filter(|i| self.get(i) != i.textbook) {
            a.set(i, self.get(i));
            if (i.matters)(c) { out.push((format!("{}: {}", i.name, i.choices[self.get(i)].name), a.clone())); }
        }
        out
    }
    /// These assumptions with one of them swapped for each of its alternatives in turn.
    pub fn swapped(&self, c: &Case) -> Vec<(String, Self)> {
        c.items().iter().filter(|i| (i.matters)(c)).flat_map(|i| (0..i.choices.len()).filter(|k| *k != self.get(i)).map(move |k| { let mut a = self.clone(); a.set(i, k); (format!("{}: {}", i.name, i.choices[k].name), a) })).collect()
    }
}

// ---- What is uncertain ----

/// Something that could move the answer, with the runs that show how far.
pub struct Cause {
    pub key: String,
    pub name: String,
    /// "model" or "input".
    pub class: &'static str,
    pub ends: Vec<End>,
    /// An end that fails to settle, or that `Case::applies` rules out, then counts as no change.
    pub optional: bool,
    /// Two engines whose causes carry the same key here are moved by it together, so that it largely cancels between them. None: never.
    pub shared: Option<Shared>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Shared { pub key: String, pub why: String }
pub enum End {
    /// Another engine.
    Case(Box<Case>),
    /// The same engine with one of the model's own constants changed.
    Model(&'static str, f64),
}

// ---- Solving, and the answer ----

/// How hard to try, and what to change in the model.
#[derive(Clone, Debug)]
pub struct Solve {
    /// Cells across, from the axis to the edge.
    pub nr: usize,
    pub parallel: bool,
    /// Set from outside to give up early; the answer then counts as not settled.
    pub stop: Option<&'static AtomicBool>,
    /// Pressures of the surroundings to solve at besides vacuum [Pa], for engines whose inside feels them.
    pub outside: [f64; 4],
    pub model: Vec<(&'static str, f64)>,
}
impl Default for Solve { fn default() -> Self { Self { nr: 16, parallel: false, stop: None, outside: [101_325., 0., 0., 0.], model: vec![] } } }
impl Solve {
    pub fn constant(&self, name: &str) -> Option<f64> { self.model.iter().find(|m| m.0 == name).map(|m| m.1) }
    pub fn stopped(&self) -> bool { self.stop.is_some_and(|s| s.load(std::sync::atomic::Ordering::Relaxed)) }
}

/// A number an engine can be asked for. `shown` is the factor and unit people read it in.
pub struct Quantity { pub key: &'static str, pub name: &'static str, pub unit: &'static str, pub shown: (f64, &'static str), /** Whether it comes with an error band. */ pub band: bool, pub meaning: &'static str }
macro_rules! q { ($($key:literal, $name:literal, $unit:literal, $k:literal, $shown:literal, $band:literal, $meaning:literal;)*) => { &[$(Quantity { key: $key, name: $name, unit: $unit, shown: ($k, $shown), band: $band, meaning: $meaning }),*] } }
/// Every number any family can give, in the order they are shown.
pub const QUANTITIES: &[Quantity] = q![
    "isp_vac", "Specific impulse, vacuum", "s", 1., "s", true, "Thrust per weight of propellant used each second";
    "isp_sea_level", "Specific impulse, sea level", "s", 1., "s", true, "The same with sea-level air outside";
    "thrust_vac", "Thrust, vacuum", "N", 1e-3, "kN", true, "";
    "thrust_sea_level", "Thrust, sea level", "N", 1e-3, "kN", true, "";
    "mdot", "Propellant flow", "kg/s", 1., "kg/s", true, "";
    "cstar", "Characteristic velocity", "m/s", 1., "m/s", true, "Chamber pressure times throat area over flow: how good the burning is, whatever the nozzle";
    "efficiency", "Efficiency", "", 100., "%", true, "Directed jet power over all the power released";
    "efficiency_steerable", "Efficiency of the nozzle", "", 100., "%", true, "Directed jet power over the part a nozzle of this kind can steer";
    "nozzle_gain", "Thrust added by the nozzle", "", 100., "%", true, "What the magnetic field adds, over the thrust the plasma has when it enters";
    "momentum_share", "Momentum turned into thrust", "", 100., "%", true, "Thrust over the momentum the charged particles are born with, in all directions";
    "energy_per_kg", "Energy per kilogram", "J/kg", 1e-6, "MJ/kg", true, "Power released over propellant flow: the horizontal axis on which every family can be placed";
    "power", "Power released", "W", 1e-6, "MW", true, "";
    "ideal_isp", "Perfect engine would give", "s", 1., "s", false, "One-dimensional flow without any loss, to the same area ratio";
    "chamber_k", "Chamber temperature", "K", 1., "K", false, "";
    "wall_heat", "Heat into the walls", "W", 1e-6, "MW", false, "";
    "peak_heat_flux", "Peak heat flux", "W/m2", 1e-6, "MW/m2", false, "";
];
pub fn quantity(key: &str) -> Option<&'static Quantity> { QUANTITIES.iter().find(|q| q.key == key) }
/// Numbers by the keys of `QUANTITIES`.
pub type Numbers = BTreeMap<String, f64>;

/// One place along the wall: distance from the throat [m], area over throat area, wall pressure [Pa], heat flux [W/m^2].
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Station { pub z: f64, pub area_ratio: f64, pub pressure: f64, pub heat_flux: f64 }

/// Something that changes along the engine: `along` says along what, `mark` is a place worth marking there, such as the throat.
#[derive(Clone, Debug)]
pub struct Curve { pub key: &'static str, pub name: &'static str, pub unit: &'static str, pub along: &'static str, pub x: Vec<f64>, pub y: Vec<f64>, pub mark: Option<(f64, &'static str)> }

/// A plain number that says whether the model applies.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Validity { pub name: String, pub value: f64, /** The model holds while the value is within these. */ pub from: f64, pub to: f64, pub meaning: String }
impl Validity { pub fn holds(&self) -> bool { self.value >= self.from && self.value <= self.to } }

/// How much a note matters.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Weight {
    /// The number is wrong or meaningless if this is ignored.
    Wrong,
    /// Outside what has been tested, or a design that would not survive.
    Untested,
    /// Good to know.
    Aside,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Note { pub weight: Weight, pub text: String }
impl Note {
    pub fn wrong(t: impl Into<String>) -> Self { Self { weight: Weight::Wrong, text: t.into() } }
    pub fn untested(t: impl Into<String>) -> Self { Self { weight: Weight::Untested, text: t.into() } }
    pub fn aside(t: impl Into<String>) -> Self { Self { weight: Weight::Aside, text: t.into() } }
}

/// The inside of an engine as a picture, whatever flows there.
#[derive(Clone, Debug, Default)]
pub struct View {
    /// Cells along and across, and their corners as (z, r): (nz + 1) * (nr + 1) points. No cells where only paths are drawn.
    pub nz: usize,
    pub nr: usize,
    pub nodes: Vec<[f64; 2]>,
    /// Whether the inner and the outer edge are metal, cell by cell from upstream.
    pub solid: [Vec<bool>; 2],
    pub layers: Vec<Layer>,
    /// Speed along z and r in each cell [m/s].
    pub velocity: Vec<[f64; 2]>,
    pub lines: Vec<Path>,
    /// Coils as boxes: center (z, r), length and width [m].
    pub coils: Vec<[f64; 4]>,
}
/// One quantity, cell by cell (index i * nr + j, i along).
#[derive(Clone, Debug)]
pub struct Layer { pub key: &'static str, pub name: &'static str, pub unit: &'static str, /** Spans so many sizes that it is best shown by its logarithm. */ pub log: bool, pub values: Vec<f64> }
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PathKind { Field, Particle, Edge }
#[derive(Clone, Debug)]
pub struct Path { pub kind: PathKind, pub name: &'static str, pub at: Vec<[f64; 2]> }

/// What a family's own solver found, for what only that family shows.
#[derive(Clone, Debug)]
pub enum Detail { Gas(Box<crate::engine::Outcome>), Plasma(Box<crate::magnetic::PlasmaOutcome>), Beam(Box<crate::beam::BeamOutcome>) }

#[derive(Clone, Debug)]
pub struct Answer {
    pub numbers: Numbers,
    pub ledger: Ledger,
    pub converged: bool,
    pub steps: usize,
    /// Time spent on this engine alone [s].
    pub seconds: f64,
    pub profile: Vec<Station>,
    pub curves: Vec<Curve>,
    pub validity: Vec<Validity>,
    pub notes: Vec<Note>,
    /// Set by a family that can tell its own answer is wrong: why.
    pub refused: Option<String>,
    pub detail: Detail,
}
impl Answer {
    /// Why this answer must not be used, if it must not: it never settled, the family refuses it, or it makes power out of nothing.
    pub fn trouble(&self) -> Option<String> {
        if !self.converged { return Some(format!("the flow did not settle for this shape ({} steps)", self.steps)) }
        self.refused.clone().or_else(|| (self.ledger.eta() > 1.).then(|| format!("the answer gives {:.0}% of the power released, which is impossible: the model does not cover this engine", 100. * self.ledger.eta())))
    }
    pub fn get(&self, key: &str) -> f64 { self.numbers.get(key).copied().unwrap_or(f64::NAN) }
    pub fn gas(&self) -> Option<&crate::engine::Outcome> { if let Detail::Gas(o) = &self.detail { Some(o) } else { None } }
    /// The inside, in surroundings of this pressure [Pa] where that makes a difference.
    pub fn view(&self, ambient: f64) -> View { match &self.detail { Detail::Gas(o) => gas::view(o, ambient), Detail::Plasma(o) => o.view(), Detail::Beam(o) => o.view.clone() } }
}
/// Which edges of a grid are metal, from its boundary faces.
pub fn solid(m: &crate::mesh::Mesh) -> [Vec<bool>; 2] {
    let mut s = [vec![false; m.ni], vec![false; m.ni]];
    for q in &m.faces { if let Side::Body | Side::Shell = q.side { s[(q.side == Side::Shell) as usize][q.l as usize / m.nj] = true } }
    s
}
