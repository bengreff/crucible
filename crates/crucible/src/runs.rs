//! The list of runs: what to solve, under which assumptions, how hard and where, and everything found so far.
//!
//! Each run is one JSON file. It is divided into steps that do not depend on each other, and every finished step is written at once,
//! so a run cut off at any moment goes on from its last finished step and ends with the same numbers.
use crate::{assess::*, assume::Assumptions, away, compare::{compare, Comparison}, contour::Nozzle, design::rao_bell, plan::{pilot, plan, Budget, Plan}, spec::*};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, fs, io, path::{Path, PathBuf}, sync::{atomic::{AtomicBool, Ordering}, Arc, Mutex}, time::{Instant, SystemTime, UNIX_EPOCH}};

/// An input of an engine that a run can vary. `get` gives None where the engine has no such thing.
pub struct Input { pub key: &'static str, pub name: &'static str, pub unit: &'static str, get: fn(&Spec) -> Option<f64>, set: fn(&mut Spec, f64), pub limits: (f64, f64) }
impl Input {
    pub fn get(&self, s: &Spec) -> Option<f64> { (self.get)(s) }
    pub fn set(&self, s: &mut Spec, v: f64) { (self.set)(s, v) }
    pub fn find(key: &str) -> Option<&'static Input> { INPUTS.iter().find(|i| i.key == key) }
    pub fn label(&self) -> String { if self.unit.is_empty() { self.name.into() } else { format!("{} ({})", self.name, self.unit) } }
    /// A range worth looking at around the engine's own value.
    pub fn range(&self, s: &Spec) -> Option<(f64, f64)> {
        let v = self.get(s)?;
        let (a, b) = match self.key { "mixture_ratio" => (0.7, 1.4), "nozzle_length" | "nozzle_half_angle" => (0.75, 1.25), "wall_k" => (0.5, 1.5), "temperature_k" => (0.8, 1.2), _ => (0.5, 2.) };
        let tidy = |x: f64| { let d = 10f64.powf(x.abs().max(1e-9).log10().floor() - 1.); (x / d).round() * d };
        Some((tidy((v * a).clamp(self.limits.0, self.limits.1)), tidy((v * b).clamp(self.limits.0, self.limits.1))))
    }
}
/// A nozzle's length as a share of the 15 degree cone's. The chart of best bells knows only three lengths, so a charted bell keeps its angles.
fn length(s: &mut Spec, v: f64) {
    let eps = s.shape.expansion;
    match &mut s.shape.nozzle {
        NozzleSpec::Bell { length, .. } | NozzleSpec::Drawn { length, .. } => *length = v,
        n @ NozzleSpec::RaoBell { .. } => {
            let NozzleSpec::RaoBell { length } = *n else { unreachable!() };
            if let Nozzle::Bell { start_deg, end_deg, .. } = rao_bell(eps, length) { *n = NozzleSpec::Bell { start_deg, end_deg, length: v }; }
        }
        _ => {}
    }
}
/// A new exit area. A drawn wall is stretched so that its dots keep their place between throat and exit.
fn expansion(s: &mut Spec, v: f64) {
    if let NozzleSpec::Drawn { radii, .. } = &mut s.shape.nozzle { for q in radii { *q = 1. + (*q - 1.) * (v.sqrt() - 1.) / (s.shape.expansion.sqrt() - 1.); } }
    s.shape.expansion = v;
}
pub const INPUTS: &[Input] = &[
    Input { key: "mixture_ratio", name: "Mixture ratio", unit: "", limits: (0.05, 100.), get: |s| match s.feed { Feed::Burned { mixture_ratio, .. } => Some(mixture_ratio), _ => None }, set: |s, v| if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = v } },
    Input { key: "temperature_k", name: "Gas temperature", unit: "K", limits: (500., 3500.), get: |s| match s.feed { Feed::Heated { temperature_k, .. } => Some(temperature_k), _ => None }, set: |s, v| if let Feed::Heated { temperature_k, .. } = &mut s.feed { *temperature_k = v } },
    Input { key: "pressure_mpa", name: "Chamber pressure", unit: "MPa", limits: (0.05, 30.), get: |s| Some(s.pressure_mpa), set: |s, v| s.pressure_mpa = v },
    Input { key: "expansion", name: "Expansion ratio", unit: "", limits: (2., 1000.), get: |s| Some(s.shape.expansion), set: expansion },
    Input { key: "nozzle_length", name: "Nozzle length", unit: "share of a 15 degree cone", limits: (0.4, 1.5), get: |s| match s.shape.nozzle { NozzleSpec::RaoBell { length } | NozzleSpec::Bell { length, .. } | NozzleSpec::Drawn { length, .. } => Some(length), _ => None }, set: length },
    Input { key: "nozzle_half_angle", name: "Cone half angle", unit: "degrees", limits: (4., 35.), get: |s| match s.shape.nozzle { NozzleSpec::Cone { half_deg } => Some(half_deg), _ => None }, set: |s, v| if let NozzleSpec::Cone { half_deg } = &mut s.shape.nozzle { *half_deg = v } },
    Input { key: "spike_length", name: "Spike length kept", unit: "share of the full spike", limits: (0.05, 1.), get: |s| match s.shape.nozzle { NozzleSpec::Spike { length, .. } => Some(length), _ => None }, set: |s, v| if let NozzleSpec::Spike { length, .. } = &mut s.shape.nozzle { *length = v } },
    Input { key: "spike_tilt", name: "Tilt of the throat", unit: "degrees", limits: (0., 90.), get: |s| match s.shape.nozzle { NozzleSpec::Spike { tilt_deg, .. } => tilt_deg, _ => None }, set: |s, v| if let NozzleSpec::Spike { tilt_deg, .. } = &mut s.shape.nozzle { *tilt_deg = Some(v) } },
    Input { key: "throat_radius_mm", name: "Throat radius", unit: "mm", limits: (1., 1000.), get: |s| Some(s.shape.throat_radius_mm), set: |s, v| s.shape.throat_radius_mm = v },
    Input { key: "contraction", name: "Contraction ratio", unit: "", limits: (1.5, 15.), get: |s| Some(s.shape.contraction), set: |s, v| s.shape.contraction = v },
    Input { key: "chamber_length", name: "Straight chamber length", unit: "throat radii", limits: (0.2, 30.), get: |s| Some(s.shape.cylinder), set: |s, v| s.shape.cylinder = v },
    Input { key: "wall_k", name: "Wall temperature", unit: "K", limits: (250., 3000.), get: |s| s.wall.cooling.is_none().then_some(s.wall.temperature_k), set: |s, v| s.wall.temperature_k = v },
    Input { key: "elements", name: "Injector elements", unit: "", limits: (1., 5000.), get: |s| s.injector.as_ref()?.elements.map(|n| n as f64), set: |s, v| if let Some(i) = &mut s.injector { i.elements = Some(v.round().max(1.) as usize) } },
    Input { key: "drop_oxidizer", name: "Injector drop, oxidizer", unit: "share of pressure", limits: (0.02, 1.), get: |s| Some(s.injector.as_ref()?.drop_oxidizer), set: |s, v| if let Some(i) = &mut s.injector { i.drop_oxidizer = v } },
    Input { key: "drop_fuel", name: "Injector drop, fuel", unit: "share of pressure", limits: (0.02, 1.), get: |s| Some(s.injector.as_ref()?.drop_fuel), set: |s, v| if let Some(i) = &mut s.injector { i.drop_fuel = v } },
];

/// A number with as many digits as its size deserves, and no trailing zeros.
pub fn plain(v: f64) -> String {
    let d = (3 - v.abs().max(1e-12).log10().floor() as i32).clamp(0, 6) as usize;
    let t = format!("{v:.d$}");
    if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').into() } else { t }
}
/// The name of a cause of uncertainty as a person would say it: inputs by their own names.
pub fn cause(name: &str) -> String { INPUTS.iter().find(|i| i.key == name.replace(' ', "_")).map_or(name.into(), |i| i.name.to_lowercase()) }

/// One input taken through evenly spaced values.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Vary { pub input: String, pub from: f64, pub to: f64, pub points: usize }
impl Vary {
    pub fn new(input: &'static Input, s: &Spec, points: usize) -> Option<Self> { input.range(s).map(|(from, to)| Self { input: input.key.into(), from, to, points }) }
    pub fn value(&self, k: usize) -> f64 { if self.points < 2 { self.from } else { self.from + (self.to - self.from) * k as f64 / (self.points - 1) as f64 } }
    fn check(&self, s: &Spec) -> Result<&'static Input, String> {
        let i = Input::find(&self.input).ok_or_else(|| format!("no input called {}; there are {}", self.input, INPUTS.iter().map(|i| i.key).collect::<Vec<_>>().join(", ")))?;
        if i.get(s).is_none() { return Err(format!("{} has no {} to vary", s.name, i.name.to_lowercase())) }
        if !(self.from.is_finite() && self.to.is_finite() && self.from.min(self.to) >= i.limits.0 && self.from.max(self.to) <= i.limits.1) { return Err(format!("{} can go from {} to {}", i.name, i.limits.0, i.limits.1)) }
        if self.points == 0 || self.points > 500 { return Err("between 1 and 500 points, please".into()) }
        Ok(i)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Kind {
    /// One engine, with or without its error band.
    Engine { band: bool },
    Sweep { vary: Vary, band: bool },
    Map { x: Vary, y: Vary },
    /// What each assumption changes in the specific impulse: put back one by one from the textbook case, and swapped one at a time.
    Audit,
    /// This engine against another, with a band on the difference. `one_injector`: see `compare`.
    Compare { with: Box<Spec>, #[serde(default)] with_assume: Assumptions, #[serde(default, skip_serializing_if = "Option::is_none")] one_injector: Option<bool> },
}
impl Kind {
    pub fn name(&self) -> &'static str { match self { Kind::Engine { .. } => "one engine", Kind::Sweep { .. } => "sweep", Kind::Map { .. } => "map", Kind::Audit => "assumption audit", Kind::Compare { .. } => "comparison" } }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Effort {
    /// 16 cells across, error runs on 12.
    Quick,
    /// 48 cells across, error runs on 24.
    #[default]
    Standard,
    /// The finest grids that fit this many seconds for the whole run.
    Time { seconds: f64 },
    ByHand { nr: usize, band_nr: usize },
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Machine { #[default] ThisMac, Backhouse }
impl Machine {
    pub const ALL: [Machine; 2] = [Machine::ThisMac, Machine::Backhouse];
    pub fn name(self) -> &'static str { match self { Machine::ThisMac => "this Mac", Machine::Backhouse => "backhouse" } }
    /// Cores used when the run does not say.
    pub fn cores(self) -> usize { match self { Machine::ThisMac => std::thread::available_parallelism().map_or(4, |n| n.get()).saturating_sub(2).max(1), Machine::Backhouse => 16 } }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Run {
    pub name: String,
    pub engine: Spec,
    #[serde(default, skip_serializing_if = "Assumptions::is_best")]
    pub assume: Assumptions,
    pub kind: Kind,
    #[serde(default)]
    pub effort: Effort,
    #[serde(default)]
    pub machine: Machine,
    /// Processor cores; 0 leaves the choice to the program.
    #[serde(default)]
    pub cores: usize,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum State { #[default] Waiting, Running, Paused, Stopped, Done }

/// What one step found.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Part {
    /// Central value, low and high end of its band, for `QUANTITIES` and for "peak_heat_flux" (which has no band).
    pub values: BTreeMap<String, [f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trouble: Option<String>,
    /// The whole answer, for runs of one or two engines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub full: Option<Box<Assessment>>,
}
impl Part {
    pub fn central(&self, q: &str) -> Option<f64> { self.values.get(q).map(|v| v[0]) }
}

/// A run with its state and everything found so far: one file.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Record {
    pub id: String,
    /// Where it stands in the list.
    pub place: f64,
    pub run: Run,
    #[serde(default)]
    pub state: State,
    /// Fixed when the run first starts, so that going on later uses the same grids.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plan: Option<Plan>,
    #[serde(default)]
    pub parts: BTreeMap<String, Part>,
    /// Time spent so far [s], over all sittings.
    #[serde(default)]
    pub seconds: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trouble: Option<String>,
    /// The window's own settings for this engine, so that it can be put back on the controls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window: Option<serde_json::Value>,
}

/// One piece of a run that stands on its own.
#[derive(Clone, Debug)]
pub struct Step { pub key: String, pub label: String, pub at: Vec<f64>, pub engine: Spec, pub assume: Assumptions, band: bool, whole: bool }

impl Run {
    pub fn check(&self) -> Result<(), String> {
        match &self.kind {
            Kind::Sweep { vary, .. } => { vary.check(&self.engine)?; }
            Kind::Map { x, y } => {
                x.check(&self.engine)?; y.check(&self.engine)?;
                if x.input == y.input { return Err("a map needs two different inputs".into()) }
                if x.points * y.points > 2500 { return Err("a map can have up to 2,500 points".into()) }
            }
            _ => {}
        }
        match self.effort {
            Effort::Time { seconds } if !(seconds > 0. && seconds <= 7. * 86400.) => Err("the time must be between nothing and a week".into()),
            Effort::ByHand { nr, band_nr } if nr < 8 || nr > 256 || band_nr > nr || (band_nr > 0 && band_nr < 8) => Err("a grid has 8 to 256 cells across, and error runs need 8 or more, but no more than the main grid".into()),
            _ => Ok(()),
        }
    }
    pub fn cores(&self) -> usize { if self.cores == 0 { self.machine.cores() } else { self.cores } }
    /// Whether its engines come with error bands.
    pub fn band(&self) -> bool { matches!(self.kind, Kind::Engine { band: true } | Kind::Sweep { band: true, .. } | Kind::Compare { .. }) }
    /// The steps, in the order they are shown.
    pub fn steps(&self) -> Vec<Step> {
        let one = |key: String, label: String, at: Vec<f64>, engine: Spec, assume: Assumptions| Step { key, label, at, engine, assume, band: self.band(), whole: matches!(self.kind, Kind::Engine { .. } | Kind::Compare { .. }) };
        match &self.kind {
            Kind::Engine { .. } => vec![one("engine".into(), self.engine.name.clone(), vec![], self.engine.clone(), self.assume)],
            Kind::Compare { with, with_assume, .. } => vec![one("a".into(), self.engine.name.clone(), vec![], self.engine.clone(), self.assume), one("b".into(), with.name.clone(), vec![], (**with).clone(), *with_assume)],
            Kind::Sweep { vary, .. } => (0..vary.points).filter_map(|k| {
                let (i, v) = (Input::find(&vary.input)?, vary.value(k));
                let mut s = self.engine.clone();
                i.set(&mut s, v);
                Some(one(format!("{}={v:.9}", i.key), format!("{} {}", i.name, plain(v)), vec![v], s, self.assume))
            }).collect(),
            Kind::Map { x, y } => (0..y.points).flat_map(|b| (0..x.points).map(move |a| (a, b))).filter_map(|(a, b)| {
                let (i, j, u, v) = (Input::find(&x.input)?, Input::find(&y.input)?, x.value(a), y.value(b));
                let mut s = self.engine.clone();
                i.set(&mut s, u);
                j.set(&mut s, v);
                Some(one(format!("{}={u:.9} {}={v:.9}", i.key, j.key), format!("{} {}, {} {}", i.name, plain(u), j.name.to_lowercase(), plain(v)), vec![u, v], s, self.assume))
            }).collect(),
            Kind::Audit => {
                let up = self.assume.ladder(&self.engine).into_iter().map(|(l, a)| ("up", l, a));
                let swap = self.assume.swapped(&self.engine).into_iter().map(|(l, a)| ("swap", l, a));
                up.chain(swap).map(|(g, l, a)| one(format!("{g} {l}"), l, vec![], self.engine.clone(), a)).collect()
            }
        }
    }
    /// Two runs whose finished steps are interchangeable: the same but for what is varied, and housekeeping.
    fn same_solves(&self, o: &Run) -> bool {
        let family = |k: &Kind| match k { Kind::Engine { band } => (0, *band), Kind::Sweep { band, .. } => (1, *band), Kind::Map { .. } => (2, false), Kind::Audit => (3, false), Kind::Compare { .. } => (4, true) };
        let with = |k: &Kind| match k { Kind::Compare { with, with_assume, .. } => Some((with.clone(), *with_assume)), _ => None };
        self.engine == o.engine && self.assume == o.assume && self.effort == o.effort && family(&self.kind) == family(&o.kind) && with(&self.kind) == with(&o.kind)
    }
    fn plan(&self, steps: usize) -> Plan {
        let cores = self.cores();
        let mut p = match self.effort {
            Effort::Quick => Plan { nr: 16, band_nr: 12, cores, seconds: 0. },
            Effort::Standard => Plan { nr: 48, band_nr: 24, cores, seconds: 0. },
            Effort::ByHand { nr, band_nr } => Plan { nr, band_nr, cores, seconds: 0. },
            Effort::Time { seconds } => {
                let pairs = if self.band() { 3 + self.engine.uncertain.len() } else { 0 };
                // Many steps run side by side, each on one core; one or two steps spread their own solves over all of them.
                let b = if steps >= cores { Budget { seconds: seconds * cores as f64 / steps as f64, cores: 1 } } else { Budget { seconds: seconds / steps.max(1) as f64, cores } };
                Plan { cores, seconds, ..plan(&b, pilot(&self.engine), pairs) }
            }
        };
        if !self.band() { p.band_nr = 0; }
        p
    }
}
impl Record {
    pub fn new(run: Run) -> Self {
        static COUNT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let t = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_micros() as u64);
        let id = format!("{t:x}-{:x}{:x}", std::process::id(), COUNT.fetch_add(1, Ordering::Relaxed));
        Self { id, place: t as f64 * 1e-6, run, state: State::Waiting, plan: None, parts: BTreeMap::new(), seconds: 0., trouble: None, window: None }
    }
    /// Take on an edited run, keeping the finished steps that are still true.
    pub fn edit(&mut self, run: Run) {
        if !self.run.same_solves(&run) || (matches!(run.effort, Effort::Time { .. }) && self.run.steps().len() != run.steps().len()) { self.parts.clear(); self.plan = None; self.seconds = 0.; }
        self.run = run;
        if self.state == State::Done && !self.finished() { self.state = State::Paused; }
    }
    pub fn finished(&self) -> bool { self.run.steps().iter().all(|s| self.parts.contains_key(&s.key)) }
    /// Steps with an answer or a reason why there is none, and all steps.
    pub fn count(&self) -> (usize, usize) { let s = self.run.steps(); (s.iter().filter(|s| self.parts.contains_key(&s.key)).count(), s.len()) }
    /// The finished steps in order.
    pub fn found(&self) -> Vec<(Step, &Part)> { self.run.steps().into_iter().filter_map(|s| { let p = self.parts.get(&s.key)?; Some((s, p)) }).collect() }
    pub fn assessment(&self) -> Option<&Assessment> { ["engine", "a"].iter().find_map(|k| self.parts.get(*k)?.full.as_deref()) }
    /// The comparison this run asked for, once both engines are solved.
    pub fn comparison(&self) -> Option<Result<Comparison, String>> {
        let Kind::Compare { one_injector, .. } = &self.run.kind else { return None };
        let of = |k: &str| self.parts.get(k)?.full.as_deref();
        Some(compare(of("a")?, of("b")?, *one_injector))
    }
    /// The audit: the textbook case and what each step up adds to the specific impulse [s]; then what each single swap does to the full model.
    #[allow(clippy::type_complexity)]
    pub fn audit(&self) -> (Vec<(String, f64, f64)>, Vec<(String, f64)>) {
        let isp = |s: &Step, p: &Part| p.central("isp_vac").map(|v| (s.label.clone(), v));
        let of = |g: &str| self.found().iter().filter(|(s, _)| s.key.starts_with(g)).filter_map(|(s, p)| isp(s, p)).collect::<Vec<_>>();
        let up = of("up ");
        let top = up.last().map(|u| u.1);
        let whole = self.run.steps().iter().filter(|s| s.key.starts_with("up ")).all(|s| self.parts.get(&s.key).is_some_and(|p| p.trouble.is_none()));
        let ladder = up.iter().enumerate().map(|(k, (l, v))| (l.clone(), *v, if k == 0 { 0. } else { v - up[k - 1].1 })).collect();
        (ladder, if let (Some(t), true) = (top, whole) { of("swap ").into_iter().map(|(l, v)| (l, v - t)).collect() } else { vec![] })
    }
    /// Everything found, as a table for a spreadsheet.
    pub fn csv(&self) -> String {
        let q: Vec<(&str, &str)> = QUANTITIES.iter().copied().chain([("peak_heat_flux", "W/m2")]).collect();
        let quote = |s: &str| format!("\"{}\"", s.replace('"', "'"));
        let mut head = vec!["step".to_string()];
        match &self.run.kind { Kind::Sweep { vary, .. } => head.push(vary.input.clone()), Kind::Map { x, y } => head.extend([x.input.clone(), y.input.clone()]), _ => {} }
        let wide = self.run.band();
        for (n, u) in &q { let n = if u.is_empty() { n.to_string() } else { format!("{n} [{u}]") }; if wide { head.extend([n.clone(), format!("{n} low"), format!("{n} high")]) } else { head.push(n) } }
        head.push("problem".into());
        let mut out = head.join(",") + "\n";
        for (s, p) in self.found() {
            let mut row = vec![quote(&s.label)];
            row.extend(s.at.iter().map(|v| v.to_string()));
            for (n, _) in &q { let v = p.values.get(*n); for k in 0..if wide { 3 } else { 1 } { row.push(v.map_or(String::new(), |v| v[k].to_string())); } }
            row.push(p.trouble.as_deref().map_or(String::new(), quote));
            out += &(row.join(",") + "\n");
        }
        if let Some(Ok(c)) = self.comparison() {
            out += "\nA minus B,difference,low,high\n";
            for (n, b) in &c.difference { out += &format!("{n},{},{},{}\n", b.central, b.lo(), b.hi()); }
        }
        out
    }
}

/// Solve one step on the cores the caller runs on. None if it was stopped.
fn solve(s: &Step, p: &Plan, watch: Watch) -> Option<Part> {
    let p = Plan { band_nr: if s.band { p.band_nr } else { 0 }, ..*p };
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| assess_here(&s.engine, &s.assume, &p, watch))).unwrap_or_else(|_| Err("outside what the gas model covers".into()));
    match r {
        Err(e) if e == "stopped" => None,
        Err(e) => Some(Part { values: BTreeMap::new(), trouble: Some(e), full: None }),
        Ok((a, _)) => {
            let mut values: BTreeMap<String, [f64; 3]> = a.bands.iter().map(|(k, b)| (k.clone(), if s.band { [b.central, b.lo(), b.hi()] } else { [b.central; 3] })).collect();
            values.insert("peak_heat_flux".into(), [a.peak_heat_flux; 3]);
            Some(Part { values, trouble: None, full: s.whole.then(|| Box::new(a)) })
        }
    }
}

/// How a run under way is doing.
#[derive(Clone, Copy, Debug, Default)]
pub struct Progress { pub share: f64, /// Seconds left, once there is something to judge by.
    pub left: Option<f64> }
struct Live { stop: &'static AtomicBool, progress: Progress, seen: Instant }

/// Work through a record's missing steps. `change` gets hold of the record to read or alter it, and is expected to keep it safe.
fn work(change: &(dyn Fn(&mut dyn FnMut(&mut Record)) + Sync), stop: &'static AtomicBool, tell: &(dyn Fn(Progress) + Sync)) {
    let clock = Instant::now();
    let (mut run, mut fixed, mut had, mut before) = (None, None, vec![], 0.);
    change(&mut |r| { (run, fixed, had, before) = (Some(r.run.clone()), r.plan, r.parts.keys().cloned().collect(), r.seconds); });
    let run = run.unwrap();
    let steps = run.steps();
    let p = fixed.unwrap_or_else(|| { let p = run.plan(steps.len()); change(&mut |r| r.plan = Some(p)); p });
    let todo: Vec<&Step> = steps.iter().filter(|s| !had.contains(&s.key)).collect();
    let done = Mutex::new((steps.len() - todo.len()) as f64);
    let hear = |share: f64| {
        let mut d = done.lock().unwrap();
        *d += share;
        let f = (*d / steps.len() as f64).min(1.);
        let spent = before + clock.elapsed().as_secs_f64();
        tell(Progress { share: f, left: (f > 0.02 && spent > 1.).then(|| spent * (1. - f) / f) });
    };
    hear(0.);
    let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(p.cores.max(1)).build() else { return };
    let last = Mutex::new(0.);
    pool.install(|| todo.par_iter().with_max_len(1).for_each(|s| {
        if stop.load(Ordering::Relaxed) { return }
        let told = Mutex::new(0.);
        let Some(part) = solve(s, &p, Watch { stop: Some(stop), tell: Some(&|share| { *told.lock().unwrap() += share; hear(share); }) }) else { return };
        // A step that failed halfway is still finished.
        hear(1. - told.into_inner().unwrap());
        let now = clock.elapsed().as_secs_f64();
        let more = { let mut l = last.lock().unwrap(); std::mem::replace(&mut *l, now) };
        change(&mut |r| { r.parts.insert(s.key.clone(), part.clone()); r.seconds += (now - more).max(0.); });
    }));
}

/// Do a whole record's work in this thread, writing it to `file` after every step: the other computer's side of `Machine::Backhouse`.
pub fn work_file(file: &Path) -> Result<(), String> {
    let r: Record = serde_json::from_str(&fs::read_to_string(file).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let r = Mutex::new(r);
    static NEVER: AtomicBool = AtomicBool::new(false);
    work(&|f| { let mut r = r.lock().unwrap(); f(&mut r); let _ = write(file, &r); }, &NEVER, &|_| {});
    let mut r = r.into_inner().unwrap();
    r.state = State::Done;
    write(file, &r).map_err(|e| e.to_string())
}
/// A file appears whole or not at all.
fn write(file: &Path, r: &Record) -> io::Result<()> {
    let part = file.with_extension("part");
    fs::write(&part, serde_json::to_string_pretty(r)? + "\n")?;
    fs::rename(part, file)
}

struct Inner { records: Vec<Record>, live: BTreeMap<String, Live>, read: BTreeMap<String, SystemTime>, problems: Vec<String>, turn: u64, /// Runs someone asked for by name: they start even while the list is held.
    wanted: Vec<String> }
/// The list of runs in one folder, shared between the window or command line and the threads that do the work.
#[derive(Clone)]
pub struct Shelf { folder: PathBuf, inner: Arc<Mutex<Inner>>, pub held: Arc<AtomicBool> }

/// Another program may be busy with a run: its process number is in the claim.
fn claimed(folder: &Path, id: &str) -> bool {
    let Ok(t) = fs::read_to_string(folder.join(format!("{id}.busy"))) else { return false };
    t.trim() != std::process::id().to_string() && std::process::Command::new("kill").args(["-0", t.trim()]).stderr(std::process::Stdio::null()).status().is_ok_and(|s| s.success())
}

impl Shelf {
    /// Open the list. Runs cut off when the program last closed wait again, and if there are any, or any were still waiting, the list
    /// starts out held, so that opening the window never sets the machine to work by itself.
    pub fn open(folder: &Path) -> io::Result<Self> {
        fs::create_dir_all(folder)?;
        let s = Self { folder: folder.into(), inner: Arc::new(Mutex::new(Inner { records: vec![], live: BTreeMap::new(), read: BTreeMap::new(), problems: vec![], turn: 0, wanted: vec![] })), held: Arc::new(AtomicBool::new(false)) };
        s.take_in();
        let mut left = false;
        let mut i = s.inner.lock().unwrap();
        for r in i.records.iter_mut().filter(|r| !claimed(folder, &r.id)) {
            if r.state == State::Running { r.state = State::Waiting; }
            left |= r.state == State::Waiting && r.run.machine == Machine::ThisMac;
        }
        drop(i);
        s.held.store(left, Ordering::Relaxed);
        Ok(s)
    }
    pub fn folder(&self) -> &Path { &self.folder }
    fn file(&self, id: &str) -> PathBuf { self.folder.join(format!("{id}.json")) }
    fn save(&self, i: &mut Inner, id: &str) {
        i.turn += 1;
        let Some(r) = i.records.iter().find(|r| r.id == id) else { return };
        let f = self.file(id);
        match write(&f, r) {
            Ok(()) => { if let Ok(t) = fs::metadata(&f).and_then(|m| m.modified()) { i.read.insert(id.into(), t); } }
            Err(e) => i.problems.push(format!("could not save {}: {e}", r.run.name)),
        }
    }
    /// Take in what other programs have added, changed or deleted, and set aside the runs of those that are gone.
    pub fn refresh(&self) {
        self.take_in();
        let mut i = self.inner.lock().unwrap();
        let lost: Vec<String> = i.records.iter().filter(|r| r.state == State::Running && !i.live.contains_key(&r.id) && !claimed(&self.folder, &r.id)).map(|r| r.id.clone()).collect();
        for id in lost {
            if let Some(r) = i.records.iter_mut().find(|r| r.id == id) { r.state = State::Paused; }
            self.save(&mut i, &id);
        }
    }
    fn take_in(&self) {
        let mut i = self.inner.lock().unwrap();
        let mut here = vec![];
        for f in fs::read_dir(&self.folder).into_iter().flatten().flatten().map(|f| f.path()).filter(|f| f.extension().is_some_and(|e| e == "json")) {
            let Some(id) = f.file_stem().map(|s| s.to_string_lossy().to_string()) else { continue };
            here.push(id.clone());
            let Ok(t) = fs::metadata(&f).and_then(|m| m.modified()) else { continue };
            if i.live.contains_key(&id) || i.read.get(&id) == Some(&t) { continue }
            i.read.insert(id.clone(), t);
            match fs::read_to_string(&f).map_err(|e| e.to_string()).and_then(|x| serde_json::from_str::<Record>(&x).map_err(|e| e.to_string())) {
                Ok(r) if r.id == id => { i.turn += 1; i.records.retain(|o| o.id != id); i.records.push(r); }
                Ok(_) => i.problems.push(format!("{} does not carry its own name and was left out", f.display())),
                Err(e) => i.problems.push(format!("{} could not be read: {e}", f.display())),
            }
        }
        let Inner { records, live, read, .. } = &mut *i;
        records.retain(|r| here.contains(&r.id) || live.contains_key(&r.id));
        read.retain(|id, _| here.contains(id));
        records.sort_by(|a, b| a.place.total_cmp(&b.place));
    }
    /// Look at the records, in order.
    pub fn read<T>(&self, f: impl FnOnce(&[Record]) -> T) -> T { f(&self.inner.lock().unwrap().records) }
    /// Goes up whenever any record changes, so that a copy need only be made then.
    pub fn turn(&self) -> u64 { self.inner.lock().unwrap().turn }
    pub fn take_problems(&self) -> Vec<String> { std::mem::take(&mut self.inner.lock().unwrap().problems) }
    pub fn progress(&self, id: &str) -> Option<Progress> {
        self.inner.lock().unwrap().live.get(id).map(|l| Progress { left: l.progress.left.map(|x| (x - l.seen.elapsed().as_secs_f64()).max(1.)), ..l.progress })
    }
    pub fn add(&self, r: Record) {
        let id = r.id.clone();
        let mut i = self.inner.lock().unwrap();
        i.records.retain(|o| o.id != id);
        i.records.push(r);
        i.records.sort_by(|a, b| a.place.total_cmp(&b.place));
        self.save(&mut i, &id);
    }
    /// Change a record that is not being worked on, or rename or move one that is.
    pub fn change(&self, id: &str, f: impl FnOnce(&mut Record)) {
        let mut i = self.inner.lock().unwrap();
        if let Some(r) = i.records.iter_mut().find(|r| r.id == id) { f(r); }
        i.records.sort_by(|a, b| a.place.total_cmp(&b.place));
        self.save(&mut i, id);
    }
    /// Swap a run with its neighbor above or below.
    pub fn shift(&self, id: &str, down: bool) {
        let mut i = self.inner.lock().unwrap();
        let Some(k) = i.records.iter().position(|r| r.id == id) else { return };
        let n = if down { k + 1 } else { k.wrapping_sub(1) };
        if n >= i.records.len() { return }
        let (a, b) = (i.records[k].place, i.records[n].place);
        (i.records[k].place, i.records[n].place) = (b, a);
        i.records.swap(k, n);
        for m in [k, n] { let id = i.records[m].id.clone(); self.save(&mut i, &id); }
    }
    pub fn duplicate(&self, id: &str) -> Option<String> {
        let (mut r, next) = self.read(|v| { let k = v.iter().position(|r| r.id == id)?; Some((v[k].clone(), v.get(k + 1).map(|n| n.place))) })?;
        let place = next.map_or(r.place + 1., |n| 0.5 * (r.place + n));
        r = Record { place, window: r.window.clone(), state: State::Paused, ..Record::new(Run { name: format!("{} (copy)", r.run.name), ..r.run }) };
        let id = r.id.clone();
        self.add(r);
        Some(id)
    }
    fn halt(&self, id: &str, to: State) {
        let mut i = self.inner.lock().unwrap();
        if let Some(l) = i.live.get(id) { l.stop.store(true, Ordering::Relaxed); } else if claimed(&self.folder, id) { i.problems.push("Another program, perhaps the command line, is working on this run; stop it there.".into()); return }
        if let Some(r) = i.records.iter_mut().find(|r| r.id == id && r.state != State::Done) { r.state = to; }
        self.save(&mut i, id);
    }
    /// Set a run aside. What is finished is kept, and `proceed` goes on from there.
    pub fn pause(&self, id: &str) { self.halt(id, State::Paused) }
    /// End a run. What is finished can still be looked at; `proceed` starts it over.
    pub fn stop(&self, id: &str) { self.halt(id, State::Stopped) }
    /// Start a run, or go on with it: also when the list is held, since it was asked for by name.
    pub fn proceed(&self, id: &str) {
        self.inner.lock().unwrap().wanted.push(id.into());
        self.change(id, |r| {
            if matches!(r.state, State::Stopped | State::Done) { r.parts.clear(); (r.plan, r.seconds) = (None, 0.); }
            (r.state, r.trouble) = (State::Waiting, None);
        });
    }
    pub fn delete(&self, id: &str) -> io::Result<()> {
        if claimed(&self.folder, id) { return Err(io::Error::other("another program is working on this run; stop it there first")) }
        self.halt(id, State::Stopped);
        let mut i = self.inner.lock().unwrap();
        i.records.retain(|r| r.id != id);
        i.read.remove(id);
        fs::remove_file(self.file(id))
    }
    pub fn busy(&self) -> bool { !self.inner.lock().unwrap().live.is_empty() }
    /// Start the next waiting run on each machine that has nothing to do. Call it now and then.
    pub fn tick(&self) {
        for m in Machine::ALL {
            let held = m == Machine::ThisMac && self.held.load(Ordering::Relaxed);
            let mut i = self.inner.lock().unwrap();
            let wanted = if held { i.wanted.clone() } else { vec![] };
            if i.records.iter().any(|r| r.run.machine == m && i.live.contains_key(&r.id)) { continue }
            let Some(r) = i.records.iter_mut().find(|r| r.state == State::Waiting && r.run.machine == m && (!held || wanted.contains(&r.id)) && !claimed(&self.folder, &r.id)) else { continue };
            if let Err(e) = r.run.check() { (r.state, r.trouble) = (State::Paused, Some(e)); let id = r.id.clone(); self.save(&mut i, &id); continue }
            r.state = State::Running;
            r.trouble = None;
            let id = r.id.clone();
            let stop: &'static AtomicBool = Box::leak(Box::new(AtomicBool::new(false)));
            i.wanted.retain(|w| *w != id);
            i.live.insert(id.clone(), Live { stop, progress: Progress::default(), seen: Instant::now() });
            let _ = fs::write(self.folder.join(format!("{id}.busy")), std::process::id().to_string());
            self.save(&mut i, &id);
            drop(i);
            let me = self.clone();
            std::thread::spawn(move || {
                let trouble = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| me.carry_out(&id, m, stop))).unwrap_or_else(|_| Err("the run broke off unexpectedly".into()));
                let mut i = me.inner.lock().unwrap();
                i.live.remove(&id);
                let _ = fs::remove_file(me.folder.join(format!("{id}.busy")));
                if let Some(r) = i.records.iter_mut().find(|r| r.id == id) {
                    if r.finished() { r.state = State::Done; } else if r.state == State::Running { r.state = State::Paused; }
                    if let Err(e) = trouble { r.trouble = Some(e); }
                    me.save(&mut i, &id);
                }
            });
        }
    }
    fn carry_out(&self, id: &str, m: Machine, stop: &'static AtomicBool) -> Result<(), String> {
        let change = |f: &mut dyn FnMut(&mut Record)| {
            let mut i = self.inner.lock().unwrap();
            if let Some(r) = i.records.iter_mut().find(|r| r.id == id) { f(r); self.save(&mut i, id); }
        };
        let tell = |p: Progress| if let Some(l) = self.inner.lock().unwrap().live.get_mut(id) { (l.progress, l.seen) = (p, Instant::now()); };
        match m {
            Machine::ThisMac => { work(&change, stop, &tell); Ok(()) }
            Machine::Backhouse => {
                let mut r = None;
                change(&mut |x| r = Some(x.clone()));
                let Some(r) = r else { return Ok(()) };
                let total = r.run.steps().len();
                away::run(&r, stop, &mut |far| {
                    let share = far.parts.len() as f64 / total as f64;
                    change(&mut |x| { (x.parts, x.plan, x.seconds) = (far.parts.clone(), far.plan, far.seconds); });
                    tell(Progress { share, left: (share > 0.02 && share < 1.).then(|| far.seconds * (1. - share) / share) });
                })
            }
        }
    }
    /// Work through every waiting run and wait for the end; for the command line. `hear` is called a few times a second.
    pub fn finish(&self, hear: &mut dyn FnMut(&Self)) {
        self.held.store(false, Ordering::Relaxed);
        loop {
            self.tick();
            hear(self);
            if !self.busy() && !self.read(|v| v.iter().any(|r| r.state == State::Waiting && !claimed(&self.folder, &r.id))) { return }
            std::thread::sleep(std::time::Duration::from_millis(250));
        }
    }
    /// For the window: look without holding the list for long.
    pub fn one(&self, id: &str) -> Option<Record> { self.read(|v| v.iter().find(|r| r.id == id).cloned()) }
}
