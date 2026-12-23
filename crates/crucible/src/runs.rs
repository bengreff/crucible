//! The list of runs: what to solve, under which assumptions, how hard and where, and everything found so far.
//!
//! Each run is one JSON file. It is divided into steps that do not depend on each other, and every finished step is written at once,
//! so a run cut off at any moment goes on from its last finished step and ends with the same numbers.
use crate::{assess::*, away, case::*, compare::{compare, Comparison}, ledger::{Band, Source}, plan::{pairs, pilot, plan, Budget, Plan}, search};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, fs, io, path::{Path, PathBuf}, sync::{atomic::{AtomicBool, Ordering}, Arc, Mutex}, time::{Instant, SystemTime, UNIX_EPOCH}};

/// One input taken through evenly spaced values.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Vary { pub input: String, pub from: f64, pub to: f64, pub points: usize }
impl Vary {
    pub fn new(input: &'static Input, s: &Case, points: usize) -> Option<Self> { input.range(s).map(|(from, to)| Self { input: input.key.into(), from, to, points }) }
    pub fn value(&self, k: usize) -> f64 { if self.points < 2 { self.from } else { self.from + (self.to - self.from) * k as f64 / (self.points - 1) as f64 } }
    fn check(&self, s: &Case) -> Result<&'static Input, String> {
        let i = s.input(&self.input).ok_or_else(|| format!("{} has no {} to vary; it has {}", s.name(), self.input, s.inputs().map(|i| i.key).collect::<Vec<_>>().join(", ")))?;
        if !(self.from.is_finite() && self.to.is_finite() && self.from.min(self.to) >= i.limits.0 && self.from.max(self.to) <= i.limits.1) { return Err(format!("{} can go from {} to {}", i.name, i.limits.0, i.limits.1)) }
        if self.points == 0 || self.points > 500 { return Err("between 1 and 500 points, please".into()) }
        Ok(i)
    }
}

/// One input a search may change, and how far.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Span { pub input: String, pub from: f64, pub to: f64 }
/// What counts as better: more of a quantity, or less of it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Goal { pub quantity: String, #[serde(default, skip_serializing_if = "std::ops::Not::not")] pub least: bool }
impl Default for Goal { fn default() -> Self { Self { quantity: "isp_vac".into(), least: false } } }
impl Goal {
    fn score(&self, v: f64) -> f64 { if !v.is_finite() { f64::NEG_INFINITY } else if self.least { -v } else { v } }
    /// The score a number surely reaches, from its central value and its ends: the worse for every bit its grids disagree.
    fn surely(&self, v: &[f64; 3]) -> f64 { self.score(v[0]) - (v[2] - v[1]) }
    fn check(&self) -> Result<(), String> {
        match quantity(&self.quantity) { Some(q) if q.band => Ok(()), _ => Err(format!("engines can be ranked by {}, not by {}", QUANTITIES.iter().filter(|q| q.band).map(|q| q.key).collect::<Vec<_>>().join(", "), self.quantity)) }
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
    Compare { with: Box<Case>, #[serde(default)] with_assume: Assumptions, #[serde(default, skip_serializing_if = "Option::is_none")] one_injector: Option<bool> },
    /// This engine and others, best first, with those that cannot be told from the best marked.
    Rank { others: Vec<Case>, #[serde(default)] by: Goal },
    /// Look for the best values of several inputs at once; then the best found against this engine, as a comparison.
    /// `seeds` are sets of values, in the order of `over`, to try first: the climb begins from the best of them and the start.
    Search { over: Vec<Span>, #[serde(default)] by: Goal, tries: usize, #[serde(default, skip_serializing_if = "Vec::is_empty")] seeds: Vec<Vec<f64>> },
    /// The best any shape achieves: one input taken through its range, with a search of its own at every value. `tries` is for each value.
    Frontier { along: Vary, over: Vec<Span>, #[serde(default)] by: Goal, tries: usize, #[serde(default, skip_serializing_if = "Vec::is_empty")] seeds: Vec<Vec<f64>> },
}
impl Kind {
    pub fn name(&self) -> &'static str { match self { Kind::Engine { .. } => "one engine", Kind::Sweep { .. } => "sweep", Kind::Map { .. } => "map", Kind::Audit => "assumption audit", Kind::Compare { .. } => "comparison", Kind::Rank { .. } => "ranking", Kind::Search { .. } => "search", Kind::Frontier { .. } => "best shapes" } }
}
/// Everything a search for a better wall needs: the engine with its wall drawn by five numbers; how far each may go, from a little inside a
/// straight cone to far outside any known bell, at the engine's own length and exit area; and a dozen plain bells of very different angles to try
/// first. None for an engine without such a wall.
pub fn wall_search(c: &Case) -> Option<(Case, Vec<Span>, Vec<Vec<f64>>)> {
    use crate::{contour::Nozzle, spec::NozzleSpec};
    let mut c = c.clone();
    let s = c.gas_mut()?;
    if matches!(s.shape.nozzle, NozzleSpec::Spike { .. }) { return None }
    let Nozzle::Drawn { start_deg, length, radii } = s.chamber().drawn() else { return None };
    s.shape.nozzle = NozzleSpec::Drawn { start_deg, length, radii };
    let wide = s.shape.expansion.sqrt() - 1.;
    let mut v = vec![Span { input: "bell_start".into(), from: start_deg.min(8.), to: start_deg.max(50.) }];
    for (k, r) in radii.iter().enumerate() {
        let f = 0.2 * (k + 1) as f64;
        v.push(Span { input: format!("wall_{}", 20 * (k + 1)), from: r.min(1. + 0.9 * wide * f.powf(1.15)).max(0.97), to: r.max(1. + wide * f.powf(0.25)) });
    }
    let bells = [20., 27., 34., 41.].iter().flat_map(|a| [4., 8., 13.].map(|b| (*a, b))).filter_map(|(start_deg, end_deg)| {
        let mut s = c.gas()?.clone();
        s.shape.nozzle = NozzleSpec::Bell { start_deg, end_deg, length };
        let Nozzle::Drawn { start_deg, radii, .. } = s.chamber().drawn() else { return None };
        Some(std::iter::once(start_deg).chain(radii).collect::<Vec<f64>>()).filter(|v| v.iter().all(|x| x.is_finite()))
    }).collect();
    Some((c, v, bells))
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
    pub engine: Case,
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
    /// Central value, low and high end of its band, for every quantity by its key; one without a band has all three the same.
    pub values: BTreeMap<String, [f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trouble: Option<String>,
    /// What makes most of each band.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub widest: BTreeMap<String, Source>,
    /// A search's try: the inputs it was really solved with. A later version may search differently, and must not claim shapes nobody solved.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub at: Vec<f64>,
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
}

/// One piece of a run that stands on its own.
#[derive(Clone, Debug)]
pub struct Step { pub key: String, pub label: String, pub at: Vec<f64>, pub engine: Case, pub assume: Assumptions, band: bool, whole: bool, /** One of many tries, made on the grid of the error runs. */ rough: bool }
/// An engine's place in a ranking.
#[derive(Clone, Debug)]
pub struct Place {
    pub key: String,
    pub name: String,
    /// The number it is ranked by, with its band. None if it could not be solved; then `trouble` says why.
    pub value: Option<[f64; 3]>,
    /// The best engine's number less this one's, with the band on that difference.
    pub behind: Option<Band>,
    /// It may be as good as the best, or better: the band on the difference reaches zero.
    pub tie: bool,
    pub trouble: Option<String>,
}

impl Run {
    pub fn check(&self) -> Result<(), String> {
        self.engine.check()?;
        match &self.kind {
            Kind::Sweep { vary, .. } => { vary.check(&self.engine)?; }
            Kind::Compare { with, .. } => with.check().map_err(|e| format!("{}: {e}", with.name()))?,
            Kind::Map { x, y } => {
                x.check(&self.engine)?; y.check(&self.engine)?;
                if x.input == y.input { return Err("a map needs two different inputs".into()) }
                if x.points * y.points > 2500 { return Err("a map can have up to 2,500 points".into()) }
            }
            Kind::Rank { others, by } => {
                by.check()?;
                if others.is_empty() || others.len() > 199 { return Err("a ranking takes 2 to 200 engines".into()) }
                for o in others { o.check().map_err(|e| format!("{}: {e}", o.name()))?; }
            }
            Kind::Search { over, by, tries, seeds } | Kind::Frontier { over, by, tries, seeds, .. } => {
                if seeds.iter().any(|s| s.len() != over.len() || s.iter().any(|v| !v.is_finite())) { return Err("every seed of a search needs one value for each input it changes".into()) }
                if let Kind::Frontier { along, .. } = &self.kind {
                    along.check(&self.engine)?;
                    if over.iter().any(|s| s.input == along.input) { return Err(format!("{} cannot be both stepped through and searched", along.input)) }
                }
                by.check()?;
                if over.is_empty() || over.len() > 12 { return Err("a search changes 1 to 12 inputs".into()) }
                for (k, s) in over.iter().enumerate() {
                    let i = Vary { input: s.input.clone(), from: s.from, to: s.to, points: 1 }.check(&self.engine)?;
                    let v = i.get(&self.engine).unwrap();
                    if !(s.from < s.to) { return Err(format!("{}: a search needs a range, from less to more", i.name)) }
                    if !(v >= s.from && v <= s.to) { return Err(format!("{} is {} in the engine to start from, outside the range to search, {} to {}", i.name, plain(v), plain(s.from), plain(s.to))) }
                    if over[..k].iter().any(|o| o.input == s.input) { return Err(format!("{} is listed twice", i.name)) }
                }
                let least = 2 + seeds.len() + search::ROUND;
                if *tries < least || *tries > 5000 { return Err(format!("this search takes {least} to 5,000 tries")) }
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
    pub fn band(&self) -> bool { matches!(self.kind, Kind::Engine { band: true } | Kind::Sweep { band: true, .. } | Kind::Compare { .. } | Kind::Rank { .. } | Kind::Search { .. } | Kind::Frontier { .. }) }
    /// How many steps it takes, or at most takes.
    pub fn size(&self) -> usize { match &self.kind { Kind::Search { tries, .. } => tries + 2, Kind::Frontier { along, tries, .. } => along.points * (tries + 1), _ => self.steps().len() } }
    /// The steps, in the order they are shown. A search's later steps depend on what the earlier ones found: `Record::steps` has them.
    pub fn steps(&self) -> Vec<Step> { self.steps_after(&BTreeMap::new()) }
    fn steps_after(&self, had: &BTreeMap<String, Part>) -> Vec<Step> {
        let one = |key: String, label: String, at: Vec<f64>, engine: Case, assume: Assumptions| Step { key, label, at, engine, assume, band: self.band(), whole: matches!(self.kind, Kind::Engine { .. } | Kind::Compare { .. } | Kind::Rank { .. }), rough: false };
        match &self.kind {
            Kind::Engine { .. } => vec![one("engine".into(), self.engine.name().to_string(), vec![], self.engine.clone(), self.assume.clone())],
            Kind::Compare { with, with_assume, .. } => vec![one("a".into(), self.engine.name().to_string(), vec![], self.engine.clone(), self.assume.clone()), one("b".into(), with.name().to_string(), vec![], (**with).clone(), with_assume.clone())],
            Kind::Sweep { vary, .. } => (0..vary.points).filter_map(|k| {
                let (i, v) = (self.engine.input(&vary.input)?, vary.value(k));
                let mut s = self.engine.clone();
                i.set(&mut s, v);
                Some(one(format!("{}={v:.9}", i.key), format!("{} {}", i.name, plain(v)), vec![v], s, self.assume.clone()))
            }).collect(),
            Kind::Map { x, y } => (0..y.points).flat_map(|b| (0..x.points).map(move |a| (a, b))).filter_map(|(a, b)| {
                let (i, j, u, v) = (self.engine.input(&x.input)?, self.engine.input(&y.input)?, x.value(a), y.value(b));
                let mut s = self.engine.clone();
                i.set(&mut s, u);
                j.set(&mut s, v);
                Some(one(format!("{}={u:.9} {}={v:.9}", i.key, j.key), format!("{} {}, {} {}", i.name, plain(u), j.name.to_lowercase(), plain(v)), vec![u, v], s, self.assume.clone()))
            }).collect(),
            Kind::Rank { others, .. } => std::iter::once(&self.engine).chain(others).enumerate().map(|(k, c)| one(format!("engine {k}"), c.name().to_string(), vec![], c.clone(), self.assume.clone())).collect(),
            Kind::Search { over, by, tries, seeds } => {
                let Hunt { steps: mut v, best, .. } = self.tries(&self.engine, "", (over, seeds), by, *tries, had);
                if let Some(k) = best {
                    let mut c = v[k].engine.clone();
                    c.rename(format!("{}, best found", self.engine.name()));
                    v.push(Step { whole: true, ..one("a".into(), c.name().to_string(), v[k].at.clone(), c, self.assume.clone()) });
                    v.push(Step { whole: true, ..one("b".into(), self.engine.name().to_string(), v[0].at.clone(), self.engine.clone(), self.assume.clone()) });
                }
                v
            }
            Kind::Frontier { along, over, by, tries, seeds } => (0..along.points).filter_map(|n| Some((n, self.engine.input(&along.input)?))).flat_map(|(n, i)| {
                let mut from = self.engine.clone();
                i.set(&mut from, along.value(n));
                let Hunt { steps: mut v, best, .. } = self.tries(&from, &format!("{} {n} ", i.key), (over, seeds), by, *tries, had);
                if let Some(k) = best {
                    let mut c = v[k].engine.clone();
                    c.rename(format!("{}, best at {} {} {}", self.engine.name(), i.name.to_lowercase(), plain(along.value(n)), i.unit).trim_end());
                    let at = std::iter::once(along.value(n)).chain(v[k].at.iter().copied()).collect();
                    v.push(Step { whole: true, ..one(format!("best {n}"), format!("{} {}", i.name, plain(along.value(n))), at, c, self.assume.clone()) });
                }
                v
            }).collect(),
            Kind::Audit => {
                let up = self.assume.ladder(&self.engine).into_iter().map(|(l, a)| ("up", l, a));
                let swap = self.assume.swapped(&self.engine).into_iter().map(|(l, a)| ("swap", l, a));
                up.chain(swap).map(|(g, l, a)| one(format!("{g} {l}"), l, vec![], self.engine.clone(), a)).collect()
            }
        }
    }
    /// A search from `start`, its tries' keys beginning with `mark`.
    fn tries(&self, start: &Case, mark: &str, (over, seeds): (&[Span], &[Vec<f64>]), by: &Goal, most: usize, had: &BTreeMap<String, Part>) -> Hunt {
        let spans: Vec<(&Input, &Span)> = over.iter().filter_map(|s| Some((start.input(&s.input)?, s))).collect();
        let from: Vec<f64> = spans.iter().map(|(i, s)| (i.get(start).unwrap_or(s.from) - s.from) / (s.to - s.from)).collect();
        // By what a try surely reaches: the worse for every bit its two grids disagree. A search would otherwise climb onto the grid's errors.
        let score = |k: usize| had.get(&format!("{mark}try {k}")).map(|p| p.values.get(&by.quantity).map_or(f64::NEG_INFINITY, |v| by.surely(v)));
        let seeds: Vec<Vec<f64>> = seeds.iter().map(|s| s.iter().zip(&spans).map(|(v, (_, s))| (v - s.from) / (s.to - s.from)).collect()).collect();
        let t = search::tries(&from, &seeds, most, &score);
        let mut points: Vec<Vec<f64>> = t.points.iter().map(|x| x.iter().zip(&spans).map(|(x, (_, s))| s.from + x * (s.to - s.from)).collect()).collect();
        // What was solved is what counts, down to the last digit another computer may round differently.
        let solved = |k: usize| had.get(&format!("{mark}try {k}")).map(|p| p.at.clone()).filter(|a| a.len() == spans.len());
        let foreign = (0..points.len()).any(|k| solved(k).is_some_and(|a| a.iter().zip(&points[k]).zip(&spans).any(|((a, b), (_, s))| (a - b).abs() > 1e-6 * (s.to - s.from))));
        if foreign { points = (0..).map_while(solved).collect(); } else { for (k, p) in points.iter_mut().enumerate() { if let Some(a) = solved(k) { *p = a; } } }
        let v: Vec<Step> = points.into_iter().enumerate().map(|(k, at)| {
            let mut engine = start.clone();
            if k > 0 { for (v, (i, _)) in at.iter().zip(&spans) { i.set(&mut engine, *v) } }
            Step { key: format!("{mark}try {k}"), label: if k == 0 { "the start".into() } else { format!("try {k}") }, at, engine, assume: self.assume.clone(), band: false, whole: false, rough: true }
        }).collect();
        let best = (0..v.len()).filter_map(|k| Some((k, score(k)?))).filter(|b| b.1.is_finite()).max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)));
        let ended = foreign || (t.over && (0..v.len()).all(|k| score(k).is_some()));
        Hunt { steps: v, best: best.filter(|_| ended).map(|b| b.0), settled: t.settled, foreign }
    }
    /// Two runs whose finished steps are interchangeable: the same but for what is varied, and housekeeping.
    fn same_solves(&self, o: &Run) -> bool {
        let family = |k: &Kind| match k { Kind::Engine { band } => (0, *band), Kind::Sweep { band, .. } => (1, *band), Kind::Map { .. } => (2, false), Kind::Audit => (3, false), Kind::Compare { .. } => (4, true), Kind::Rank { .. } => (5, true), Kind::Search { .. } => (6, true), Kind::Frontier { .. } => (7, true) };
        if family(&self.kind).0 > 4 { return self.engine == o.engine && self.assume == o.assume && self.effort == o.effort && self.kind == o.kind }
        let with = |k: &Kind| match k { Kind::Compare { with, with_assume, .. } => Some((with.clone(), with_assume.clone())), _ => None };
        self.engine == o.engine && self.assume == o.assume && self.effort == o.effort && family(&self.kind) == family(&o.kind) && with(&self.kind) == with(&o.kind)
    }
    fn plan(&self, steps: usize) -> Plan {
        let cores = self.cores();
        let mut p = match self.effort {
            Effort::Quick => Plan { nr: 16, band_nr: 12, cores, seconds: 0. },
            Effort::Standard => Plan { nr: 48, band_nr: 24, cores, seconds: 0. },
            Effort::ByHand { nr, band_nr } => Plan { nr, band_nr, cores, seconds: 0. },
            Effort::Time { seconds } => {
                let pairs = if self.band() { pairs(&self.engine, &self.assume) } else { 0 };
                // Many steps run side by side, each on one core; one or two steps spread their own solves over all of them.
                let b = if steps >= cores { Budget { seconds: seconds * cores as f64 / steps as f64, cores: 1 } } else { Budget { seconds: seconds / steps.max(1) as f64, cores } };
                Plan { cores, seconds, ..plan(&b, pilot(&self.engine, &self.assume), pairs) }
            }
        };
        if !self.band() { p.band_nr = 0; }
        p
    }
}
/// A search as far as it has got.
struct Hunt {
    steps: Vec<Step>,
    /// Which try was best, once it is over.
    best: Option<usize>,
    /// Whether it had stopped getting better.
    settled: bool,
    /// Its finished tries are not the ones this version would have made.
    foreign: bool,
}
impl Record {
    pub fn new(run: Run) -> Self {
        static COUNT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let t = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_micros() as u64);
        let id = format!("{t:x}-{:x}{:x}", std::process::id(), COUNT.fetch_add(1, Ordering::Relaxed));
        Self { id, place: t as f64 * 1e-6, run, state: State::Waiting, plan: None, parts: BTreeMap::new(), seconds: 0., trouble: None }
    }
    /// Take on an edited run, keeping the finished steps that are still true.
    pub fn edit(&mut self, run: Run) {
        if !self.run.same_solves(&run) || (matches!(run.effort, Effort::Time { .. }) && self.run.size() != run.size()) { self.parts.clear(); self.plan = None; self.seconds = 0.; }
        self.run = run;
        if self.state == State::Done && !self.finished() { self.state = State::Paused; }
    }
    /// All steps known so far, the finished ones and those that can be done now.
    pub fn steps(&self) -> Vec<Step> { self.run.steps_after(&self.parts) }
    pub fn finished(&self) -> bool { self.steps().iter().all(|s| self.parts.contains_key(&s.key)) }
    /// Steps with an answer or a reason why there is none, and all steps.
    pub fn count(&self) -> (usize, usize) {
        // The window asks at every frame, and a search's steps are many.
        if let Kind::Search { .. } | Kind::Frontier { .. } = self.run.kind { let n = self.parts.len(); return (n, if self.state == State::Done { n } else { self.run.size().max(n) }) }
        let s = self.steps();
        (s.iter().filter(|s| self.parts.contains_key(&s.key)).count(), s.len())
    }
    /// The finished steps in order.
    pub fn found(&self) -> Vec<(Step, &Part)> { self.steps().into_iter().filter_map(|s| { let p = self.parts.get(&s.key)?; Some((s, p)) }).collect() }
    pub fn assessment(&self) -> Option<&Assessment> { ["engine", "a"].iter().find_map(|k| self.parts.get(*k)?.full.as_deref()) }
    /// The comparison this run asked for, once both engines are solved.
    pub fn comparison(&self) -> Option<Result<Comparison, String>> {
        // What a search found is the same engine with other numbers: the same injector unless the search changed it.
        let one_injector = match &self.run.kind { Kind::Compare { one_injector, .. } => *one_injector, Kind::Search { .. } => None, _ => return None };
        let of = |k: &str| self.parts.get(k)?.full.as_deref();
        Some(compare(of("a")?, of("b")?, one_injector))
    }
    /// A ranking's engines, best first; those that could not be solved come last.
    pub fn ranking(&self) -> Vec<Place> {
        let Kind::Rank { by, .. } = &self.run.kind else { return vec![] };
        let mut v: Vec<(Place, Option<&Assessment>)> = self.found().into_iter().map(|(s, p)| (Place { key: s.key, name: s.label, value: p.values.get(&by.quantity).copied(), behind: None, tie: false, trouble: p.trouble.clone() }, p.full.as_deref())).collect();
        let score = |p: &Place| p.value.map_or(f64::NEG_INFINITY, |v| by.score(v[0]));
        v.sort_by(|a, b| score(&b.0).total_cmp(&score(&a.0)));
        let Some(top) = v.first().and_then(|f| f.1) else { return v.into_iter().map(|x| x.0).collect() };
        v.into_iter().enumerate().map(|(k, (mut p, a))| {
            if let Some(d) = a.filter(|_| k > 0).and_then(|a| compare(top, a, None).ok()?.difference.remove(&by.quantity)) { p.tie = d.lo() <= 0. && d.hi() >= 0.; p.behind = Some(d); }
            p
        }).collect()
    }
    /// Whether a finished search had stopped getting better; if not, more tries would find more. None while it runs.
    pub fn searched_out(&self) -> Option<bool> {
        let Kind::Search { over, by, tries, seeds } = &self.run.kind else { return None };
        let h = self.run.tries(&self.run.engine, "", (over, seeds), by, *tries, &self.parts);
        h.best.filter(|_| !h.foreign).map(|_| h.settled)
    }
    /// Whether another version of the program, searching in another way, made the finished tries. They are shown as they were solved.
    pub fn foreign(&self) -> bool {
        match &self.run.kind {
            Kind::Search { over, by, tries, seeds } => self.run.tries(&self.run.engine, "", (over, seeds), by, *tries, &self.parts).foreign,
            Kind::Frontier { along, over, by, tries, seeds } => self.run.engine.input(&along.input).is_some_and(|i| (0..along.points).any(|n| {
                let mut from = self.run.engine.clone();
                i.set(&mut from, along.value(n));
                self.run.tries(&from, &format!("{} {n} ", i.key), (over, seeds), by, *tries, &self.parts).foreign
            })),
            _ => false,
        }
    }
    /// The best found at each value a frontier steps through: the value, the engine and its numbers.
    pub fn frontier(&self) -> Vec<(f64, Step, &Part)> { if let Kind::Frontier { .. } = self.run.kind { self.found().into_iter().filter(|(s, _)| s.key.starts_with("best ")).map(|(s, p)| (s.at[0], s, p)).collect() } else { vec![] } }
    /// How a search went: after each try, the most that any try so far surely reaches: its number less what its two grids disagree about, which is
    /// what the search goes by.
    pub fn climb(&self) -> Vec<f64> {
        let Kind::Search { by, .. } = &self.run.kind else { return vec![] };
        let mut best = f64::NEG_INFINITY;
        (0..).map_while(|k| self.parts.get(&format!("try {k}"))).map(|p| { best = best.max(p.values.get(&by.quantity).map_or(f64::NEG_INFINITY, |v| by.surely(v))); if by.least { -best } else { best } }).collect()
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
        // Only what this run's engines can give at all.
        let q: Vec<(&str, &str)> = QUANTITIES.iter().filter(|q| self.parts.values().any(|p| p.values.contains_key(q.key))).map(|q| (q.key, q.unit)).collect();
        let quote = |s: &str| format!("\"{}\"", s.replace('"', "'"));
        let mut head = vec!["step".to_string()];
        match &self.run.kind { Kind::Sweep { vary, .. } => head.push(vary.input.clone()), Kind::Map { x, y } => head.extend([x.input.clone(), y.input.clone()]), Kind::Search { over, .. } => head.extend(over.iter().map(|s| s.input.clone())), Kind::Frontier { along, over, .. } => { head.push(along.input.clone()); head.extend(over.iter().map(|s| s.input.clone())) } _ => {} }
        let wide = self.run.band();
        for (n, u) in &q { let n = if u.is_empty() { n.to_string() } else { format!("{n} [{u}]") }; if wide { head.extend([n.clone(), format!("{n} low"), format!("{n} high")]) } else { head.push(n) } }
        head.push("problem".into());
        let mut out = head.join(",") + "\n";
        // Of a frontier only the best at each value: the tries behind them have no place in the same columns.
        for (s, p) in self.found().into_iter().filter(|(s, _)| !matches!(self.run.kind, Kind::Frontier { .. }) || s.key.starts_with("best ")) {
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
    let p = Plan { nr: if s.rough && p.band_nr > 0 { p.band_nr.max(16) } else { p.nr }, band_nr: if s.band { p.band_nr } else { 0 }, ..*p };
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| assess_here(&s.engine, &s.assume, &p, watch))).unwrap_or_else(|_| Err("outside what the models cover".into()));
    let at = if s.rough { s.at.clone() } else { vec![] };
    match r {
        Err(e) if e == "stopped" => None,
        Err(e) => Some(Part { values: BTreeMap::new(), trouble: Some(e), widest: BTreeMap::new(), at, full: None }),
        Ok((a, _)) => {
            let mut values: BTreeMap<String, [f64; 3]> = a.bands.iter().map(|(k, b)| {
                // Of a search's try only the calculation's own errors count: a search must not prefer engines for being better known.
                let own = || Band { central: b.central, sources: b.sources.iter().filter(|x| x.class == "grid").cloned().collect() };
                (k.clone(), if s.rough { let b = own(); [b.central, b.lo(), b.hi()] } else if s.band { [b.central, b.lo(), b.hi()] } else { [b.central; 3] })
            }).collect();
            values.extend(a.also.iter().map(|(k, v)| (k.clone(), [*v; 3])));
            let widest = if s.band { a.bands.iter().filter_map(|(k, b)| Some((k.clone(), b.widest()?.clone()))).collect() } else { BTreeMap::new() };
            Some(Part { values, trouble: None, widest, at, full: s.whole.then(|| Box::new(a)) })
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
    let (mut run, mut fixed, mut had, mut before) = (None, None, 0, 0.);
    // Another version's unfinished search cannot be gone on with along the same path.
    change(&mut |r| if r.foreign() { r.parts.clear(); r.seconds = 0.; });
    change(&mut |r| { (run, fixed, had, before) = (Some(r.run.clone()), r.plan, r.parts.len(), r.seconds); });
    let run = run.unwrap();
    let size = run.size();
    let p = fixed.unwrap_or_else(|| { let p = run.plan(size); change(&mut |r| r.plan = Some(p)); p });
    let done = Mutex::new(had as f64);
    let hear = |share: f64| {
        let mut d = done.lock().unwrap();
        *d += share;
        let f = (*d / size as f64).min(1.);
        let spent = before + clock.elapsed().as_secs_f64();
        tell(Progress { share: f, left: (f > 0.02 && spent > 1.).then(|| spent * (1. - f) / f) });
    };
    hear(0.);
    let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(p.cores.max(1)).build() else { return };
    let last = Mutex::new(0.);
    loop {
        // A search has new steps once a round is finished; everything else is done in one go.
        let mut todo: Vec<Step> = vec![];
        change(&mut |r| todo = r.steps().into_iter().filter(|s| !r.parts.contains_key(&s.key)).collect());
        if todo.is_empty() || stop.load(Ordering::Relaxed) { return }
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
        r = Record { place, state: State::Paused, ..Record::new(Run { name: format!("{} (copy)", r.run.name), ..r.run }) };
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
