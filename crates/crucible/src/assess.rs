//! From an engine of any family to a result someone may rely on: central values, a band with named causes, and what the models do not cover.
use crate::{case::*, ledger::*, plan::Plan};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, hash::{DefaultHasher, Hash, Hasher}, path::{Path, PathBuf}, sync::atomic::AtomicBool};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Assessment {
    pub version: String,
    pub cells_across: usize,
    /// How the compute was spent.
    pub plan: Plan,
    pub seconds: f64,
    #[serde(alias = "spec")]
    pub engine: Case,
    #[serde(default, skip_serializing_if = "Assumptions::is_best")]
    pub assume: Assumptions,
    /// Every quantity with an error band, by its key in `case::QUANTITIES`.
    pub bands: BTreeMap<String, Band>,
    /// The runs behind the bands, so that two engines can be compared cause by cause.
    #[serde(default)]
    pub moves: Vec<Move>,
    pub ledger: Ledger,
    /// The quantities that come without a band.
    #[serde(default)]
    pub also: Numbers,
    /// Along the wall, injector to exit, where there is one.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub profile: Vec<Station>,
    #[serde(default)]
    pub validity: Vec<Validity>,
    /// Everything the reader must know before using the numbers, what matters most first.
    pub notes: Vec<Note>,
}

/// One cause of uncertainty and how far it moved each quantity, run by run and with sign.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Move { pub key: String, pub name: String, pub class: String, pub runs: Vec<Numbers>, #[serde(default, skip_serializing_if = "Option::is_none")] pub shared: Option<Shared> }
/// Someone looking over a solve's shoulder: a way to stop it, and to hear what share of its work each finished piece was.
#[derive(Clone, Copy, Default)]
pub struct Watch<'a> { pub stop: Option<&'static AtomicBool>, pub tell: Option<&'a (dyn Fn(f64) + Sync)> }

impl Assessment {
    /// Any number it holds: the central value of a band, or one that has none.
    pub fn get(&self, key: &str) -> Option<f64> { self.bands.get(key).map(|b| b.central).or_else(|| self.also.get(key).copied()) }
    /// Write the whole run, inputs included, to `folder`; the same inputs always give the same file name.
    pub fn save(&self, folder: &Path) -> std::io::Result<PathBuf> {
        let mut h = DefaultHasher::new();
        (serde_json::to_string(&self.engine)?, self.cells_across, &self.version, &self.assume).hash(&mut h);
        let safe: String = self.engine.name().chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect();
        std::fs::create_dir_all(folder)?;
        let file = folder.join(format!("{safe}-{:08x}.json", h.finish() as u32));
        std::fs::write(&file, serde_json::to_string_pretty(self)? + "\n")?;
        Ok(file)
    }
}
pub fn version() -> String { format!("crucible {} {}", env!("CARGO_PKG_VERSION"), option_env!("CRUCIBLE_BUILD").unwrap_or("(local build)")) }

/// The band at one resolution throughout, on every core, with the best models.
pub fn assess(case: impl Into<Case>, nr: usize) -> Result<(Assessment, Answer), String> {
    assess_with(case, &Plan { nr, band_nr: nr, cores: rayon::current_num_threads(), seconds: 0. })
}
/// Solve the engine at two grids and at both ends of every model and input range, as `plan` says.
/// The central answer comes back too, for drawing.
pub fn assess_with(case: impl Into<Case>, plan: &Plan) -> Result<(Assessment, Answer), String> { assess_as(&case.into(), &Assumptions::default(), plan, Watch::default()) }
/// The same under chosen assumptions, on `plan.cores` processor cores.
pub fn assess_as(case: &Case, assume: &Assumptions, plan: &Plan, watch: Watch) -> Result<(Assessment, Answer), String> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(plan.cores.max(1)).build().map_err(|e| e.to_string())?;
    pool.install(|| assess_here(case, assume, plan, watch))
}

/// One solve, with a crash inside the models turned into words.
pub fn solve(case: &Case, a: &Assumptions, s: &Solve) -> Result<Answer, String> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| case.solve(a, s))).map_err(|_| "outside what the models cover".to_string())
}
fn less(a: &Numbers, b: &Numbers) -> Numbers { a.iter().filter_map(|(k, v)| Some((k.clone(), v - b.get(k)?))).collect() }

/// The same on whatever cores the caller already runs on.
pub fn assess_here(case: &Case, assume: &Assumptions, plan: &Plan, watch: Watch) -> Result<(Assessment, Answer), String> {
    let clock = std::time::Instant::now();
    case.check()?;
    let (nr, m) = (plan.nr, plan.band_nr);
    let set = Solve { nr, stop: watch.stop, ..Default::default() };
    // The central answer, its coarser twin, then the error runs with a center of their own.
    let mut jobs = vec![(case.clone(), set.clone()), (case.clone(), Solve { nr: nr / 2, ..set.clone() })];
    let own = m > 0 && m != nr;
    let small = Solve { nr: m, ..set.clone() };
    if own { jobs.push((case.clone(), small.clone())); }
    let causes = case.causes(assume);
    // Each end of each cause: the job that shows it, or none where the central answer alone tells.
    let ends: Vec<Vec<Option<usize>>> = causes.iter().map(|c| c.ends.iter().map(|e| {
        let job = match e {
            End::Model(k, _) if case.derived(k) => return None,
            _ if m == 0 => return None,
            End::Case(x) => ((**x).clone(), small.clone()),
            End::Model(k, v) => (case.clone(), Solve { model: vec![(k, *v)], ..small.clone() }),
        };
        jobs.push(job);
        Some(jobs.len() - 1)
    }).collect()).collect();
    let all: f64 = jobs.iter().map(|j| crate::plan::work(j.1.nr)).sum();
    let optional = |k: usize| causes.iter().zip(&ends).any(|(c, e)| c.optional && e.contains(&Some(k)));
    let mut outs: Vec<Answer> = jobs.par_iter().with_max_len(1).map(|(c, s)| {
        let o = solve(c, assume, s);
        if let Some(tell) = watch.tell { tell(crate::plan::work(s.nr) / all); }
        o
    }).collect::<Result<Vec<_>, _>>().map_err(|e| if set.stopped() { "stopped".into() } else { e })?;
    if set.stopped() { return Err("stopped".into()) }
    let bad: Vec<Option<String>> = outs.iter().map(Answer::trouble).collect();
    if let Some((k, t)) = bad.iter().enumerate().find_map(|(k, t)| Some((k, t.as_ref().filter(|_| !optional(k))?))) { return Err(format!("{t} (run {} of {})", k + 1, outs.len())) }
    let n = |k: usize| &outs[k].numbers;
    let base = if own { n(2) } else { n(0) };
    // The error shrinks in proportion to the cell size, so half the last change is a fair range about the extrapolated value.
    let step = less(n(0), n(1));
    let half = |by: f64| -> Numbers { step.iter().map(|(k, v)| (k.clone(), by * v)).collect() };
    let mut moves = vec![Move { key: "grid".into(), name: "grid".into(), class: "grid".into(), runs: vec![half(-0.5), half(0.5)], shared: Some(Shared { key: format!("{nr} and {m} cells"), why: "both ran on the same grids".into() }) }];
    let mut said = outs[0].notes.clone();
    for (c, e) in causes.iter().zip(&ends) {
        let mut runs = vec![];
        for (end, job) in c.ends.iter().zip(e) {
            runs.push(match (end, job) {
                (End::Model(k, v), None) => match case.quick(&outs[0], k, *v) { Some(x) => less(&x, n(0)), None => continue },
                (End::Model(k, _), Some(_)) if c.optional && !case.applies(&outs[0], k) => Numbers::new(),
                (_, Some(j)) => match &bad[*j] { None => less(n(*j), base), Some(t) => { said.push(Note::untested(format!("One run for \"{}\" is missing from the band: {t}.", c.name))); Numbers::new() } },
                (End::Case(_), None) => continue,
            });
        }
        // A cause that moves nothing here has nothing to say.
        if runs.iter().all(|r| r.values().all(|v| *v == 0.)) { continue }
        moves.push(Move { key: c.key.clone(), name: c.name.clone(), class: c.class.into(), runs, shared: c.shared.clone() });
    }
    // A number that some run could not give (sea level, where one of them separates) has no band.
    let everywhere = |q: &str| outs.iter().all(|o| o.numbers.contains_key(q));
    let bands: BTreeMap<String, Band> = QUANTITIES.iter().filter(|q| q.band && everywhere(q.key)).map(|q| {
        let k = q.key;
        let sources = moves.iter().filter_map(|m| {
            let ends = m.runs.iter().filter_map(|r| r.get(k)).fold((0f64, 0f64), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
            // Kept as the two ends came where there are two, so that a reader sees which way each one goes.
            let two = match &m.runs[..] { [a, b] if m.class != "grid" && a.contains_key(k) && b.contains_key(k) => (a[k], b[k]), _ => ends };
            (two != (0., 0.)).then(|| Source { name: m.name.clone(), class: m.class.clone(), low_end: two.0, high_end: two.1 })
        }).collect();
        (k.to_string(), Band { central: n(0)[k] + step[k], sources })
    }).collect();
    if let Some(b) = bands.get("efficiency").filter(|b: &&Band| b.central > 1.) { return Err(format!("the answer gives {:.0}% of the power released, which is impossible: {nr} cells across are too few for this shape", 100. * b.central)) }
    if !assume.is_best() { said.push(Note::wrong(format!("This run is simplified on purpose ({}). It shows what those assumptions do, not what the engine would do.", assume.simplified(case).join("; ")))); }
    said.sort_by_key(|n| n.weight);
    let o = outs.swap_remove(0);
    let also = QUANTITIES.iter().filter(|q| !q.band).filter_map(|q| Some((q.key.to_string(), *o.numbers.get(q.key)?))).collect();
    let a = Assessment { version: version(), cells_across: nr, plan: *plan, seconds: clock.elapsed().as_secs_f64(), engine: case.clone(), assume: assume.clone(), bands, moves, ledger: o.ledger, also, profile: o.profile.clone(), validity: o.validity.clone(), notes: said };
    Ok((a, o))
}
