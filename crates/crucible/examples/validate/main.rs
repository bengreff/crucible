//! How good is this program? Every measured case in docs/validation solved with today's code and compared.
//!
//!   validate                      every point's central value on 16 cells; error bands carried over from the last full run (two minutes on 8 cores)
//!   validate full [cells=24]      bands computed too, on this grid
//!   validate hydrogen_gas ...     only these cases (folder names)
//!
//! Writes docs/VALIDATION.md, docs/validation/results.json and each case's result.csv. Nothing here may be tuned to a case; where a
//! model did learn from one, its row says so.
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, fmt::Write, time::Instant};

mod burn;
mod cool;
mod engines;
mod firings;
mod heat;
mod hot;
mod shapes;
mod spikes;
#[allow(dead_code)]
mod walls;

/// One measured number and ours.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Point {
    pub quantity: String,
    /// Which firing, place or engine.
    pub at: String,
    /// Empty for a plain ratio. Misses are quoted in percent of the measured value, or in this unit if it is K, "points" (of a plain ratio) or "pt" (percent of thrust).
    pub unit: String,
    pub measured: f64,
    pub ours: f64,
    /// The error band, for quantities the program gives one for.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub band: Option<[f64; 2]>,
    /// Plus-or-minus error of the measurement, for differences between shapes, where it decides what the test can tell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<f64>,
}
impl Point {
    pub fn new(quantity: &str, at: impl Into<String>, unit: &str, measured: f64, ours: f64) -> Self { Self { quantity: quantity.into(), at: at.into(), unit: unit.into(), measured, ours, band: None, error: None } }
    pub fn within(mut self, lo: f64, hi: f64) -> Self { self.band = Some([lo, hi]); self }
    fn absolute(&self) -> bool { matches!(self.unit.as_str(), "K" | "points" | "pt") }
    pub fn miss(&self) -> f64 { if self.absolute() { self.ours - self.measured } else { 100. * (self.ours / self.measured - 1.) } }
}
/// How much work to spend.
#[derive(Clone, Copy)]
pub struct Ask { pub nr: usize, pub band: bool }
pub struct Case {
    pub folder: &'static str,
    pub title: &'static str,
    /// What was measured, and by whom.
    pub source: &'static str,
    /// What the models learned from this data, by the start of the quantity's name ("" for all). Everything else learned nothing.
    pub learned: &'static [(&'static str, &'static str)],
    pub solve: fn(&Ask) -> Vec<Point>,
}
#[derive(Serialize, Deserialize)]
struct Row { case: String, title: String, source: String, quantity: String, unit: String, points: usize, mean_miss: f64, rms_miss: f64, worst_miss: f64, worst_at: String, inside_band: Option<usize>, half_width: Option<f64>, learned: String }
#[derive(Serialize, Deserialize)]
struct Results {
    made: String,
    cells: usize,
    bands_made: String,
    seconds: f64,
    rows: Vec<Row>,
    points: BTreeMap<String, Vec<Point>>,
    /// Cases solved again on their own after that, in words.
    #[serde(default)]
    since: String,
    /// By case, what gave no answer.
    #[serde(default)]
    unsolved: BTreeMap<String, Vec<String>>,
}

pub fn folder() -> std::path::PathBuf { std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs/validation") }
/// The rows of a table, by column name; lines starting with # are remarks.
pub fn csv(file: &str) -> Vec<BTreeMap<String, String>> {
    let text = std::fs::read_to_string(folder().join(file)).unwrap_or_else(|e| panic!("{file}: {e}"));
    let mut l = text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let head: Vec<String> = l.next().unwrap().split(',').map(|x| x.trim().to_string()).collect();
    l.map(|l| head.iter().cloned().zip(l.split(',').map(|x| x.trim().to_string())).collect()).collect()
}
pub fn num(r: &BTreeMap<String, String>, k: &str) -> f64 { let v = r.get(k).unwrap_or_else(|| panic!("no column {k}")); v.parse().unwrap_or(f64::NAN) }
pub fn json(file: &str) -> serde_json::Value { serde_json::from_str(&std::fs::read_to_string(folder().join(file)).unwrap_or_else(|e| panic!("{file}: {e}"))).unwrap() }
/// Along straight lines through the points, held at the ends.
pub fn lerp(t: &[(f64, f64)], x: f64) -> f64 {
    let i = t.partition_point(|q| q.0 <= x).clamp(1, t.len() - 1);
    t[i - 1].1 + ((x - t[i - 1].0) / (t[i].0 - t[i - 1].0)).clamp(0., 1.) * (t[i].1 - t[i - 1].1)
}
static UNSOLVED: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(vec![]);
/// Remember what the program could not solve, so that no point goes missing unseen.
pub fn unsolved(what: impl Into<String>) { let what = what.into(); let mut l = UNSOLVED.lock().unwrap(); if !l.contains(&what) { l.push(what) } }
/// Solve many things side by side.
pub fn each<T: Sync, U: Send>(list: &[T], f: impl Fn(&T) -> Vec<U> + Sync + Send) -> Vec<U> { list.par_iter().with_max_len(1).flat_map_iter(f).collect() }

fn cases() -> Vec<Case> { [hot::cases(), engines::cases(), spikes::cases(), shapes::cases(), heat::cases(), cool::cases(), burn::cases()].into_iter().flatten().collect() }

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let full = args.iter().any(|a| a == "full");
    let nr = args.iter().find_map(|a| a.strip_prefix("cells=")).map_or(16, |x| x.parse().expect("cells=NUMBER"));
    let named: Vec<&String> = args.iter().filter(|a| *a != "full" && !a.contains('=')).collect();
    let all = cases();
    for n in &named { assert!(all.iter().any(|c| c.folder == n.as_str()), "no case {n}; there are {}", all.iter().map(|c| c.folder).collect::<Vec<_>>().join(", ")) }
    let ask = Ask { nr, band: full };
    let store = folder().join("results.json");
    let old: Option<Results> = std::fs::read_to_string(&store).ok().and_then(|t| serde_json::from_str(&t).ok());
    let today = String::from_utf8(std::process::Command::new("date").arg("+%-d %B %Y, %H:%M").output().unwrap().stdout).unwrap().trim().to_string();
    let clock = Instant::now();
    let (mut points, mut rows, mut spent, mut failed) = (BTreeMap::new(), vec![], 0., BTreeMap::new());
    for c in &all {
        let was = old.as_ref().and_then(|o| o.points.get(c.folder));
        let picked = named.is_empty() || named.iter().any(|n| c.folder == n.as_str());
        let t = Instant::now();
        let mut p = if picked { (c.solve)(&ask) } else { was.cloned().unwrap_or_default() };
        if picked { spent += t.elapsed().as_secs_f64() }
        let mut lost = if picked { std::mem::take(&mut *UNSOLVED.lock().unwrap()) } else { old.as_ref().and_then(|o| o.unsolved.get(c.folder)).cloned().unwrap_or_default() };
        lost.sort();
        if picked && !full {
            // The band moves along with the central value.
            for q in &mut p { if let (None, Some(o)) = (q.band, was.and_then(|w| w.iter().find(|o| o.quantity == q.quantity && o.at == q.at))) { q.band = o.band.map(|b| b.map(|b| b + q.ours - o.ours)) } }
        }
        let made = rows_of(c, &p);
        if picked {
            println!("\n{} ({:.0} s)", c.title, t.elapsed().as_secs_f64());
            for r in &made {
                let before = old.as_ref().and_then(|o| o.rows.iter().find(|x| x.case == r.case && x.quantity == r.quantity));
                println!("  {:44} {:3} points, mean {}, RMS {}{}{}", r.quantity, r.points, miss(r.mean_miss, &r.unit, true), miss(r.rms_miss, &r.unit, false), r.inside_band.map_or(String::new(), |k| format!(", {k} in band")), before.filter(|b| (b.mean_miss - r.mean_miss).abs() > 0.05 || (b.rms_miss - r.rms_miss).abs() > 0.05).map_or(String::new(), |b| format!("   was {} and {}", miss(b.mean_miss, &b.unit, true), miss(b.rms_miss, &b.unit, false))));
            }
            if !lost.is_empty() { println!("  no answer: {}", lost.join("; ")) }
            let mut t = String::from("quantity,at,unit,measured,ours,band_low,band_high,miss,measurement_error\n");
            for q in &p { writeln!(t, "{},{},{},{},{},{},{},{:+.2}{},{}", q.quantity.replace(',', ";"), q.at.replace(',', ";"), q.unit, short(q.measured), short(q.ours), q.band.map_or(String::new(), |b| short(b[0])), q.band.map_or(String::new(), |b| short(b[1])), q.miss(), if q.absolute() { "" } else { "%" }, q.error.map_or(String::new(), |e| e.to_string())).unwrap(); }
            std::fs::write(folder().join(c.folder).join("result.csv"), t).unwrap();
        }
        rows.extend(made);
        points.insert(c.folder.to_string(), p);
        if !lost.is_empty() { failed.insert(c.folder.to_string(), lost); }
    }
    let bands_made = if full && named.is_empty() { today.clone() } else { old.as_ref().map_or("never".into(), |o| o.bands_made.clone()) };
    // A run of a few cases leaves the date of the last complete one standing.
    let (made, cells, seconds, since) = match &old {
        Some(o) if !named.is_empty() => (o.made.clone(), o.cells, o.seconds, format!("; {} solved again {today} on {nr} cells{}", named.iter().map(|n| n.as_str()).collect::<Vec<_>>().join(", "), if full { ", bands too" } else { "" })),
        _ => (today, nr, spent, String::new()),
    };
    let r = Results { made, cells, bands_made, seconds, rows, points, since, unsolved: failed };
    std::fs::write(&store, serde_json::to_string(&r).unwrap() + "\n").unwrap();
    std::fs::write(folder().join("../VALIDATION.md"), page(&r, &all)).unwrap();
    println!("\n{:.0} s. Written: docs/VALIDATION.md, docs/validation/results.json, result.csv of each case.", clock.elapsed().as_secs_f64());
}
fn short(x: f64) -> String { if x == 0. { return "0".into() } let d = (4 - x.abs().log10().floor() as i32).clamp(0, 9) as usize; format!("{x:.d$}") }
fn miss(x: f64, unit: &str, signed: bool) -> String {
    let u = match unit { "%" => "%".to_string(), "points" => String::new(), u => format!(" {u}") };
    let d = if unit == "points" { 3 } else if x.abs() >= 20. { 0 } else { 1 };
    if signed { format!("{x:+.d$}{u}") } else { format!("{x:.d$}{u}") }
}
fn rows_of(c: &Case, p: &[Point]) -> Vec<Row> {
    let mut names: Vec<&str> = vec![];
    for q in p { if !names.contains(&q.quantity.as_str()) { names.push(&q.quantity) } }
    names.into_iter().map(|n| {
        let v: Vec<&Point> = p.iter().filter(|q| q.quantity == n && q.measured.is_finite() && q.ours.is_finite()).collect();
        let d: Vec<f64> = v.iter().map(|q| q.miss()).collect();
        let k = (0..d.len()).max_by(|a, b| d[*a].abs().total_cmp(&d[*b].abs())).unwrap_or(0);
        let banded: Vec<&&Point> = v.iter().filter(|q| q.band.is_some()).collect();
        let absolute = v.first().is_some_and(|q| q.absolute());
        let mut half: Vec<f64> = banded.iter().map(|q| { let b = q.band.unwrap(); 0.5 * (b[1] - b[0]) * if absolute { 1. } else { 100. / q.measured.abs() } }).collect();
        half.sort_by(f64::total_cmp);
        Row {
            case: c.folder.into(), title: c.title.into(), source: c.source.into(), quantity: n.into(), unit: if absolute { v[0].unit.clone() } else { "%".into() }, points: d.len(),
            mean_miss: d.iter().sum::<f64>() / d.len().max(1) as f64, rms_miss: (d.iter().map(|x| x * x).sum::<f64>() / d.len().max(1) as f64).sqrt(), worst_miss: d.get(k).copied().unwrap_or(0.), worst_at: v.get(k).map_or(String::new(), |q| q.at.clone()),
            inside_band: (!banded.is_empty()).then(|| banded.iter().filter(|q| { let b = q.band.unwrap(); b[0] <= q.measured && q.measured <= b[1] }).count()), half_width: half.get(half.len() / 2).copied(),
            learned: c.learned.iter().find(|l| n.starts_with(l.0)).map_or("no".into(), |l| l.1.into()),
        }
    }).collect()
}
fn page(r: &Results, all: &[Case]) -> String {
    let mut o = String::new();
    writeln!(o, "# How good this program is\n").unwrap();
    writeln!(o, "Every measured case solved again with today's code. **This page is written by a program:** `cargo run --release --example validate` (two minutes on 8 cores;").unwrap();
    writeln!(o, "`full` also recomputes the error bands). Last run of all cases {} on {} cells across, {:.0} s; bands from {}{}.\n", r.made, r.cells, r.seconds, r.bands_made, r.since).unwrap();
    writeln!(o, "- **Miss** is ours minus measured. The mean shows a steady lean, the RMS the typical size.").unwrap();
    writeln!(o, "- **In band:** how many measured values lie inside the error band the program gave, and that band's usual half-width. A wide band is easy to hit. The test's own error is not counted here.").unwrap();
    writeln!(o, "- **Learned from it:** whether any model was set or adjusted with this data in view. Where it was, the row says nothing about new engines.").unwrap();
    writeln!(o, "- Each case has a folder in `docs/validation/` with its inputs, the measurements, our result and what the misses mean.\n").unwrap();
    let table = |o: &mut String, rows: &[&Row]| {
        writeln!(o, "| Case | Quantity | Points | Mean miss | RMS | Worst | In band | Learned from it |\n|---|---|---|---|---|---|---|---|").unwrap();
        let mut last = "";
        for r in rows {
            let name = if r.case == last { String::new() } else { format!("[{}](validation/{}/README.md)", r.title, r.case) };
            last = &r.case;
            let band = r.inside_band.map_or("no band given".into(), |k| format!("{k} of {} (±{})", r.points, miss(r.half_width.unwrap_or(0.), &r.unit, false)));
            writeln!(o, "| {name} | {} | {} | {} | {} | {} | {band} | {} |", r.quantity, r.points, miss(r.mean_miss, &r.unit, true), miss(r.rms_miss, &r.unit, false), miss(r.worst_miss, &r.unit, true), r.learned).unwrap();
        }
        writeln!(o).unwrap();
    };
    let (shape, one): (Vec<&Row>, Vec<&Row>) = r.rows.iter().partition(|x| x.case.starts_with("shapes_"));
    writeln!(o, "## Can a difference between two nozzle shapes be trusted?\n").unwrap();
    writeln!(o, "{}", shapes::verdict(&r.points)).unwrap();
    table(&mut o, &shape);
    writeln!(o, "## One engine at a time\n").unwrap();
    table(&mut o, &one);
    if !r.unsolved.is_empty() {
        writeln!(o, "## No answer\n\nTest points where the flow did not settle in the last run. They are missing from the counts above.\n").unwrap();
        for c in all { if let Some(l) = r.unsolved.get(c.folder) { writeln!(o, "- **{}:** {}", c.title, l.join("; ")).unwrap(); } }
        writeln!(o).unwrap();
    }
    writeln!(o, "## Sources\n").unwrap();
    for c in all { writeln!(o, "- **{}:** {}", c.title, c.source).unwrap(); }
    o
}
