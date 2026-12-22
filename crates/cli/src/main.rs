//! crucible run ENGINE.json [more.json ...] [--fine] [--out FOLDER]
//! crucible audit ENGINE.json [--fine]                    what each common assumption changes
//! crucible compare A.json B.json [--fine]                one engine against another, with a band on the difference
//! crucible queue FILE.json [--folder FOLDER]             a list of runs, worked through in order; interrupted runs go on where they were
//! crucible solve REQUEST.json RESULT.json ERROR.txt      (used by the window for runs on another computer)
//! crucible work RECORD.json                              (the same, for the list of runs)
//! `run` solves each engine, prints its result with the error band and where the energy goes, and saves the whole run.
use crucible::{assess::*, assume::Assumptions, compare::{compare, Comparison}, plan::{pilot, plan, Request}, runs::*, spec::Spec};
use serde::Deserialize;
use std::{collections::BTreeMap, fs, hash::{DefaultHasher, Hash, Hasher}, io::{IsTerminal, Write}, path::{Path, PathBuf}, process::ExitCode};

const HELP: &str = "\
crucible run ENGINE.json [more.json ...] [--fine] [--out FOLDER]
  --fine   64 cells across instead of 32: about four times slower
  --out    where runs are saved (default: runs)

crucible audit ENGINE.json [--fine]
  what each common assumption changes in the specific impulse

crucible compare A.json B.json [--fine] [--same-injector | --other-injector]
  engine files or saved runs; gives the difference with its own error band

crucible queue FILE.json [--folder FOLDER]
  works through a list of runs (see engines/queue-example.json) and keeps them in FOLDER
  (default: runs/queue), where the window finds them too

Examples are in the engines folder.";

fn one(path: &str, nr: usize, out: &Path) -> Result<(), String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let spec: Spec = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    let t = std::time::Instant::now();
    let (a, _) = assess(&spec, nr).map_err(|e| format!("{path}: {e}"))?;
    println!("\n{}   ({:.1} s, {nr} cells across)", spec.name, t.elapsed().as_secs_f64());
    for (name, unit) in QUANTITIES {
        let Some(b) = a.bands.get(name) else { continue };
        let (k, unit) = if unit == "N" { (1e-3, "kN") } else if unit.is_empty() { (100., "%") } else { (1., unit) };
        println!("  {name:16} {:10.2} {unit:5} between {:.2} and {:.2}", k * b.central, k * b.lo(), k * b.hi());
    }
    println!("  ideal Isp {:.1} s, chamber {:.0} K, wall heat {:.2} MW, peak {:.1} MW/m2", a.ideal_isp, a.chamber_temperature, a.wall_heat_w / 1e6, a.peak_heat_flux / 1e6);
    println!("  what makes the Isp uncertain (s):");
    let mut s = a.bands["isp_vac"].sources.clone();
    s.sort_by(|x, y| (y.high_end - y.low_end).abs().total_cmp(&(x.high_end - x.low_end).abs()));
    for s in &s { println!("    {:32} {:+6.2} {:+6.2}", s.name, s.low_end, s.high_end); }
    println!("  where the energy goes (% of what the supplies carry):");
    for (n, w) in a.ledger.lines() { println!("    {n:36} {:7.3}", 100. * w / a.ledger.available); }
    for w in &a.warnings { println!("  NOTE: {w}"); }
    let file = a.save(out).map_err(|e| e.to_string())?;
    println!("  saved {}", file.display());
    Ok(())
}

/// One request from the window. The files appear whole or not at all.
fn solve(ask: &str, answer: &str, trouble: &str) -> Result<(), String> {
    let put = |to: &str, text: String| { let part = format!("{to}.part"); fs::write(&part, text).and_then(|_| fs::rename(&part, to)).map_err(|e| e.to_string()) };
    let r: Request = serde_json::from_str(&fs::read_to_string(ask).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let done = std::panic::catch_unwind(|| {
        let p = r.plan.unwrap_or_else(|| plan(&r.budget, pilot(&r.spec), 3 + r.spec.uncertain.len()));
        assess_with(&r.spec, &p)
    }).unwrap_or_else(|_| Err("outside what the gas model covers".into()));
    match done {
        Ok((a, _)) => put(answer, serde_json::to_string(&a).map_err(|e| e.to_string())?),
        Err(e) => put(trouble, e),
    }
}

fn read_engine(path: &str) -> Result<Spec, String> {
    serde_json::from_str(&fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?).map_err(|e| format!("{path}: {e}"))
}
/// A finished run from its file, if that is what the file is: a saved assessment, or a record of the run list.
fn read_answer(path: &str) -> Option<Assessment> {
    let t = fs::read_to_string(path).ok()?;
    serde_json::from_str::<Assessment>(&t).ok().or_else(|| serde_json::from_str::<Record>(&t).ok()?.assessment().cloned())
}
fn side(path: &str, nr: usize) -> Result<Assessment, String> {
    if let Some(a) = read_answer(path) { return Ok(a) }
    let s = read_engine(path)?;
    println!("solving {}...", s.name);
    assess(&s, nr).map(|a| a.0).map_err(|e| format!("{path}: {e}"))
}
fn tell_comparison(c: &Comparison) {
    println!("\n{} against {}", c.a, c.b);
    for (name, unit) in QUANTITIES {
        let (Some(d), Some(v)) = (c.difference.get(name), c.values.get(name)) else { continue };
        let (k, unit) = if unit == "N" { (1e-3, "kN") } else if unit.is_empty() { (100., "%") } else { (1., unit) };
        println!("  {name:16} {:10.2} against {:10.2} {unit:5} difference {:+8.3}, between {:+.3} and {:+.3}", k * v[0], k * v[1], k * d.central, k * d.lo(), k * d.hi());
    }
    println!("  Specific impulse in vacuum: {}", c.verdict("isp_vac"));
    println!("  what makes that difference uncertain (s):");
    let mut s = c.difference["isp_vac"].sources.clone();
    s.sort_by(|x, y| (y.high_end - y.low_end).total_cmp(&(x.high_end - x.low_end)));
    for s in &s { println!("    {:60} {:9} {:+6.2} {:+6.2}", s.name, s.class, s.low_end, s.high_end); }
    println!("  moved in both at once:");
    for t in &c.together { println!("    {t}"); }
    if !c.apart.is_empty() { println!("  moved in one at a time:"); }
    for t in &c.apart { println!("    {t}"); }
    for n in &c.notes { println!("  NOTE: {n}"); }
}
fn tell_audit(r: &Record) {
    let (up, swap) = r.audit();
    println!("\n{}: from the textbook case to {} (specific impulse in vacuum, s)", r.run.engine.name, if r.run.assume.is_best() { "the full model" } else { "this run's own assumptions" });
    for (k, (l, v, d)) in up.iter().enumerate() { println!("  {:48} {v:8.2} {}", if k == 0 { l.clone() } else { format!("+ {l}") }, if k == 0 { String::new() } else { format!("{d:+7.2}") }); }
    println!("  the same model with one assumption swapped:");
    for (l, d) in &swap { println!("  {l:48} {:8} {d:+7.2}", ""); }
    for (s, p) in r.found() { if let Some(t) = &p.trouble { println!("  NOTE: {}: {t}", s.label); } }
}
fn tell(r: &Record) {
    println!("\n{} ({}, {:.0} s{})", r.run.name, r.run.kind.name(), r.seconds, r.plan.map_or(String::new(), |p| format!(", {} cells across", p.nr)));
    if let Some(t) = &r.trouble { println!("  NOTE: {t}"); }
    if !r.run.assume.is_best() { println!("  simplified on purpose: {}", r.run.assume.simplified().join("; ")); }
    match &r.run.kind {
        Kind::Audit => tell_audit(r),
        Kind::Compare { .. } => match r.comparison() { Some(Ok(c)) => tell_comparison(&c), Some(Err(e)) => println!("  {e}"), None => {} },
        _ => for (s, p) in r.found() {
            if let Some(t) = &p.trouble { println!("  {:44} {t}", s.label); continue }
            let v = p.values["isp_vac"];
            println!("  {:44} Isp {:.2} s{}, peak heat {:.1} MW/m2", s.label, v[0], if v[1] < v[2] { format!(" ({:.2} to {:.2})", v[1], v[2]) } else { String::new() }, p.values["peak_heat_flux"][0] / 1e6);
        }
    }
}
/// Go through every waiting run in the folder, with one line of progress that redraws itself on a terminal.
fn carry_out(shelf: &Shelf, mine: &[String]) {
    let live = std::io::stdout().is_terminal();
    let mut told: Vec<String> = vec![];
    shelf.finish(&mut |s| {
        if live {
            let busy = s.read(|v| v.iter().filter(|r| r.state == State::Running).map(|r| (r.id.clone(), r.run.name.clone(), r.run.machine.name())).collect::<Vec<_>>());
            let line: Vec<String> = busy.into_iter().map(|(id, n, m)| { let p = s.progress(&id).unwrap_or_default(); format!("{n} on {m}: {:.0}%{}", 100. * p.share, p.left.map_or(String::new(), |l| format!(", about {l:.0} s left"))) }).collect();
            print!("\r\x1b[K{}", line.join("; "));
            let _ = std::io::stdout().flush();
        }
        for id in mine {
            if told.contains(id) { continue }
            if let Some(r) = s.one(id).filter(|r| matches!(r.state, State::Done | State::Paused | State::Stopped)) {
                if live { print!("\r\x1b[K"); }
                tell(&r);
                told.push(id.clone());
            }
        }
        for p in s.take_problems() { eprintln!("{p}"); }
    });
}

/// A run as written in a queue file: an engine may be given as the name of its file.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Order {
    name: Option<String>,
    engine: serde_json::Value,
    #[serde(rename = "do")]
    kind: serde_json::Value,
    #[serde(default)]
    assume: Assumptions,
    #[serde(default)]
    effort: Effort,
    #[serde(default)]
    machine: Machine,
    #[serde(default)]
    cores: usize,
}
fn engine_of(v: &serde_json::Value, near: &Path) -> Result<Spec, String> {
    match v { serde_json::Value::String(f) => read_engine(&near.join(f).to_string_lossy()), _ => serde_json::from_value(v.clone()).map_err(|e| e.to_string()) }
}
fn queue(path: &str, folder: &Path) -> Result<(), String> {
    let near = Path::new(path).parent().unwrap_or(Path::new(".")).to_path_buf();
    let orders: Vec<Order> = serde_json::from_str(&fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?).map_err(|e| format!("{path}: {e}"))?;
    let mut runs = vec![];
    let mut seen: BTreeMap<u64, usize> = BTreeMap::new();
    for (k, o) in orders.into_iter().enumerate() {
        let wrong = |e: String| format!("{path}, run {}: {e}", k + 1);
        let engine = engine_of(&o.engine, &near).map_err(wrong)?;
        let mut kind = o.kind;
        if let Some(w) = kind.pointer_mut("/compare/with") { *w = serde_json::to_value(engine_of(w, &near).map_err(wrong)?).map_err(|e| e.to_string())?; }
        let kind: Kind = serde_json::from_value(kind).map_err(|e| wrong(e.to_string()))?;
        let run = Run { name: o.name.unwrap_or_else(|| format!("{}, {}", engine.name, kind.name())), engine, assume: o.assume, kind, effort: o.effort, machine: o.machine, cores: o.cores };
        run.check().map_err(wrong)?;
        // The same order always has the same name on disk, so giving the file again goes on with it instead of starting a second one.
        let mut h = DefaultHasher::new();
        serde_json::to_string(&run).map_err(|e| e.to_string())?.hash(&mut h);
        let n = seen.entry(h.finish()).or_default();
        *n += 1;
        runs.push((format!("q{:016x}-{n}", h.finish()), run));
    }
    // Nothing is started unless the whole file is in order.
    let shelf = Shelf::open(folder).map_err(|e| e.to_string())?;
    for (id, run) in &runs {
        match shelf.one(id) { None => shelf.add(Record { id: id.clone(), ..Record::new(run.clone()) }), Some(r) if r.state != State::Done => shelf.proceed(id), Some(_) => {} }
    }
    carry_out(&shelf, &runs.into_iter().map(|r| r.0).collect::<Vec<_>>());
    println!("\nkept in {}", folder.display());
    Ok(())
}
/// An audit takes seconds, so it is kept nowhere.
fn audit(path: &str, nr: usize) -> Result<(), String> {
    let engine = read_engine(path)?;
    let folder = std::env::temp_dir().join(format!("crucible-audit-{}", std::process::id()));
    let shelf = Shelf::open(&folder).map_err(|e| e.to_string())?;
    shelf.add(Record::new(Run { name: engine.name.clone(), engine, assume: Assumptions::default(), kind: Kind::Audit, effort: Effort::ByHand { nr, band_nr: 0 }, machine: Machine::ThisMac, cores: 0 }));
    shelf.finish(&mut |_| {});
    shelf.read(|v| tell_audit(&v[0]));
    let _ = fs::remove_dir_all(&folder);
    Ok(())
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let has = |n: &str| args.iter().any(|a| a == n);
    let after = |n: &str| args.iter().position(|a| a == n).and_then(|i| args.get(i + 1)).cloned();
    let nr = if has("--fine") { 64 } else { 32 };
    let given: Vec<&str> = (1..args.len()).filter(|i| !args[*i].starts_with("--") && !["--out", "--folder"].contains(&args[i - 1].as_str())).map(|i| args[i].as_str()).collect();
    let done = match (args.first().map(String::as_str), &given[..]) {
        (Some("solve"), [ask, answer, trouble]) => solve(ask, answer, trouble),
        (Some("work"), [f]) => work_file(Path::new(f)),
        (Some("queue"), [f]) => queue(f, Path::new(&after("--folder").unwrap_or("runs/queue".into()))),
        (Some("audit"), [f]) => audit(f, nr),
        (Some("compare"), [a, b]) => side(a, nr).and_then(|x| compare(&x, &side(b, nr)?, if has("--same-injector") { Some(true) } else if has("--other-injector") { Some(false) } else { None })).map(|c| tell_comparison(&c)),
        (Some("run"), files) if !files.is_empty() => {
            let out = PathBuf::from(after("--out").unwrap_or("runs".into()));
            let wrong: Vec<String> = files.iter().filter_map(|f| one(f, nr, &out).err()).collect();
            if wrong.is_empty() { Ok(()) } else { Err(wrong.join("\n")) }
        }
        _ => { println!("{HELP}"); return ExitCode::from(2) }
    };
    match done { Ok(()) => ExitCode::SUCCESS, Err(e) => { eprintln!("{e}"); ExitCode::FAILURE } }
}
