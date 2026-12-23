//! The command line: `crucible` alone prints what it can do.
use crucible::{assess::*, case::*, compare::{compare, Comparison}, ledger::Band, plan::{pairs, pilot, plan, Request}, runs::*};
use serde::Deserialize;
use std::{collections::BTreeMap, fs, hash::{DefaultHasher, Hash, Hasher}, io::{IsTerminal, Write}, path::{Path, PathBuf}, process::ExitCode};

const HELP: &str = "\
crucible run ENGINE.json [more.json ...] [--fine] [--out FOLDER]
  solves each engine, prints its numbers with their error bands and where the energy goes, and saves the whole run
  --fine   64 cells across instead of 32: about four times slower
  --out    where runs are saved (default: runs)

crucible audit ENGINE.json [--fine]
  what each common assumption changes in the specific impulse

crucible compare A.json B.json [--fine] [--same-injector | --other-injector]
  engine files or saved runs, of any two families; gives the difference with its own error band

crucible rank A.json B.json [more.json ...] [--by QUANTITY] [--fine]
  the engines from best to worst, with those that cannot be told from the best marked

crucible search ENGINE.json [--over INPUT,INPUT] [--by QUANTITY] [--tries N] [--fine]
  looks for the best values of several inputs at once (their names: crucible inputs ENGINE.json);
  without --over it looks for the best nozzle wall, at the engine's own length and exit area

crucible queue FILE.json [--folder FOLDER]
  works through a list of runs (see engines/queue-example.json) and keeps them in FOLDER
  (default: runs/queue), where the window finds them too; interrupted runs go on where they were

crucible new FAMILY > ENGINE.json
  a working engine to start from: gas, magnetic_nozzle or beamed_core

crucible inputs ENGINE.json
  what can be varied in this engine, and what is assumed about it

Examples are in the engines folder.";

/// A band on one line, in the unit people read it in.
fn row(q: &Quantity, b: &Band) -> String {
    let (k, unit) = q.shown;
    let d = |v: f64| if v.abs() >= 1e5 { format!("{v:.4e}") } else if v.abs() < 0.1 && v != 0. { format!("{v:.3e}") } else { format!("{v:.2}") };
    format!("  {:28} {:>12} {unit:6} between {} and {}", q.name, d(k * b.central), d(k * b.lo()), d(k * b.hi()))
}
fn one(path: &str, nr: usize, out: &Path) -> Result<(), String> {
    let case = read_engine(path)?;
    let t = std::time::Instant::now();
    let (a, _) = assess(&case, nr).map_err(|e| format!("{path}: {e}"))?;
    println!("\n{}   ({}, {}; {:.1} s, {nr} cells across)", case.name(), case.family().name(), case.family().level().name(), t.elapsed().as_secs_f64());
    for q in QUANTITIES {
        if let Some(b) = a.bands.get(q.key) { println!("{}", row(q, b)); } else if let Some(v) = a.also.get(q.key) { println!("  {:28} {:>12} {}", q.name, plain(q.shown.0 * v), q.shown.1); }
    }
    println!("  What makes the specific impulse uncertain (s):");
    let mut s = a.bands["isp_vac"].sources.clone();
    s.sort_by(|x, y| (y.high_end - y.low_end).abs().total_cmp(&(x.high_end - x.low_end).abs()));
    for s in &s { println!("    {:36} {:+9.2} {:+9.2}", s.name, s.low_end, s.high_end); }
    println!("  Where the energy goes (% of what is released):");
    for l in a.ledger.lines() { println!("    {:8} {:36} {:8.3}", l.stage.map_or("", |s| s.name()), l.name, 100. * l.watts / a.ledger.available); }
    let k = a.ledger.kept();
    println!("    kept by each stage: release {:.4}, convert {:.4}, expand {:.4}, detach {:.4}", k[0], k[1], k[2], k[3]);
    for v in a.validity.iter().filter(|v| !v.holds()) { println!("  OUTSIDE: {} is {}. {}.", v.name, plain(v.value), v.meaning); }
    for n in &a.notes { println!("  {}: {}", match n.weight { Weight::Wrong => "WARNING", Weight::Untested => "CAUTION", Weight::Aside => "NOTE" }, n.text); }
    let file = a.save(out).map_err(|e| e.to_string())?;
    println!("  saved {}", file.display());
    Ok(())
}
fn inputs(path: &str) -> Result<(), String> {
    let c = read_engine(path)?;
    println!("{} ({})", c.name(), c.family().name());
    for i in c.inputs() { println!("  {:20} {:>12} {:26} {} to {}   {}", i.key, plain(i.get(&c).unwrap()), i.unit, plain(i.limits.0), plain(i.limits.1), i.name); }
    println!("  Assumptions, the best model first:");
    for i in c.items().iter().filter(|i| (i.matters)(&c)) { println!("  {:20} {}", i.key, i.choices.iter().map(|c| c.key).collect::<Vec<_>>().join(", ")); }
    c.check()
}
fn new(family: &str) -> Result<(), String> {
    let f = Family::ALL.into_iter().find(|f| f.key() == family).ok_or_else(|| format!("no family called {family}; there are {}", Family::ALL.map(|f| f.key()).join(", ")))?;
    println!("{}", serde_json::to_string_pretty(&f.example()).map_err(|e| e.to_string())?);
    Ok(())
}

/// One request from the window. The files appear whole or not at all.
fn solve(ask: &str, answer: &str, trouble: &str) -> Result<(), String> {
    let put = |to: &str, text: String| { let part = format!("{to}.part"); fs::write(&part, text).and_then(|_| fs::rename(&part, to)).map_err(|e| e.to_string()) };
    let r: Request = serde_json::from_str(&fs::read_to_string(ask).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let done = std::panic::catch_unwind(|| {
        r.engine.check()?;
        let p = r.plan.unwrap_or_else(|| plan(&r.budget, pilot(&r.engine, &r.assume), pairs(&r.engine, &r.assume)));
        assess_as(&r.engine, &r.assume, &p, Watch::default())
    }).unwrap_or_else(|_| Err("outside what the models cover".into()));
    match done {
        Ok((a, _)) => put(answer, serde_json::to_string(&a).map_err(|e| e.to_string())?),
        Err(e) => put(trouble, e),
    }
}

fn read_engine(path: &str) -> Result<Case, String> { Case::read(&fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?).map_err(|e| format!("{path}: {e}")) }
/// A finished run from its file, if that is what the file is: a saved assessment, or a record of the run list.
fn read_answer(path: &str) -> Option<Assessment> {
    let t = fs::read_to_string(path).ok()?;
    serde_json::from_str::<Assessment>(&t).ok().or_else(|| serde_json::from_str::<Record>(&t).ok()?.assessment().cloned())
}
fn side(path: &str, nr: usize) -> Result<Assessment, String> {
    if let Some(a) = read_answer(path) { return Ok(a) }
    let s = read_engine(path)?;
    println!("solving {}...", s.name());
    assess(&s, nr).map(|a| a.0).map_err(|e| format!("{path}: {e}"))
}
fn tell_comparison(c: &Comparison) {
    println!("\n{} against {}", c.a, c.b);
    for q in QUANTITIES {
        let (Some(d), Some(v)) = (c.difference.get(q.key), c.values.get(q.key)) else { continue };
        let (k, unit) = q.shown;
        println!("  {:28} {:>12} against {:>12} {unit:6} difference {:+.3}, between {:+.3} and {:+.3}", q.name, plain(k * v[0]), plain(k * v[1]), k * d.central, k * d.lo(), k * d.hi());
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
    println!("\n{}: from the textbook case to {} (specific impulse in vacuum, s)", r.run.engine.name(), if r.run.assume.is_best() { "the full model" } else { "this run's own assumptions" });
    for (k, (l, v, d)) in up.iter().enumerate() { println!("  {:48} {v:8.2} {}", if k == 0 { l.clone() } else { format!("+ {l}") }, if k == 0 { String::new() } else { format!("{d:+7.2}") }); }
    println!("  the same model with one assumption swapped:");
    for (l, d) in &swap { println!("  {l:48} {:8} {d:+7.2}", ""); }
    for (s, p) in r.found() { if let Some(t) = &p.trouble { println!("  NOTE: {}: {t}", s.label); } }
}
fn tell(r: &Record) {
    println!("\n{} ({}, {:.0} s{})", r.run.name, r.run.kind.name(), r.seconds, r.plan.map_or(String::new(), |p| format!(", {} cells across", p.nr)));
    if let Some(t) = &r.trouble { println!("  NOTE: {t}"); }
    if !r.run.assume.is_best() { println!("  simplified on purpose: {}", r.run.assume.simplified(&r.run.engine).join("; ")); }
    match &r.run.kind {
        Kind::Audit => tell_audit(r),
        Kind::Rank { .. } => tell_ranking(r),
        Kind::Search { .. } => { tell_search(r); if let Some(c) = r.comparison() { match c { Ok(c) => tell_comparison(&c), Err(e) => println!("  {e}") } } }
        Kind::Frontier { over, by, .. } => {
            let q = quantity(&by.quantity).unwrap();
            for (_, s, p) in r.frontier() {
                let (Some(v), Some(e)) = (p.values.get(q.key), p.central("energy_per_kg")) else { println!("  {:44} {}", s.label, p.trouble.as_deref().unwrap_or("no answer")); continue };
                println!("  {:44} {:>10} MJ/kg  {} {:.2} {} ({:.2} to {:.2}) with {}", s.label, plain(1e-6 * e), q.name.to_lowercase(), q.shown.0 * v[0], q.shown.1, q.shown.0 * v[1], q.shown.0 * v[2], over.iter().zip(&s.at[1..]).map(|(o, v)| format!("{} {}", o.input, plain(*v))).collect::<Vec<_>>().join(", "));
            }
        }
        Kind::Compare { .. } => match r.comparison() { Some(Ok(c)) => tell_comparison(&c), Some(Err(e)) => println!("  {e}"), None => {} },
        _ => for (s, p) in r.found() {
            if let Some(t) = &p.trouble { println!("  {:44} {t}", s.label); continue }
            let v = p.values["isp_vac"];
            println!("  {:44} Isp {:.2} s{}, efficiency {:.2}%", s.label, v[0], if v[1] < v[2] { format!(" ({:.2} to {:.2})", v[1], v[2]) } else { String::new() }, 100. * p.central("efficiency").unwrap_or(f64::NAN));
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
fn engine_of(v: &serde_json::Value, near: &Path) -> Result<Case, String> {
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
        let run = Run { name: o.name.unwrap_or_else(|| format!("{}, {}", engine.name(), kind.name())), engine, assume: o.assume, kind, effort: o.effort, machine: o.machine, cores: o.cores };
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
fn tell_ranking(r: &Record) {
    let Kind::Rank { by, .. } = &r.run.kind else { return };
    let q = quantity(&by.quantity).unwrap();
    let (k, unit) = q.shown;
    println!("\nRanked by {}{}", q.name.to_lowercase(), if by.least { ", least first" } else { "" });
    let v = r.ranking();
    let ties = v.iter().filter(|p| p.tie).count();
    for (n, p) in v.iter().enumerate() {
        let Some(x) = p.value else { println!("   -  {:44} {}", p.name, p.trouble.as_deref().unwrap_or("no answer")); continue };
        let from_top = p.behind.as_ref().map_or(String::new(), |d| format!("{:+.2} ({:+.2} to {:+.2}) from the best", -k * d.central, -k * d.hi(), -k * d.lo()));
        println!("  {:>2}{} {:44} {:>10.2} {unit:4} {from_top}", n + 1, if p.tie { "=" } else { " " }, p.name, k * x[0]);
    }
    if ties > 0 { println!("  = cannot be told from the best: {}", if ties == 1 { "1 engine".into() } else { format!("{ties} engines") }); }
}
fn tell_search(r: &Record) {
    let Kind::Search { over, by, .. } = &r.run.kind else { return };
    let (q, climb) = (quantity(&by.quantity).unwrap(), r.climb());
    println!("\n{}: {} tries for the {} {}", r.run.engine.name(), climb.len(), if by.least { "least" } else { "most" }, q.name.to_lowercase());
    println!("  surely reached so far (the number less what two grids disagree about), every {} tries: {}", (climb.len() / 8).max(1), climb.iter().step_by((climb.len() / 8).max(1)).chain(climb.last()).map(|v| plain(q.shown.0 * v)).collect::<Vec<_>>().join(", "));
    if r.searched_out() == Some(false) { println!("  NOTE: it was still getting better when the tries ran out; give it more with --tries"); }
    let failed = r.found().iter().filter(|(s, p)| s.key.starts_with("try") && p.trouble.is_some()).count();
    if failed > 0 { println!("  {failed} tries could not be solved and were passed over"); }
    let found = r.found();
    if let Some((s, _)) = found.iter().find(|(s, _)| s.key == "a") {
        println!("  found, against where it started:");
        for (o, v) in over.iter().zip(&s.at) { let i = r.run.engine.input(&o.input).unwrap(); println!("    {:40} {:>10} from {:>10} {}{}", i.name, plain(*v), plain(i.get(&r.run.engine).unwrap()), i.unit, if (v - o.from).abs() < 1e-3 * (o.to - o.from) || (o.to - v).abs() < 1e-3 * (o.to - o.from) { "  (at the edge of its range)" } else { "" }); }
    }
}
/// One run that leaves no files behind.
fn at_once(engine: Case, kind: Kind, effort: Effort) -> Result<(), String> {
    let folder = std::env::temp_dir().join(format!("crucible-{}", std::process::id()));
    let run = Run { name: engine.name().to_string(), engine, assume: Assumptions::default(), kind, effort, machine: Machine::ThisMac, cores: 0 };
    run.check()?;
    let shelf = Shelf::open(&folder).map_err(|e| e.to_string())?;
    let r = Record::new(run);
    let id = r.id.clone();
    shelf.add(r);
    carry_out(&shelf, &[id]);
    let _ = fs::remove_dir_all(&folder);
    Ok(())
}
fn search(path: &str, over: Option<String>, by: Goal, tries: usize, nr: usize) -> Result<(), String> {
    let engine = read_engine(path)?;
    let (engine, over, seeds) = match over {
        None => wall_search(&engine).ok_or_else(|| format!("{path}: this engine has no wall to search; name the inputs with --over. It has {}", engine.inputs().map(|i| i.key).collect::<Vec<_>>().join(", ")))?,
        Some(l) => {
            let v = l.split(',').map(|k| { let i = engine.input(k.trim()).ok_or_else(|| format!("{path}: no input called {k}; there are {}", engine.inputs().map(|i| i.key).collect::<Vec<_>>().join(", ")))?; let (from, to) = i.range(&engine).unwrap(); Ok(Span { input: i.key.into(), from, to }) }).collect::<Result<Vec<_>, String>>()?;
            (engine, v, vec![])
        }
    };
    at_once(engine, Kind::Search { over, by, tries, seeds }, Effort::ByHand { nr, band_nr: nr / 2 })
}

fn main() -> ExitCode {
    // A crash inside the models is caught and told in words; its trace is for whoever asks for it.
    if std::env::var_os("CRUCIBLE_TRACE").is_none() { std::panic::set_hook(Box::new(|_| {})); }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let has = |n: &str| args.iter().any(|a| a == n);
    let after = |n: &str| args.iter().position(|a| a == n).and_then(|i| args.get(i + 1)).cloned();
    let nr = if has("--fine") { 64 } else { 32 };
    let given: Vec<&str> = (1..args.len()).filter(|i| !args[*i].starts_with("--") && !["--out", "--folder", "--by", "--over", "--tries"].contains(&args[i - 1].as_str())).map(|i| args[i].as_str()).collect();
    let by = || Goal { quantity: after("--by").unwrap_or("isp_vac".into()), least: has("--least") };
    let done = match (args.first().map(String::as_str), &given[..]) {
        (Some("solve"), [ask, answer, trouble]) => solve(ask, answer, trouble),
        (Some("work"), [f]) => work_file(Path::new(f)),
        (Some("queue"), [f]) => queue(f, Path::new(&after("--folder").unwrap_or("runs/queue".into()))),
        (Some("audit"), [f]) => read_engine(f).and_then(|e| at_once(e, Kind::Audit, Effort::ByHand { nr, band_nr: 0 }).map_err(|e| format!("{f}: {e}"))),
        (Some("rank"), [f, others @ ..]) if !others.is_empty() => read_engine(f).and_then(|e| at_once(e, Kind::Rank { others: others.iter().map(|o| read_engine(o)).collect::<Result<_, _>>()?, by: by() }, Effort::ByHand { nr, band_nr: nr / 2 })),
        (Some("search"), [f]) => search(f, after("--over"), by(), after("--tries").and_then(|n| n.parse().ok()).unwrap_or(150), nr),
        (Some("new"), [f]) => new(f),
        (Some("inputs"), [f]) => inputs(f),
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
