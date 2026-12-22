//! crucible run ENGINE.json [more.json ...] [--fine] [--out FOLDER]
//! crucible solve REQUEST.json RESULT.json ERROR.txt      (used by the window for runs on another computer)
//! Solves each engine, prints its result with the error band and where the energy goes, and saves the whole run.
use crucible::{assess::*, plan::{pilot, plan, Request}, spec::Spec};
use std::{fs, path::{Path, PathBuf}, process::ExitCode};

const HELP: &str = "crucible run ENGINE.json [more.json ...] [--fine] [--out FOLDER]\n  --fine   24 cells across instead of 16: about four times slower\n  --out    where runs are saved (default: runs)\nExamples are in the engines folder.";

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
        let p = r.plan.unwrap_or_else(|| plan(&r.budget, pilot(&r.spec), 2 + r.spec.uncertain.len()));
        assess_with(&r.spec, &p)
    }).unwrap_or_else(|_| Err("outside what the gas model covers".into()));
    match done {
        Ok((a, _)) => put(answer, serde_json::to_string(&a).map_err(|e| e.to_string())?),
        Err(e) => put(trouble, e),
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let [verb, ask, answer, trouble] = &args[..] {
        if verb == "solve" {
            return match solve(ask, answer, trouble) { Ok(()) => ExitCode::SUCCESS, Err(e) => { eprintln!("{e}"); ExitCode::FAILURE } };
        }
    }
    if args.first().map(String::as_str) != Some("run") || args.len() < 2 {
        println!("{HELP}");
        return ExitCode::from(2);
    }
    let out = args.iter().position(|a| a == "--out").and_then(|i| args.get(i + 1)).cloned();
    let nr = if args.iter().any(|a| a == "--fine") { 24 } else { 16 };
    let files = args[1..].iter().filter(|a| !a.starts_with("--") && Some(*a) != out.as_ref());
    let folder = PathBuf::from(out.clone().unwrap_or("runs".into()));
    let mut code = ExitCode::SUCCESS;
    for f in files {
        if let Err(e) = one(f, nr, &folder) {
            eprintln!("{e}");
            code = ExitCode::FAILURE;
        }
    }
    code
}
