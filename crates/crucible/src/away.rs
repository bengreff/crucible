//! Runs on backhouse. The job belongs to backhouse; this side only asks how far it is now and then, so the Mac may sleep meanwhile.
use crate::runs::{Record, State};
use std::{hash::{DefaultHasher, Hash, Hasher}, io::Write, process::{Command, Stdio}, sync::atomic::{AtomicBool, Ordering}, time::Duration};

pub const HOST: &str = "backhouse";
pub const CORES: usize = 28;
/// Where the core is installed there; CRUCIBLE_FAR names another folder, for trying a new version beside the one in use.
fn folder() -> String { std::env::var("CRUCIBLE_FAR").ok().filter(|f| f.chars().all(|c| c.is_ascii_alphanumeric() || "-_".contains(c))).unwrap_or("crucible-app".into()) }

/// Run one of the scripts in tools/ there with this on its standard input. An empty error means there was no contact.
pub fn call(script: &str, args: &str, text: &str) -> Result<String, String> {
    let mut c = Command::new("ssh").args(["-o", "BatchMode=yes", "-o", "ConnectTimeout=8", HOST, &format!("wsl -d Ubuntu -- /home/greff/{}/tools/{script} {args}", folder())])
        .stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
    let sent = c.stdin.take().unwrap().write_all(text.as_bytes());
    let out = c.wait_with_output().map_err(|e| e.to_string())?;
    if out.status.code() == Some(127) { return Err("backhouse has no program for this yet; run tools/backhouse_install.sh".into()) }
    if sent.is_err() { return Err(String::new()) }
    let t = String::from_utf8_lossy(&out.stdout).trim().to_string();
    if let Some(e) = t.strip_prefix("error: ") { return Err(e.into()) }
    Ok(t)
}

/// Have a run done there, reporting each time more of it is finished. Stopping here stops it there.
pub fn run(r: &Record, stop: &AtomicBool, hear: &mut dyn FnMut(&Record)) -> Result<(), String> {
    // The same question always has the same name, and a changed one never does.
    let mut h = DefaultHasher::new();
    serde_json::to_string(&(&r.run.engine, &r.run.assume, &r.run.kind, &r.run.effort, r.run.cores())).map_err(|e| e.to_string())?.hash(&mut h);
    let name = format!("{}-{:08x}", r.id, h.finish() as u32);
    let ask = Record { state: State::Running, window: None, ..r.clone() };
    let mut text = serde_json::to_string(&ask).map_err(|e| e.to_string())?;
    let (mut lost, mut seen) = (0, usize::MAX);
    loop {
        let wait = match call("backhouse_runs.sh", &format!("work {name} {}", r.run.cores()), &text) {
            Ok(t) if t.starts_with('{') => {
                lost = 0;
                let far: Record = serde_json::from_str(&t).map_err(|e| format!("backhouse answered in another version's format ({e}); run tools/backhouse_install.sh"))?;
                if far.parts.len() != seen || far.state == State::Done { seen = far.parts.len(); hear(&far); }
                if far.state == State::Done { return Ok(()) }
                text.clear();
                12
            }
            Ok(_) => { lost += 1; 60 }
            Err(e) if !e.is_empty() => return Err(e),
            Err(_) => { lost += 1; 60 }
        };
        // Ten minutes without contact: say so, but the job goes on there and going on here picks it up again.
        if lost >= 40 { return Err("backhouse cannot be reached; the run goes on there".into()) }
        for _ in 0..wait {
            if stop.load(Ordering::Relaxed) { let _ = call("backhouse_runs.sh", &format!("stop {name}"), ""); return Ok(()) }
            std::thread::sleep(Duration::from_millis(250));
        }
    }
}
