//! Runs on backhouse. The job belongs to backhouse; this side only asks for its result now and then, so the Mac may sleep meanwhile.
use crucible::{assess::Assessment, plan::Request};
use std::{io::Write, process::{Command, Stdio}, sync::atomic::{AtomicBool, Ordering}, time::Duration};

pub const HOST: &str = "backhouse";
pub const CORES: usize = 28;

/// Ask once: a result, or `None` while it is still being worked out.
fn ask(text: &str) -> Result<Option<Assessment>, String> {
    let mut c = Command::new("ssh").args(["-o", "BatchMode=yes", "-o", "ConnectTimeout=8", HOST, "wsl -d Ubuntu -- /home/greff/crucible-core/tools/backhouse_serve.sh"])
        .stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
    c.stdin.take().unwrap().write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    let out = c.wait_with_output().map_err(|e| e.to_string())?;
    let t = String::from_utf8_lossy(&out.stdout);
    let t = t.trim();
    if let Some(e) = t.strip_prefix("error: ") { return Err(e.into()) }
    if t == "running" { return Ok(None) }
    if t.starts_with('{') { return serde_json::from_str(t).map(Some).map_err(|e| format!("backhouse answered in another version's format ({e}); run tools/backhouse_install.sh")) }
    Err(String::new())
}
/// Ask until there is an answer. A lost connection is not a failure: the job goes on and the question is simply repeated.
pub fn solve(r: &Request, stop: &AtomicBool) -> Result<Assessment, String> {
    let text = serde_json::to_string(r).map_err(|e| e.to_string())?;
    let mut lost = 0;
    loop {
        match ask(&text) {
            Ok(Some(a)) => return Ok(a),
            Ok(None) => lost = 0,
            Err(e) if e.is_empty() && lost < 40 => lost += 1,
            Err(e) if e.is_empty() => return Err("backhouse cannot be reached".into()),
            Err(e) => return Err(e),
        }
        for _ in 0..if lost > 0 { 60 } else { 12 } {
            if stop.load(Ordering::Relaxed) { return Err("stopped".into()) }
            std::thread::sleep(Duration::from_millis(250));
        }
    }
}
