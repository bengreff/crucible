//! The commit this window is built from, so that figures and files can say what made them.
use std::process::Command;
fn main() {
    let git = |a: &[&str]| Command::new("git").args(a).output().ok().filter(|o| o.status.success()).map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string());
    let commit = git(&["rev-parse", "--short", "HEAD"]).unwrap_or_else(|| "unknown".into());
    println!("cargo:rustc-env=CRUCIBLE_COMMIT={commit}");
    println!("cargo:rerun-if-changed=build.rs");
    if let Some(log) = git(&["rev-parse", "--git-path", "logs/HEAD"]) { println!("cargo:rerun-if-changed={log}"); }
}
