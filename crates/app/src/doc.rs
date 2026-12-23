//! The engine as a document: opening, saving, undoing, the files used last, and what the window remembers from one day to the next.
use crate::{case::{self, Opened}, export::Paper, lab::*, runs};
use crucible::{assess::Assessment, case::{Assumptions, Case}};
use serde::{Deserialize, Serialize};
use std::{path::{Path, PathBuf}, sync::{mpsc, Mutex}, time::Instant};

/// Steps back and forward. A drag or a typed number is one step, however many values it passes through.
#[derive(Default)]
pub struct History { undo: Vec<Case>, redo: Vec<Case>, still: Option<Case> }
impl History {
    /// Look at the engine once a frame; `busy` while a hand is still on it.
    pub fn watch(&mut self, now: &Case, busy: bool) {
        match &self.still {
            None => self.still = Some(now.clone()),
            Some(s) if s != now && !busy => { self.undo.push(self.still.replace(now.clone()).unwrap()); self.redo.clear(); if self.undo.len() > 300 { self.undo.remove(0); } }
            _ => {}
        }
    }
    pub fn back(&mut self, now: &mut Case) { self.watch(now, false); if let Some(s) = self.undo.pop() { self.redo.push(std::mem::replace(now, s)); self.still = Some(now.clone()); } }
    pub fn forward(&mut self, now: &mut Case) { self.watch(now, false); if let Some(s) = self.redo.pop() { self.undo.push(std::mem::replace(now, s)); self.still = Some(now.clone()); } }
    pub fn can(&self) -> (bool, bool) { (!self.undo.is_empty(), !self.redo.is_empty()) }
}

/// Where the engine on the controls lives, and what that file holds.
#[derive(Default)]
pub struct Doc { pub file: Option<PathBuf>, pub saved: Option<Case>, pub recent: Vec<PathBuf>, pub history: History }
impl Doc {
    pub fn edited(&self, now: &Case) -> bool { self.saved.as_ref() != Some(now) }
    fn lately(&mut self, f: &Path) { self.recent.retain(|r| r != f); self.recent.insert(0, f.into()); self.recent.truncate(8); }
}

/// What is kept between one start and the next.
#[derive(Serialize, Deserialize, Default)]
#[serde(default)]
struct Session { engine: Option<Case>, assume: Assumptions, file: Option<PathBuf>, saved: Option<Case>, recent: Vec<PathBuf>, km: f64, vacuum: bool, compute: Option<Compute>, paper: Paper, shown: Option<String>, tracers: bool, /** The last finished answer and the version that worked it out. */ done: Option<Box<Assessment>>, by: String, welcome: bool, /** What is left off the chart of all engines, and which efficiency it shows. */ left_off: std::collections::BTreeSet<String>, steerable: bool }
pub fn session_file() -> Option<PathBuf> {
    let home = PathBuf::from(std::env::var_os("HOME")?);
    Some(if cfg!(target_os = "macos") { home.join("Library/Application Support/CRUCIBLE/session.json") } else { home.join(".config/crucible/session.json") })
}
/// A file appears whole or not at all.
pub fn put(f: &Path, text: &str) -> Result<(), String> {
    let part = f.with_extension("part");
    f.parent().map_or(Ok(()), std::fs::create_dir_all).and_then(|_| std::fs::write(&part, text)).and_then(|_| std::fs::rename(&part, f)).map_err(|e| format!("{} could not be written: {e}", f.display()))
}

/// What a file is wanted for.
pub enum Purpose { Open, SaveAs, Figure(Box<crate::export::Job>), Table(String) }
/// A question to the person which file to use, answered by the system's own dialog.
pub struct Asked { purpose: Purpose, answer: Mutex<mpsc::Receiver<Option<PathBuf>>> }

impl Lab {
    /// Take up where the last window left off. A file that cannot be read is left alone and the window starts afresh.
    pub fn resume(&mut self, file: PathBuf) {
        if let Some(s) = std::fs::read_to_string(&file).ok().and_then(|t| serde_json::from_str::<Session>(&t).ok()) {
            if let Some(e) = s.engine { self.now = e; }
            (self.assume, self.doc.file, self.doc.saved, self.doc.recent, self.km, self.vacuum, self.paper, self.tracers) = (s.assume, s.file, s.saved, s.recent, s.km, s.vacuum, s.paper, s.tracers);
            if let Some(c) = s.compute { self.compute = c; }
            if let Some(k) = s.shown { self.shown = k; }
            (self.welcome, self.overview.off, self.overview.steer) = (s.welcome, s.left_off, s.steerable);
            self.kept = s.done.map(|a| (*a, s.by == crate::export::version()));
        } else {
            let a = crate::guide::first();
            (self.now, self.assume, self.welcome, self.vacuum) = (a.engine.clone(), a.assume.clone(), true, true);
            self.kept = Some((a, false));
        }
        self.session = Some(file);
    }
    /// Write down where the window stands, if anything has changed.
    pub fn remember(&mut self) {
        let Some(f) = &self.session else { return };
        let s = Session { engine: Some(self.now.clone()), assume: self.assume.clone(), file: self.doc.file.clone(), saved: self.doc.saved.clone(), recent: self.doc.recent.clone(), km: self.km, vacuum: self.vacuum, compute: Some(self.compute), paper: self.paper, shown: Some(self.shown.clone()), tracers: self.tracers, done: self.got.as_ref().filter(|g| self.current(g) && !g.old).and_then(|g| g.full.clone()).map(Box::new), by: crate::export::version(), welcome: self.welcome, left_off: self.overview.off.clone(), steerable: self.overview.steer };
        let t = serde_json::to_string_pretty(&s).unwrap_or_default();
        if t != self.remembered { let _ = put(f, &t); self.remembered = t; }
    }
    pub fn say(&mut self, t: impl Into<String>) { self.said = Some(Said { text: t.into(), bad: false, at: Instant::now() }); }
    pub fn complain(&mut self, t: impl Into<String>) { self.said = Some(Said { text: t.into(), bad: true, at: Instant::now() }); }
    /// Put an engine on the controls. The one that was there is an undo away.
    pub fn put_on(&mut self, s: Case, a: Assumptions) {
        self.doc.history.watch(&self.now, false);
        (self.now, self.assume, self.desk.on, self.dirty) = (s, a, false, true);
        self.doc.history.watch(&self.now, false);
        (self.doc.file, self.doc.saved) = (None, None);
    }
    pub fn fresh(&mut self) { self.put_on(start(), Assumptions::default()); }
    pub fn open(&mut self, f: &Path) {
        let what = f.file_name().map_or(String::new(), |n| n.to_string_lossy().into());
        match std::fs::read(f).map_err(|e| format!("it could not be read: {e}")).and_then(|b| case::read(&b)) {
            Ok(Opened::Engine(s, a)) => {
                let plain = f.extension().is_some_and(|e| e == "json") && std::fs::read_to_string(f).is_ok_and(|t| Case::read(&t).is_ok());
                self.put_on(*s, a);
                // Saving goes back into an engine's own file, never into a figure or a result.
                if plain { (self.doc.file, self.doc.saved) = (Some(f.into()), Some(self.now.clone())); }
                self.doc.lately(f);
                self.say(format!("Opened {what}"));
            }
            Ok(Opened::Result(a)) => { self.put_on(a.engine.clone(), a.assume.clone()); self.kept = Some((*a, false)); self.doc.lately(f); self.say(format!("Opened {what}")); }
            Ok(Opened::Runs(v)) => { let id = v[0].id.clone(); for r in v { self.desk.shelf.add(r); } self.desk.on = true; self.desk.choose(&id); self.doc.lately(f); self.say(format!("{what} is now on the list of runs")); }
            Err(e) => { self.doc.recent.retain(|r| r != f || f.exists()); self.complain(format!("{what} was not opened: {e}.")); }
        }
    }
    pub fn save(&mut self) { match self.doc.file.clone() { Some(f) => self.save_to(&f), None => self.ask(Purpose::SaveAs) } }
    fn save_to(&mut self, f: &Path) {
        let f = if f.extension().is_none() { f.with_extension("json") } else { f.into() };
        match put(&f, &case::write(&self.now)) { Ok(()) => { (self.doc.file, self.doc.saved) = (Some(f.clone()), Some(self.now.clone())); self.doc.lately(&f); self.say(format!("Saved {}", f.display())); } Err(e) => self.complain(e) }
    }
    /// Ask which file; the answer comes back through `tick`.
    pub fn ask(&mut self, purpose: Purpose) {
        if self.asked.is_some() { return }
        let (tx, rx) = mpsc::channel();
        let safe = |t: &str| t.chars().map(|c| if c.is_alphanumeric() || " -_.,".contains(c) { c } else { '-' }).collect::<String>();
        let (name, kinds): (String, Vec<&str>) = match &purpose {
            Purpose::Open => (String::new(), vec!["json", "svg", "pdf", "png"]),
            Purpose::SaveAs => (format!("{}.json", safe(self.now.name())), vec!["json"]),
            Purpose::Figure(j) => (format!("{}.{}", safe(&j.name), j.paper.kind.ending()), vec![j.paper.kind.ending()]),
            Purpose::Table(_) => (format!("{}.csv", safe(&self.desk.name())), vec!["csv"]),
        };
        if let Some(f) = self.answers.pop() { let _ = tx.send(Some(f)); } else {
            let folder = self.doc.file.as_ref().and_then(|f| f.parent().map(Path::to_path_buf)).or_else(|| runs::home().parent().map(|p| p.join("engines"))).filter(|p| p.is_dir());
            let open = matches!(purpose, Purpose::Open);
            std::thread::spawn(move || {
                let mut d = rfd::AsyncFileDialog::new().add_filter(if open { "Engines, runs and figures" } else { "File" }, &kinds);
                if let Some(f) = folder { d = d.set_directory(f); }
                let f = if open { bevy::tasks::block_on(d.pick_file()) } else { bevy::tasks::block_on(d.set_file_name(name).save_file()) };
                let _ = tx.send(f.map(|f| f.path().to_path_buf()));
            });
        }
        self.asked = Some(Asked { purpose, answer: Mutex::new(rx) });
    }
    /// Act on an answered file dialog.
    pub fn answered(&mut self) {
        let Some(r) = self.asked.as_ref().map(|a| a.answer.lock().unwrap().try_recv()) else { return };
        let f = match r { Err(mpsc::TryRecvError::Empty) => return, Err(_) => { self.asked = None; self.complain("The file dialog could not be shown."); return } Ok(f) => f };
        let (Some(a), Some(f)) = (self.asked.take(), f) else { return };
        match a.purpose {
            Purpose::Open => self.open(&f),
            Purpose::SaveAs => self.save_to(&f),
            Purpose::Table(t) => match put(&f, &t) { Ok(()) => self.say(format!("Table saved: {}", f.display())), Err(e) => self.complain(e) },
            Purpose::Figure(j) => match j.write(&f) { Ok(()) => { self.say(format!("Figure saved: {}", f.display())); self.shown_file = Some(f); } Err(e) => self.complain(format!("The figure was not saved: {e}.")) },
        }
    }
}
