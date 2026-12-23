//! The list of runs: what to solve, how hard and where, how far each one is, and what came of it.
//! Left the list, right the chosen run, in the middle its chart or the flow inside one of its engines.
use crate::{case::{self, plain, signed, Assumptions, Case, Quantity, Solve, Weight, QUANTITIES}, controls, doc::Purpose, export::{version, Tag}, figure::{self, Bar, Curve, Figure, Hue, Lines, Plane, Space, Tiles}, lab::*, panels::*, view::Frame};
use bevy_egui::egui::{self, Align2, Color32, FontId};
use crucible::{compare::{compare, Comparison, PAIRS}, runs::*};
use std::{path::PathBuf, sync::{atomic::Ordering, mpsc, Arc, Mutex}, time::Instant};

const GOOD: Color32 = Color32::from_rgb(110, 190, 140);
const TEXT: Color32 = Color32::from_gray(190);

/// Where runs are kept: the project's own folder wherever the program is started from.
pub fn home() -> PathBuf {
    let exe = std::env::current_exe().unwrap_or_default();
    exe.ancestors().find(|p| p.join("engines").is_dir() && p.join("crates").is_dir()).map_or(PathBuf::from("runs"), |p| p.join("runs"))
}

/// The flow inside one engine of a finished run.
pub struct Opened { id: String, key: String, pub name: String, pub case: Case, pub frame: Frame, nr: usize, full: usize }
impl Opened {
    pub fn what(&self) -> String { format!("{}, {} cells across{}", self.name, self.nr, if self.nr < self.full { format!(" (its numbers used {})", self.full) } else { String::new() }) }
}
/// One line of the list: its id, its name, what it is, how it stands in words, and its state.
type Listed = (String, String, String, (String, Color32), State);
/// Copies of chosen records, made again only when the list has changed.
type Seen = Option<(u64, Arc<Record>)>;
pub struct Desk {
    pub on: bool,
    /// The chart of all engines in place of the list.
    pub whole: bool,
    pub chart: bool,
    pub shelf: Shelf,
    pub pick: Option<String>,
    /// A second run beside the picked one.
    pub other: Option<String>,
    pub opened: Option<Opened>,
    opening: Wait<Result<Opened, String>>,
    pub quantity: usize,
    /// The chosen step of a sweep or map.
    pub point: Option<String>,
    pub asking: Option<String>,
    unlocked: Option<String>,
    said: Option<String>,
    seen: [Seen; 2],
    /// What a ranking is looked at by, when not by its own goal.
    pub by: Option<Goal>,
    /// The steps and the ranking of a record: they take some work, so they are kept until it changes.
    steps: Option<(Arc<Record>, Arc<Vec<Step>>, Option<bool>)>,
    /// Whether another version of the program searched here in another way.
    pub foreign: bool,
    places: Option<(Arc<Record>, Goal, Arc<Vec<Place>>)>,
    rows: Option<(u64, bool, Arc<Vec<Listed>>)>,
    looked: Instant,
}
impl Default for Desk {
    fn default() -> Self { Self::at(home().join("queue")) }
}
impl Desk {
    pub fn at(folder: PathBuf) -> Self {
        let (shelf, said) = match Shelf::open(&folder) {
            Ok(s) => (s, None),
            Err(e) => { let t = std::env::temp_dir().join("crucible-queue"); (Shelf::open(&t).expect("a folder for temporary files"), Some(format!("Runs cannot be kept in {} ({e}); they go to {} for now.", folder.display(), t.display()))) }
        };
        Self { on: false, whole: false, chart: true, shelf, pick: None, other: None, opened: None, opening: None, quantity: 0, point: None, asking: None, unlocked: None, said, seen: [None, None], by: None, steps: None, foreign: false, places: None, rows: None, looked: Instant::now() }
    }
    /// Keep the runs going. True if a new picture has come in.
    pub fn tick(&mut self) -> bool {
        if self.looked.elapsed().as_secs_f64() > 2. { self.shelf.refresh(); self.looked = Instant::now(); if let Some(p) = self.shelf.take_problems().pop() { self.said = Some(p); } }
        self.shelf.tick();
        let done = self.opening.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
        let Some(r) = done else { return false };
        self.opening = None;
        match r { Ok(o) => { self.opened = Some(o); self.chart = false; true } Err(e) => { self.said = Some(e); false } }
    }
    fn record(&mut self, slot: usize) -> Option<Arc<Record>> {
        let id = (if slot == 0 { &self.pick } else { &self.other }).clone()?;
        let turn = self.shelf.turn();
        if self.seen[slot].as_ref().is_none_or(|(t, r)| *t != turn || r.id != id) { self.seen[slot] = self.shelf.one(&id).map(|r| (turn, Arc::new(r))); }
        self.seen[slot].as_ref().map(|s| s.1.clone())
    }
    pub fn steps(&mut self, r: &Arc<Record>) -> Arc<Vec<Step>> {
        if self.steps.as_ref().is_none_or(|s| !Arc::ptr_eq(&s.0, r)) { let (v, other) = as_solved(r); self.steps = Some((r.clone(), Arc::new(v), if other { None } else { r.searched_out() })); self.foreign = other; }
        self.steps.as_ref().unwrap().1.clone()
    }
    /// Whether a search had stopped getting better when it ended.
    pub fn searched_out(&mut self, r: &Arc<Record>) -> Option<bool> { self.steps(r); self.steps.as_ref().unwrap().2 }
    pub fn places(&mut self, r: &Arc<Record>, g: &Goal) -> Arc<Vec<Place>> {
        if self.places.as_ref().is_none_or(|p| !Arc::ptr_eq(&p.0, r) || p.1 != *g) {
            let mut n = (**r).clone();
            if let Kind::Rank { by, .. } = &mut n.run.kind { *by = g.clone(); }
            self.places = Some((r.clone(), g.clone(), Arc::new(n.ranking())));
        }
        self.places.as_ref().unwrap().2.clone()
    }
    pub fn picked(&mut self) -> Option<Arc<Record>> { self.record(0) }
    /// The picked run's name, for a file.
    pub fn name(&mut self) -> String { self.picked().map_or("runs".into(), |r| r.run.name.clone()) }
    /// Whether there is nothing left to wait for before a picture of the window is taken.
    pub fn settled(&self) -> bool { self.opening.is_none() }
    pub fn choose(&mut self, id: &str) {
        self.whole = false;
        if self.pick.as_deref() == Some(id) { return }
        (self.pick, self.point, self.other, self.asking, self.unlocked, self.chart, self.by) = (Some(id.into()), None, None, None, None, true, None);
    }
    /// Work out the flow inside one engine of a run again, for the picture. The solver always gives the same answer, so nothing needs storing.
    pub fn look_inside(&mut self, r: &Arc<Record>, key: &str) {
        let all = self.steps(r);
        let many = all.len() > 1;
        let Some(s) = all.iter().find(|s| s.key == key).cloned() else { return };
        if self.opened.as_ref().is_some_and(|o| o.id == r.id && o.key == key) { self.chart = false; return }
        let full = r.plan.map_or(24, |p| p.nr);
        // Up to 48 cells across takes seconds; the picture gains nothing from more.
        let nr = full.min(48);
        let (id, key, name) = (r.id.clone(), key.to_string(), if many { format!("{}: {}", r.run.name, s.label) } else { r.run.name.clone() });
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let o = crucible::assess::solve(&s.engine, &s.assume, &Solve { nr, parallel: true, ..Default::default() });
            let _ = tx.send(match o { Ok(o) if o.trouble().is_none() => Ok(Opened { id, key, name, case: s.engine.clone(), frame: Frame::of(&o, 0.), nr, full }), _ => Err("The flow inside this engine could not be drawn.".into()) });
        });
        self.opening = Some(Mutex::new(rx));
    }
}

/// A record's steps with the engines that were really solved. A record keeps the values it found, but works the engines of a search out again,
/// and a later version may search differently. Where the whole answer was kept, its own engine counts; true if any of them differs.
fn as_solved(r: &Record) -> (Vec<Step>, bool) {
    let mut other = false;
    let over: Vec<&str> = match &r.run.kind { Kind::Search { over, .. } => over.iter().map(|s| s.input.as_str()).collect(), Kind::Frontier { along, over, .. } => std::iter::once(along.input.as_str()).chain(over.iter().map(|s| s.input.as_str())).collect(), _ => return (r.steps(), false) };
    let v = r.steps().into_iter().map(|mut s| {
        let Some(e) = r.parts.get(&s.key).and_then(|p| p.full.as_ref()).map(|a| &a.engine) else { return s };
        let near = |k: &&str| match (e.input(k).and_then(|i| i.get(e)), s.engine.input(k).and_then(|i| i.get(&s.engine))) { (Some(a), Some(b)) => (a - b).abs() <= 1e-9 * a.abs().max(b.abs()), (a, b) => a.is_none() && b.is_none() };
        if !over.iter().all(near) { other = true; s.at = over.iter().map(|k| e.input(k).and_then(|i| i.get(e)).unwrap_or(f64::NAN)).collect(); s.engine = e.clone(); }
        s
    }).collect();
    (v, other)
}
/// Put the engine on the controls onto the list.
pub fn add(lab: &mut Lab) {
    let spec = lab.now.clone();
    let n = 1 + lab.desk.shelf.read(|v| v.iter().filter(|r| r.run.engine.name() == spec.name()).count());
    let run = Run { name: if n > 1 { format!("{} {n}", spec.name()) } else { spec.name().to_string() }, engine: spec, assume: lab.assume.clone(), kind: Kind::Engine { band: true }, effort: Effort::Standard, machine: Machine::ThisMac, cores: 0 };
    let r = Record { state: State::Paused, ..Record::new(run) };
    let id = r.id.clone();
    lab.desk.shelf.add(r);
    lab.desk.on = true;
    lab.desk.choose(&id);
}

fn state(r: &Record, held: bool) -> (String, Color32) {
    let (n, all) = r.count();
    let some = |w: &str| if all > 1 && n > 0 { format!("{w}, {n} of {all}") } else { w.into() };
    let bad = r.parts.values().filter(|p| p.trouble.is_some()).count();
    match r.state {
        State::Waiting => (some(if held && r.run.machine == Machine::ThisMac { "held" } else { "waiting" }), DIM),
        State::Running => (some("running"), LINE),
        State::Paused if n == 0 => ("not started".into(), DIM),
        State::Paused => (some("paused"), WARN),
        State::Stopped => (some("stopped"), WARN),
        State::Done if bad > 0 => (format!("done, {bad} without an answer"), WARN),
        State::Done => ("done".into(), GOOD),
    }
}
fn effort(e: &Effort) -> String {
    match e { Effort::Quick => "quick".into(), Effort::Standard => "standard".into(), Effort::Time { seconds } => format!("{} of time", spell(*seconds)), Effort::ByHand { nr, band_nr } => format!("{nr} across{}", if *band_nr > 0 { format!(", {band_nr} for errors") } else { String::new() }) }
}

fn list(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(6.);
    ui.horizontal(|ui| {
        ui.heading("Runs");
        if ui.button("New run").on_hover_text("A run of the engine now on the controls (the Engine tab)").clicked() { add(lab); }
    });
    let d = &mut lab.desk;
    let held = d.shelf.held.load(Ordering::Relaxed);
    if held {
        ui.colored_label(WARN, "The list is held: no waiting run starts on this Mac.");
        if ui.button("Let it go").clicked() { d.shelf.held.store(false, Ordering::Relaxed); }
    } else if ui.button("Hold the list").on_hover_text("Let the present run finish, but start no other on this Mac").clicked() { d.shelf.held.store(true, Ordering::Relaxed); }
    if let Some(t) = &d.said { ui.colored_label(WARN, t); }
    ui.separator();
    // Only words are copied out of the list, not the results.
    let turn = d.shelf.turn();
    if d.rows.as_ref().is_none_or(|r| r.0 != turn || r.1 != held) { d.rows = Some((turn, held, Arc::new(d.shelf.read(|v| v.iter().map(|r| (r.id.clone(), r.run.name.clone(), format!("{}, {}, {}", r.run.kind.name(), effort(&r.run.effort), r.run.machine.name()), state(r, held), r.state)).collect())))); }
    let rows = d.rows.as_ref().unwrap().2.clone();
    if rows.is_empty() { ui.colored_label(DIM, "Nothing here yet. Set an engine under Engine, then press New run."); }
    let last = rows.len().saturating_sub(1);
    for (k, (id, name, what, (word, hue), st)) in rows.iter().cloned().enumerate() {
        let on = d.pick.as_deref() == Some(id.as_str());
        let f = egui::Frame::NONE.fill(if on { Color32::from_gray(52) } else { Color32::from_gray(33) }).corner_radius(4.).inner_margin(7.).show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.horizontal(|ui| {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.add(egui::Label::new(egui::RichText::new(&word).color(hue)).selectable(false));
                    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| ui.add(egui::Label::new(egui::RichText::new(&name).strong()).truncate().selectable(false)));
                });
            });
            ui.add(egui::Label::new(egui::RichText::new(&what).color(DIM)).truncate().selectable(false));
            if let (State::Running, Some(p)) = (st, d.shelf.progress(&id)) {
                ui.add(egui::ProgressBar::new(p.share as f32).desired_height(14.).text(egui::RichText::new(match p.left { Some(l) => format!("{:.0}%, about {} left", 100. * p.share, spell(l)), None => format!("{:.0}%", 100. * p.share) }).size(11.)));
            }
        });
        if f.response.interact(egui::Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand).clicked() { d.choose(&id); }
        if on {
            ui.horizontal(|ui| {
                if ui.add_enabled(k > 0, egui::Button::new("Up").small()).clicked() { d.shelf.shift(&id, false); }
                if ui.add_enabled(k < last, egui::Button::new("Down").small()).clicked() { d.shelf.shift(&id, true); }
                if ui.small_button("Duplicate").clicked() { if let Some(n) = d.shelf.duplicate(&id) { d.choose(&n); } }
                if d.asking.as_deref() != Some(id.as_str()) && ui.small_button("Delete").clicked() { d.asking = Some(id.clone()); }
            });
            if d.asking.as_deref() == Some(id.as_str()) {
                ui.colored_label(WARN, "Delete this run and everything it found? This cannot be undone.");
                ui.horizontal(|ui| {
                    if ui.button("Delete it").clicked() { if let Err(e) = d.shelf.delete(&id) { d.said = Some(e.to_string()); } (d.pick, d.asking) = (None, None); d.chart = true; }
                    if ui.button("Keep it").clicked() { d.asking = None; }
                });
            }
        }
        ui.add_space(3.);
    }
}

fn vary(ui: &mut egui::Ui, salt: &str, v: &mut Vary, s: &Case, most: usize) {
    controls::vary_box(ui, salt, v, s, 230.);
    ui.horizontal(|ui| controls::vary_ends(ui, v, s, most));
}

/// What each kind of run does.
fn what(name: &str) -> &'static str {
    match name {
        "one engine" => "Solve this engine, with or without its error band",
        "sweep" => "Take one input through a range and draw a curve",
        "map" => "Take two inputs through their ranges and color a chart",
        "assumption audit" => "What each simplification that textbooks make would do to the answer",
        "comparison" => "This engine against another, with an error band on the difference",
        "ranking" => "Put several engines in order, and mark those that cannot be told from the best",
        "search" => "Change several inputs at once to find the best engine",
        _ => "Take one input through a range, and find the best shape at each of its values",
    }
}
fn settings(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, run: &mut Run) {
    ui.strong("What to do");
    let here = run.kind.name();
    let pick = |ui: &mut egui::Ui, name: &str, run: &mut Run, make: &dyn Fn(&Run) -> Option<Kind>| if ui.selectable_label(here == name, name).on_hover_text(what(name)).clicked() && here != name { if let Some(k) = make(run) { run.kind = k; } };
    // A sweep starts with the expansion ratio or the magnetic field, or whatever a family lists first; a map with its first two inputs.
    let of = |s: &Case, n: usize| s.input("expansion").or_else(|| s.input("field_t")).or_else(|| s.inputs().next()).and_then(|i| Vary::new(i, s, n));
    let two = |s: &Case| { let mut v = s.inputs().filter_map(|i| Vary::new(i, s, 9)); Some((v.next()?, v.next()?)) };
    egui::ComboBox::from_id_salt("what").width(230.).selected_text(here).show_ui(ui, |ui| {
        pick(ui, "one engine", run, &|_| Some(Kind::Engine { band: true }));
        pick(ui, "sweep", run, &|r| Some(Kind::Sweep { vary: of(&r.engine, 11)?, band: true }));
        pick(ui, "map", run, &|r| two(&r.engine).map(|(x, y)| Kind::Map { x, y }));
        pick(ui, "assumption audit", run, &|_| Some(Kind::Audit));
        pick(ui, "comparison", run, &|r| Some(Kind::Compare { with: Box::new(r.engine.clone()), with_assume: r.assume.clone(), one_injector: None }));
        let pinned = lab.pinned.as_ref().map(|p| p.case.clone());
        pick(ui, Kind::Rank { others: vec![], by: Goal::default() }.name(), run, &|r| { let mut c = pinned.clone().unwrap_or_else(|| lab.now.clone()); if c.name() == r.engine.name() { let t = format!("{} (other)", c.name()); c.rename(t); } Some(Kind::Rank { others: vec![c], by: Goal::default() }) });
        if ui.selectable_label(matches!(run.kind, Kind::Search { .. }), Kind::Search { over: vec![], by: Goal::default(), tries: 0, seeds: vec![] }.name()).on_hover_text(what("search")).clicked() && !matches!(run.kind, Kind::Search { .. }) { if let Some((c, k)) = crate::rank::search(run) { (run.engine, run.kind) = (c, k); } }
        if ui.selectable_label(here == "best shapes", "best shapes").on_hover_text(what("best shapes")).clicked() && here != "best shapes" { if let Some((c, k)) = crate::rank::best_at(&run.engine, None) { (run.engine, run.kind) = (c, k); } }
    });
    let s = run.engine.clone();
    match &mut run.kind {
        Kind::Engine { band } => { ui.checkbox(band, "with its error band"); }
        Kind::Sweep { vary: v, band } => { vary(ui, "sweep", v, &s, 200); ui.checkbox(band, "with an error band at every point (several times the work)"); }
        Kind::Map { x, y } => { ui.colored_label(DIM, "across"); vary(ui, "x", x, &s, 50); ui.colored_label(DIM, "upward"); vary(ui, "y", y, &s, 50); }
        Kind::Rank { others, by } => crate::rank::rank_settings(ui, lab, r, others, by),
        Kind::Search { over, by, tries, seeds } => crate::rank::search_settings(ui, &s, over, by, tries, seeds),
        Kind::Frontier { along, over, by, tries, seeds } => {
            ui.colored_label(DIM, "at each value of");
            vary(ui, "along", along, &s, 50);
            crate::rank::search_settings(ui, &s, over, by, tries, seeds);
        }
        Kind::Audit => { ui.colored_label(DIM, "Starts from the textbook case and puts the real effects back one by one, then swaps each assumption alone."); }
        Kind::Compare { with, with_assume, one_injector } => {
            ui.label("against");
            let others: Vec<(String, Case, Assumptions)> = lab.desk.shelf.read(|v| v.iter().filter(|o| o.id != r.id).map(|o| (o.run.name.clone(), o.run.engine.clone(), o.run.assume.clone())).collect());
            egui::ComboBox::from_id_salt("with").width(230.).selected_text(with.name()).show_ui(ui, |ui| {
                if ui.selectable_label(false, "the engine on the controls").clicked() { let mut n = lab.now.clone(); if n.name() == s.name() { let t = format!("{} (other)", n.name()); n.rename(t); } (**with, *with_assume) = (n, lab.assume.clone()); }
                for (name, mut c, a) in others { if ui.selectable_label(false, format!("the engine of {name}")).clicked() { c.rename(name); (**with, *with_assume) = (c, a); } }
            });
            ui.colored_label(DIM, case::line(with));
            ui.horizontal(|ui| { ui.label("injectors:"); for (v, n, h) in [(None, "by type", "The same if both are of one type or class"), (Some(true), "the same", "One unknown stands behind both, so most of it cancels"), (Some(false), "different", "Each has its own unknown")] { ui.selectable_value(one_injector, v, n).on_hover_text(h); } });
        }
    }
    ui.add_space(4.);
    let simple = run.assume.simplified(&run.engine);
    egui::CollapsingHeader::new(if simple.is_empty() { "Physics: the full model".to_string() } else { format!("Physics: {} simplified", simple.len()) }).id_salt("physics").default_open(!simple.is_empty()).show(ui, |ui| {
        controls::physics(ui, &s, &mut run.assume);
    });
    ui.add_space(4.);
    ui.strong("How hard, and where");
    ui.horizontal(|ui| {
        let e = &mut run.effort;
        if ui.selectable_label(*e == Effort::Quick, "Quick").on_hover_text("16 cells across, 12 for the error runs").clicked() { *e = Effort::Quick; }
        if ui.selectable_label(*e == Effort::Standard, "Standard").on_hover_text("48 cells across, 24 for the error runs: about five times the work").clicked() { *e = Effort::Standard; }
        if ui.selectable_label(matches!(e, Effort::Time { .. }), "By time").on_hover_text("The finest grids that fit the time you give the whole run").clicked() && !matches!(e, Effort::Time { .. }) { *e = Effort::Time { seconds: 300. }; }
        if ui.selectable_label(matches!(e, Effort::ByHand { .. }), "By hand").clicked() && !matches!(e, Effort::ByHand { .. }) { *e = Effort::ByHand { nr: 32, band_nr: 16 }; }
    });
    ui.spacing_mut().slider_width = 150.;
    let banded = run.band();
    match &mut run.effort {
        Effort::Time { seconds } => { ui.add(egui::Slider::new(seconds, 5.0..=43200.).logarithmic(true).text("time").custom_formatter(|v, _| spell(v))); }
        Effort::ByHand { nr, band_nr } => {
            ui.add(egui::Slider::new(nr, 8..=128).step_by(4.).text("cells across"));
            if banded { ui.add(egui::Slider::new(band_nr, 0..=64).step_by(4.).text("for the error runs")); }
            *band_nr = (*band_nr).min(*nr);
            if *band_nr > 0 { *band_nr = (*band_nr).max(8); }
        }
        _ => {}
    }
    ui.horizontal(|ui| { ui.label("on"); for m in Machine::ALL { if ui.selectable_label(run.machine == m, m.name()).clicked() { (run.machine, run.cores) = (m, 0); } } });
    let most = match run.machine { Machine::ThisMac => std::thread::available_parallelism().map_or(4, |n| n.get()), Machine::Backhouse => crucible::away::CORES };
    let mut c = run.cores();
    if ui.add(egui::Slider::new(&mut c, 1..=most).text("processor cores")).changed() { run.cores = c; }
}

fn detail(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(6.);
    let Some(r) = lab.desk.picked() else { ui.colored_label(DIM, "Pick a run on the left, or make a new one."); return };
    let live = r.state == State::Running;
    let mut name = r.run.name.clone();
    if ui.add(egui::TextEdit::singleline(&mut name).font(egui::TextStyle::Heading).desired_width(f32::INFINITY)).on_hover_text("The run's name: click to change it").changed() { lab.desk.shelf.change(&r.id, |r| r.run.name = name.clone()); }
    ui.colored_label(DIM, case::line(&r.run.engine));
    crate::results::level(ui, &r.run.engine);
    let (word, hue) = state(&r, lab.desk.shelf.held.load(Ordering::Relaxed));
    let steps = lab.desk.steps(&r);
    let n = steps.iter().filter(|s| r.parts.contains_key(&s.key)).count();
    let all = if n == steps.len() { n } else if let Kind::Search { .. } | Kind::Frontier { .. } = r.run.kind { r.run.size().max(steps.len()) } else { steps.len() };
    ui.horizontal(|ui| {
        ui.colored_label(hue, word);
        if r.seconds > 0. { ui.colored_label(DIM, format!("{} spent{}", spell(r.seconds), r.plan.map_or(String::new(), |p| format!(", {} cells across", p.nr)))); }
    });
    if let Some(t) = &r.trouble { ui.colored_label(WARN, t); }
    let check = r.run.engine.check().and_then(|_| r.run.check());
    ui.horizontal(|ui| {
        let s = &lab.desk.shelf;
        match r.state {
            State::Running | State::Waiting => {
                if r.state == State::Waiting && ui.button("Start now").on_hover_text("As soon as the run before it is finished, even while the list is held").clicked() { s.proceed(&r.id); }
                if ui.button("Pause").on_hover_text("Set it aside, keep what is finished, and go on later from there").clicked() { s.pause(&r.id); }
                if ui.button("Stop").on_hover_text("End it. What is finished stays to look at").clicked() { s.stop(&r.id); }
            }
            State::Paused => {
                if ui.add_enabled(check.is_ok(), egui::Button::new(if n > 0 { "Go on" } else { "Start" })).clicked() { s.proceed(&r.id); }
                if n > 0 && ui.button("Stop").clicked() { s.stop(&r.id); }
            }
            State::Stopped | State::Done => if ui.add_enabled(check.is_ok(), egui::Button::new("Run again")).on_hover_text("From the beginning").clicked() { s.proceed(&r.id); },
        }
        if ui.button("Put on the controls").on_hover_text("Bring this engine to the Engine tab").clicked() { lab.put_on(r.run.engine.clone(), r.run.assume.clone()); }
        if n > 0 && ui.button("Save table...").on_hover_text("Everything found so far, for a spreadsheet").clicked() { lab.ask(Purpose::Table(r.csv())); }
    });
    if let Err(e) = &check { ui.colored_label(WARN, format!("This cannot be run: {e}.")); }
    ui.separator();
    let open = n == 0 || lab.desk.unlocked.as_deref() == Some(r.id.as_str());
    if live || !open {
        ui.colored_label(DIM, format!("{}; {}; {} on {} cores", if r.run.assume.is_best() { "Full model".to_string() } else { r.run.assume.simplified(&r.run.engine).join(", ") }, effort(&r.run.effort), r.run.machine.name(), r.run.cores()));
        if !live && ui.button("Change the settings").on_hover_text("Finished points that no longer hold are dropped; to keep them, duplicate the run first").clicked() { lab.desk.unlocked = Some(r.id.clone()); }
    } else {
        let mut run = r.run.clone();
        if n > 0 { ui.colored_label(WARN, "A change drops the finished points that no longer hold."); }
        if ui.button("Use the engine on the controls").on_hover_text(case::line(&lab.now)).clicked() { (run.engine, run.assume) = (lab.now.clone(), lab.assume.clone()); }
        settings(ui, lab, &r, &mut run);
        if run != r.run { lab.desk.shelf.change(&r.id, |r| r.edit(run)); }
    }
    ui.separator();
    if n == 0 { ui.colored_label(DIM, if all > 1 { format!("{all} engines to solve.") } else { "Nothing found yet.".into() }); return }
    results(ui, lab, &r);
}

fn numbers(ui: &mut egui::Ui, p: &Part, wide: bool) {
    for q in QUANTITIES {
        let Some(v) = p.values.get(q.key) else { continue };
        let ((f, u), w) = (case::fitting(q, v[0]), v[2] - v[1]);
        let [mid, lo, hi] = v.map(|x| case::rounded(f * x, f * w));
        let side = if wide && lo != hi { format!("{lo} to {hi}") } else { String::new() };
        crate::results::row(ui, q.name, q.meaning, format!("{mid} {u}"), side.clone(), DIM, side);
    }
}
/// An engine of a run under a name that says which one it is.
fn called(s: &Step) -> Case { let mut c = s.engine.clone(); if !s.at.is_empty() && s.key != "a" && s.key != "b" && !s.key.starts_with("best ") { c.rename(format!("{}, {}", s.engine.name(), s.label.to_lowercase())); } c }
fn results(ui: &mut egui::Ui, lab: &mut Lab, r: &Arc<Record>) {
    let wide = r.run.band();
    let steps = lab.desk.steps(r);
    let found: Vec<(&Step, &Part)> = steps.iter().filter_map(|s| Some((s, r.parts.get(&s.key)?))).collect();
    // What a sweep or map found at the chosen point; one engine speaks for itself, and so does the best of many.
    let key = lab.desk.point.clone().or_else(|| match &r.run.kind {
        Kind::Engine { .. } | Kind::Compare { .. } => Some(found[0].0.key.clone()),
        Kind::Rank { by, .. } => { let g = lab.desk.by.clone().unwrap_or_else(|| by.clone()); lab.desk.places(r, &g).first().map(|p| p.key.clone()) }
        Kind::Search { by, .. } => if r.parts.contains_key("a") { Some("a".into()) } else { crate::rank::top(r, &steps, by).map(|s| s.key.clone()) },
        _ => None,
    });
    let pair = matches!(r.run.kind, Kind::Compare { .. }) || r.parts.contains_key("a");
    match key.and_then(|k| found.iter().find(|(s, _)| s.key == k)) {
        Some((s, p)) => {
            if pair { for (s, _) in found.iter().filter(|f| ["a", "b"].contains(&f.0.key.as_str())) { if ui.add(egui::Button::selectable(lab.desk.point.as_deref().unwrap_or("a") == s.key, &s.label).truncate()).clicked() { lab.desk.point = Some(s.key.clone()); } } } else { ui.strong(&s.label); }
            if let Some(t) = &p.trouble { ui.colored_label(WARN, format!("No answer: {t}.")); }
            numbers(ui, p, wide);
            ui.horizontal(|ui| {
                if lab.desk.opening.is_some() { ui.spinner(); ui.label("drawing the flow..."); }
                else if p.trouble.is_none() {
                    for (flat, n) in [(true, "See the flow, 2D"), (false, "See the slice")] { if ui.button(n).clicked() { lab.flat = flat; lab.dirty = true; lab.desk.look_inside(r, &s.key); } }
                    if (!s.at.is_empty() || matches!(r.run.kind, Kind::Rank { .. })) && ui.button("Put on the controls").on_hover_text("Bring this engine to the Engine tab").clicked() { lab.put_on(called(s), s.assume.clone()); }
                }
            });
            if let Some(a) = &p.full { for n in &a.notes { ui.colored_label(match n.weight { Weight::Wrong => Color32::from_rgb(255, 140, 110), Weight::Untested => WARN, _ => DIM }, capital(&n.text)); } }
        }
        None if matches!(r.run.kind, Kind::Sweep { .. } | Kind::Map { .. } | Kind::Frontier { .. }) => { ui.colored_label(DIM, "Click a point in the chart to read it and to see the flow inside that engine."); if let Some(t) = apart(r) { ui.colored_label(DIM, t); } }
        None => {}
    }
    if let (Kind::Sweep { .. }, 2..=200) = (&r.run.kind, found.len()) { if ui.button("Rank these points").on_hover_text("Solve each of them with its error band and put them in order, with those that cannot be told from the best marked").clicked() {
        let v = found.iter().filter(|f| f.1.trouble.is_none()).map(|f| called(f.0)).collect::<Vec<_>>();
        if v.len() > 1 { crate::rank::these(lab, format!("Ranking: {}", r.run.name), v, r.run.assume.clone()); }
        return
    } }
    // Two finished runs side by side: sweeps over the same input share a chart, single engines are compared.
    let fits = |o: &Record| o.id != r.id && match (&r.run.kind, &o.run.kind) { (Kind::Sweep { vary: a, .. }, Kind::Sweep { vary: b, .. }) => a.input == b.input && !o.parts.is_empty(), (Kind::Engine { .. } | Kind::Compare { .. }, Kind::Engine { .. } | Kind::Compare { .. }) => o.assessment().is_some(), _ => false };
    let others: Vec<(String, String)> = lab.desk.shelf.read(|v| v.iter().filter(|o| fits(o)).map(|o| (o.id.clone(), o.run.name.clone())).collect());
    if !others.is_empty() && !matches!(r.run.kind, Kind::Compare { .. }) {
        ui.separator();
        ui.strong("Compare with another run");
        let d = &mut lab.desk;
        let now = d.other.as_ref().and_then(|o| others.iter().find(|x| x.0 == *o)).map_or("none", |x| &x.1);
        egui::ComboBox::from_id_salt("other").width(230.).selected_text(now).show_ui(ui, |ui| {
            if ui.selectable_label(d.other.is_none(), "none").clicked() { d.other = None; }
            for (id, n) in &others { if ui.selectable_label(d.other.as_ref() == Some(id), n).clicked() { (d.other, d.chart) = (Some(id.clone()), true); } }
        });
        if d.other.is_some() && matches!(r.run.kind, Kind::Sweep { band: true, .. }) { ui.colored_label(DIM, "Each band is for that engine alone. Much of what widens them is shared, so the difference is known better than they suggest: a comparison run gives its own band."); }
    }
}

// The middle of the window.

/// What stands behind a run's results.
pub fn tag(r: &Record) -> Tag {
    let what = match &r.run.kind { Kind::Sweep { vary, .. } => format!("{} from {} to {} in {} points; ", r.run.engine.input(&vary.input).map_or("", |i| i.name).to_lowercase(), plain(vary.from), plain(vary.to), vary.points), Kind::Compare { with, .. } => format!("against {} ({}); ", with.name(), case::line(with)), Kind::Audit => "assumption audit; ".into(), Kind::Rank { others, .. } => format!("ranked with {} others; ", others.len()), Kind::Search { over, tries, .. } => format!("search over {} inputs, at most {tries} tries; ", over.len()), _ => String::new() };
    let simple = r.run.assume.simplified(&r.run.engine);
    Tag { name: r.run.name.clone(), settings: format!("{}; {}; {what}{}{}", case::line(&r.run.engine), r.run.engine.family().level().name(), r.plan.map_or(String::new(), |p| format!("steady solver on {} cells across{}", p.nr, if p.band_nr > 0 { format!(", error runs on {}", p.band_nr) } else { String::new() })), if simple.is_empty() { String::new() } else { format!("; simplified: {}", simple.join(", ")) }), version: version(), engine: case::write(&r.run.engine) }
}
/// Paint a chart over the whole room and hand back its response and the way from values to places.
fn chart(ui: &mut egui::Ui, make: impl Fn(&Space) -> (Figure, Plane)) -> (egui::Response, impl Fn(f64, f64) -> egui::Pos2) {
    let (area, resp) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click());
    let (f, p) = make(&Space::screen(area.size()));
    f.paint(ui.painter(), area.min);
    (resp, move |x, y| { let q = p.at(x, y); area.min + egui::vec2(q[0], q[1]) })
}

fn center(ui: &mut egui::Ui, lab: &mut Lab) {
    let Some(r) = lab.desk.picked() else {
        ui.centered_and_justified(|ui| ui.colored_label(DIM, "A run is one job: solving an engine with its error band, taking an input through a range,\ncomparing or ranking engines, or searching for the best one."));
        return;
    };
    let other = lab.desk.record(1);
    if let (Kind::Engine { .. }, Some(o)) = (&r.run.kind, &other) {
        match (r.assessment(), o.assessment()) { (Some(a), Some(b)) => match compare(a, b, None) { Ok(mut c) => { if c.a == "A" || c.b == "B" { (c.a, c.b) = (r.run.name.clone(), o.run.name.clone()); } versus(ui, lab, tag(&r), &c) } Err(e) => { ui.colored_label(WARN, e); } }, _ => { ui.colored_label(DIM, "Both runs must be finished."); } }
        return;
    }
    match &r.run.kind {
        Kind::Sweep { vary, band } => sweep(ui, lab, &r, other.as_deref(), vary, *band),
        Kind::Map { x, y } => map(ui, lab, &r, x, y),
        Kind::Rank { .. } => crate::rank::ranking(ui, lab, &r),
        Kind::Search { .. } => crate::rank::searching(ui, lab, &r),
        Kind::Frontier { .. } => crate::rank::frontier(ui, lab, &r),
        Kind::Audit => audit(ui, lab, &r),
        Kind::Compare { .. } => match r.comparison() { Some(Ok(c)) => versus(ui, lab, tag(&r), &c), Some(Err(e)) => { ui.colored_label(WARN, e); } None => empty(ui, &r) },
        Kind::Engine { .. } => match r.parts.get("engine") { Some(p) => causes(ui, lab, &r, p), None => empty(ui, &r) },
    }
}
pub fn empty(ui: &mut egui::Ui, r: &Record) { ui.centered_and_justified(|ui| ui.colored_label(DIM, match r.state { State::Running => "Working on it...", State::Waiting => "Waiting for its turn.", _ => "Not started yet. Set it up on the right, then press Start." })); }
/// Choose what a chart shows.
fn quantity(ui: &mut egui::Ui, lab: &mut Lab, r: &Record) {
    let has = |k: &str| r.parts.values().any(|p| p.values.contains_key(k));
    if !has(QUANTITIES[lab.desk.quantity].key) { lab.desk.quantity = 0; }
    egui::ComboBox::from_id_salt("quantity").width(200.).selected_text(QUANTITIES[lab.desk.quantity].name).show_ui(ui, |ui| for (k, q) in QUANTITIES.iter().enumerate() { if has(q.key) { ui.selectable_value(&mut lab.desk.quantity, k, q.name); } });
}
/// An input's name and unit, for an axis.
fn label(c: &Case, key: &str) -> String { c.input(key).map_or(key.into(), |i| i.label()) }
/// A sweep's points as (key, x, [value, low, high]).
fn points(r: &Record, q: &Quantity) -> Vec<(String, f64, [f64; 3])> {
    let mut p: Vec<_> = r.found().iter().filter_map(|(s, p)| Some((s.key.clone(), s.at[0], p.values.get(q.key)?.map(|x| q.shown.0 * x)))).collect();
    p.sort_by(|a, b| a.1.total_cmp(&b.1));
    p
}
/// Differences in a quantity, as shown, below which two points of a run cannot be told apart. Between shapes that is what 40 tests of nozzle
/// pairs missed (`compare` books the same); between anything else on one grid, only the digits shown.
fn close(r: &Record, q: &Quantity, over: &[&Vary]) -> f64 {
    let most = |k: &str| r.parts.values().filter_map(|p| p.central(k)).fold(0f64, |a, v| a.max(v.abs()));
    let shape = |c: &Case| c.gas().map(|s| (s.shape.nozzle.clone(), s.shape.expansion));
    let bends = |v: &&Vary| r.run.engine.input(&v.input).is_some_and(|i| { let at = |x| { let mut c = r.run.engine.clone(); i.set(&mut c, x); shape(&c) }; at(v.from) != at(v.to) });
    let missed = if !over.iter().any(bends) { 0. } else { match q.key { "isp_vac" | "isp_sea_level" => PAIRS * most("isp_vac"), "thrust_vac" | "thrust_sea_level" => PAIRS * most("thrust_vac"), "efficiency" | "efficiency_steerable" => 2. * PAIRS * most(q.key), _ => 0. } };
    q.shown.0 * missed.max(2e-4 * most(q.key))
}
/// Why some points of a run count as equal.
fn apart(r: &Record) -> Option<String> {
    let over: Vec<&Vary> = match &r.run.kind { Kind::Sweep { vary, .. } => vec![vary], Kind::Map { x, y } => vec![x, y], _ => return None };
    let q = &QUANTITIES[0];
    let c = close(r, q, &over);
    (c > 3e-4 * q.shown.0 * r.parts.values().filter_map(|p| p.central(q.key)).fold(0., f64::max)).then(|| format!("Shapes closer than {c:.1} s are called equal: differences between tested nozzles were off by up to {:.1}% of thrust.", 100. * PAIRS))
}
/// Where a sweep is highest, and how far around that it could as well be; or that nothing stands out.
fn best(p: &[(String, f64, [f64; 3])], close: f64, unit: &str) -> Option<(Option<(f64, f64)>, String)> {
    let k = (0..p.len()).max_by(|a, b| p[*a].2[0].total_cmp(&p[*b].2[0])).filter(|_| p.len() > 1)?;
    let top = p[k].2[0];
    let same = |i: &usize| top - p[*i].2[0] <= close;
    if (0..p.len()).all(|i| same(&i)) { return Some((None, figure::FLAT.into())) }
    let (a, b) = ((0..k).rev().take_while(same).last().unwrap_or(k), (k + 1..p.len()).take_while(same).last().unwrap_or(k));
    let near = if a < b { format!("; {} to {} is too close to call", plain(p[a].1), plain(p[b].1)) } else { String::new() };
    Some((Some((p[k].1, top)), format!("highest {} {unit} at {}{near}", case::four(top), plain(p[k].1))))
}
fn sweep_lines(r: &Record, other: Option<&Record>, v: &Vary, q: &Quantity, picked: Option<&str>) -> Option<Lines> {
    let mine = points(r, q);
    if mine.is_empty() { return None }
    let of = |r: &Record, p: Vec<(String, f64, [f64; 3])>, hue| Curve { name: r.run.name.clone(), hue, band: matches!(r.run.kind, Kind::Sweep { band: true, .. }), dots: true, at: p.into_iter().map(|p| (p.1, p.2)).collect() };
    let best = best(&mine, close(r, q, &[v]), q.shown.1);
    let picked = picked.and_then(|k| mine.iter().find(|m| m.0 == k)).map(|m| (m.1, m.2[0]));
    let curves = std::iter::once(of(r, mine, Hue::First)).chain(other.map(|o| of(o, points(o, q), Hue::Second)).filter(|c| !c.at.is_empty())).collect();
    Some(Lines { x: label(&r.run.engine, &v.input), y: if q.shown.1.is_empty() { q.name.into() } else { format!("{} ({})", q.name, q.shown.1) }, curves, best, gaps: r.found().iter().filter(|f| f.1.trouble.is_some()).map(|f| f.0.at[0]).collect(), picked, span: Some((v.from, v.to)), ..Default::default() })
}
fn sweep(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, other: Option<&Record>, v: &Vary, band: bool) {
    let mut l = None;
    ui.horizontal(|ui| {
        quantity(ui, lab, r);
        l = sweep_lines(r, other, v, &QUANTITIES[lab.desk.quantity], lab.desk.point.as_deref());
        // On paper nothing is picked.
        if let Some(l) = &l { let l = Lines { picked: None, ..l.clone() }; saver(ui, lab, QUANTITIES[lab.desk.quantity].name, tag(r), |s, _| figure::lines(s, &l).0); }
    });
    let Some(l) = l else { empty(ui, r); return };
    let (resp, at) = chart(ui, |s| figure::lines(s, &l));
    let Some(h) = resp.hover_pos() else { return };
    for (st, part) in r.found() { if let Some(t) = &part.trouble {
        if (at(st.at[0], 0.).x - h.x).abs() < 8. && resp.rect.bottom() - h.y < 80. { if resp.clicked() { lab.desk.point = Some(st.key.clone()); } resp.on_hover_text(format!("{}\nno answer: {t}", st.label)); return }
    } }
    let mine = points(r, &QUANTITIES[lab.desk.quantity]);
    let q = mine.iter().min_by(|a, b| (at(a.1, 0.).x - h.x).abs().total_cmp(&(at(b.1, 0.).x - h.x).abs())).unwrap();
    if resp.clicked() { lab.desk.point = Some(q.0.clone()); }
    resp.on_hover_text(format!("{} {}\n{} {}{}", r.run.engine.input(&v.input).map_or("", |i| i.name), plain(q.1), plain(q.2[0]), QUANTITIES[lab.desk.quantity].shown.1, if band { format!("\nbetween {} and {}", plain(q.2[1]), plain(q.2[2])) } else { String::new() }));
}
/// One input of the engine on the controls taken through a range, beside the last sweep that did so. It is a run like any other.
pub fn varied(ui: &mut egui::Ui, lab: &mut Lab) {
    let r = lab.varied.as_ref().and_then(|id| lab.desk.shelf.one(id));
    let mut l = None;
    let room = ui.available_rect_before_wrap();
    let left = egui::Rect::from_min_size(room.min, egui::vec2(262., room.height()));
    ui.scope_builder(egui::UiBuilder::new().max_rect(left), |ui| {
        let mut v = lab.vary_now();
        controls::vary_box(ui, "vary", &mut v, &lab.now, 250.);
        ui.horizontal(|ui| controls::vary_ends(ui, &mut v, &lab.now, 60));
        lab.vary = Some(v);
        let going = r.as_ref().is_some_and(|r| matches!(r.state, State::Running | State::Waiting));
        ui.horizontal(|ui| {
            if ui.add_enabled(!going, egui::Button::new("Run it")).on_hover_text("Goes on the list of runs and starts at once").clicked() { lab.sweep(); }
            ui.checkbox(&mut lab.vary_band, "error bands").on_hover_text("Several times the work");
            if going { ui.spinner(); }
        });
        let Some(r) = &r else { return };
        ui.separator();
        quantity(ui, lab, r);
        if let Kind::Sweep { vary, .. } = &r.run.kind { l = sweep_lines(r, None, vary, &QUANTITIES[lab.desk.quantity], None).map(|l| (l, vary.clone())); }
        ui.horizontal(|ui| {
            if let Some((l, _)) = &l { saver(ui, lab, QUANTITIES[lab.desk.quantity].name, tag(r), |s, _| figure::lines(s, l).0); }
            if ui.button("Open under Runs").clicked() { lab.desk.choose(&r.id); lab.desk.on = true; }
        });
        if let Some(t) = &r.trouble { ui.colored_label(WARN, t); }
    });
    let right = egui::Rect::from_min_max(egui::pos2(left.right() + 10., room.top()), room.max);
    ui.scope_builder(egui::UiBuilder::new().max_rect(right), |ui| {
        let (Some(r), Some((l, vary))) = (&r, l) else { ui.centered_and_justified(|ui| ui.colored_label(DIM, if r.is_some() { "Working on it..." } else { "Choose an input and its range, then press Run it." })); return };
        let old = r.run.engine != lab.now;
        if old { ui.colored_label(DIM, "Around the engine you had before:"); }
        let (resp, at) = chart(ui, |s| figure::lines(&Space { font: 11.5, ..*s }, &l));
        let mine = points(r, &QUANTITIES[lab.desk.quantity]);
        if let Some(q) = resp.hover_pos().and_then(|h| mine.into_iter().min_by(|a, b| (at(a.1, 0.).x - h.x).abs().total_cmp(&(at(b.1, 0.).x - h.x).abs()))) {
            let Some(i) = r.run.engine.input(&vary.input) else { return };
            if resp.clicked() && !old { i.set(&mut lab.now, q.1); }
            resp.on_hover_text(format!("{} {}\n{} {}{}", i.name, plain(q.1), plain(q.2[0]), QUANTITIES[lab.desk.quantity].shown.1, if old { "" } else { "\nClick to give the engine this value" }));
        }
    });
}

fn map(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, x: &Vary, y: &Vary) {
    let found = r.found();
    let place = |v: &Vary, a: f64| ((a - v.from) / (v.to - v.from) * (v.points - 1) as f64).round() as usize;
    let of = |s: &Step| (place(x, s.at[0]), place(y, s.at[1]));
    let mut t = Tiles::default();
    ui.horizontal(|ui| {
        quantity(ui, lab, r);
        let q = &QUANTITIES[lab.desk.quantity];
        t = Tiles { x: label(&r.run.engine, &x.input), y: label(&r.run.engine, &y.input), name: q.name.into(), unit: q.shown.1.into(), nx: (0..x.points).map(|k| x.value(k)).collect(), ny: (0..y.points).map(|k| y.value(k)).collect(), at: found.iter().filter_map(|(s, p)| Some((of(s), q.shown.0 * p.central(q.key)?))).collect(), picked: None, close: close(r, q, &[x, y]) };
        if !t.at.is_empty() { saver(ui, lab, q.name, tag(r), |s, _| figure::map(s, &t).0); }
    });
    if t.at.is_empty() { empty(ui, r); return }
    t.picked = lab.desk.point.as_ref().and_then(|k| found.iter().find(|f| f.0.key == *k)).map(|f| of(&f.0));
    let (resp, at) = chart(ui, |s| figure::map(s, &t));
    let Some(h) = resp.hover_pos() else { return };
    let q = &QUANTITIES[lab.desk.quantity];
    let (dx, dy) = ((at(x.value(1), y.from).x - at(x.from, y.from).x).abs() * 0.5, (at(x.from, y.value(1)).y - at(x.from, y.from).y).abs() * 0.5);
    if let Some((s, p)) = found.iter().find(|(s, _)| { let c = at(s.at[0], s.at[1]); (c.x - h.x).abs() <= dx && (c.y - h.y).abs() <= dy }) {
        if resp.clicked() { lab.desk.point = Some(s.key.clone()); }
        resp.on_hover_text(match (p.central(q.key), &p.trouble) { (Some(v), _) => format!("{} {}\n{} {}\n{} {}", t.x, plain(s.at[0]), t.y, plain(s.at[1]), plain(q.shown.0 * v), q.shown.1), (_, Some(t)) => format!("{}\nno answer: {t}", s.label), _ => s.label.clone() });
    }
}

/// The widest first.
fn sorted(mut v: Vec<Bar>) -> Vec<Bar> { v.sort_by(|a, b| (b.to - b.from).abs().total_cmp(&(a.to - a.from).abs())); v }
/// Headed groups of bars on one page, with the button that saves them all.
fn sheet(ui: &mut egui::Ui, lab: &mut Lab, what: &str, t: Tag, parts: &[(String, Vec<Bar>, bool)]) {
    let make = |s: &Space| figure::stack(s, parts.iter().map(|(n, b, stairs)| (n.clone(), figure::bars(s, b, *stairs))).collect());
    ui.horizontal(|ui| saver(ui, lab, what, t, |s, _| make(s)));
    ui.add_space(6.);
    crate::results::draw(ui, make);
}
/// One engine: what makes its numbers uncertain.
fn causes(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, p: &Part) {
    let Some(a) = &p.full else { if let Some(t) = &p.trouble { ui.colored_label(WARN, format!("No answer: {t}.")); } return };
    egui::ScrollArea::vertical().show(ui, |ui| {
        let Some(b) = a.bands.get("isp_vac") else { return };
        ui.heading({ let of = |v: f64| if v < 1e4 { secs(v) } else { case::rounded(v, b.hi() - b.lo()) }; format!("Specific impulse in vacuum {} s, between {} and {} s", of(b.central), of(b.lo()), of(b.hi())) });
        if let Some(i) = a.get("ideal_isp") { ui.label(format!("A perfect engine would give {i:.1} s.")); }
        ui.add_space(8.);
        let s = b.sources.iter().map(|s| Bar { name: capital(&s.name), from: s.low_end, to: s.high_end, hue: if s.class == "input" { Hue::Second } else { Hue::First }, text: format!("{} {}", signed(s.low_end), signed(s.high_end)) }).collect();
        sheet(ui, lab, "uncertainty and energy", tag(r), &[("What makes the specific impulse uncertain (s)".into(), sorted(s), false), ("Where the energy goes (% of what the supplies carry)".into(), case::energy(&a.ledger), false)]);
    });
}

fn secs(v: f64) -> String { if v < 1e4 { format!("{v:.1}") } else { case::grouped(v) } }
fn audit(ui: &mut egui::Ui, lab: &mut Lab, r: &Record) {
    let (up, swap) = r.audit();
    if up.is_empty() { empty(ui, r); return }
    egui::ScrollArea::vertical().show(ui, |ui| {
        let end = up.last().unwrap().1;
        ui.heading(format!("A textbook gives {} s. {} gives {} s.", secs(up[0].1), if r.run.assume.is_best() { "The full model" } else { "This run's own set of assumptions" }, secs(end)));
        ui.add_space(8.);
        let steps = up.iter().enumerate().map(|(k, (n, v, d))| Bar { name: n.clone(), from: if k == 0 { 0. } else { v - d }, to: *v, hue: if k == 0 { Hue::Second } else if *d < 0. { Hue::Loss } else { Hue::Good }, text: if k == 0 { secs(*v) } else { format!("{}   {}", signed(*d), secs(*v)) } }).collect();
        let mut parts = vec![("From the textbook case, one real effect at a time (seconds of specific impulse)".to_string(), steps, true)];
        if !swap.is_empty() { parts.push(("The same model with one assumption swapped (change in seconds)".into(), swap.iter().map(|(n, d)| Bar { name: n.clone(), from: 0., to: *d, hue: Hue::Second, text: signed(*d) }).collect(), false)); }
        sheet(ui, lab, "assumptions", tag(r), &parts);
        ui.add_space(8.);
        for (s, p) in r.found() { if let Some(t) = &p.trouble { ui.colored_label(WARN, format!("No answer for \"{}\": {t}.", s.label)); } }
        ui.colored_label(DIM, if swap.is_empty() { "The second part appears when every step above is finished." } else { "A bar to the right means that this assumption makes the engine look better than the run's own model says it is." });
    });
}

fn versus(ui: &mut egui::Ui, lab: &mut Lab, t: Tag, c: &Comparison) { egui::ScrollArea::vertical().show(ui, |ui| against(ui, lab, t, c, None)); }
/// One engine against another: the numbers of both, the differences with their bands, and what stands behind those.
pub fn against(ui: &mut egui::Ui, lab: &mut Lab, t: Tag, c: &Comparison, called: Option<[&str; 2]>) {
    {
        let headed = called.is_none();
        let [a, b] = called.unwrap_or([&c.a, &c.b]);
        if headed { ui.heading(format!("{} against {}", c.a, c.b)); }
        let q = if c.difference.contains_key(QUANTITIES[lab.desk.quantity].key) { lab.desk.quantity } else { 0 };
        if headed { ui.label(c.verdict(if c.difference.contains_key(QUANTITIES[q].key) { QUANTITIES[q].key } else { "isp_vac" })); }
        ui.add_space(8.);
        egui::Grid::new("versus").num_columns(5).striped(true).spacing([18., 5.]).show(ui, |ui| {
            for t in ["", a, b, "Difference", "Between"] { ui.scope(|ui| { ui.set_max_width(150.); ui.add(egui::Label::new(egui::RichText::new(t).color(DIM)).truncate()).on_hover_text(t); }); }
            ui.end_row();
            for q in QUANTITIES {
                let (Some(v), Some(d), (f, u)) = (c.values.get(q.key), c.difference.get(q.key), c.values.get(q.key).map_or(q.shown, |v| case::fitting(q, v[0].abs().max(v[1].abs())))) else { continue };
                let (big, w) = (f * v[0].abs().max(v[1].abs()), f * (d.hi() - d.lo()));
                let p = if big < 10. { 3 } else if big < 1000. { 2 } else { 1 };
                let (is, by) = (|x: f64| if big < 0.01 { plain(f * x) } else if big < 1e5 { format!("{:.p$}", f * x) } else { case::rounded(f * x, w) }, |x: f64| if big < 0.01 { format!("{}{}", if x < 0. { "" } else { "+" }, plain(f * x)) } else if big < 1e5 { format!("{:+.p$}", f * x) } else { format!("{}{}", if x < 0. { "" } else { "+" }, case::rounded(f * x, w)) });
                ui.label(format!("{} ({u})", q.name)); ui.monospace(is(v[0])); ui.monospace(is(v[1]));
                // Nothing left of a difference at the digits shown.
                let least = if (0.01..1e5).contains(&big) { 0.5 * 10f64.powi(-(p as i32)) } else { 1e-5 * big };
                let same = [d.central, d.lo(), d.hi()].iter().all(|x| (f * x).abs() < least);
                if same { ui.colored_label(DIM, "the same"); ui.label(""); ui.end_row(); continue }
                let sure = d.lo() > 0. || d.hi() < 0.;
                ui.colored_label(if sure { GOOD } else { WARN }, by(d.central));
                ui.monospace(format!("{} to {}{}", by(d.lo()), by(d.hi()), if sure { "" } else { "   too close to call" }));
                ui.end_row();
            }
        });
        ui.add_space(12.);
        ui.horizontal(|ui| { ui.strong("What makes the difference uncertain, for"); egui::ComboBox::from_id_salt("cause of").width(210.).selected_text(QUANTITIES[q].name).show_ui(ui, |ui| for (k, s) in QUANTITIES.iter().enumerate() { if c.difference.contains_key(s.key) { ui.selectable_value(&mut lab.desk.quantity, k, s.name); } }); });
        let (f, u) = QUANTITIES[q].shown;
        if let Some(d) = c.difference.get(QUANTITIES[q].key) {
            let s = d.sources.iter().map(|s| Bar { name: format!("{} ({})", capital(&s.name), match s.class.as_str() { "together" => "both at once", "measured" => "measured", _ => "one alone" }), from: f * s.low_end, to: f * s.high_end, hue: if s.class == "together" { Hue::Second } else { Hue::First }, text: format!("{} {} {u}", signed(f * s.low_end), signed(f * s.high_end)) }).collect();
            sheet(ui, lab, "difference", t, &[(format!("{} minus {}: {} ({u})", c.a, c.b, QUANTITIES[q].name.to_lowercase()), sorted(s), false)]);
        }
        ui.add_space(12.);
        ui.strong("Moved in both engines at once, so most of it cancels");
        for t in &c.together { ui.colored_label(DIM, capital(t)); }
        if !c.apart.is_empty() { ui.add_space(6.); ui.strong("Moved in one engine at a time"); for t in &c.apart { ui.colored_label(DIM, capital(t)); } }
        for n in &c.notes { ui.colored_label(WARN, n); }
    }
}

/// Everything between the menus and the status line while the list is on show. Returns the room taken at the left, the right and the top.
pub fn panels(root: &mut egui::Ui, lab: &mut Lab) -> [f32; 3] {
    let left = egui::Panel::left("list").resizable(false).exact_size(330.).show(root, |ui| { egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| list(ui, lab)); }).response.rect.width();
    let right = egui::Panel::right("run").resizable(false).exact_size(390.).show(root, |ui| { egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| detail(ui, lab)); }).response.rect.width();
    let top = egui::Panel::top("run tools").resizable(false).show(root, |ui| crate::bar::tools(ui, lab)).response.rect.height();
    // What the picture shows, below it: the toolbar has no room.
    if let (false, Some(o)) = (lab.desk.chart, &lab.desk.opened) { let r = root.available_rect_before_wrap(); root.painter().text(r.left_bottom() + egui::vec2(14., -12.), Align2::LEFT_BOTTOM, o.what(), FontId::proportional(14.), TEXT); }
    if lab.desk.chart { egui::CentralPanel::default().frame(egui::Frame::NONE.fill(Color32::from_gray(24)).inner_margin(12.)).show(root, |ui| center(ui, lab)); }
    [left, right, top]
}
