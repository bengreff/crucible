//! The list of runs: what to solve, how hard and where, how far each one is, and what came of it.
//! Left the list, right the chosen run, in the middle its chart or the flow inside one of its engines.
use crate::{lab::*, panels::{spell, DIM, LINE, WARN}, view::{self, Frame}};
use bevy_egui::egui::{self, Align2, Color32, FontId, Pos2, Rect, Stroke};
use crucible::{assume::{self, ITEMS}, compare::{compare, Comparison}, engine::Settings, runs::*, spec::{Feed, NozzleSpec, Spec}};
use std::{path::PathBuf, sync::{atomic::Ordering, mpsc, Arc, Mutex}, time::Instant};

const GOOD: Color32 = Color32::from_rgb(110, 190, 140);
const COOL: Color32 = Color32::from_rgb(110, 150, 210);
const LOSS: Color32 = Color32::from_rgb(220, 130, 90);
const GRID: Color32 = Color32::from_gray(52);
const TEXT: Color32 = Color32::from_gray(190);
/// What a chart can show: name in the results, words, factor and unit.
const SHOWN: [(&str, &str, f64, &str); 8] = [("isp_vac", "Specific impulse, vacuum", 1., "s"), ("isp_sea_level", "Specific impulse, sea level", 1., "s"), ("thrust_vac", "Thrust, vacuum", 1e-3, "kN"), ("thrust_sea_level", "Thrust, sea level", 1e-3, "kN"), ("mdot", "Propellant flow", 1., "kg/s"), ("cstar", "Characteristic velocity", 1., "m/s"), ("efficiency", "Efficiency", 100., "%"), ("peak_heat_flux", "Peak heat flux", 1e-6, "MW/m2")];

/// Where runs are kept: the project's own folder wherever the program is started from.
pub fn home() -> PathBuf {
    let exe = std::env::current_exe().unwrap_or_default();
    exe.ancestors().find(|p| p.join("engines").is_dir() && p.join("crates").is_dir()).map_or(PathBuf::from("runs"), |p| p.join("runs"))
}

/// The flow inside one engine of a finished run.
pub struct Opened { id: String, key: String, name: String, pub frame: Frame, nr: usize, full: usize }
impl Opened {
    pub fn what(&self) -> String { format!("{}, {} cells across{}", self.name, self.nr, if self.nr < self.full { format!(" (its numbers used {})", self.full) } else { String::new() }) }
}
/// Copies of chosen records, made again only when the list has changed.
type Seen = Option<(u64, Arc<Record>)>;
pub struct Desk {
    pub on: bool,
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
        Self { on: false, chart: true, shelf, pick: None, other: None, opened: None, opening: None, quantity: 0, point: None, asking: None, unlocked: None, said, seen: [None, None], looked: Instant::now() }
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
    pub fn picked(&mut self) -> Option<Arc<Record>> { self.record(0) }
    /// Whether there is nothing left to wait for before a picture of the window is taken.
    pub fn settled(&self) -> bool { self.opening.is_none() }
    pub fn choose(&mut self, id: &str) {
        if self.pick.as_deref() == Some(id) { return }
        (self.pick, self.point, self.other, self.asking, self.unlocked, self.chart) = (Some(id.into()), None, None, None, None, true);
    }
    /// Work out the flow inside one engine of a run again, for the picture. The solver always gives the same answer, so nothing needs storing.
    pub fn look_inside(&mut self, r: &Record, key: &str) {
        let Some(s) = r.run.steps().into_iter().find(|s| s.key == key) else { return };
        if self.opened.as_ref().is_some_and(|o| o.id == r.id && o.key == key) { self.chart = false; return }
        let full = r.plan.map_or(24, |p| p.nr);
        // Up to 48 cells across takes seconds; the picture gains nothing from more.
        let nr = full.min(48);
        let (id, key, name) = (r.id.clone(), key.to_string(), if r.run.steps().len() > 1 { format!("{}: {}", r.run.name, s.label) } else { r.run.name.clone() });
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let o = std::panic::catch_unwind(|| assume::solve(&s.engine, &s.assume, &Settings { nr, parallel: true, ..Default::default() }));
            let _ = tx.send(match o { Ok(o) if o.converged => Ok(Opened { id, key, name, frame: Frame::steady(&o, 0.), nr, full }), _ => Err("The flow inside this engine could not be drawn.".into()) });
        });
        self.opening = Some(Mutex::new(rx));
    }
}

/// Put the engine on the controls onto the list.
pub fn add(lab: &mut Lab) {
    let spec = lab.now.spec();
    let n = 1 + lab.desk.shelf.read(|v| v.iter().filter(|r| r.run.engine.name == spec.name).count());
    let run = Run { name: if n > 1 { format!("{} {n}", spec.name) } else { spec.name.clone() }, engine: spec, assume: Default::default(), kind: Kind::Engine { band: true }, effort: Effort::Standard, machine: Machine::ThisMac, cores: 0 };
    let r = Record { state: State::Paused, window: serde_json::to_value(lab.now).ok(), ..Record::new(run) };
    let id = r.id.clone();
    lab.desk.shelf.add(r);
    lab.desk.on = true;
    lab.desk.choose(&id);
}

pub fn tabs(ui: &mut egui::Ui, lab: &mut Lab) {
    let was = lab.desk.on;
    ui.selectable_value(&mut lab.desk.on, false, "Engine").on_hover_text("The engine on the controls, solved as you change it");
    let left = lab.desk.shelf.read(|v| v.iter().filter(|r| matches!(r.state, State::Waiting | State::Running)).count());
    ui.selectable_value(&mut lab.desk.on, true, if left > 0 { format!("Runs ({left} to go)") } else { "Runs".into() }).on_hover_text("The list of runs: sweeps, maps, audits and comparisons");
    if lab.desk.on != was { lab.dirty = true; }
    ui.separator();
    if lab.desk.on && lab.desk.opened.is_some() {
        ui.selectable_value(&mut lab.desk.chart, true, "Results");
        if ui.selectable_value(&mut lab.desk.chart, false, "Flow").on_hover_text("The flow inside the engine opened last").clicked() { lab.dirty = true; }
        ui.separator();
    }
    if lab.desk.on && lab.desk.chart { ui.colored_label(DIM, "Kept on disk: a run cut off by closing the window goes on where it was."); }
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
    let rows: Vec<_> = d.shelf.read(|v| v.iter().map(|r| (r.id.clone(), r.run.name.clone(), format!("{}, {}, {}", r.run.kind.name(), effort(&r.run.effort), r.run.machine.name()), state(r, held), r.state)).collect());
    if rows.is_empty() { ui.colored_label(DIM, "Nothing here yet. Set an engine under Engine, then press New run."); }
    let last = rows.len().saturating_sub(1);
    for (k, (id, name, what, (word, hue), st)) in rows.into_iter().enumerate() {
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

/// An engine in one line.
fn engine(s: &Spec) -> String {
    let feed = match &s.feed { Feed::Burned { oxidizer, fuel, mixture_ratio } => format!("{} and {} at {mixture_ratio:.2}", oxidizer.replace("(L)", ""), fuel.keys().map(|k| k.replace("(L)", "")).collect::<Vec<_>>().join(" + ")), Feed::Heated { gas, temperature_k } => format!("{gas} heated to {temperature_k:.0} K") };
    let n = match s.shape.nozzle { NozzleSpec::RaoBell { length } => format!("Rao bell, {:.0}% long", 100. * length), NozzleSpec::Bell { length, .. } => format!("bell, {:.0}% long", 100. * length), NozzleSpec::Cone { half_deg } => format!("{half_deg:.0} degree cone"), NozzleSpec::Drawn { .. } => "drawn wall".into(), NozzleSpec::Points { ref wall, .. } => format!("wall from {} points", wall.len()), NozzleSpec::Spike { length, .. } => format!("aerospike, {:.0}% of its spike", 100. * length) };
    format!("{feed}, {:.2} MPa, throat {:.1} mm, expansion {:.1}, {n}", s.pressure_mpa, s.shape.throat_radius_mm, s.shape.expansion)
}

/// Pick an input and the values to take it through.
fn vary(ui: &mut egui::Ui, salt: &str, v: &mut Vary, s: &Spec, most: usize) {
    let now = Input::find(&v.input);
    egui::ComboBox::from_id_salt(salt).width(230.).selected_text(now.map_or(v.input.clone(), |i| i.label())).show_ui(ui, |ui| for i in INPUTS.iter().filter(|i| i.get(s).is_some()) {
        if ui.selectable_label(v.input == i.key, i.label()).clicked() && v.input != i.key { if let Some(n) = Vary::new(i, s, v.points) { *v = n; } }
    });
    let Some(i) = now else { return };
    ui.horizontal(|ui| {
        let (a, b) = ((v.from.abs() * 0.01).max(1e-3), (v.to.abs() * 0.01).max(1e-3));
        ui.label("from"); ui.add(egui::DragValue::new(&mut v.from).speed(a).range(i.limits.0..=i.limits.1).max_decimals(3));
        ui.label("to"); ui.add(egui::DragValue::new(&mut v.to).speed(b).range(i.limits.0..=i.limits.1).max_decimals(3));
        ui.label("in"); ui.add(egui::DragValue::new(&mut v.points).speed(0.1).range(2..=most)); ui.label("points");
    });
}

fn settings(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, run: &mut Run) {
    ui.strong("What to do");
    let here = run.kind.name();
    let pick = |ui: &mut egui::Ui, name: &str, run: &mut Run, make: &dyn Fn(&Run) -> Option<Kind>| if ui.selectable_label(here == name, name).clicked() && here != name { if let Some(k) = make(run) { run.kind = k; } };
    let of = |s: &Spec, key: &str, n: usize| Input::find(key).and_then(|i| Vary::new(i, s, n));
    let mix = |s: &Spec| if matches!(s.feed, Feed::Burned { .. }) { "mixture_ratio" } else { "temperature_k" };
    egui::ComboBox::from_id_salt("what").width(230.).selected_text(here).show_ui(ui, |ui| {
        pick(ui, "one engine", run, &|_| Some(Kind::Engine { band: true }));
        pick(ui, "sweep", run, &|r| Some(Kind::Sweep { vary: of(&r.engine, "expansion", 11)?, band: true }));
        pick(ui, "map", run, &|r| Some(Kind::Map { x: of(&r.engine, mix(&r.engine), 9)?, y: of(&r.engine, "pressure_mpa", 9)? }));
        pick(ui, "assumption audit", run, &|_| Some(Kind::Audit));
        pick(ui, "comparison", run, &|r| Some(Kind::Compare { with: Box::new(r.engine.clone()), with_assume: r.assume, one_injector: None }));
    });
    let s = run.engine.clone();
    match &mut run.kind {
        Kind::Engine { band } => { ui.checkbox(band, "with its error band"); }
        Kind::Sweep { vary: v, band } => { vary(ui, "sweep", v, &s, 200); ui.checkbox(band, "with an error band at every point (several times the work)"); }
        Kind::Map { x, y } => { ui.colored_label(DIM, "across"); vary(ui, "x", x, &s, 50); ui.colored_label(DIM, "upward"); vary(ui, "y", y, &s, 50); }
        Kind::Audit => { ui.colored_label(DIM, "Starts from the textbook case and puts the real effects back one by one, then swaps each assumption alone."); }
        Kind::Compare { with, with_assume, one_injector } => {
            ui.label("against");
            let others: Vec<(String, Spec, crucible::assume::Assumptions)> = lab.desk.shelf.read(|v| v.iter().filter(|o| o.id != r.id).map(|o| (o.run.name.clone(), o.run.engine.clone(), o.run.assume)).collect());
            egui::ComboBox::from_id_salt("with").width(230.).selected_text(&with.name).show_ui(ui, |ui| {
                if ui.selectable_label(false, "the engine on the controls").clicked() { let mut n = lab.now.spec(); if n.name == s.name { n.name = format!("{} (other)", n.name); } (**with, *with_assume) = (n, Default::default()); }
                for (name, spec, a) in others { if ui.selectable_label(false, format!("the engine of {name}")).clicked() { (**with, *with_assume) = (Spec { name, ..spec }, a); } }
            });
            ui.colored_label(DIM, engine(with));
            ui.horizontal(|ui| { ui.label("injectors:"); for (v, n, h) in [(None, "by type", "The same if both are of one type or class"), (Some(true), "the same", "One unknown stands behind both, so most of it cancels"), (Some(false), "different", "Each has its own unknown")] { ui.selectable_value(one_injector, v, n).on_hover_text(h); } });
        }
    }
    ui.add_space(4.);
    let simple = run.assume.simplified();
    egui::CollapsingHeader::new(if simple.is_empty() { "Physics: the full model".to_string() } else { format!("Physics: {} simplified", simple.len()) }).id_salt("physics").default_open(!simple.is_empty()).show(ui, |ui| {
        for i in ITEMS.iter().filter(|i| i.matters(&s)) {
            let now = i.get(&run.assume);
            ui.horizontal(|ui| {
                ui.allocate_ui_with_layout(egui::vec2(104., 20.), egui::Layout::left_to_right(egui::Align::Center), |ui| { ui.set_min_width(104.); ui.label(i.name) });
                egui::ComboBox::from_id_salt(i.key).width(190.).selected_text(i.choices[now].0).show_ui(ui, |ui| for (k, c) in i.choices.iter().enumerate() { if ui.selectable_label(k == now, c.0).on_hover_text(c.1).clicked() { i.set(&mut run.assume, k); } });
            });
        }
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
    ui.colored_label(DIM, engine(&r.run.engine));
    let (word, hue) = state(&r, lab.desk.shelf.held.load(Ordering::Relaxed));
    let (n, all) = r.count();
    ui.horizontal(|ui| {
        ui.colored_label(hue, word);
        if r.seconds > 0. { ui.colored_label(DIM, format!("{} spent{}", spell(r.seconds), r.plan.map_or(String::new(), |p| format!(", {} cells across", p.nr)))); }
    });
    if let Some(t) = &r.trouble { ui.colored_label(WARN, t); }
    let check = r.run.check();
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
        if let Some(v) = r.window.as_ref().and_then(|v| serde_json::from_value::<Inputs>(v.clone()).ok()) {
            if ui.button("Put on the controls").on_hover_text("Bring this engine back to the Engine tab").clicked() { lab.now = v; lab.desk.on = false; lab.dirty = true; }
        }
        if n > 0 && ui.button("Save table").on_hover_text("Everything found so far, for a spreadsheet").clicked() {
            let safe: String = r.run.name.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect();
            let f = home().join(format!("{safe}.csv"));
            lab.desk.said = Some(match std::fs::create_dir_all(home()).and_then(|_| std::fs::write(&f, r.csv())) { Ok(()) => format!("Table saved: {}", f.display()), Err(e) => format!("The table could not be saved: {e}") });
        }
    });
    if let Err(e) = &check { ui.colored_label(WARN, format!("This cannot be run: {e}.")); }
    ui.separator();
    let open = n == 0 || lab.desk.unlocked.as_deref() == Some(r.id.as_str());
    if live || !open {
        ui.colored_label(DIM, format!("{}; {}; {} on {} cores", if r.run.assume.is_best() { "Full model".to_string() } else { r.run.assume.simplified().join(", ") }, effort(&r.run.effort), r.run.machine.name(), r.run.cores()));
        if !live && ui.button("Change the settings").on_hover_text("Finished points that no longer hold are dropped; to keep them, duplicate the run first").clicked() { lab.desk.unlocked = Some(r.id.clone()); }
    } else {
        let mut run = r.run.clone();
        if n > 0 { ui.colored_label(WARN, "A change drops the finished points that no longer hold."); }
        if ui.button("Use the engine on the controls").on_hover_text(engine(&lab.now.spec())).clicked() { run.engine = lab.now.spec(); let w = serde_json::to_value(lab.now).ok(); lab.desk.shelf.change(&r.id, |r| r.window = w); }
        settings(ui, lab, &r, &mut run);
        if run != r.run { lab.desk.shelf.change(&r.id, |r| r.edit(run)); }
    }
    ui.separator();
    if n == 0 { ui.colored_label(DIM, if all > 1 { format!("{all} engines to solve.") } else { "Nothing found yet.".into() }); return }
    results(ui, lab, &r);
}

fn numbers(ui: &mut egui::Ui, p: &Part, wide: bool) {
    egui::Grid::new("found").num_columns(3).spacing([10., 3.]).show(ui, |ui| for (k, n, f, u) in SHOWN {
        let Some(v) = p.values.get(k) else { continue };
        let d = if f * v[0].abs() < 10. { 3 } else if f * v[0].abs() < 1000. { 2 } else { 1 };
        ui.label(n); ui.strong(format!("{:.d$} {u}", f * v[0]));
        if wide && v[1] < v[2] { ui.colored_label(DIM, format!("{:.d$} to {:.d$}", f * v[1], f * v[2])); }
        ui.end_row();
    });
}
fn results(ui: &mut egui::Ui, lab: &mut Lab, r: &Arc<Record>) {
    let wide = r.run.band();
    let found = r.found();
    // What a sweep or map found at the chosen point; one engine speaks for itself.
    let key = lab.desk.point.clone().or_else(|| (matches!(r.run.kind, Kind::Engine { .. } | Kind::Compare { .. })).then(|| found[0].0.key.clone()));
    match key.and_then(|k| found.iter().find(|(s, _)| s.key == k)) {
        Some((s, p)) => {
            if matches!(r.run.kind, Kind::Compare { .. }) { for (s, _) in &found { if ui.add(egui::Button::selectable(lab.desk.point.as_deref().unwrap_or("a") == s.key, &s.label).truncate()).clicked() { lab.desk.point = Some(s.key.clone()); } } } else { ui.strong(&s.label); }
            if let Some(t) = &p.trouble { ui.colored_label(WARN, format!("No answer: {t}.")); }
            numbers(ui, p, wide);
            ui.horizontal(|ui| {
                if lab.desk.opening.is_some() { ui.spinner(); ui.label("drawing the flow..."); }
                else if p.trouble.is_none() {
                    for (flat, n) in [(true, "See the flow, 2D"), (false, "See the slice")] { if ui.button(n).clicked() { lab.flat = flat; lab.dirty = true; lab.desk.look_inside(r, &s.key); } }
                }
            });
            if let Some(a) = &p.full { for w in &a.warnings { ui.colored_label(WARN, w); } }
        }
        None if matches!(r.run.kind, Kind::Sweep { .. } | Kind::Map { .. }) => { ui.colored_label(DIM, "Click a point in the chart to read it and to see the flow inside that engine."); }
        None => {}
    }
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

/// Round steps for an axis.
fn ticks(lo: f64, hi: f64, about: f64) -> Vec<f64> {
    let raw = (hi - lo).max(1e-30) / about;
    let p = 10f64.powf(raw.log10().floor());
    let step = [1., 2., 2.5, 5., 10.].iter().map(|m| m * p).find(|s| *s >= raw).unwrap_or(10. * p);
    let first = (lo / step).ceil() as i64;
    (0..40).map(|k| (first + k) as f64 * step).take_while(|v| *v <= hi + 1e-9 * step).collect()
}
/// A plotting area with its axes drawn, and the way from values to the screen.
struct Plane { r: Rect, x: (f64, f64), y: (f64, f64) }
impl Plane {
    fn new(ui: &mut egui::Ui, area: Rect, x: (f64, f64), y: (f64, f64), names: (&str, &str)) -> Self {
        let r = Rect::from_min_max(area.min + egui::vec2(66., 28.), area.max - egui::vec2(18., 46.));
        let s = Self { r, x, y };
        let p = ui.painter();
        let f = FontId::proportional(13.);
        for v in ticks(x.0, x.1, (r.width() / 90.) as f64) { let a = s.at(v, y.0).x; p.vline(a, r.y_range(), Stroke::new(1., GRID)); p.text(egui::pos2(a, r.bottom() + 5.), Align2::CENTER_TOP, plain(v), f.clone(), TEXT); }
        for v in ticks(y.0, y.1, (r.height() / 55.) as f64) { let a = s.at(x.0, v).y; p.hline(r.x_range(), a, Stroke::new(1., GRID)); p.text(egui::pos2(r.left() - 6., a), Align2::RIGHT_CENTER, plain(v), f.clone(), TEXT); }
        p.text(egui::pos2(r.center().x, r.bottom() + 24.), Align2::CENTER_TOP, names.0, FontId::proportional(14.), TEXT);
        p.text(egui::pos2(area.left() + 10., area.top() + 4.), Align2::LEFT_TOP, names.1, FontId::proportional(14.), TEXT);
        s
    }
    fn at(&self, x: f64, y: f64) -> Pos2 { egui::pos2(self.r.left() + self.r.width() * ((x - self.x.0) / (self.x.1 - self.x.0)) as f32, self.r.bottom() - self.r.height() * ((y - self.y.0) / (self.y.1 - self.y.0)) as f32) }
}

fn center(ui: &mut egui::Ui, lab: &mut Lab) {
    let Some(r) = lab.desk.picked() else {
        ui.centered_and_justified(|ui| ui.colored_label(DIM, "A run is one job: an engine with its error band, a sweep of one input, a map of two,\nan audit of the assumptions, or a comparison of two engines."));
        return;
    };
    let other = lab.desk.record(1);
    if let (Kind::Engine { .. }, Some(o)) = (&r.run.kind, &other) {
        match (r.assessment(), o.assessment()) { (Some(a), Some(b)) => match compare(a, b, None) { Ok(mut c) => { if c.a == "A" || c.b == "B" { (c.a, c.b) = (r.run.name.clone(), o.run.name.clone()); } versus(ui, lab, &c) } Err(e) => { ui.colored_label(WARN, e); } }, _ => { ui.colored_label(DIM, "Both runs must be finished."); } }
        return;
    }
    match &r.run.kind {
        Kind::Sweep { vary, band } => sweep(ui, lab, &r, other.as_deref(), vary, *band),
        Kind::Map { x, y } => map(ui, lab, &r, x, y),
        Kind::Audit => audit(ui, &r),
        Kind::Compare { .. } => match r.comparison() { Some(Ok(c)) => versus(ui, lab, &c), Some(Err(e)) => { ui.colored_label(WARN, e); } None => empty(ui, &r) },
        Kind::Engine { .. } => match r.parts.get("engine") { Some(p) => causes(ui, p), None => empty(ui, &r) },
    }
}
fn empty(ui: &mut egui::Ui, r: &Record) { ui.centered_and_justified(|ui| ui.colored_label(DIM, match r.state { State::Running => "Working on it...", State::Waiting => "Waiting for its turn.", _ => "Not started yet. Set it up on the right, then press Start." })); }
fn quantity(ui: &mut egui::Ui, d: &mut Desk, r: &Record) {
    let has = |k: &str| r.parts.values().any(|p| p.values.contains_key(k));
    if !has(SHOWN[d.quantity].0) { d.quantity = 0; }
    ui.horizontal(|ui| {
        ui.label("Show");
        egui::ComboBox::from_id_salt("quantity").width(220.).selected_text(SHOWN[d.quantity].1).show_ui(ui, |ui| for (k, q) in SHOWN.iter().enumerate() { if has(q.0) { ui.selectable_value(&mut d.quantity, k, q.1); } });
    });
}

fn sweep(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, other: Option<&Record>, v: &Vary, band: bool) {
    quantity(ui, &mut lab.desk, r);
    let (key, name, f, unit) = SHOWN[lab.desk.quantity];
    let line = |r: &Record| -> Vec<(String, f64, [f64; 3])> { let mut p: Vec<_> = r.found().iter().filter_map(|(s, p)| Some((s.key.clone(), s.at[0], p.values.get(key)?.map(|x| f * x)))).collect(); p.sort_by(|a, b| a.1.total_cmp(&b.1)); p };
    let mine = line(r);
    if mine.is_empty() { empty(ui, r); return }
    let theirs = other.map(line).unwrap_or_default();
    let all = || mine.iter().chain(&theirs);
    let (x0, x1) = (all().map(|p| p.1).fold(v.from.min(v.to), f64::min), all().map(|p| p.1).fold(v.from.max(v.to), f64::max));
    let (mut y0, mut y1) = all().flat_map(|p| p.2).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
    let room = (0.08 * (y1 - y0)).max(1e-3 * y1.abs()).max(1e-9);
    (y0, y1) = (y0 - room, y1 + room);
    let (area, resp) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click());
    let i = Input::find(&v.input).unwrap();
    let pl = Plane::new(ui, area, (x0, x1.max(x0 + 1e-9)), (y0, y1), (&i.label(), &format!("{name} ({unit})")));
    let p = ui.painter();
    for (line, hue, banded) in [(&theirs, COOL, other.is_some_and(|o| matches!(o.run.kind, Kind::Sweep { band: true, .. }))), (&mine, LINE, band)] {
        if banded { for w in line.windows(2) { p.add(egui::Shape::convex_polygon(vec![pl.at(w[0].1, w[0].2[1]), pl.at(w[1].1, w[1].2[1]), pl.at(w[1].1, w[1].2[2]), pl.at(w[0].1, w[0].2[2])], hue.gamma_multiply(0.18), Stroke::NONE)); } }
        p.add(egui::Shape::line(line.iter().map(|q| pl.at(q.1, q.2[0])).collect(), Stroke::new(2., hue)));
        for q in line { p.circle_filled(pl.at(q.1, q.2[0]), 3., hue); }
    }
    if let Some(b) = mine.iter().max_by(|a, b| a.2[0].total_cmp(&b.2[0])) { p.circle_stroke(pl.at(b.1, b.2[0]), 6., Stroke::new(1.5, GOOD)); p.text(egui::pos2(pl.r.right(), area.top() + 4.), Align2::RIGHT_TOP, format!("highest {} {unit} at {}", plain(b.2[0]), plain(b.1)), FontId::proportional(13.), GOOD); }
    if let Some(o) = other { let q = |k: usize, n: &str, hue| { p.text(egui::pos2(pl.r.left() + 10., pl.r.top() + 8. + 18. * k as f32), Align2::LEFT_TOP, n, FontId::proportional(13.), hue); }; q(0, &r.run.name, LINE); q(1, &o.run.name, COOL); }
    if let Some(k) = &lab.desk.point { if let Some(q) = mine.iter().find(|q| q.0 == *k) { p.circle_stroke(pl.at(q.1, q.2[0]), 9., Stroke::new(2., Color32::WHITE)); } }
    // Points without an answer are marked on the axis, so that a gap is never mistaken for a smooth stretch.
    for (st, part) in r.found() { if part.trouble.is_some() {
        let c = pl.at(st.at[0], y0) - egui::vec2(0., 9.);
        for d in [egui::vec2(4., 4.), egui::vec2(4., -4.)] { p.line_segment([c - d, c + d], Stroke::new(2., WARN)); }
        if resp.hover_pos().is_some_and(|h| h.distance(c) < 12.) { if resp.clicked() { lab.desk.point = Some(st.key.clone()); } resp.on_hover_text(format!("{}\nno answer: {}", st.label, part.trouble.as_deref().unwrap_or(""))); return }
    } }
    if let Some(at) = resp.hover_pos() {
        let q = mine.iter().min_by(|a, b| (pl.at(a.1, 0.).x - at.x).abs().total_cmp(&(pl.at(b.1, 0.).x - at.x).abs())).unwrap();
        if resp.clicked() { lab.desk.point = Some(q.0.clone()); }
        resp.on_hover_text(format!("{} {}\n{} {unit}{}", i.name, plain(q.1), plain(q.2[0]), if band { format!("\nbetween {} and {}", plain(q.2[1]), plain(q.2[2])) } else { String::new() }));
    }
}

fn map(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, x: &Vary, y: &Vary) {
    quantity(ui, &mut lab.desk, r);
    let (key, _, f, unit) = SHOWN[lab.desk.quantity];
    let found = r.found();
    let v: Vec<(&Step, f64)> = found.iter().filter_map(|(s, p)| Some((s, f * p.central(key)?))).collect();
    if v.is_empty() { empty(ui, r); return }
    let (lo, hi) = v.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v.1), b.max(v.1)));
    let (area, resp) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click());
    // Each point owns a tile; the axes reach half a step beyond the outer points.
    let side = |v: &Vary| { let h = 0.5 * (v.to - v.from).abs().max(1e-9) / (v.points.max(2) - 1) as f64; (v.from.min(v.to) - h, v.from.max(v.to) + h, h) };
    let ((x0, x1, hx), (y0, y1, hy)) = (side(x), side(y));
    let (i, j) = (Input::find(&x.input).unwrap(), Input::find(&y.input).unwrap());
    let pl = Plane::new(ui, Rect::from_min_max(area.min, area.max - egui::vec2(70., 0.)), (x0, x1), (y0, y1), (&i.label(), &j.label()));
    let p = ui.painter();
    let hue = |q: f64| { let c = view::color(0.08 + 0.9 * ((q - lo) / (hi - lo).max(1e-12)) as f32); Color32::from_rgb((c[0] * 255.) as u8, (c[1] * 255.) as u8, (c[2] * 255.) as u8) };
    let tile = |s: &Step| Rect::from_two_pos(pl.at(s.at[0] - hx, s.at[1] - hy), pl.at(s.at[0] + hx, s.at[1] + hy));
    for (s, q) in &v { p.rect_filled(tile(s).expand(0.5), 0., hue(*q)); }
    // Lines of equal value, by marching over the squares between neighboring points.
    let grid: std::collections::HashMap<(usize, usize), f64> = v.iter().map(|(s, q)| { let n = |v: &Vary, a: f64| ((a - v.from) / (v.to - v.from) * (v.points - 1) as f64).round() as usize; ((n(x, s.at[0]), n(y, s.at[1])), *q) }).collect();
    let levels = ticks(lo, hi, 7.);
    // Dark lines on bright tiles, bright lines on dark ones.
    let ink = |l: f64| if l > 0.5 * (lo + hi) { Color32::from_black_alpha(150) } else { Color32::from_white_alpha(130) };
    for a in 0..x.points - 1 { for b in 0..y.points - 1 {
        let c = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(p, q)| grid.get(&(a + p, b + q)).map(|z| (pl.at(x.value(a + p), y.value(b + q)), *z)));
        let [Some(c0), Some(c1), Some(c2), Some(c3)] = c else { continue };
        for l in &levels {
            let cuts: Vec<Pos2> = [(c0, c1), (c1, c2), (c2, c3), (c3, c0)].iter().filter(|(p, q)| (p.1 < *l) != (q.1 < *l)).map(|(p, q)| p.0 + (q.0 - p.0) * ((l - p.1) / (q.1 - p.1)) as f32).collect();
            for w in cuts.chunks_exact(2) { p.line_segment([w[0], w[1]], Stroke::new(1.3, ink(*l))); }
        }
    } }
    let best = v.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let c = pl.at(best.0.at[0], best.0.at[1]);
    p.circle_stroke(c, 7., Stroke::new(3.5, Color32::from_black_alpha(160)));
    p.circle_stroke(c, 7., Stroke::new(2., GOOD));
    p.text(egui::pos2(pl.r.right(), area.top() + 4.), Align2::RIGHT_TOP, format!("highest {} {unit} at {}, {}", plain(best.1), plain(best.0.at[0]), plain(best.0.at[1])), FontId::proportional(13.), GOOD);
    if let Some(k) = &lab.desk.point { if let Some((s, _)) = v.iter().find(|s| s.0.key == *k) { p.rect_stroke(tile(s), 0., Stroke::new(2., Color32::WHITE), egui::StrokeKind::Inside); } }
    // The color scale.
    let bar = Rect::from_min_max(egui::pos2(area.right() - 66., pl.r.top()), egui::pos2(area.right() - 50., pl.r.bottom()));
    for k in 0..100 { let y = |k: i32| bar.bottom() - bar.height() * k as f32 / 100.; p.rect_filled(Rect::from_min_max(egui::pos2(bar.left(), y(k + 1)), egui::pos2(bar.right(), y(k) + 0.5)), 0., hue(lo + (hi - lo) * (k as f64 + 0.5) / 100.)); }
    for t in &levels { p.text(egui::pos2(bar.right() + 5., bar.bottom() - bar.height() * ((t - lo) / (hi - lo).max(1e-12)) as f32), Align2::LEFT_CENTER, plain(*t), FontId::proportional(12.), TEXT); }
    p.text(egui::pos2(bar.left(), bar.top() - 8.), Align2::LEFT_BOTTOM, unit, FontId::proportional(12.), TEXT);
    if let Some(at) = resp.hover_pos() {
        if let Some((s, q)) = found.iter().map(|(s, p)| (s, p)).find(|(s, _)| tile(s).contains(at)) {
            if resp.clicked() { lab.desk.point = Some(s.key.clone()); }
            resp.on_hover_text(match (q.central(key), &q.trouble) { (Some(v), _) => format!("{} {}\n{} {}\n{} {unit}", i.name, plain(s.at[0]), j.name, plain(s.at[1]), plain(f * v)), (_, Some(t)) => format!("{}\nno answer: {t}", s.label), _ => s.label.clone() });
        }
    }
}

/// Bars from a common zero: name, low and high end, color, and the numbers in words.
fn bars(ui: &mut egui::Ui, rows: &[(String, f64, f64, Color32, String)]) {
    let (lo, hi) = rows.iter().fold((0f64, 1e-9f64), |(a, b), r| (a.min(r.1).min(r.2), b.max(r.1).max(r.2)));
    let names = 330f32.min(0.45 * ui.available_width());
    for (n, from, to, hue, t) in rows {
        let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 22.), egui::Sense::hover());
        let p = ui.painter();
        let (a, b) = (r.left() + names, r.right() - 130.);
        let x = |v: f64| a + (b - a) * ((v - lo) / (hi - lo)) as f32;
        p.with_clip_rect(Rect::from_min_max(r.min, egui::pos2(a - 8., r.bottom()))).text(egui::pos2(r.left() + 4., r.center().y), Align2::LEFT_CENTER, n, FontId::proportional(13.5), TEXT);
        p.vline(x(0.), r.y_range(), Stroke::new(1., Color32::from_gray(90)));
        p.rect_filled(Rect::from_x_y_ranges(x(from.min(*to))..=x(from.max(*to)).max(x(from.min(*to)) + 1.5), r.top() + 4.0..=r.bottom() - 4.), 2., *hue);
        p.text(egui::pos2(b + 10., r.center().y), Align2::LEFT_CENTER, t, FontId::proportional(13.5), TEXT);
    }
}
fn tidy(v: f64) -> f64 { if v.abs() < 5e-3 { 0. } else { v } }

/// One engine: what makes its numbers uncertain.
fn causes(ui: &mut egui::Ui, p: &Part) {
    let Some(a) = &p.full else { if let Some(t) = &p.trouble { ui.colored_label(WARN, format!("No answer: {t}.")); } return };
    egui::ScrollArea::vertical().show(ui, |ui| {
        let b = &a.bands["isp_vac"];
        ui.heading(format!("Specific impulse in vacuum {:.1} s, between {:.1} and {:.1} s", b.central, b.lo(), b.hi()));
        ui.label(format!("A perfect engine would give {:.1} s.", a.ideal_isp));
        ui.add_space(10.);
        ui.strong("What makes it uncertain (seconds)");
        let mut s: Vec<_> = b.sources.iter().map(|s| (capital(&cause(&s.name)), s.low_end, s.high_end, if s.class == "input" { COOL } else { LINE }, format!("{:+.2} {:+.2}", tidy(s.low_end), tidy(s.high_end)))).collect();
        s.sort_by(|a, b| (b.2 - b.1).abs().total_cmp(&(a.2 - a.1).abs()));
        bars(ui, &s);
        ui.add_space(14.);
        ui.strong("Where the energy goes (% of what the supplies carry)");
        let l: Vec<_> = a.ledger.lines().iter().filter(|(n, _)| !n.starts_with("residual")).map(|(n, w)| { let v = 100. * w / a.ledger.available; (capital(n), 0., v, if *n == "directed jet" { GOOD } else if n.starts_with("exit") { COOL } else { LOSS }, format!("{v:.2}%")) }).collect();
        bars(ui, &l);
    });
}
fn capital(s: &str) -> String { let mut c = s.chars(); c.next().map_or(String::new(), |f| f.to_uppercase().chain(c).collect()) }

fn audit(ui: &mut egui::Ui, r: &Record) {
    let (up, swap) = r.audit();
    if up.is_empty() { empty(ui, r); return }
    egui::ScrollArea::vertical().show(ui, |ui| {
        let end = up.last().unwrap().1;
        ui.heading(format!("A textbook gives {:.1} s. {} gives {end:.1} s.", up[0].1, if r.run.assume.is_best() { "The full model" } else { "This run's own set of assumptions" }));
        ui.add_space(8.);
        ui.strong("From one to the other, one real effect at a time (seconds of specific impulse)");
        // A staircase: each step hangs where the last one ended.
        let (lo, hi) = up.iter().fold((f64::MAX, f64::MIN), |(a, b), u| (a.min(u.1), b.max(u.1)));
        let (lo, hi) = (lo - 0.12 * (hi - lo).max(1e-6), hi);
        for (k, (n, v, d)) in up.iter().enumerate() {
            let (a, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 26.), egui::Sense::hover());
            let p = ui.painter();
            let (l, w) = (a.left() + 330f32.min(0.45 * a.width()), a.right() - 130.);
            let x = |v: f64| l + (w - l) * ((v - lo) / (hi - lo)) as f32;
            p.text(egui::pos2(a.left() + 4., a.center().y), Align2::LEFT_CENTER, n, FontId::proportional(13.5), TEXT);
            let (from, hue) = if k == 0 { (lo, COOL) } else { (v - d, if *d < 0. { LOSS } else { GOOD }) };
            p.rect_filled(Rect::from_x_y_ranges(x(from.min(*v))..=x(from.max(*v)).max(x(from.min(*v)) + 1.5), a.top() + 5.0..=a.bottom() - 5.), 2., hue);
            if k + 1 < up.len() { p.vline(x(*v), a.center().y..=a.bottom() + 8., Stroke::new(1., Color32::from_gray(100))); }
            p.text(egui::pos2(w + 10., a.center().y), Align2::LEFT_CENTER, if k == 0 { format!("{v:.1}") } else { format!("{d:+.2}   {v:.1}") }, FontId::proportional(13.5), TEXT);
        }
        ui.add_space(14.);
        if swap.is_empty() { ui.colored_label(DIM, "The second part appears when every step above is finished."); return }
        ui.strong("The same model with one assumption swapped (change in seconds)");
        let rows: Vec<_> = swap.iter().map(|(n, d)| (n.clone(), 0., *d, COOL, format!("{:+.2}", tidy(*d)))).collect();
        bars(ui, &rows);
        ui.add_space(8.);
        ui.colored_label(DIM, "A bar to the right means that this assumption makes the engine look better than the run's own model says it is.");
    });
}

fn versus(ui: &mut egui::Ui, lab: &mut Lab, c: &Comparison) {
    egui::ScrollArea::vertical().show(ui, |ui| {
        ui.heading(format!("{} against {}", c.a, c.b));
        let q = lab.desk.quantity.min(6);
        ui.label(c.verdict(if c.difference.contains_key(SHOWN[q].0) { SHOWN[q].0 } else { "isp_vac" }));
        ui.add_space(8.);
        egui::Grid::new("versus").num_columns(5).striped(true).spacing([18., 5.]).show(ui, |ui| {
            for t in ["", &c.a, &c.b, "Difference", "Between"] { ui.scope(|ui| { ui.set_max_width(210.); ui.add(egui::Label::new(egui::RichText::new(t).color(DIM)).truncate()).on_hover_text(t); }); }
            ui.end_row();
            for (k, n, f, u) in SHOWN {
                let (Some(v), Some(d)) = (c.values.get(k), c.difference.get(k)) else { continue };
                let p = if f * v[0].abs() < 10. { 3 } else if f * v[0].abs() < 1000. { 2 } else { 1 };
                ui.label(format!("{n} ({u})")); ui.monospace(format!("{:.p$}", f * v[0])); ui.monospace(format!("{:.p$}", f * v[1]));
                let sure = d.lo() > 0. || d.hi() < 0.;
                ui.colored_label(if sure { GOOD } else { WARN }, format!("{:+.p$}", f * d.central));
                ui.monospace(format!("{:+.p$} to {:+.p$}{}", f * d.lo(), f * d.hi(), if sure { "" } else { "   too close to call" }));
                ui.end_row();
            }
        });
        ui.add_space(12.);
        ui.horizontal(|ui| { ui.strong("What makes the difference uncertain, for"); egui::ComboBox::from_id_salt("cause of").width(210.).selected_text(SHOWN[q].1).show_ui(ui, |ui| for (k, s) in SHOWN.iter().enumerate().take(7) { if c.difference.contains_key(s.0) { ui.selectable_value(&mut lab.desk.quantity, k, s.1); } }); });
        let (key, _, f, u) = SHOWN[q];
        if let Some(d) = c.difference.get(key) {
            let mut s: Vec<_> = d.sources.iter().map(|s| (format!("{} ({})", capital(&s.name), if s.class == "together" { "both at once" } else { "one alone" }), f * s.low_end, f * s.high_end, if s.class == "together" { COOL } else { LINE }, format!("{:+.2} {:+.2} {u}", tidy(f * s.low_end), tidy(f * s.high_end)))).collect();
            s.sort_by(|a, b| (b.2 - b.1).abs().total_cmp(&(a.2 - a.1).abs()));
            bars(ui, &s);
        }
        ui.add_space(12.);
        ui.strong("Moved in both engines at once, so most of it cancels");
        for t in &c.together { ui.colored_label(DIM, capital(t)); }
        if !c.apart.is_empty() { ui.add_space(6.); ui.strong("Moved in one engine at a time"); for t in &c.apart { ui.colored_label(DIM, capital(t)); } }
        for n in &c.notes { ui.colored_label(WARN, n); }
    });
}

/// The whole window while the list is on show. Returns the widths taken at the left, the right and the bottom.
pub fn panels(root: &mut egui::Ui, lab: &mut Lab, toolbar: fn(&mut egui::Ui, &mut Lab)) -> [f32; 3] {
    let left = egui::Panel::left("list").resizable(false).exact_size(330.).show(root, |ui| { egui::ScrollArea::vertical().show(ui, |ui| list(ui, lab)); }).response.rect.width();
    let right = egui::Panel::right("run").resizable(false).exact_size(390.).show(root, |ui| { egui::ScrollArea::vertical().show(ui, |ui| detail(ui, lab)); }).response.rect.width();
    egui::Panel::top("tools").resizable(false).show(root, |ui| toolbar(ui, lab));
    // What the picture shows, below it: the toolbar has no room.
    if let (false, Some(o)) = (lab.desk.chart, &lab.desk.opened) { let r = root.available_rect_before_wrap(); root.painter().text(r.left_bottom() + egui::vec2(14., -12.), Align2::LEFT_BOTTOM, o.what(), FontId::proportional(14.), TEXT); }
    if lab.desk.chart { egui::CentralPanel::default().frame(egui::Frame::NONE.fill(Color32::from_gray(24)).inner_margin(12.)).show(root, |ui| center(ui, lab)); }
    [left, right, 0.]
}

#[cfg(test)]
mod tests {
    //! A hand on the mouse without a window: words are found on the drawn page and clicked. Run with `cargo test --profile app -p crucible-app`.
    use super::*;
    use egui::{Event, PointerButton, RawInput, Shape};

    struct Hand { ctx: egui::Context, lab: Lab, time: f64, page: Vec<(String, Rect)> }
    impl Hand {
        fn frame(&mut self, events: Vec<Event>) {
            self.time += 0.05;
            let input = RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1500., 900.))), time: Some(self.time), events, ..Default::default() };
            self.lab.desk.tick();
            let (ctx, lab) = (self.ctx.clone(), &mut self.lab);
            let out = ctx.run_ui(input, |ui| crate::panels::all(ui.ctx(), lab));
            fn walk(s: &Shape, page: &mut Vec<(String, Rect)>) { match s { Shape::Text(t) => page.push((t.galley.text().into(), t.visual_bounding_rect())), Shape::Vec(v) => for s in v { walk(s, page) }, _ => {} } }
            self.page.clear();
            for s in &out.shapes { walk(&s.shape, &mut self.page); }
        }
        fn find(&self, text: &str) -> Option<Rect> { self.page.iter().rev().find(|p| p.0 == text).map(|p| p.1) }
        fn press(&mut self, at: Pos2) {
            self.frame(vec![Event::PointerMoved(at)]);
            for pressed in [true, false] { self.frame(vec![Event::PointerButton { pos: at, button: PointerButton::Primary, pressed, modifiers: Default::default() }]); }
            self.frame(vec![]);
        }
        fn click(&mut self, text: &str) {
            let r = self.find(text).unwrap_or_else(|| panic!("no \"{text}\" on the page: {:?}", self.page.iter().map(|p| &p.0).collect::<Vec<_>>()));
            self.press(r.center());
        }
        fn until(&mut self, what: &str, f: impl Fn(&Self) -> bool) {
            let t = Instant::now();
            while !f(self) { assert!(t.elapsed().as_secs() < 90, "waited too long for {what}"); std::thread::sleep(std::time::Duration::from_millis(30)); self.frame(vec![]); }
        }
        fn names(&self) -> Vec<String> { self.lab.desk.shelf.read(|v| v.iter().map(|r| r.run.name.clone()).collect()) }
        fn run(&self) -> Record { self.lab.desk.shelf.one(self.lab.desk.pick.as_ref().unwrap()).unwrap() }
    }

    #[test]
    fn a_run_from_first_click_to_last() {
        let folder = std::env::temp_dir().join(format!("crucible-window-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&folder);
        let mut lab = Lab::default();
        lab.desk = Desk::at(folder.clone());
        let mut h = Hand { ctx: egui::Context::default(), lab, time: 0., page: vec![] };
        for _ in 0..3 { h.frame(vec![]); }
        h.click("Runs");
        assert!(h.lab.desk.on);
        h.click("New run");
        assert_eq!(h.names(), ["Hydrogen and oxygen"]);
        // A sweep, quick, without bands.
        h.click("one engine");
        h.click("sweep");
        assert!(matches!(h.run().run.kind, Kind::Sweep { band: true, .. }));
        h.click("with an error band at every point (several times the work)");
        h.click("Quick");
        assert!(h.run().run.effort == Effort::Quick && matches!(h.run().run.kind, Kind::Sweep { band: false, .. }));
        // Without friction.
        h.click("Physics: the full model");
        for _ in 0..12 { h.frame(vec![]); }
        h.click("turbulent");
        h.click("none");
        assert_eq!(h.run().run.assume.layer, assume::Layer::None);
        h.click("Start");
        h.until("the first point", |h| h.run().parts.len() > 1);
        h.click("Pause");
        h.until("the pause", |h| !h.lab.desk.shelf.busy());
        let had = h.run().parts.len();
        assert!(h.run().state == State::Paused || h.run().state == State::Done);
        println!("paused with {had} of 11");
        if h.run().state == State::Paused { h.click("Go on"); }
        h.until("the end", |h| h.run().state == State::Done);
        assert_eq!(h.run().parts.len(), 11);
        // A point in the chart: the middle of the plotting area belongs to the sixth.
        for _ in 0..3 { h.frame(vec![]); }
        h.press(egui::pos2(735., 450.));
        println!("point {:?}", h.lab.desk.point);
        assert!(h.lab.desk.point.as_ref().is_some_and(|p| h.run().run.steps()[5].key == *p));
        h.click("See the slice");
        h.until("the flow", |h| !h.lab.desk.chart);
        assert!(!h.lab.flat && h.lab.frame().is_some());
        h.click("Results");
        assert!(h.lab.desk.chart);
        // A new name, a copy, a new order, and away with the copy.
        h.press(egui::pos2(1300., 20.));
        h.frame(vec![Event::Key { key: egui::Key::End, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() }, Event::Text(" slick".into())]);
        h.frame(vec![]);
        assert!(h.run().run.name.contains(" slick"), "{}", h.run().run.name);
        let name = h.run().run.name;
        h.click("Duplicate");
        assert_eq!(h.names(), [name.clone(), format!("{name} (copy)")]);
        h.click("Up");
        assert_eq!(h.names(), [format!("{name} (copy)"), name.clone()]);
        h.click("Delete");
        assert_eq!(h.names().len(), 2, "deleting asks first");
        h.click("Keep it");
        h.click("Delete");
        h.click("Delete it");
        assert_eq!(h.names(), [name.clone()]);
        // Everything is still there for the next window.
        let next = Desk::at(folder.clone());
        assert!(next.shelf.read(|v| v[0].state == State::Done && v[0].parts.len() == 11));
        let _ = std::fs::remove_dir_all(&folder);
    }
}
