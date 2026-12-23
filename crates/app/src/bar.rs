//! Menus, shortcuts, the row of buttons over the picture, and the line at the bottom that says what is going on.
use crate::{doc::Purpose, figure, lab::*, panels::*, view::{self, SHOCKS}};
use bevy_egui::egui::{self, Color32, Key, KeyboardShortcut, Modifiers};
use crucible::runs::{Machine, State};
use std::sync::atomic::Ordering;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Do { New, Open, Save, SaveAs, Figure, Undo, Redo, Pin, Swap, Add, Vary, Wall, Engine, Runs, All, Flat, Cut, Whole, Tracers, Guide, Help }
const CMD: Modifiers = Modifiers::COMMAND;
const SHIFT: Modifiers = Modifiers { shift: true, ..Modifiers::COMMAND };
/// Every command: its menu, its words and its keys. Longer key combinations stand before the shorter ones they contain.
const ALL: [(Do, &str, &str, Modifiers, Key); 21] = [
    (Do::New, "File", "New engine", CMD, Key::N), (Do::Open, "File", "Open...", CMD, Key::O), (Do::SaveAs, "File", "Save as...", SHIFT, Key::S), (Do::Save, "File", "Save", CMD, Key::S), (Do::Figure, "File", "Save the picture as a figure...", CMD, Key::E),
    (Do::Redo, "Edit", "Redo", SHIFT, Key::Z), (Do::Undo, "Edit", "Undo", CMD, Key::Z),
    (Do::Swap, "Engine", "Swap with the pinned engine", SHIFT, Key::P), (Do::Pin, "Engine", "Pin to compare", CMD, Key::P), (Do::Vary, "Engine", "Vary one input", CMD, Key::Y), (Do::Wall, "Engine", "Find the best wall", CMD, Key::B), (Do::Add, "Engine", "Add to the list of runs", CMD, Key::R),
    (Do::Engine, "View", "Engine", CMD, Key::Num1), (Do::Runs, "View", "Runs", CMD, Key::Num2), (Do::All, "View", "All engines on one chart", CMD, Key::Num3), (Do::Flat, "View", "Flat picture", CMD, Key::Num4), (Do::Cut, "View", "Engine cut open", CMD, Key::Num5), (Do::Whole, "View", "Whole engine in view", CMD, Key::Num0), (Do::Tracers, "View", "Tracers", CMD, Key::T),
    (Do::Guide, "Help", "What the numbers mean", CMD, Key::I), (Do::Help, "Help", "Keys and mouse", CMD, Key::Slash),
];
/// A command by its name here, for scripts.
pub fn named(n: &str) -> Option<Do> { ALL.iter().map(|a| a.0).find(|d| format!("{d:?}").eq_ignore_ascii_case(n)) }
fn can(lab: &Lab, d: Do) -> bool {
    match d { Do::Undo => lab.doc.history.can().0, Do::Redo => lab.doc.history.can().1, Do::Pin | Do::Figure => lab.got.is_some(), Do::Swap => lab.pinned.is_some(), Do::Wall => crate::rank::walled(&lab.now), _ => true }
}
pub fn act(lab: &mut Lab, d: Do) {
    match d {
        Do::New => lab.fresh(),
        Do::Open => lab.ask(Purpose::Open),
        Do::Save => lab.save(),
        Do::SaveAs => lab.ask(Purpose::SaveAs),
        Do::Figure => picture(lab),
        Do::Undo => { lab.doc.history.back(&mut lab.now); lab.desk.on = false; }
        Do::Redo => { lab.doc.history.forward(&mut lab.now); lab.desk.on = false; }
        Do::Pin => lab.pin(),
        Do::Swap => lab.swap(),
        Do::Add => crate::runs::add(lab),
        Do::Vary => { (lab.desk.on, lab.dock, lab.dirty) = (false, Dock::Vary, true); }
        Do::Wall => crate::rank::best_wall(lab),
        Do::Engine | Do::Runs => { (lab.desk.on, lab.desk.whole, lab.dirty) = (d == Do::Runs, false, true); }
        Do::All => { (lab.desk.on, lab.desk.whole, lab.desk.chart, lab.dirty) = (true, true, true, true); }
        Do::Flat | Do::Cut => lab.flat = d == Do::Flat,
        Do::Whole => lab.refit = true,
        Do::Tracers => lab.tracers = !lab.tracers,
        Do::Guide => lab.guide = !lab.guide,
        Do::Help => lab.help = !lab.help,
    }
}
/// The picture of the flow as a figure: flat ones are drawn anew, the cut-open one is taken from the graphics chip.
pub fn picture(lab: &mut Lab) {
    if lab.desk.on && lab.desk.whole { lab.overview.save = true; return }
    let Some(f) = lab.frame().cloned() else { return };
    let (key, paper, t) = (lab.key(), lab.paper, picture_tag(lab));
    if lab.flat { let fig = figure::flow(&paper.space(0.5), &f, &key, lab.seen, paper.dots()); lab.keep(&format!("{key} in the flow"), fig, t); } else { lab.snap = Some(paper); lab.say("Taking the picture..."); }
}
pub fn keys(ctx: &egui::Context, lab: &mut Lab) {
    let typing = ctx.memory(|m| m.focused()).is_some_and(|id| egui::TextEdit::load_state(ctx, id).is_some());
    for (d, _, _, m, k) in ALL {
        // While a text is being typed, undo belongs to the text.
        if typing && matches!(d, Do::Undo | Do::Redo) { continue }
        if ctx.input_mut(|i| i.consume_shortcut(&KeyboardShortcut::new(m, k))) && can(lab, d) { act(lab, d); }
    }
}
pub fn menus(ui: &mut egui::Ui, lab: &mut Lab) {
    let mut wish = None;
    egui::MenuBar::new().ui(ui, |ui| {
        for menu in ["File", "Edit", "Engine", "View", "Help"] {
            ui.menu_button(menu, |ui| {
                ui.set_min_width(230.);
                let mut of: Vec<_> = ALL.iter().filter(|a| a.1 == menu).collect();
                if menu == "File" { of.swap(2, 3); } else if menu == "Edit" { of.reverse(); } else if menu == "Engine" { of.swap(0, 1); }
                for (d, _, name, m, k) in of {
                    let keys = ui.ctx().format_shortcut(&KeyboardShortcut::new(*m, *k));
                    if ui.add_enabled(can(lab, *d), egui::Button::new(*name).shortcut_text(keys)).clicked() { wish = Some(*d); ui.close(); }
                    if *d == Do::New { ui.menu_button("New from an example", |ui| crate::guide::examples(ui, lab)); }
                    if *d == Do::Open {
                        let recent = lab.doc.recent.clone();
                        ui.add_enabled_ui(!recent.is_empty(), |ui| ui.menu_button("Open again", |ui| for f in recent { if ui.button(f.file_name().map_or(String::new(), |n| n.to_string_lossy().into())).on_hover_text(f.display().to_string()).clicked() { lab.open(&f); ui.close(); } }));
                    }
                }
                if menu == "Help" { ui.separator(); ui.colored_label(DIM, crate::export::version()); }
            });
        }
        ui.separator();
        let left = lab.desk.shelf.read(|v| v.iter().filter(|r| matches!(r.state, State::Waiting | State::Running)).count());
        let (on, whole) = (lab.desk.on, lab.desk.whole);
        for (d, here, name, tip) in [
            (Do::Engine, !on, "Engine".to_string(), "The engine on the controls, solved as you change it"),
            (Do::Runs, on && !whole, if left > 0 { format!("Runs ({left} to go)") } else { "Runs".into() }, "The list of runs: sweeps, maps, audits, comparisons, rankings and searches"),
            (Do::All, on && whole, "All engines".into(), "Every kind of engine on one chart: efficiency against energy per kilogram"),
        ] { if ui.selectable_label(here, name).on_hover_text(tip).clicked() && !here { wish = Some(d); } }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.add_space(6.);
            let t = match &lab.doc.file { Some(f) => format!("{}{}", f.file_name().map_or(String::new(), |n| n.to_string_lossy().into()), if lab.doc.edited(&lab.now) { " (edited)" } else { "" }), None => "not in a file yet".into() };
            ui.add(egui::Label::new(egui::RichText::new(t).color(DIM)).truncate()).on_hover_text(lab.doc.file.as_ref().map_or("The window remembers this engine. Save it to keep a copy of your own.".into(), |f| f.display().to_string()));
        });
    });
    if let Some(d) = wish { act(lab, d); }
}
/// The buttons over the picture.
pub fn tools(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.horizontal(|ui| {
        if lab.desk.on && lab.desk.opened.is_some() {
            ui.selectable_value(&mut lab.desk.chart, true, "Results");
            if ui.selectable_value(&mut lab.desk.chart, false, "Flow").on_hover_text("The flow inside the engine opened last").clicked() { lab.dirty = true; }
            ui.separator();
        }
        if lab.desk.on && lab.desk.chart { ui.colored_label(DIM, "Kept on disk: a run cut off by closing the window goes on where it was."); return }
        ui.selectable_value(&mut lab.flat, true, "Flat");
        ui.selectable_value(&mut lab.flat, false, "Cut open");
        ui.separator();
        let key = lab.key();
        let Some(f) = lab.frame() else { return };
        let (choices, layer) = (f.choices(), f.layer(&key).map(|l| (l.label(lab.range.0), l.label(lab.range.1))));
        let name = choices.iter().find(|c| c.0 == key).map_or(String::new(), |c| c.1.clone());
        egui::ComboBox::from_id_salt("shown").width(170.).selected_text(name).show_ui(ui, |ui| for (k, n) in choices { if ui.selectable_label(k == key, n).clicked() { lab.shown = k.into(); } });
        // What does not fit goes first: the color scale, then the tracers.
        let room = ui.available_width() - 118.;
        if let (Some((lo, hi)), true) = (layer.filter(|_| key != SHOCKS), room > 270.) {
            ui.label(lo);
            let (r, _) = ui.allocate_exact_size(egui::vec2(120., 12.), egui::Sense::hover());
            for k in 0..60 { let c = view::color(k as f32 / 59.); ui.painter().rect_filled(egui::Rect::from_min_size(r.min + egui::vec2(k as f32 * 2., 0.), egui::vec2(2.5, 12.)), 0., Color32::from_rgb((c[0] * 255.) as u8, (c[1] * 255.) as u8, (c[2] * 255.) as u8)); }
            ui.label(hi);
        }
        if room > 90. && lab.frame().is_some_and(|f| !f.velocity.is_empty()) { ui.checkbox(&mut lab.tracers, "tracers"); }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| if paper_menu(ui, &mut lab.paper) { picture(lab); });
    });
}
/// What is being worked on, and the last thing to report.
pub fn status(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.horizontal(|ui| {
        ui.set_height(20.);
        if lab.job.is_some() { ui.spinner(); ui.label("Solving"); }
        else if lab.band.is_some() { ui.spinner(); ui.label(if lab.compute.away { "backhouse is working out the numbers and their error band" } else { "Refining the numbers and their error band" }); }
        else if let Some(a) = lab.got.as_ref().and_then(|g| g.full.as_ref()) { ui.colored_label(DIM, format!("Numbers: {} cells across, {:.1} s", a.cells_across, a.seconds)); }
        else { ui.colored_label(DIM, "Numbers: quick look"); }
        ui.separator();
        match (lab.progress, lab.fine_now()) {
            (Some(p), _) if lab.resolves() => { ui.label("Resolving the flow"); ui.add(egui::ProgressBar::new(p).desired_width(80.).desired_height(8.)); }
            (_, Some(f)) => { ui.colored_label(DIM, format!("Picture: resolved flow, {} cells across{}", f.nr, if f.settled { "" } else { ", NOT settled" })).on_hover_text(&lab.chip_name); }
            _ => if let Some(g) = &lab.got { ui.colored_label(DIM, if g.case.family() == crucible::case::Family::Beam { "Picture: tracks of single particles in the field".into() } else { format!("Picture: steady flow, {} cells across", g.frame.nr()) }); },
        }
        let running = lab.desk.shelf.read(|v| v.iter().find(|r| r.state == State::Running).map(|r| (r.id.clone(), r.run.name.clone())));
        if let Some((id, n)) = running { ui.separator(); ui.label(figure::cut(&format!("Run: {n}"), 13., 220.)); if let Some(p) = lab.desk.shelf.progress(&id) { ui.add(egui::ProgressBar::new(p.share as f32).desired_width(80.).desired_height(8.)); } }
        else if lab.desk.shelf.held.load(Ordering::Relaxed) && lab.desk.shelf.read(|v| v.iter().any(|r| r.state == State::Waiting && r.run.machine == Machine::ThisMac)) { ui.separator(); ui.colored_label(WARN, "Waiting runs are held: let them go under Runs"); }
        // Good news fades, bad news stays until it is read.
        if lab.said.as_ref().is_some_and(|s| !s.bad && s.at.elapsed().as_secs() > 12) { lab.said = None; }
        if let Some(s) = &lab.said {
            let (t, hue) = (s.text.clone(), if s.bad { Color32::from_rgb(255, 150, 110) } else { Color32::from_rgb(140, 210, 160) });
            let file = lab.shown_file.clone().filter(|f| t.contains(&*f.display().to_string()));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("x").clicked() { lab.said = None; }
                if let Some(f) = file { if ui.small_button("Open it").clicked() { let _ = std::process::Command::new("open").arg(f).spawn(); } }
                ui.add(egui::Label::new(egui::RichText::new(&t).color(hue)).truncate()).on_hover_text(&t);
            });
        }
    });
}
pub fn help(ctx: &egui::Context, lab: &mut Lab) {
    let mut open = lab.help;
    egui::Window::new("Keys and mouse").open(&mut open).resizable(false).collapsible(false).show(ctx, |ui| {
        egui::Grid::new("keys").num_columns(2).spacing([24., 4.]).show(ui, |ui| for (_, menu, name, m, k) in ALL { ui.label(format!("{menu}: {}", name.trim_end_matches("..."))); ui.monospace(ctx.format_shortcut(&KeyboardShortcut::new(m, k))); ui.end_row(); });
        ui.separator();
        for t in ["Drop an engine file, a saved run or a figure made here on the window to open it.", "In the picture: point to read values, drag to move or turn, scroll to zoom, right-click for the whole engine.", "Under the picture: drag the dots to reshape the wall.", "Any number can be dragged sideways, or clicked and typed.", "± gives an input a range that the error band takes in."] { ui.label(t); }
    });
    lab.help = open;
}
