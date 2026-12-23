//! Where everything stands in the window, and the small things its parts share.
use crate::{bar, case, controls, export::*, figure::{self, Curve, Figure, Hue, Lines, Space}, lab::*, results, shape};
use bevy::prelude::{ResMut, Result};
use bevy_egui::{egui::{self, Color32}, EguiContexts};

/// Secondary text: quieter than the labels but still easy to read.
pub const DIM: Color32 = Color32::from_gray(165);
pub const WARN: Color32 = Color32::from_rgb(240, 200, 110);
pub const LINE: Color32 = Color32::from_rgb(245, 170, 80);

/// Seconds as a person would say them.
pub fn spell(s: f64) -> String { if s < 90. { format!("{s:.0} s") } else if s < 5400. { format!("{:.0} min", s / 60.) } else { format!("{:.1} h", s / 3600.) } }
pub fn capital(s: &str) -> String { let mut c = s.chars(); c.next().map_or(String::new(), |f| f.to_uppercase().chain(c).collect()) }

/// How a figure goes on paper, and the button that saves it. True when it is pressed.
pub fn paper_menu(ui: &mut egui::Ui, p: &mut Paper) -> bool {
    let mut go = false;
    egui::containers::menu::MenuButton::new("Save figure").config(egui::containers::menu::MenuConfig::new().close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside)).ui(ui, |ui| {
        ui.set_min_width(250.);
        ui.horizontal(|ui| { ui.label("As"); for k in Kind::ALL { ui.selectable_value(&mut p.kind, k, k.ending().to_uppercase()); } });
        ui.horizontal(|ui| { ui.label("Width"); for (w, n) in [(85., "column"), (160., "text"), (250., "slide")] { ui.selectable_value(&mut p.mm, w, n); } ui.add(egui::DragValue::new(&mut p.mm).range(40.0..=600.).suffix(" mm")); });
        ui.horizontal(|ui| { ui.label("Writing"); ui.add(egui::DragValue::new(&mut p.font).range(5.0..=24.).speed(0.05).max_decimals(1).suffix(" points")); });
        ui.checkbox(&mut p.dark, "on a dark ground");
        ui.checkbox(&mut p.caption, "print the engine and settings under it");
        ui.colored_label(DIM, "Every figure carries its engine: drop the file on this window to get it back.");
        if ui.button("Save...").clicked() { go = true; ui.close(); }
    });
    go
}
/// A button that saves what `make` draws. It gets the room on the page and how many picture points to a point.
pub fn saver(ui: &mut egui::Ui, lab: &mut Lab, what: &str, tag: Tag, make: impl Fn(&Space, f32) -> Figure) { if paper_menu(ui, &mut lab.paper) { let f = make(&lab.paper.space(0.62), lab.paper.dots()); lab.keep(what, f, tag); } }
impl Lab {
    /// Ask where a figure should go, and write it there.
    pub fn keep(&mut self, what: &str, figure: Figure, tag: Tag) { let name = format!("{}, {what}", tag.name); let paper = self.paper; self.ask(crate::doc::Purpose::Figure(Box::new(Job { name, figure, paper, tag }))); }
}
/// What stands behind the results on show for the engine on the controls.
pub fn live_tag(lab: &Lab) -> Tag {
    let s = lab.got.as_ref().map_or(&lab.now, |g| &g.case);
    let how = match lab.got.as_ref().and_then(|g| g.full.as_ref()) { Some(a) => format!("steady solver on {} cells across, error runs on {}", a.cells_across, a.plan.band_nr), None => "steady solver, quick look on 12 cells across".into() };
    let simple = lab.assume.simplified(&lab.now);
    Tag { name: s.name().to_string(), settings: format!("{}; {how}; {}{}", case::line(s), s.family().level().name(), if simple.is_empty() { String::new() } else { format!("; simplified: {}", simple.join(", ")) }), version: version(), engine: case::write(s) }
}
/// The same for the picture, which may be the resolved flow or the inside of an engine from the list of runs.
pub fn picture_tag(lab: &Lab) -> Tag {
    if let (true, Some(o)) = (lab.desk.on, &lab.desk.opened) { return Tag { name: o.name.clone(), settings: format!("{}; steady solver on {} cells across, in vacuum", case::line(&o.case), o.frame.nr()), version: version(), engine: case::write(&o.case) } }
    let t = live_tag(lab);
    let s = lab.got.as_ref().map_or(&lab.now, |g| &g.case);
    match lab.fine_now() { Some(f) => Tag { settings: format!("{}; resolved flow on {} cells across at {:.1} kPa outside{}", case::line(s), f.nr, f.p_air / 1e3, if f.settled { "" } else { ", not settled" }), ..t }, None => Tag { settings: format!("{}; steady flow on {} cells across", case::line(s), lab.frame().map_or(0, |f| f.nr())), ..t } }
}

/// The gas under the cursor.
fn probe(ctx: &egui::Context, lab: &Lab) {
    let (Some((z, r)), Some(f), Some(at)) = (lab.probe, lab.frame(), ctx.pointer_hover_pos()) else { return };
    let Some((i, j)) = f.net.find(z, r) else { return };
    egui::Area::new("probe".into()).fixed_pos(at + egui::vec2(16., 14.)).order(egui::Order::Tooltip).interactable(false).show(ctx, |ui| egui::Frame::popup(ui.style()).show(ui, |ui| {
        ui.set_max_width(230.);
        for l in f.layers.iter() { ui.label(format!("{} {} {}", l.name, crate::view::short(l.values[i * f.nr() + j] as f64), l.unit)); }
        ui.colored_label(DIM, format!("{:.1} mm past the throat, {:.1} mm out", z * 1e3, r * 1e3));
    }));
}

/// The curves along the wall chosen to be on show.
fn along(lab: &Lab) -> Vec<Lines> {
    lab.got.iter().flat_map(|g| &g.out.curves).filter(|c| lab.curve.is_none_or(|n| n == c.name)).map(|c| {
        // Meters for large things, millimeters for small ones.
        let long = c.x.last().zip(c.x.first()).is_some_and(|(b, a)| b - a > 3.);
        let ((f, unit), k) = (case::people(c.unit), if long { 1. } else { 1e3 });
        let at = c.x.iter().zip(&c.y).map(|(x, y)| (k * x, [f * y; 3])).collect();
        Lines { x: capital(&if long { c.along.to_string() } else { c.along.replace("(m)", "(mm)") }), y: if unit.is_empty() { c.name.into() } else { format!("{} ({unit})", c.name) }, curves: vec![Curve { name: c.name.into(), hue: Hue::First, band: false, dots: false, at }], places: c.mark.iter().map(|m| (k * m.0, m.1.to_string())).collect(), from_zero: true, ..Default::default() }
    }).collect()
}
/// The strip under the picture: the wall to pull about, the curves along it, or a sweep of one input.
fn dock(ui: &mut egui::Ui, lab: &mut Lab) {
    let of = if lab.dock == Dock::Wall { along(lab) } else { vec![] };
    ui.horizontal(|ui| {
        for (d, n) in [(Dock::Shape, "Shape"), (Dock::Wall, "Along the engine"), (Dock::Vary, "Vary one input")] { ui.selectable_value(&mut lab.dock, d, n); }
        ui.separator();
        match lab.dock {
            Dock::Shape => { ui.add(egui::Label::new(egui::RichText::new(if lab.now.gas().is_some() { "Drag the dots to reshape the wall." } else if shape::coils(&mut lab.now).is_some() { "Drag the dots to move the coils." } else { "" }).color(DIM)).truncate()); }
            Dock::Wall => {
                let names: Vec<&'static str> = lab.got.iter().flat_map(|g| &g.out.curves).map(|c| c.name).collect();
                ui.selectable_value(&mut lab.curve, None, "all");
                for n in names { ui.selectable_value(&mut lab.curve, Some(n), n.split(',').next().unwrap().trim_end_matches(" along the wall")); }
                let t = live_tag(lab);
                if !of.is_empty() { ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| saver(ui, lab, "along the engine", t, |s, _| if of.len() == 1 { figure::lines(s, &of[0]).0 } else { figure::stack(s, of.iter().map(|l| (String::new(), figure::lines(&Space { h: 0.38 * s.w, ..*s }, l).0)).collect()) })); }
            }
            Dock::Vary => { ui.add(egui::Label::new(egui::RichText::new("The engine on the controls, taken through a range of one input.").color(DIM)).truncate()); }
        }
    });
    // The strip keeps its height whatever is in it.
    let size = ui.available_size();
    ui.allocate_ui(size, |ui| { ui.set_min_size(size); match lab.dock {
        Dock::Shape => shape::editor(ui, lab),
        Dock::Wall => {
            let (r, _) = ui.allocate_exact_size(ui.available_size(), egui::Sense::hover());
            let w = r.width() / of.len().max(1) as f32;
            for (k, l) in of.iter().enumerate() { figure::lines(&Space { font: 11.5, ..Space::screen(egui::vec2(w - 6., r.height())) }, l).0.paint(ui.painter(), r.min + egui::vec2(k as f32 * w, 0.)); }
        }
        Dock::Vary => crate::runs::varied(ui, lab),
    } });
}

pub fn panels(mut contexts: EguiContexts, mut lab: ResMut<Lab>) -> Result {
    all(contexts.ctx_mut()?, &mut lab);
    Ok(())
}
/// The whole interface for one frame.
pub fn all(ctx: &egui::Context, lab: &mut Lab) {
    let mut root = egui::Ui::new(ctx.clone(), "root".into(), egui::UiBuilder::new().layer_id(egui::LayerId::background()).max_rect(ctx.viewport_rect()));
    bar::keys(ctx, lab);
    let before = (lab.now.clone(), lab.assume.clone(), lab.km, lab.vacuum);
    let mut high = egui::Panel::top("menus").resizable(false).show(&mut root, |ui| bar::menus(ui, lab)).response.rect.height();
    let mut low = egui::Panel::bottom("status").resizable(false).show(&mut root, |ui| bar::status(ui, lab)).response.rect.height();
    if lab.desk.on && lab.desk.whole {
        let [left, right, top] = crate::overview::panels(&mut root, lab);
        lab.panels = [left, right, low, high + top];
    } else if lab.desk.on {
        let [left, right, top] = crate::runs::panels(&mut root, lab);
        lab.panels = [left, right, low, high + top];
    } else {
        let left = egui::Panel::left("inputs").resizable(false).exact_size(340.).show(&mut root, |ui| { egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| controls::all(ui, lab)); }).response.rect.width();
        let right = egui::Panel::right("results").resizable(false).exact_size(370.).show(&mut root, |ui| { egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| results::all(ui, lab)); }).response.rect.width();
        low += egui::Panel::bottom("dock").resizable(true).default_size(230.).size_range(180.0..=560.).show(&mut root, |ui| dock(ui, lab)).response.rect.height();
        if lab.welcome { high += egui::Panel::top("welcome").resizable(false).show(&mut root, |ui| crate::guide::welcome(ui, lab)).response.rect.height(); }
        high += egui::Panel::top("tools").resizable(false).show(&mut root, |ui| bar::tools(ui, lab)).response.rect.height();
        lab.panels = [left, right, low, high];
    }
    if lab.help { bar::help(ctx, lab); }
    if lab.guide { crate::guide::page(ctx, lab); }
    if (&lab.now, &lab.assume, lab.km, lab.vacuum) != (&before.0, &before.1, before.2, before.3) { lab.touch(); }
    let busy = ctx.input(|i| i.pointer.any_down()) || ctx.memory(|m| m.focused()).is_some_and(|id| egui::TextEdit::load_state(ctx, id).is_some());
    let now = lab.now.clone();
    lab.doc.history.watch(&now, busy);
    // A menu, a list or a dialog over the picture keeps the mouse to itself.
    lab.taken = ctx.egui_is_using_pointer() || ctx.pointer_hover_pos().and_then(|p| ctx.layer_id_at(p)).is_some_and(|l| !matches!(l.order, egui::Order::Background | egui::Order::Tooltip));
    if !(lab.desk.on && lab.desk.chart) && !lab.taken { probe(ctx, lab); }
}
