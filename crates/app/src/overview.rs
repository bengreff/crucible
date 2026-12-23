//! Every kind of engine on the same axes: efficiency against energy per kilogram, from the finished runs and the engine on the controls.
use crate::{case, export::{version, Tag}, figure::{self, At, Figure, Hue, Mark, Plane, Space}, lab::*, panels::*};
use bevy_egui::egui::{self, RichText};
use crucible::{case::{quantity, Family, Level}, runs::*};
use std::{collections::BTreeSet, sync::Arc};

/// One engine: energy per kilogram [MJ/kg] and both efficiencies [%], each as value, low and high end.
#[derive(Clone)]
pub struct Dot { name: String, key: String, x: [f64; 3], y: [[f64; 3]; 2] }
/// What one run puts on the chart: engines on their own, or a line through them.
#[derive(Clone)]
pub struct Series { id: String, name: String, family: Family, line: bool, dots: Vec<Dot> }
#[derive(Default)]
pub struct Overview { /** Runs left off the chart. */ pub off: BTreeSet<String>, /** Whether to count only what a nozzle could steer. */ pub steer: bool, pub fit: bool, /** The chart is wanted as a figure. */ pub save: bool, had: Option<(u64, Arc<Vec<Series>>)> }

fn dot(name: &str, key: &str, get: impl Fn(&str) -> Option<[f64; 3]>) -> Option<Dot> {
    let of = |k: &str| { let f = quantity(k)?.shown.0; get(k).map(|v| v.map(|x| f * x)).filter(|v| v[0].is_finite()) };
    let all = of("efficiency")?;
    // Hot gas has no such number of its own, because a wall can turn all of it.
    Some(Dot { name: name.into(), key: key.into(), x: of("energy_per_kg").filter(|v| v[0] > 0.)?, y: [all, of("efficiency_steerable").unwrap_or(all)] })
}
fn series(r: &Record) -> Option<Series> {
    let wants = |k: &str| match &r.run.kind { Kind::Map { .. } | Kind::Audit => false, Kind::Search { .. } => k == "a", Kind::Frontier { .. } => k.starts_with("best "), _ => true };
    let dots: Vec<(Dot, Family)> = r.steps().iter().filter(|s| wants(&s.key)).filter_map(|s| {
        let p = r.parts.get(&s.key)?;
        let alone = matches!(r.run.kind, Kind::Engine { .. });
        Some((dot(if alone { &r.run.name } else { &s.label }, &s.key, |k| p.values.get(k).copied())?, s.engine.family()))
    }).collect();
    let family = dots.first()?.1;
    Some(Series { id: r.id.clone(), name: r.run.name.clone(), family, line: matches!(r.run.kind, Kind::Sweep { .. } | Kind::Frontier { .. }), dots: dots.into_iter().map(|d| d.0).collect() })
}
/// One series for each family a run mixes, so that every engine has its own color.
fn split(r: &Record) -> Vec<Series> {
    let mut v = vec![];
    if let Kind::Compare { .. } | Kind::Rank { .. } = r.run.kind {
        let steps = r.steps();
        if let Some(s) = series(r) { for f in Family::ALL { let dots: Vec<Dot> = s.dots.iter().filter(|d| steps.iter().any(|t| t.key == d.key && t.engine.family() == f)).cloned().collect(); if !dots.is_empty() { v.push(Series { family: f, dots, ..s.clone() }); } } }
    } else { v.extend(series(r)); }
    v
}
fn hue(f: Family) -> Hue { match f { Family::Gas => Hue::First, Family::MagneticNozzle => Hue::Second, Family::Beam => Hue::Good } }

/// The chart, and where each engine stands on it.
fn chart(s: &Space, v: &[&Series], steer: bool, fit: bool) -> (Figure, Vec<(At, usize, usize)>) {
    let mut f = Figure::new(s);
    let (g, u) = (s.font, s.u());
    let y = |d: &Dot| d.y[steer as usize];
    let all = || v.iter().flat_map(|s| &s.dots);
    // The names of the families, in as many rows as they need.
    let (mut a, mut b) = (0.4 * g, 0.8 * g);
    for k in Family::ALL.into_iter().filter(|k| v.iter().any(|s| s.family == *k)) {
        let t = format!("{} ({})", k.name(), k.level().name());
        let w = figure::width(&t, g) + 2.6 * g;
        if a > 1. * g && a + w > s.w { (a, b) = (0.4 * g, b + 1.5 * g); }
        mark(&mut f, [a, b], 3.6 * u, k);
        f.text([a + 0.8 * g, b], g, Hue::Text, -1, 0, t);
        a += w;
    }
    let (lo, hi) = all().fold((f64::MAX, f64::MIN), |(a, b), d| (a.min(d.x[1]), b.max(d.x[2])));
    let (mut x0, mut x1) = if lo > hi { (1., 11.) } else if fit { let (a, b) = (lo.log10(), hi.log10()); let e = (0.08 * (b - a)).max(0.05); (a - e, b + e) } else { (lo.log10().floor().min(1.), hi.log10().ceil().max(11.)) };
    if x1 - x0 < 0.1 { (x0, x1) = (x0 - 0.05, x1 + 0.05); }
    let (mut y0, mut y1) = (0f64, 100f64);
    if fit && lo <= hi { let (a, b) = all().map(y).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v[1]), b.max(v[2]))); let e = (0.08 * (b - a)).max(1.); (y0, y1) = ((a - e).max(0.), (b + e).min(100.)); }
    let title = if steer { "Efficiency of the nozzle (%)" } else { "Efficiency (%)" };
    let p = Plane::log(&mut f, s, (x0, x1), (y0, y1), ("Energy set free per kilogram that leaves (MJ/kg)", title), b + 0.7 * g);
    let at = |x: f64, y: f64| p.at(x.max(1e-9).log10(), y);
    let mut place = vec![];
    let wide = |s: &Series| { let (a, b) = s.dots.iter().map(|d| at(d.x[0], 0.)[0]).fold((f32::MAX, f32::MIN), |(a, b), x| (a.min(x), b.max(x))); b - a > 14. * u };
    for (i, s) in v.iter().enumerate() {
        let (h, known) = (hue(s.family), s.family.level() == Level::Tested);
        if s.line && s.dots.len() > 1 {
            // An upright line has no room for a band beside it: its points get bars instead.
            if wide(s) { f.marks.push(Mark::Band { low: s.dots.iter().map(|d| at(d.x[0], y(d)[1])).collect(), high: s.dots.iter().map(|d| at(d.x[0], y(d)[2])).collect(), hue: h, fade: 0.18 }); }
            f.marks.push(Mark::Line { at: s.dots.iter().map(|d| at(d.x[0], y(d)[0])).collect(), w: 1.7 * u, hue: h, dash: !known, fade: 1. });
        }
        for (k, d) in s.dots.iter().enumerate() {
            let c = at(d.x[0], y(d)[0]);
            if !s.line || !wide(s) {
                f.line(vec![at(d.x[0], y(d)[1]), at(d.x[0], y(d)[2])], 1.2 * u, h);
                f.line(vec![at(d.x[1], y(d)[0]), at(d.x[2], y(d)[0])], 1.2 * u, h);
            }
            mark(&mut f, c, if s.line { 2.6 } else { 4.2 } * u, s.family);
            place.push((c, i, k));
        }
    }
    // Names beside the points, where they cover neither a point nor another name; the rest can be pointed at.
    let mut full: Vec<[f32; 4]> = place.iter().map(|(c, ..)| [c[0] - 4. * u, c[1] - 4. * u, c[0] + 4. * u, c[1] + 4. * u]).collect();
    for (c, i, k) in &place {
        let s = v[*i];
        if s.line && *k + 1 < s.dots.len() { continue }
        let t = figure::cut(if s.line { &s.name } else { &s.dots[*k].name }, 0.92 * g, 0.4 * (p.max[0] - p.min[0]));
        let (w, h) = (figure::width(&t, 0.92 * g), 1.05 * g);
        let gap = 8. * u;
        for (x, y) in [(c[0] + gap, c[1]), (c[0] - gap - w, c[1]), (c[0] + gap, c[1] - 1.2 * g), (c[0] + gap, c[1] + 1.2 * g), (c[0] - gap - w, c[1] - 1.2 * g), (c[0] - gap - w, c[1] + 1.2 * g), (c[0] + gap, c[1] - 2.4 * g), (c[0] + gap, c[1] + 2.4 * g)] {
            let r = [x, y - 0.5 * h, x + w, y + 0.5 * h];
            if r[0] < p.min[0] || r[2] > p.max[0] || r[1] < p.min[1] || r[3] > p.max[1] || full.iter().any(|q| r[0] < q[2] && q[0] < r[2] && r[1] < q[3] && q[1] < r[3]) { continue }
            f.text([x, y], 0.92 * g, Hue::Text, -1, 0, t);
            full.push(r);
            break
        }
    }
    (f, place)
}
/// Filled where real engines stand behind the numbers, hollow where not.
fn mark(f: &mut Figure, at: At, r: f32, k: Family) { f.marks.push(if k.level() == Level::Tested { Mark::Dot { at, r, hue: hue(k) } } else { Mark::Ring { at, r, w: 0.45 * r, hue: hue(k) } }); }

pub fn panels(root: &mut egui::Ui, lab: &mut Lab) -> [f32; 3] {
    let turn = lab.desk.shelf.turn();
    if lab.overview.had.as_ref().is_none_or(|h| h.0 != turn) { lab.overview.had = Some((turn, Arc::new(lab.desk.shelf.read(|v| v.iter().flat_map(split).collect())))); }
    let runs = lab.overview.had.as_ref().unwrap().1.clone();
    let mut all: Vec<Series> = runs.to_vec();
    if let Some(g) = lab.got.as_ref().filter(|g| lab.current(g)) {
        let get = |k: &str| g.full.as_ref().and_then(|a| a.bands.get(k)).map(|b| [b.central, b.lo(), b.hi()]).or_else(|| g.out.numbers.get(k).map(|v| [*v; 3]));
        if let Some(d) = dot(g.case.name(), "", get) { all.push(Series { id: "now".into(), name: format!("On the controls: {}", g.case.name()), family: g.case.family(), line: false, dots: vec![d] }); }
    }
    let left = egui::Panel::left("shown engines").resizable(false).exact_size(330.).show(root, |ui| egui::ScrollArea::vertical().auto_shrink(false).show(ui, |ui| {
        ui.add_space(6.);
        ui.heading("All engines");
        ui.label("Every kind of engine on the same axes: how much energy each kilogram of its exhaust was given, and how much of that ends up as a straight, even jet.");
        ui.add_space(6.);
        ui.strong("Efficiency of");
        let o = &mut lab.overview;
        ui.radio_value(&mut o.steer, false, "all the energy set free").on_hover_text(quantity("efficiency").map_or("", |q| q.meaning));
        ui.radio_value(&mut o.steer, true, "what the nozzle could steer").on_hover_text("Leaves out what no nozzle of that kind can turn, such as gamma rays. For hot gas both are the same.");
        ui.checkbox(&mut o.fit, "zoom in on what is shown");
        ui.add_space(6.);
        ui.separator();
        ui.horizontal(|ui| { ui.strong("On the chart"); if ui.small_button("all").clicked() { o.off.clear(); } if ui.small_button("none").clicked() { o.off = all.iter().map(|s| s.id.clone()).collect(); } });
        let mut seen = BTreeSet::new();
        for s in all.iter().rev().filter(|s| seen.insert(s.id.clone())) {
            let mut on = !o.off.contains(&s.id);
            ui.horizontal(|ui| {
                let c = ui.checkbox(&mut on, "");
                ui.add(egui::Label::new(RichText::new(&s.name).color(hue(s.family).screen())).truncate()).on_hover_text(s.dots.iter().map(|d| d.name.as_str()).collect::<Vec<_>>().join("\n"));
                if c.changed() { if on { o.off.remove(&s.id); } else { o.off.insert(s.id.clone()); } }
            });
        }
        if runs.is_empty() { ui.colored_label(DIM, "Finished runs appear here by themselves: single engines, comparisons and rankings as points, sweeps as lines."); }
    })).response.rect.width();
    egui::CentralPanel::default().frame(egui::Frame::NONE.fill(egui::Color32::from_gray(24)).inner_margin(12.)).show(root, |ui| {
        let on: Vec<&Series> = all.iter().filter(|s| !lab.overview.off.contains(&s.id)).collect();
        let (steer, fit) = (lab.overview.steer, lab.overview.fit);
        let t = Tag { name: "All engines".into(), settings: on.iter().map(|s| format!("{} ({}, {})", s.name, s.family.name(), s.family.level().name())).collect::<Vec<_>>().join("; "), version: version(), engine: String::new() };
        if std::mem::take(&mut lab.overview.save) && !on.is_empty() { let f = chart(&lab.paper.space(0.62), &on, steer, fit).0; lab.keep("efficiency", f, t.clone()); }
        ui.horizontal(|ui| { if !on.is_empty() { saver(ui, lab, if steer { "efficiency of the nozzle" } else { "efficiency" }, t, |s, _| chart(s, &on, steer, fit).0); } ui.colored_label(DIM, "Point at an engine to read it, click it to open its run."); });
        if on.is_empty() { ui.centered_and_justified(|ui| ui.colored_label(DIM, "Nothing is chosen. Tick something on the left.")); return }
        let (area, resp) = ui.allocate_exact_size(ui.available_size(), egui::Sense::click());
        let (f, place) = chart(&Space { font: 13., ..Space::screen(area.size()) }, &on, steer, fit);
        f.paint(ui.painter(), area.min);
        let near = resp.hover_pos().and_then(|h| place.iter().map(|p| ((area.min + egui::vec2(p.0[0], p.0[1])).distance(h), p)).filter(|p| p.0 < 16.).min_by(|a, b| a.0.total_cmp(&b.0)).map(|p| p.1));
        let Some((_, i, k)) = near else { return };
        let (s, d) = (on[*i], &on[*i].dots[*k]);
        let (e, x) = (d.y[steer as usize], d.x);
        let to = |v: [f64; 3], n: &dyn Fn(f64) -> String| if v[1] < v[2] { format!(" ({} to {})", n(v[1]), n(v[2])) } else { String::new() };
        if resp.clicked() && s.id != "now" { lab.desk.choose(&s.id); lab.desk.point = Some(d.key.clone()).filter(|k| !k.is_empty()); lab.desk.whole = false; }
        resp.on_hover_text(format!("{}\n{}\nefficiency {:.1}%{}\n{} MJ/kg{}\n{}, {}", d.name, s.name, e[0], to(e, &|v| format!("{v:.1}")), case::four(x[0]), to(x, &case::four), s.family.name(), s.family.level().name()));
    });
    [left, 0., 0.]
}
