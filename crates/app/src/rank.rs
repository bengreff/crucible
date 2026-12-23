//! Rankings of many engines, and searches for the best one: how each is set up, and what the middle of the window shows of it.
use crate::{case::{self, plain, Assumptions, Case, Quantity, QUANTITIES}, controls, figure::{self, At, Curve, Figure, Hue, Lines, Mark, Space}, lab::*, panels::*, runs::{against, empty, tag}};
use bevy_egui::egui::{self, RichText};
use crucible::{runs::*, spec::NozzleSpec};
use std::sync::Arc;

/// Rank these engines, at once. Two of one name would be told apart by nothing, so they get numbers.
pub fn these(lab: &mut Lab, name: String, mut v: Vec<Case>, assume: Assumptions) {
    for k in 1..v.len() { let mut n = 2; while v[..k].iter().any(|c| c.name() == v[k].name()) { let t = format!("{} ({n})", v[k].name().split(" (").next().unwrap_or("")); v[k].rename(t); n += 1; } }
    let engine = v.remove(0);
    lab.launch(Run { name, engine, assume, kind: Kind::Rank { others: v, by: Goal::default() }, effort: Effort::Standard, machine: Machine::ThisMac, cores: 0 });
}
/// Whether an engine has a wall that `best_wall` can look for.
pub fn walled(c: &Case) -> bool { c.gas().is_some_and(|s| !matches!(s.shape.nozzle, NozzleSpec::Spike { .. })) }
/// Look for the wall of this length and exit area that gives the most specific impulse.
pub fn best_wall(lab: &mut Lab) {
    if let Err(e) = lab.now.check() { lab.complain(format!("There is no engine to start from: {e}.")); return }
    let Some((engine, over, seeds)) = wall_search(&lab.now) else { lab.complain("This engine has no wall to look for."); return };
    lab.launch(Run { name: format!("Best wall for {}", engine.name()), engine, assume: lab.assume.clone(), kind: Kind::Search { over, by: Goal::default(), tries: 200, seeds }, effort: Effort::ByHand { nr: 32, band_nr: 16 }, machine: Machine::ThisMac, cores: 0 });
}

/// What counts as better.
fn goal(ui: &mut egui::Ui, g: &mut Goal) {
    ui.horizontal(|ui| {
        if ui.selectable_label(!g.least, "most").clicked() { g.least = false; }
        if ui.selectable_label(g.least, "least").clicked() { g.least = true; }
        egui::ComboBox::from_id_salt("goal").width(190.).selected_text(case::quantity(&g.quantity).map_or("", |q| q.name)).show_ui(ui, |ui| for q in QUANTITIES.iter().filter(|q| q.band) { if ui.selectable_label(g.quantity == q.key, q.name).on_hover_text(q.meaning).clicked() { g.quantity = q.key.into(); } });
    });
}
pub fn rank_settings(ui: &mut egui::Ui, lab: &mut Lab, r: &Record, others: &mut Vec<Case>, by: &mut Goal) {
    ui.colored_label(DIM, "best first, by the"); goal(ui, by);
    ui.colored_label(DIM, "this engine, and:");
    let mut gone = None;
    for (k, o) in others.iter().enumerate() { ui.horizontal(|ui| {
        if ui.small_button("x").on_hover_text("Leave this one out").clicked() { gone = Some(k); }
        ui.add(egui::Label::new(o.name()).truncate()).on_hover_text(case::line(o));
    }); }
    if let Some(k) = gone { others.remove(k); }
    let more: Vec<Case> = std::iter::once(lab.now.clone()).chain(lab.pinned.iter().map(|p| p.case.clone())).chain(lab.desk.shelf.read(|v| v.iter().filter(|o| o.id != r.id).map(|o| o.assessment().map_or(o.run.engine.clone(), |a| a.engine.clone())).collect::<Vec<_>>())).collect();
    ui.menu_button("Add an engine", |ui| egui::ScrollArea::vertical().max_height(320.).show(ui, |ui| for (k, c) in more.into_iter().enumerate() {
        let t = if k == 0 { format!("the one on the controls: {}", c.name()) } else { c.name().to_string() };
        if ui.button(t).on_hover_text(case::line(&c)).clicked() { let mut c = c; let mut n = 2; let base = c.name().to_string(); while c.name() == r.run.engine.name() || others.iter().any(|o| o.name() == c.name()) { c.rename(format!("{base} ({n})")); n += 1; } others.push(c); }
    }));
}
pub fn search_settings(ui: &mut egui::Ui, c: &Case, over: &mut Vec<Span>, by: &mut Goal, tries: &mut usize) {
    ui.colored_label(DIM, "look for the"); goal(ui, by);
    ui.colored_label(DIM, "by changing, all at once:");
    let mut gone = None;
    let many = over.len() > 1;
    for (k, s) in over.iter_mut().enumerate() {
        let mut v = Vary { input: s.input.clone(), from: s.from, to: s.to, points: 2 };
        ui.horizontal(|ui| { controls::vary_box(ui, &format!("over{k}"), &mut v, c, 230.); if many && ui.small_button("x").clicked() { gone = Some(k); } });
        ui.horizontal(|ui| { controls::ends(ui, &mut v, c); ui.colored_label(DIM, format!("now {}", c.input(&v.input).and_then(|i| i.get(c)).map_or(String::new(), plain))); });
        *s = Span { input: v.input, from: v.from, to: v.to };
    }
    if let Some(k) = gone { over.remove(k); }
    if over.len() < 12 && ui.button("Change one more").clicked() { if let Some(s) = span(c, over) { over.push(s); } }
    ui.horizontal(|ui| { ui.label("at most"); ui.add(egui::DragValue::new(tries).speed(1.).range(14..=5000)); ui.label("tries"); });
    ui.colored_label(DIM, "It ends sooner when nothing gets better any more.");
}
/// The next input a search does not change yet, with the range usual for a sweep.
fn span(c: &Case, had: &[Span]) -> Option<Span> { c.inputs().filter(|i| !had.iter().any(|s| s.input == i.key)).find_map(|i| Vary::new(i, c, 2)).map(|v| Span { input: v.input, from: v.from.min(v.to), to: v.from.max(v.to) }) }
/// A search to start from: the wall where there is one, else the first two inputs.
pub fn search(r: &Run) -> Option<(Case, Kind)> {
    let (c, over, seeds) = wall_search(&r.engine).or_else(|| { let mut v = vec![]; while let Some(s) = span(&r.engine, &v).filter(|_| v.len() < 2) { v.push(s); } (!v.is_empty()).then(|| (r.engine.clone(), v, vec![])) })?;
    Some((c, Kind::Search { over, by: Goal::default(), tries: 200, seeds }))
}

/// One engine of a ranking, in words and as a place on the line.
struct Row { name: String, value: Option<[f64; 3]>, under: String, side: String, more: String, tie: bool }
const HIGH: f32 = 2.9;
/// The ranking as a figure: name and value on the left, its band in the middle, how far it is behind on the right.
fn table(s: &Space, title: &str, rows: &[Row]) -> Figure {
    let (g, u) = (s.font, s.u());
    let (small, head) = (0.86 * g, 1.9 * g);
    let mut f = Figure { w: s.w, h: head + rows.len() as f32 * HIGH * g + 0.3 * g, marks: vec![] };
    let wide = |v: &dyn Fn(&Row) -> f32, most: f32| rows.iter().map(v).fold(0., f32::max).min(most * s.w);
    let num = 2.2 * g;
    let left = num + wide(&|r| figure::width(&r.name, g).max(figure::width(&r.under, small)), 0.34) + 1.2 * g;
    let right = s.w - wide(&|r| figure::width(&r.side, g).max(figure::width(&r.more, small)), 0.3) - 0.6 * g;
    let (lo, hi) = rows.iter().filter_map(|r| r.value).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v[1]), b.max(v[2])));
    let edge = 0.05 * (hi - lo).max(1e-6 * hi.abs()).max(1e-12);
    let (a, b) = (left, (right - 1.2 * g).max(left + 20.));
    let x = |v: f64| a + (b - a) * ((v - lo + edge) / (hi - lo + 2. * edge)) as f32;
    let foot = f.h;
    for t in figure::ticks(lo - edge, hi + edge, ((b - a) / (7. * g)) as f64) { f.line(vec![[x(t), head], [x(t), foot]], 0.8 * u, Hue::Grid); f.text([x(t), 0.3 * g], small, Hue::Quiet, 0, -1, figure::tick(t, hi)); }
    f.text([0., 0.3 * g], small, Hue::Quiet, -1, -1, title);
    let best = rows.first().and_then(|r| r.value).map(|v| v[0]);
    if let Some(v) = best { f.marks.push(Mark::Line { at: vec![[x(v), head], [x(v), foot]], w: u, hue: Hue::Good, dash: true, fade: 0.8 }); }
    for (k, r) in rows.iter().enumerate() {
        let top = head + k as f32 * HIGH * g;
        let (one, two, mid) = (top + 0.95 * g, top + 2.05 * g, top + 0.5 * HIGH * g);
        f.line(vec![[0., top], [s.w, top]], 0.8 * u, Hue::Grid);
        f.text([0., one], g, if r.tie || k == 0 { Hue::Good } else { Hue::Quiet }, -1, 0, format!("{}", k + 1));
        f.text([num, one], g, Hue::Text, -1, 0, figure::cut(&r.name, g, left - num - 0.8 * g));
        f.text([num, two], small, Hue::Quiet, -1, 0, figure::cut(&r.under, small, left - num - 0.8 * g));
        if let Some(v) = r.value {
            let hue = if r.tie || k == 0 { Hue::Good } else { Hue::First };
            let box_: [Vec<At>; 2] = [0.45 * g, -0.45 * g].map(|d| vec![[x(v[1]), mid + d], [x(v[2]).max(x(v[1]) + u), mid + d]]);
            let [low, high] = box_;
            f.marks.push(Mark::Band { low, high, hue, fade: 0.3 });
            f.marks.push(Mark::Dot { at: [x(v[0]), mid], r: 3.4 * u, hue });
        }
        f.text([right, one], g, Hue::Text, -1, 0, figure::cut(&r.side, g, s.w - right));
        f.text([right, two], small, if r.tie { Hue::Warn } else { Hue::Quiet }, -1, 0, figure::cut(&r.more, small, s.w - right));
    }
    f
}
fn rows(v: &[Place], q: &Quantity, least: bool) -> Vec<Row> {
    let (f, u) = v.first().and_then(|p| p.value).map_or(q.shown, |v| case::fitting(q, v[0]));
    let show = |x: f64, w: f64| if x.abs() < 1e4 { let d = if w > 0. && w < 20. { 2 } else { 1 }; format!("{x:.d$}") } else { case::rounded(x, w) };
    v.iter().enumerate().map(|(k, p)| {
        let value = p.value.map(|v| v.map(|x| f * x));
        let under = match (value, &p.trouble) { (Some([m, lo, hi]), _) => format!("{} {u} ({} to {})", show(m, hi - lo), show(lo, hi - lo), show(hi, hi - lo)), (_, Some(t)) => format!("no answer: {t}"), _ => String::new() };
        // Best less this one; for the least of something, the other way around.
        let gap = p.behind.as_ref().map(|d| { let (m, lo, hi) = (f * d.central, f * d.lo(), f * d.hi()); if least { (-m, -hi, -lo) } else { (m, lo, hi) } });
        let (side, more) = match gap {
            _ if k == 0 && value.is_some() => ("the best".into(), String::new()),
            Some((m, lo, hi)) => { let w = hi - lo; (format!("{} {u} behind", show(m, w)), if p.tie { "cannot be told from the best".into() } else { format!("{} to {}", show(lo, w), show(hi, w)) }) }
            None => (String::new(), String::new()),
        };
        Row { name: p.name.clone(), value, under, side, more, tie: p.tie }
    }).collect()
}
/// The middle of the window for a ranking.
pub fn ranking(ui: &mut egui::Ui, lab: &mut Lab, r: &Arc<Record>) {
    let Kind::Rank { by, .. } = &r.run.kind else { return };
    // Another quantity can be looked at without solving anything again.
    let mut g = lab.desk.by.clone().unwrap_or_else(|| by.clone());
    ui.horizontal(|ui| goal(ui, &mut g));
    let v = lab.desk.places(r, &g);
    lab.desk.by = Some(g.clone());
    if v.iter().all(|p| p.value.is_none() && p.trouble.is_none()) { empty(ui, r); return }
    let Some(q) = case::quantity(&g.quantity) else { return };
    let rows = rows(&v, q, g.least);
    let ties = v.iter().filter(|p| p.tie).count();
    let head = match (r.finished(), ties, v.first()) {
        (false, ..) => format!("{} of {} solved; the order may still change.", v.len(), r.run.size()),
        (_, 0, Some(b)) => format!("{} is the best of the {}, whatever of what is uncertain turns out true.", b.name, v.len()),
        (_, n, Some(b)) => format!("{} comes first, but {} cannot be told from it.", b.name, if n == 1 { "one other".into() } else { format!("{n} others") }),
        _ => String::new(),
    };
    ui.horizontal(|ui| { ui.heading(figure::cut(&head, 18., ui.available_width() - 110.)).on_hover_text(&head); });
    let title = if q.shown.1.is_empty() { q.name.to_string() } else { format!("{} ({})", q.name, case::fitting(q, v[0].value.map_or(1e9, |v| v[0])).1) };
    let t = tag(r);
    ui.horizontal(|ui| saver(ui, lab, "ranking", t, |s, _| table(s, &title, &rows)));
    ui.add_space(6.);
    egui::ScrollArea::vertical().show(ui, |ui| {
        let f = table(&Space { font: 13., ..Space::screen(egui::vec2(ui.available_width() - 8., 0.)) }, &title, &rows);
        let (area, resp) = ui.allocate_exact_size(egui::vec2(f.w, f.h), egui::Sense::click());
        let line = |k: usize| egui::Rect::from_min_size(area.min + egui::vec2(-4., (1.9 + k as f32 * HIGH) * 13.), egui::vec2(area.width() + 8., HIGH * 13.));
        let over = resp.hover_pos().and_then(|h| (0..v.len()).find(|k| line(*k).contains(h)));
        let chosen = v.iter().position(|p| Some(&p.key) == lab.desk.point.as_ref()).unwrap_or(0);
        for (k, a) in [(Some(chosen), 46), (over, 38)] { if let Some(k) = k { ui.painter().rect_filled(line(k), 3., egui::Color32::from_gray(a)); } }
        f.paint(ui.painter(), area.min);
        if let (Some(k), true) = (over, resp.clicked()) { lab.desk.point = Some(v[k].key.clone()); }
        ui.add_space(6.);
        ui.colored_label(DIM, "The bars are each engine's own error band. The difference from the best is known better than they suggest, since much of what is uncertain is the same in both. Click an engine to read it on the right.");
    });
}

/// The wall of an engine in throat radii, from the injector to the exit.
fn wall(c: &Case) -> Option<Vec<(f64, [f64; 3])>> {
    let s = c.gas().filter(|_| walled(c))?;
    let c = s.chamber();
    let k = c.contour();
    Some(k.z.iter().zip(&k.r).step_by(4).map(|(z, r)| (z / c.rt, [r / c.rt; 3])).chain([(k.exit().0 / c.rt, [k.exit().1 / c.rt; 3])]).collect())
}
/// The middle of the window for a search: how it goes, the two walls over each other, what was changed, and in the end the comparison.
pub fn searching(ui: &mut egui::Ui, lab: &mut Lab, r: &Arc<Record>) {
    let Kind::Search { over, by, tries, .. } = &r.run.kind else { return };
    let steps = lab.desk.steps(r);
    let climb = r.climb();
    let Some((q, best)) = case::quantity(&by.quantity).zip(top(r, &steps, by)) else { empty(ui, r); return };
    let (f, u) = q.shown;
    let start = r.parts.get("try 0").and_then(|p| p.central(q.key)).map(|v| f * v);
    let now = f * r.parts[&best.key].central(q.key).unwrap_or(f64::NAN);
    let all = climb.iter().map(|v| f * v).enumerate().filter(|v| v.1.is_finite()).map(|(k, v)| (k as f64, [v; 3])).collect::<Vec<_>>();
    // It rises in steps, at the tries that found something better.
    let all: Vec<(f64, [f64; 3])> = all.iter().take(1).copied().chain(all.windows(2).flat_map(|w| [(w[1].0, w[0].1), w[1]])).collect();
    let lone = |name: &str, hue, at| Curve { name: name.into(), hue, band: false, dots: false, at };
    let better = best.key != "try 0";
    let mut curves = vec![lone("best so far", Hue::First, all.clone())];
    if let (Some(s), Some(e)) = (start, all.last()) { curves.push(lone("the start", Hue::Second, vec![(0., [s; 3]), (e.0, [s; 3])])); }
    let up = Lines { x: "Tries".into(), y: if u.is_empty() { q.name.into() } else { format!("{} ({u})", q.name) }, curves, ..Default::default() };
    let walls = wall(&best.engine).zip(wall(&r.run.engine)).map(|(a, b)| Lines { x: "Distance from the throat (throat radii)".into(), y: "Wall radius (throat radii)".into(), curves: if better { vec![lone("the best found", Hue::First, a), lone("the start", Hue::Second, b)] } else { vec![lone("the start", Hue::Second, b)] }, from_zero: true, ..Default::default() });
    egui::ScrollArea::vertical().show(ui, |ui| {
        let gain = start.filter(|_| better).map_or(if better { String::new() } else { ", nothing better than the start yet".into() }, |s| format!(", {} {u} {} than the start", case::four((now - s).abs()), if now >= s { "more" } else { "less" }));
        let done = steps.iter().any(|s| s.key == "a");
        let both = r.comparison();
        ui.heading(match (&both, r.state) {
            (Some(Ok(c)), _) => c.verdict(q.key),
            (_, State::Running) if done => format!("Nothing better after {} tries. Working out the error bands of the best and of the start.", climb.len()),
            _ => format!("{} of at most {tries} tries: {} {u} so far{gain}.", climb.len(), case::four(now)),
        });
        if both.is_some() { ui.colored_label(DIM, format!("Found in {} tries{gain} on the coarser grid of the search.", climb.len())); }
        ui.horizontal(|ui| {
            if ui.button("Put the best on the controls").on_hover_text("Bring the best engine found so far to the Engine tab").clicked() { let mut c = best.engine.clone(); c.rename(format!("{}, best found", r.run.engine.name())); lab.put_on(c, r.run.assume.clone()); }
            let (up, walls) = (&up, &walls);
            saver(ui, lab, "search", tag(r), |s, _| figure::stack(s, std::iter::once(("How the search went".to_string(), figure::lines(s, up).0)).chain(walls.iter().map(|w| ("The two walls".to_string(), figure::lines(s, w).0))).collect()));
        });
        ui.add_space(6.);
        let parts: Vec<&Lines> = std::iter::once(&up).chain(&walls).collect();
        let w = ui.available_width() / parts.len() as f32;
        ui.horizontal(|ui| { ui.spacing_mut().item_spacing.x = 0.; for l in parts {
            let (a, _) = ui.allocate_exact_size(egui::vec2(w - 4., 290.), egui::Sense::hover());
            figure::lines(&Space { font: 12., ..Space::screen(egui::vec2(w - 16., 290.)) }, l).0.paint(ui.painter(), a.min);
        } });
        ui.add_space(8.);
        egui::Grid::new("over").num_columns(5).striped(true).spacing([20., 4.]).show(ui, |ui| {
            for t in ["Changed", "The start", "The best found", "Searched", ""] { ui.colored_label(DIM, t); }
            ui.end_row();
            for (s, x) in over.iter().zip(&best.at) {
                let Some(i) = r.run.engine.input(&s.input) else { continue };
                let (k, unit) = case::people(i.unit);
                ui.label(if unit.is_empty() { i.name.to_string() } else { format!("{} ({unit})", i.name) });
                ui.monospace(i.get(&r.run.engine).map_or(String::new(), |v| plain(k * v)));
                ui.label(RichText::new(plain(k * x)).monospace().strong());
                ui.colored_label(DIM, format!("{} to {}", plain(k * s.from), plain(k * s.to)));
                // A best value at an end says that the true best lies beyond it.
                if (x - s.from).min(s.to - x) < 0.01 * (s.to - s.from) { ui.colored_label(WARN, "at the end of its range: search further"); }
                ui.end_row();
            }
        });
        let failed = r.parts.iter().filter(|p| p.0.starts_with("try ") && p.1.trouble.is_some()).count();
        if failed > 0 { ui.colored_label(DIM, format!("{failed} tries could not be solved and were passed over.")); }
        match both { Some(Ok(c)) => { ui.add_space(8.); ui.separator(); ui.strong("The best found against the start, each with its error band"); against(ui, lab, tag(r), &c, Some(["The best found", "The start"])); } Some(Err(e)) => { ui.colored_label(WARN, e); } None => {} }
    });
}
/// The best try so far.
pub fn top<'a>(r: &Record, steps: &'a [Step], by: &Goal) -> Option<&'a Step> {
    let of = |s: &Step| r.parts.get(&s.key).and_then(|p| p.central(&by.quantity)).filter(|v| v.is_finite()).map(|v| if by.least { -v } else { v });
    // Of equal ones, the first found.
    steps.iter().rev().filter(|s| s.key.starts_with("try ")).filter_map(|s| Some((s, of(s)?))).max_by(|a, b| a.1.total_cmp(&b.1)).map(|b| b.0)
}
