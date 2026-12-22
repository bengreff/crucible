//! The right side: what came out for the engine on the controls, what to know before using it, and where its energy goes.
use crate::{case::{self, plain, Weight}, figure::{self, Figure, Space}, lab::*, panels::*};
use bevy_egui::egui::{self, Color32, RichText};

const UP: Color32 = Color32::from_rgb(120, 200, 140);
const DOWN: Color32 = Color32::from_rgb(235, 130, 110);
const BAD: Color32 = Color32::from_rgb(255, 140, 110);

pub fn digits(v: f64) -> usize { if v.abs() < 1. { 3 } else if v.abs() < 100. { 2 } else if v.abs() < 1000. { 1 } else { 0 } }
pub fn all(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(6.);
    if let Some(e) = &lab.error { ui.colored_label(BAD, format!("No answer: {e}. Shown is the last engine that worked.")); }
    let Some(s) = &lab.got else { if lab.error.is_none() { ui.label("Solving the first engine..."); ui.spinner(); } return };
    // The one number most questions are about, large.
    level(ui, &s.case);
    if let Some(f) = s.found.first() {
        ui.colored_label(DIM, f.name);
        ui.horizontal(|ui| {
            ui.label(RichText::new(if f.value < 1e4 { format!("{:.1}", f.value) } else { rounded(f.value, f.band.map_or(0., |b| b.1 - b.0)) }).size(34.).strong());
            ui.vertical(|ui| { ui.add_space(6.); ui.label(f.unit); if let Some((lo, hi)) = f.band { ui.colored_label(DIM, if hi < 1e4 { format!("{lo:.1} to {hi:.1}") } else { format!("{} to {}", rounded(lo, hi - lo), rounded(hi, hi - lo)) }).on_hover_text("With everything uncertain at its worst, added up"); } else { ui.colored_label(DIM, "quick look"); } });
        });
    }
    if let Some(a) = &s.full {
        let mut v: Vec<_> = a.bands.get("isp_vac").map_or(&[][..], |b| &b.sources).iter().map(|s| (s.name.as_str(), s.low_end.abs().max(s.high_end.abs()))).collect();
        v.sort_by(|a, b| b.1.total_cmp(&a.1));
        if v.len() > 1 { ui.colored_label(DIM, { let n = |x: f64| if x < 1e3 { format!("{x:.1}") } else { rounded(x, x) }; format!("Least certain: {} (up to {} s), then {} ({} s).", v[0].0, n(v[0].1), v[1].0, n(v[1].1)) }); }
    }
    ui.add_space(4.);
    let (mut pin, mut swap, mut clear, mut add) = (false, false, false, false);
    ui.horizontal(|ui| {
        if lab.pinned.is_some() {
            pin = ui.button("Pin this instead").on_hover_text("Compare with the present engine from now on").clicked();
            swap = ui.button("Swap").on_hover_text("Bring the pinned engine back to the controls and pin this one").clicked();
            clear = ui.button("Unpin").clicked();
        } else { pin = ui.button("Pin to compare").on_hover_text("Keep these results beside those of the engine you change it into").clicked(); }
        add = ui.button("Add to runs").on_hover_text("Put this engine on the list of runs, to map, audit, compare or solve it harder").clicked();
    });
    let here = lab.here();
    if let Some(p) = &lab.pinned {
        ui.add_space(4.);
        ui.strong(format!("Against {}", if p.case.name() == lab.now.name() { "the pinned version" } else { p.case.name() }));
        if let Some(c) = lab.versus.as_ref().and_then(|c| c.difference.get("isp_vac")) {
            let (v, lo, hi) = (c.central, c.lo(), c.hi());
            if lo > 0. { ui.colored_label(UP, format!("Better by {v:.2} s in vacuum ({lo:.2} to {hi:.2}, counting everything uncertain).")); }
            else if hi < 0. { ui.colored_label(DOWN, format!("Worse by {:.2} s in vacuum ({:.2} to {:.2}, counting everything uncertain).", -v, -hi, -lo)); }
            else { ui.colored_label(WARN, format!("Too close to call in vacuum: {v:+.2} s, but anywhere from {lo:+.2} to {hi:+.2}.")); }
            // Fine steps in shape are finer than the tests of nozzle pairs can tell apart: that is said, not hidden.
            if let Some(m) = c.sources.iter().filter(|s| s.class == "measured").max_by(|a, b| (a.high_end - a.low_end).abs().total_cmp(&(b.high_end - b.low_end).abs())) { ui.colored_label(DIM, format!("Of this, {:+.2} to {:+.2} s is {}: the program's own errors in telling two shapes apart.", m.low_end.min(m.high_end), m.low_end.max(m.high_end), m.name)); }
        } else if p.case == lab.now && p.assume == lab.assume { ui.colored_label(DIM, "Nothing changed yet."); }
        else { ui.colored_label(DIM, "The verdict comes with the error bands of both."); }
    }
    ui.add_space(4.);
    let old = |key: &str| lab.pinned.as_ref().and_then(|p| p.found.iter().find(|f| f.key == key));
    for f in s.found.iter().skip(1).filter(|f| f.value.is_finite()) {
        let d = (digits(f.value) + 1).min(3);
        // What is given has no band to show.
        let band = f.band.map(|(lo, hi)| (rounded(lo, hi - lo), rounded(hi, hi - lo))).filter(|b| b.0 != b.1);
        let (side, hue, more) = match (old(f.key), lab.versus.as_ref().and_then(|c| c.difference.get(f.key)), band) {
            (Some(_), Some(c), _) => (format!("{:+.d$}", f.factor * c.central), if c.lo() > 0. || c.hi() < 0. { Color32::WHITE } else { WARN }, format!("Difference, between {:+.d$} and {:+.d$} {}", f.factor * c.lo(), f.factor * c.hi(), f.unit)),
            (Some(o), None, _) => (format!("{:+.d$}", f.value - o.value / o.factor * f.factor), DIM, String::new()),
            (None, _, Some((lo, hi))) => (format!("{lo} to {hi}"), DIM, format!("{lo} to {hi} {}: with everything uncertain at its worst, added up", f.unit)),
            _ => (String::new(), DIM, String::new()),
        };
        row(ui, f.name, f.meaning, format!("{} {}", number(f.value), f.unit), side, hue, more);
    }
    // On the ground the sea-level lines above have said it.
    if let (Some((thrust, isp)), false) = (here, lab.km == 0. && s.found.iter().any(|f| f.key == "isp_sea_level")) { for (n, v, u) in [("Thrust at this altitude", thrust / 1e3, "kN"), ("Isp at this altitude", isp, "s")] { row(ui, n, "", format!("{} {u}", number(v)), String::new(), DIM, String::new()); } }
    notes(ui, lab);
    model(ui, lab);
    ui.separator();
    let g = lab.got.as_ref().unwrap();
    let rows = case::energy(g.full.as_ref().map_or(&g.out.ledger, |a| &a.ledger));
    ui.horizontal(|ui| { ui.strong("Where the energy goes"); ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| { let t = live_tag(lab); saver(ui, lab, "energy", t, |s, _| figure::bars(s, &rows, false)); }); });
    draw(ui, |s| figure::bars(s, &rows, false));
    if pin { lab.pin(); }
    if swap { lab.swap(); }
    if clear { (lab.pinned, lab.versus) = (None, None); }
    if add { crate::runs::add(lab); }
}
/// How much stands behind a family's numbers, wherever they are shown.
pub fn level(ui: &mut egui::Ui, c: &case::Case) { let l = c.family().level(); ui.label(RichText::new(capital(l.name())).color(if l == case::Level::Tested { UP } else { WARN })).on_hover_text(l.meaning()); }
/// One line of the numbers, in three columns that keep their place whatever is in them.
fn row(ui: &mut egui::Ui, name: &str, meaning: &str, value: String, side: String, hue: Color32, more: String) {
    let (w, h) = (ui.available_width(), 18.);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.;
        let mut cell = |x: f32, t: RichText, tip: &str| { let r = ui.allocate_ui_with_layout(egui::vec2(x, h), egui::Layout::left_to_right(egui::Align::Center), |ui| { ui.set_min_size(egui::vec2(x, h)); ui.add(egui::Label::new(t).truncate()) }).inner; if !tip.is_empty() { r.on_hover_text(tip); } };
        cell(0.44 * w, RichText::new(name), format!("{name}. {meaning}").trim());
        cell(0.26 * w, RichText::new(value).strong(), "");
        cell(0.3 * w - 12., RichText::new(side).color(hue), &more);
    });
}
/// An end of a band, to about a hundredth of the band's width: finer digits would mean nothing.
pub fn rounded(v: f64, width: f64) -> String {
    if !(width > 0.) || v.abs() < 1e4 { return number(v) }
    let step = 10f64.powf((width * 0.03).log10().floor()).max(1.);
    number((v / step).round() * step)
}
/// A number for reading: enough digits for its size, thousands apart, powers of ten only far out.
pub fn number(v: f64) -> String { if v != 0. && !(1e-3..1e9).contains(&v.abs()) { plain(v) } else if v.abs() >= 1e4 { grouped(v) } else { let d = digits(v); format!("{v:.d$}") } }
fn grouped(v: f64) -> String { let t = format!("{:.0}", v.abs()); let n = t.len(); let mut o: String = if v < 0. { "-".into() } else { String::new() }; for (k, c) in t.chars().enumerate() { if k > 0 && (n - k) % 3 == 0 { o.push(','); } o.push(c); } o }
/// The numbers that say whether the model applies here.
fn model(ui: &mut egui::Ui, lab: &Lab) {
    let Some(v) = lab.got.as_ref().map(|g| g.full.as_ref().filter(|a| !a.validity.is_empty()).map_or(&g.out.validity, |a| &a.validity)).filter(|v| !v.is_empty()) else { return };
    let out = v.iter().filter(|v| !v.holds()).count();
    egui::CollapsingHeader::new(RichText::new(if out == 0 { "The model applies here".to_string() } else { format!("Outside the model's range in {out} of {}", v.len()) }).color(if out == 0 { Color32::from_gray(200) } else { WARN })).id_salt("model").show(ui, |ui| for q in v {
        ui.label(RichText::new(format!("{}: {}", q.name, number(q.value))).color(if q.holds() { UP } else { WARN })).on_hover_text(&q.meaning);
        ui.colored_label(DIM, match (q.from > 0., q.to < 1e300) { (true, true) => format!("should lie between {} and {}", number(q.from), number(q.to)), (true, false) => format!("should be above {}", number(q.from)), _ => format!("should be below {}", number(q.to)) });
    });
}
/// Paint a figure as wide as there is room.
pub fn draw(ui: &mut egui::Ui, make: impl Fn(&Space) -> Figure) {
    let f = make(&Space { font: 12.5, ..Space::screen(egui::vec2(ui.available_width() - 4., 0.)) });
    let (r, _) = ui.allocate_exact_size(egui::vec2(f.w, f.h), egui::Sense::hover());
    f.paint(ui.painter(), r.min);
}

/// What to know before using the numbers, worst first. Only what makes them wrong is open from the start, a sentence each.
fn notes(ui: &mut egui::Ui, lab: &Lab) {
    let all = lab.notes();
    if all.is_empty() { return }
    ui.add_space(6.);
    for (w, title, hue, open) in [(Weight::Wrong, "Problems", BAD, true), (Weight::Untested, "Outside what was tested", WARN, false), (Weight::Aside, "Good to know", Color32::from_gray(200), false)] {
        let of: Vec<_> = all.iter().filter(|n| n.weight == w).collect();
        if of.is_empty() { continue }
        egui::CollapsingHeader::new(RichText::new(format!("{title} ({})", of.len())).color(hue)).id_salt(title).default_open(open).show(ui, |ui| for n in of {
            let first = n.text.find(". ").map_or(n.text.len(), |k| k + 1);
            let id = ui.id().with(&n.text[..first]);
            let long = first < n.text.len();
            let whole = !long || ui.data(|d| d.get_temp::<bool>(id).unwrap_or(false));
            let r = ui.add(egui::Label::new(if whole { n.text.clone() } else { format!("{} ...", &n.text[..first]) }).sense(egui::Sense::click()));
            if long && r.on_hover_cursor(egui::CursorIcon::PointingHand).on_hover_text(if whole { "Click to shorten" } else { "Click for the rest" }).clicked() { ui.data_mut(|d| d.insert_temp(id, !whole)); }
            ui.add_space(2.);
        });
    }
}
