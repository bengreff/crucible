//! The nozzle's shape: which kind, its own numbers, and the wall itself to pull about.
use crate::{controls::*, lab::*, panels::DIM, view};
use bevy_egui::egui::{self, Color32};
use crucible::{beam::BeamField, case::Case, coils::Coil, contour::Nozzle, cooling::Cooling, design::rao_bell, spec::*, spike::Profile};
use std::collections::BTreeMap;

const WALL: Color32 = Color32::from_rgb(205, 210, 220);
const DOT: Color32 = Color32::from_rgb(245, 170, 80);
/// The kinds of nozzle used last, so that looking at another kind loses nothing.
#[derive(Default)]
pub struct Memory { nozzles: BTreeMap<&'static str, NozzleSpec>, cooling: Option<Cooling> }

pub fn kind(n: &NozzleSpec) -> &'static str { match n { NozzleSpec::RaoBell { .. } => "Best bell", NozzleSpec::Bell { .. } => "Bell", NozzleSpec::Cone { .. } => "Cone", NozzleSpec::Drawn { .. } => "Drawn", NozzleSpec::Points { .. } => "Measured", NozzleSpec::Spike { .. } => "Aerospike" } }
/// The present wall as one that can be pulled about.
fn drawn(s: &Spec) -> NozzleSpec { match s.chamber().drawn() { Nozzle::Drawn { start_deg, length, radii } => NozzleSpec::Drawn { start_deg, length, radii }, _ => unreachable!() } }
/// Switch to another kind: as it was last time, or as close to the present wall as that kind comes.
pub fn switch(s: &mut Spec, to: &'static str, m: &mut Memory) {
    let now = s.shape.nozzle.clone();
    if kind(&now) == to { return }
    m.nozzles.insert(kind(&now), now.clone());
    s.shape.nozzle = match (to, m.nozzles.get(to), &now) {
        // A drawn wall always starts from what is there, or its dots would jump.
        ("Drawn", _, NozzleSpec::Spike { .. }) => { let mut b = s.clone(); b.shape.nozzle = NozzleSpec::RaoBell { length: 0.8 }; drawn(&b) }
        ("Drawn", ..) => drawn(s),
        (_, Some(n), _) => n.clone(),
        ("Bell", _, NozzleSpec::RaoBell { length }) => match rao_bell(s.shape.expansion, *length) { Nozzle::Bell { start_deg, end_deg, length } => NozzleSpec::Bell { start_deg, end_deg, length }, _ => now.clone() },
        ("Bell", ..) => match rao_bell(s.shape.expansion, 0.8) { Nozzle::Bell { start_deg, end_deg, length } => NozzleSpec::Bell { start_deg, end_deg, length }, _ => now.clone() },
        ("Cone", ..) => NozzleSpec::Cone { half_deg: 15. },
        ("Aerospike", ..) => NozzleSpec::Spike { length: 1., tilt_deg: None, profile: Profile::Ideal },
        _ => NozzleSpec::RaoBell { length: 0.8 },
    };
    // Cooling is not worked out for spikes; it comes back with the next bell.
    if to == "Aerospike" { m.cooling = s.wall.cooling.take().or(m.cooling.take()); } else if matches!(now, NozzleSpec::Spike { .. }) && s.wall.cooling.is_none() { s.wall.cooling = m.cooling.take(); follow_fuel(s); }
}
pub fn nozzle(ui: &mut egui::Ui, c: &mut Case, m: &mut Memory) {
    let Some(s) = c.gas_mut() else { return };
    let now = kind(&s.shape.nozzle);
    let points = now == "Measured" || m.nozzles.contains_key("Measured");
    ui.horizontal_wrapped(|ui| for (k, h) in [("Best bell", "Rao's chart gives the angles with the most thrust for this area ratio and length"), ("Bell", "A bell with your own angles and length"), ("Cone", "A straight wall"), ("Drawn", "Drag the dots under the picture"), ("Aerospike", "A ring-shaped throat around a spike. The outside air takes the place of the outer wall"), ("Measured", "The points the file gives")] {
        if k == "Measured" && !points { continue }
        if ui.selectable_label(now == k, k).on_hover_text(h).clicked() { switch(s, k, m); }
    });
    let eps = s.shape.expansion;
    match &mut s.shape.nozzle {
        NozzleSpec::RaoBell { length } => {
            let mut t = "Length as a share of a 15 degree cone's.".to_string();
            if let Nozzle::Bell { start_deg, end_deg, .. } = rao_bell(eps, *length) { t = format!("Leaves the throat at {start_deg:.1} degrees and ends at {end_deg:.1}. {t}"); }
            if !(4. ..=100.).contains(&eps) { t += " The chart covers area ratios of 4 to 100; its end is used beyond."; }
            if !(0.6..=0.9).contains(length) { t += " It covers lengths of 60 to 90%; the nearest line's angles are used beyond."; }
            input(ui, c, "nozzle_length");
            ui.colored_label(DIM, t);
        }
        NozzleSpec::Points { wall, error } => {
            ui.colored_label(DIM, format!("{} measured points, up to {:.2} throat radii past the throat. The wall is cut or carried on straight to the expansion ratio.", wall.len(), wall.last().map_or(0., |w| w[0])));
            let mut e = 100. * *error;
            if named(ui, "Smoothed within", |ui| number(ui, &mut e, (0., 5., false), 0.0..=50., "%")) { *error = e / 100.; }
            ui.colored_label(DIM, "In hundredths of the throat radius: how far the points may be off.");
        }
        NozzleSpec::Bell { .. } | NozzleSpec::Drawn { .. } | NozzleSpec::Cone { .. } => for k in ["bell_start", "bell_end", "nozzle_length", "nozzle_half_angle"] { input(ui, c, k); },
        NozzleSpec::Spike { tilt_deg, profile, .. } => {
            maybe(ui, "Throat tilt", tilt_deg, 40., (0., 80., false), "deg");
            named(ui, "Spike", |ui| {
                if ui.selectable_label(*profile == Profile::Ideal, "Ideal").on_hover_text("The shape that turns the gas without wasting any of it, worked out for this gas").clicked() { *profile = Profile::Ideal; }
                if ui.selectable_label(matches!(profile, Profile::Cone { .. }), "Straight").clicked() && !matches!(profile, Profile::Cone { .. }) { *profile = Profile::Cone { half_deg: 25. }; }
                if ui.selectable_label(matches!(profile, Profile::Drawn { .. }), "Drawn").on_hover_text("Drag the dots on the spike under the picture").clicked() && !matches!(profile, Profile::Drawn { .. }) { *profile = Profile::Drawn { radii: [0.72, 0.48, 0.28, 0.12] }; }
            });
            if let Profile::Cone { half_deg } = profile { named(ui, "Half angle", |ui| number(ui, half_deg, (10., 45., false), 2.0..=80., "deg")); }
            input(ui, c, "spike_length");
        }
    }
}

struct Sheet { paint: egui::Painter, x0: f64, low: f32, sc: f64 }
impl Sheet {
    /// A drawing area to scale for z from `a` to `b` and radii to `top`, all in throat radii.
    fn new(ui: &mut egui::Ui, a: f64, b: f64, top: f64) -> Self {
        let (r, _) = ui.allocate_exact_size(ui.available_size(), egui::Sense::hover());
        let sc = ((r.width() - 40.) as f64 / (b - a)).min((r.height() - 18.) as f64 / (top * 1.05));
        let s = Self { paint: ui.painter().with_clip_rect(r), x0: r.center().x as f64 - 0.5 * sc * (b + a), low: r.bottom() - 8., sc };
        s.paint.line_segment([s.at(a, 0.), s.at(b, 0.)], (1., Color32::from_gray(70)));
        s
    }
    fn at(&self, z: f64, q: f64) -> egui::Pos2 { egui::pos2((self.x0 + self.sc * z) as f32, self.low - (self.sc * q) as f32) }
    fn line(&self, v: Vec<egui::Pos2>) { self.paint.add(egui::Shape::line(v, egui::Stroke::new(2., WALL))); }
    /// A dot to drag: how far it was pulled, in throat radii.
    fn dot(&self, ui: &egui::Ui, id: &str, z: f64, q: f64, tip: &str) -> Option<[f64; 2]> {
        let p = self.at(z, q);
        let h = ui.interact(egui::Rect::from_center_size(p, egui::vec2(18., 18.)), ui.id().with(id), egui::Sense::drag()).on_hover_text(tip);
        let hot = h.hovered() || h.dragged();
        self.paint.circle_filled(p, if hot { 6. } else { 4.5 }, if hot { Color32::from_rgb(255, 200, 120) } else { DOT });
        h.dragged().then(|| h.drag_delta()).filter(|d| *d != egui::Vec2::ZERO).map(|d| [d.x as f64 / self.sc, -d.y as f64 / self.sc])
    }
}
fn set(s: &mut Spec, key: &str, v: f64) { let mut c = Case::Gas(s.clone()); if let Some(i) = c.input(key) { i.set(&mut c, v); } if let Case::Gas(n) = c { *s = n; } }

/// A plug nozzle in profile, from the last one solved, with dots: chamber, lip, the spike, and where it is cut.
fn spike(ui: &mut egui::Ui, s: &mut Spec, n: &view::Net, was: &Spec) {
    let (NozzleSpec::Spike { length, tilt_deg, profile }, NozzleSpec::Spike { length: old, .. }) = (s.shape.nozzle.clone(), was.shape.nozzle.clone()) else { return };
    let (Some(lip), rt) = (n.solid[1].iter().rposition(|x| *x), was.shape.throat_radius_mm * 1e-3) else { return };
    let inner: Vec<[f64; 2]> = (0..=n.nz).map(|i| n.node(i, 0)).collect();
    let outer: Vec<[f64; 2]> = (0..=lip + 1).map(|i| n.node(i, n.nr)).collect();
    let (za, ze) = (inner[0][0] / rt, inner[n.nz][0] / rt);
    let (start, full) = (inner[lip + 1], (inner[n.nz][0] - inner[lip + 1][0]) / old);
    // Room for the whole spike, so that a cut one can be pulled out again.
    let d = Sheet::new(ui, za, (start[0] + full) / rt, outer.iter().map(|q| q[1]).fold(0., f64::max) / rt);
    for l in [&inner, &outer] { d.line(l.iter().map(|q| d.at(q[0] / rt, q[1] / rt)).collect()); }
    d.line(vec![d.at(ze, 0.), d.at(ze, inner[n.nz][1] / rt)]);
    let edge = outer[lip + 1];
    if let Some(m) = d.dot(ui, "lip", edge[0] / rt, edge[1] / rt, "Lip: up and down for the expansion ratio") { let e = (s.shape.expansion.sqrt() + m[1]).max(1.).powi(2).clamp(4., 200.); set(s, "expansion", e); }
    let bend = outer.iter().take(lip / 3).copied().fold([0., 0.], |a, q| if q[1] > a[1] { q } else { a });
    if let Some(m) = d.dot(ui, "chamber", bend[0] / rt, bend[1] / rt, "Chamber: up and down for width") { let c = (s.shape.contraction * (1. + 0.02 * m[1] * d.sc)).clamp(1.8, 10.); set(s, "contraction", c); }
    // Radius of the spike at a share of its full length, from the solved shape; a straight line to the tip past the cut.
    let radius = |f: f64| { let z = start[0] + f * full; let m = inner.partition_point(|q| q[0] < z); if m <= n.nz && m > 0 { let (a, b) = (inner[m - 1], inner[m]); a[1] + (z - a[0]) / (b[0] - a[0]) * (b[1] - a[1]) } else { inner[n.nz][1] * (1. - f) / (1. - old).max(1e-6) } };
    let now = if let Profile::Drawn { radii } = profile { radii } else { [0.2, 0.4, 0.6, 0.8].map(|f| radius(f) / start[1]) };
    let (mut l, mut p) = (length, profile);
    for m in 0..4 {
        let f = 0.2 * (m + 1) as f64;
        if f > length { continue }
        if let Some(q) = d.dot(ui, &format!("spike{m}"), (start[0] + f * full) / rt, now[m] * start[1] / rt, "Spike: drag up or down") { let mut w = now; w[m] = (w[m] + q[1] * rt / start[1]).clamp(0.02, 1.2); p = Profile::Drawn { radii: w }; }
    }
    if let Some(q) = d.dot(ui, "cut", (start[0] + length * full) / rt, 0.5 * inner[n.nz][1] / rt, "Cut: sideways for how much of the spike is kept") { l = (length + q[0] * rt / full).clamp(0.08, 1.); }
    if (l, p) != (length, profile) { s.shape.nozzle = NozzleSpec::Spike { length: l, tilt_deg, profile: p }; }
}

/// The wall in profile, to scale, with dots: chamber corner, four on the nozzle, and the exit.
fn round(ui: &mut egui::Ui, s: &mut Spec) {
    let c = s.chamber();
    let k = c.contour();
    let rt = c.rt;
    let (za, ze) = (k.inlet().0 / rt, k.exit().0 / rt);
    let d = Sheet::new(ui, za, ze, k.r.iter().copied().fold(0., f64::max) / rt);
    d.line(k.z.iter().zip(&k.r).step_by(8).map(|(z, q)| d.at(z / rt, q / rt)).chain([d.at(ze, k.exit().1 / rt)]).collect());
    let zb = -(s.shape.contraction.sqrt() - 1.) * 1.7;
    if let Some(m) = d.dot(ui, "chamber", 0.5 * (za + zb.max(za)), s.shape.contraction.sqrt(), "Chamber: up and down for width, sideways for length") {
        let (w, l) = ((s.shape.contraction.sqrt() + m[1]).max(1.).powi(2).clamp(1.8, 10.), (s.shape.cylinder - 2. * m[0]).clamp(0.5, 12.));
        if m[1] != 0. { set(s, "contraction", w); }
        if m[0] != 0. { set(s, "chamber_length", l); }
    }
    let NozzleSpec::Drawn { start_deg, radii, .. } = drawn(s) else { return };
    let z2 = c.r_down * start_deg.to_radians().sin();
    for n in 0..4 {
        let f = 0.2 * (n + 1) as f64;
        if let Some(m) = d.dot(ui, &format!("wall{n}"), z2 + f * (ze - z2), radii[n], "Wall: drag up or down") {
            let most = 1.3 * s.shape.expansion.sqrt();
            let mut now = drawn(s);
            if let NozzleSpec::Drawn { radii, .. } = &mut now { radii[n] = (radii[n] + m[1]).clamp(1.02, most); }
            s.shape.nozzle = now;
        }
    }
    if let Some(m) = d.dot(ui, "exit", ze, s.shape.expansion.sqrt(), "Exit: up and down for area, sideways for length") {
        let e = (s.shape.expansion.sqrt() + m[1]).max(1.).powi(2).clamp(2.5, 400.);
        if m[1] != 0. { set(s, "expansion", e); }
        if let NozzleSpec::Bell { length, .. } | NozzleSpec::Drawn { length, .. } = &mut s.shape.nozzle { *length = (*length * (1. + m[0] / ze)).clamp(0.4, 1.5); }
    }
}
/// Coils cut open above the axis, each with a dot to move it.
fn rings(ui: &mut egui::Ui, v: &mut [Coil], n: &view::Net) {
    let (a, b) = v.iter().fold(n.ends(), |(a, b), c| (a.min(c.z - c.length), b.max(c.z + c.length)));
    let top = v.iter().map(|c| c.radius + c.width).fold(n.top(), f64::max);
    let edge = 0.08 * (b - a);
    let d = Sheet::new(ui, a - edge, b + edge, top);
    if n.nz > 0 { d.line((0..=n.nz).map(|i| { let q = n.node(i, n.nr); d.at(q[0], q[1]) }).collect()); }
    for (k, c) in v.iter_mut().enumerate() {
        let r = egui::Rect::from_two_pos(d.at(c.z - 0.5 * c.length, c.radius - 0.5 * c.width), d.at(c.z + 0.5 * c.length, c.radius + 0.5 * c.width));
        d.paint.rect_filled(r.expand2(egui::vec2((3. - 0.5 * r.width()).max(0.), (3. - 0.5 * r.height()).max(0.))), 1., Color32::from_rgb(view::COPPER[0], view::COPPER[1], view::COPPER[2]));
        if let Some(m) = d.dot(ui, &format!("coil{k}"), c.z, c.radius, "Coil: sideways for its place, up and down for its radius") { c.z += m[0]; c.radius = (c.radius + m[1]).max(0.51 * c.width); }
    }
}
/// The coils of an engine that has any.
pub fn coils(c: &mut Case) -> Option<&mut Vec<Coil>> { match c { Case::MagneticNozzle(t) => Some(&mut t.coils), Case::Beam(b) => if let BeamField::Coils { coils, .. } = &mut b.field { Some(coils) } else { None }, _ => None } }
pub fn editor(ui: &mut egui::Ui, lab: &mut Lab) {
    if let Err(e) = lab.now.check() {
        // Only the wall is at fault where the same engine with a plain cone would do. Then it stays under the hand, with what is wrong beside it.
        let mut plain = lab.now.clone();
        if let Some(s) = plain.gas_mut() { s.shape.nozzle = NozzleSpec::Cone { half_deg: 15. }; }
        let Some(s) = lab.now.gas_mut().filter(|s| !matches!(s.shape.nozzle, NozzleSpec::Spike { .. }) && plain.check().is_ok()) else { ui.colored_label(DIM, format!("The shape can be drawn once the engine can be solved: {e}.")); return };
        let area = ui.available_rect_before_wrap();
        round(ui, s);
        let t = ui.painter().layout(format!("{}. The picture above is of the last wall that worked.", crate::panels::capital(&e)), egui::FontId::proportional(13.), crate::panels::WARN, 0.45 * area.width());
        ui.painter().galley(area.min + egui::vec2(4., 4.), t, crate::panels::WARN);
        return
    }
    let net = lab.got.as_ref().filter(|g| g.case.family() == lab.now.family()).map(|g| (g.frame.net.clone(), g.case.clone()));
    if let Some(s) = lab.now.gas_mut() {
        if !matches!(s.shape.nozzle, NozzleSpec::Spike { .. }) { round(ui, s) } else if let Some((n, Case::Gas(was))) = &net { spike(ui, s, n, was) }
        return
    }
    match (coils(&mut lab.now), net) { (Some(v), Some((n, _))) => rings(ui, v, &n), (None, _) => { ui.colored_label(DIM, "This engine has no wall or coil to draw. Choose real coils on the left to place them here."); } _ => {} }
}
