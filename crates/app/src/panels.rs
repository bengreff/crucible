//! The controls and results around the picture.
use crate::{lab::*, view::{self, Shown}};
use bevy::prelude::{ResMut, Result};
use bevy_egui::{egui, EguiContexts};
use crucible::{assess::QUANTITIES, contour::Nozzle, design::rao_bell, engine::Outcome, injector::{Burning, Element, GasSide}, spike::Profile};
use egui::Color32;

/// Secondary text: quieter than the labels but still easy to read.
pub const DIM: Color32 = Color32::from_gray(165);
pub const WARN: Color32 = Color32::from_rgb(240, 200, 110);
pub const LINE: Color32 = Color32::from_rgb(245, 170, 80);

/// A plug nozzle in profile, from the last one solved, with handles: chamber, lip, the dots on the spike, and where it is cut.
fn spike_editor(ui: &mut egui::Ui, i: &mut Inputs, n: &view::Net, was: &Inputs) {
    let (Some(k), Some(old)) = (i.spike, was.spike) else { return };
    let (Some(lip), rt) = (n.solid[1].iter().rposition(|x| *x), was.rt_mm * 1e-3) else { return };
    let inner: Vec<[f64; 2]> = (0..=n.nz).map(|i| n.node(i, 0)).collect();
    let outer: Vec<[f64; 2]> = (0..=lip + 1).map(|i| n.node(i, n.nr)).collect();
    let (za, ze) = (inner[0][0] / rt, inner[n.nz][0] / rt);
    let (start, full) = (inner[lip + 1], (inner[n.nz][0] - inner[lip + 1][0]) / old.length);
    // Room for the whole spike, so that a cut one can be pulled out again.
    let far = (start[0] + full) / rt;
    let top = outer.iter().map(|q| q[1]).fold(0., f64::max) / rt;
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 118.), egui::Sense::hover());
    let paint = ui.painter().clone();
    let sc = ((r.width() - 24.) as f64 / (far - za)).min((r.height() - 14.) as f64 / (top * 1.05));
    let x0 = r.center().x as f64 - 0.5 * sc * (far + za);
    let at = |z: f64, q: f64| egui::pos2((x0 + sc * z) as f32, r.bottom() - 6. - (sc * q) as f32);
    paint.line_segment([at(za, 0.), at(far, 0.)], (1., Color32::from_gray(70)));
    for l in [&inner, &outer] { paint.add(egui::Shape::line(l.iter().map(|q| at(q[0] / rt, q[1] / rt)).collect(), egui::Stroke::new(2., Color32::from_rgb(205, 210, 220)))); }
    paint.line_segment([at(ze, 0.), at(ze, inner[n.nz][1] / rt)], (2., Color32::from_rgb(205, 210, 220)));
    let handle = |id: &str, z: f64, q: f64, tip: &str| -> Option<egui::Vec2> {
        let p = at(z, q);
        let h = ui.interact(egui::Rect::from_center_size(p, egui::vec2(18., 18.)), ui.id().with(id), egui::Sense::drag()).on_hover_text(tip);
        let hot = h.hovered() || h.dragged();
        paint.circle_filled(p, if hot { 6. } else { 4.5 }, if hot { Color32::from_rgb(255, 200, 120) } else { LINE });
        h.dragged().then(|| h.drag_delta())
    };
    let mut k = k;
    let edge = outer[lip + 1];
    if let Some(d) = handle("lip", edge[0] / rt, edge[1] / rt, "Lip: up and down for the expansion ratio") {
        i.expansion = (i.expansion.sqrt() - d.y as f64 / sc).max(1.).powi(2).clamp(4., 200.);
    }
    let bend = outer.iter().take(lip / 3).copied().fold([0., 0.], |a, q| if q[1] > a[1] { q } else { a });
    if let Some(d) = handle("chamber", bend[0] / rt, bend[1] / rt, "Chamber: up and down for width") { i.contraction = (i.contraction * (1. - 0.02 * d.y as f64)).clamp(1.8, 10.); }
    // Radius of the spike at a share of its full length, from the solved shape; a straight line to the tip past the cut.
    let radius = |f: f64| { let z = start[0] + f * full; let m = inner.partition_point(|q| q[0] < z); if m <= n.nz && m > 0 { let (a, b) = (inner[m - 1], inner[m]); a[1] + (z - a[0]) / (b[0] - a[0]) * (b[1] - a[1]) } else { inner[n.nz][1] * (1. - f) / (1. - old.length).max(1e-6) } };
    let now = if let Profile::Drawn { radii } = k.profile { radii } else { [0.2, 0.4, 0.6, 0.8].map(|f| radius(f) / start[1]) };
    for m in 0..4 {
        let f = 0.2 * (m + 1) as f64;
        if f > k.length { continue }
        if let Some(d) = handle(&format!("spike{m}"), (start[0] + f * full) / rt, now[m] * start[1] / rt, "Spike: drag up or down") {
            let mut w = now;
            w[m] = (w[m] - d.y as f64 / sc * rt / start[1]).clamp(0.02, 1.2);
            k.profile = Profile::Drawn { radii: w };
        }
    }
    if let Some(d) = handle("cut", (start[0] + k.length * full) / rt, 0.5 * inner[n.nz][1] / rt, "Cut: sideways for how much of the spike is kept") { k.length = (k.length + d.x as f64 / sc * rt / full).clamp(0.08, 1.); }
    i.spike = Some(k);
}

/// The wall in profile, to scale, with handles: chamber corner, the four dots on the nozzle, and the exit.
fn editor(ui: &mut egui::Ui, i: &mut Inputs) {
    let c = i.spec().chamber();
    let k = c.contour();
    let rt = c.rt;
    let (za, ze) = (k.inlet().0 / rt, k.exit().0 / rt);
    let top = k.r.iter().copied().fold(0., f64::max) / rt;
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 118.), egui::Sense::hover());
    let paint = ui.painter().clone();
    let sc = ((r.width() - 24.) as f64 / (ze - za)).min((r.height() - 14.) as f64 / (top * 1.05));
    let x0 = r.center().x as f64 - 0.5 * sc * (ze + za);
    let at = |z: f64, q: f64| egui::pos2((x0 + sc * z) as f32, r.bottom() - 6. - (sc * q) as f32);
    paint.line_segment([at(za, 0.), at(ze, 0.)], (1., Color32::from_gray(70)));
    let line: Vec<_> = k.z.iter().zip(&k.r).step_by(8).map(|(z, q)| at(z / rt, q / rt)).chain([at(ze, k.exit().1 / rt)]).collect();
    paint.add(egui::Shape::line(line, egui::Stroke::new(2., Color32::from_rgb(205, 210, 220))));
    let handle = |id: &str, z: f64, q: f64, tip: &str| -> Option<egui::Vec2> {
        let p = at(z, q);
        let h = ui.interact(egui::Rect::from_center_size(p, egui::vec2(18., 18.)), ui.id().with(id), egui::Sense::drag()).on_hover_text(tip);
        let hot = h.hovered() || h.dragged();
        paint.circle_filled(p, if hot { 6. } else { 4.5 }, if hot { Color32::from_rgb(255, 200, 120) } else { LINE });
        h.dragged().then(|| h.drag_delta())
    };
    let zb = -(i.contraction.sqrt() - 1.) * 1.7;
    if let Some(d) = handle("chamber", 0.5 * (za + zb.max(za)), i.contraction.sqrt(), "Chamber: up and down for width, sideways for length") {
        i.contraction = (i.contraction.sqrt() - d.y as f64 / sc).max(1.).powi(2).clamp(1.8, 10.);
        i.chamber = (i.chamber - 2. * d.x as f64 / sc).clamp(1., 12.);
    }
    let z2 = c.r_down * i.start.to_radians().sin();
    let now = i.drawn.unwrap_or_else(|| [0.2, 0.4, 0.6, 0.8].map(|f| k.radius((z2 + f * (ze - z2)) * rt) / rt));
    for n in 0..4 {
        let f = 0.2 * (n + 1) as f64;
        if let Some(d) = handle(&format!("wall{n}"), z2 + f * (ze - z2), now[n], "Wall: drag up or down") {
            if i.drawn.is_none() { i.draw_by_hand(); }
            if let Some(w) = &mut i.drawn { w[n] = (w[n] - d.y as f64 / sc).clamp(1.02, 1.3 * i.expansion.sqrt()); }
        }
    }
    if let Some(d) = handle("exit", ze, i.expansion.sqrt(), "Exit: up and down for area, sideways for length") {
        let old = i.expansion.sqrt();
        i.expansion = (old - d.y as f64 / sc).max(1.).powi(2).clamp(4., 200.);
        // The dots keep their place between the throat and the exit.
        if let Some(w) = &mut i.drawn { for q in w.iter_mut() { *q = 1. + (*q - 1.) * (i.expansion.sqrt() - 1.) / (old - 1.); } }
        if d.x != 0. && (i.drawn.is_some() || (i.bell && !i.chart)) { i.length = (i.length * (1. + d.x as f64 / sc / ze)).clamp(0.4, 1.5); }
    }
}

fn bar(ui: &mut egui::Ui, name: &str, share: f64, hue: Color32) {
    ui.horizontal(|ui| {
        ui.allocate_ui_with_layout(egui::vec2(184., 16.), egui::Layout::left_to_right(egui::Align::Center), |ui| { ui.set_min_width(184.); ui.label(name) });
        let (r, _) = ui.allocate_exact_size(egui::vec2(86., 12.), egui::Sense::hover());
        ui.painter().rect_filled(r, 2., Color32::from_gray(44));
        ui.painter().rect_filled(egui::Rect::from_min_size(r.min, egui::vec2(r.width() * (share.abs() as f32).min(1.), r.height())), 2., hue);
        ui.monospace(format!("{:6.2}%", 100. * share));
    });
}
/// A line chart from zero, with an optional marker line at a place along x and a level across.
fn plot(ui: &mut egui::Ui, title: &str, x: &[f64], y: &[f64], mark: Option<(f64, &str)>, level: Option<f64>) {
    ui.label(title);
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 66.), egui::Sense::hover());
    ui.painter().rect_filled(r, 3., Color32::from_gray(30));
    if x.len() < 2 { return }
    let (a, b) = (x[0], x[x.len() - 1]);
    let top = y.iter().copied().fold(level.unwrap_or(0.), f64::max).max(1e-12);
    let px = |v: f64| r.left() + r.width() * ((v - a) / (b - a).max(1e-30)) as f32;
    let py = |v: f64| r.bottom() - 3. - (r.height() - 8.) * (v.max(0.) / top) as f32;
    if let Some((m, name)) = mark {
        ui.painter().line_segment([egui::pos2(px(m), r.top()), egui::pos2(px(m), r.bottom())], (1., Color32::from_gray(75)));
        ui.painter().text(egui::pos2(px(m) + 3., r.top() + 2.), egui::Align2::LEFT_TOP, name, egui::FontId::proportional(10.), Color32::from_gray(140));
    }
    if let Some(l) = level { ui.painter().line_segment([egui::pos2(r.left(), py(l)), egui::pos2(r.right(), py(l))], (1., Color32::from_rgb(110, 150, 210))); }
    let step = (x.len() / 600).max(1);
    ui.painter().add(egui::Shape::line((0..x.len()).step_by(step).map(|i| egui::pos2(px(x[i]), py(y[i]))).collect(), egui::Stroke::new(1.6, LINE)));
}
/// Seconds as a person would say them.
pub fn spell(s: f64) -> String {
    if s < 90. { format!("{s:.0} s") } else if s < 5400. { format!("{:.0} min", s / 60.) } else { format!("{:.1} h", s / 3600.) }
}

fn inputs(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(6.);
    ui.heading("Engine");
    let i = &mut lab.now;
    let before = i.kind;
    egui::ComboBox::from_id_salt("kind").width(250.).selected_text(KINDS[i.kind].0).show_ui(ui, |ui| for (k, n) in KINDS.iter().enumerate() { ui.selectable_value(&mut i.kind, k, n.0); });
    if i.kind != before && !i.nuclear() { i.ratio = KINDS[i.kind].3; }
    ui.spacing_mut().slider_width = 130.;
    if i.nuclear() { ui.add(egui::Slider::new(&mut i.t_core, 1000.0..=3300.).text("hydrogen K")); } else { let c = KINDS[i.kind].3; ui.add(egui::Slider::new(&mut i.ratio, 0.5 * c..=1.6 * c).text("mixture ratio")); }
    ui.add(egui::Slider::new(&mut i.p_mpa, 0.3..=25.).logarithmic(true).text("pressure MPa"));
    egui::CollapsingHeader::new("Shape").default_open(true).show(ui, |ui| {
        ui.add(egui::Slider::new(&mut i.rt_mm, 5.0..=500.).logarithmic(true).text("throat mm"));
        ui.add(egui::Slider::new(&mut i.contraction, 1.8..=10.).text("contraction"));
        ui.add(egui::Slider::new(&mut i.chamber, 1.0..=12.).text("chamber length"));
        ui.add(egui::Slider::new(&mut i.expansion, 4.0..=200.).logarithmic(true).text("expansion"));
        ui.horizontal(|ui| {
            let round = i.spike.is_none();
            if ui.selectable_label(round && i.drawn.is_none() && i.bell, "Bell").clicked() { (i.bell, i.drawn, i.spike) = (true, None, None); }
            if ui.selectable_label(round && i.drawn.is_none() && !i.bell, "Cone").clicked() { (i.bell, i.drawn, i.spike) = (false, None, None); }
            if ui.selectable_label(round && i.drawn.is_some(), "Drawn").clicked() { i.spike = None; i.draw_by_hand(); }
            if ui.selectable_label(!round, "Aerospike").on_hover_text("A ring-shaped throat around a spike. The outside air takes the place of the outer wall").clicked() && round { i.spike = Some(SpikeIn { length: 1., tilt: None, profile: Profile::Ideal }); }
        });
        if let Some(k) = &mut i.spike {
            let mut p = k.length * 100.;
            if ui.add(egui::Slider::new(&mut p, 8.0..=100.).text("% of spike kept")).changed() { k.length = p / 100.; }
            maybe(ui, &mut k.tilt, 40., 0.0..=80., "throat tilt");
            ui.horizontal(|ui| {
                if ui.selectable_label(k.profile == Profile::Ideal, "Ideal").on_hover_text("The shape that turns the gas without wasting any of it, worked out for this gas").clicked() { k.profile = Profile::Ideal; }
                if ui.selectable_label(matches!(k.profile, Profile::Cone { .. }), "Straight").clicked() { k.profile = Profile::Cone { half_deg: 25. }; }
                if ui.selectable_label(matches!(k.profile, Profile::Drawn { .. }), "Drawn").on_hover_text("Drag the dots on the spike below").clicked() { k.profile = Profile::Drawn { radii: [0.72, 0.48, 0.28, 0.12] }; }
            });
            if let Profile::Cone { half_deg } = &mut k.profile { ui.add(egui::Slider::new(half_deg, 10.0..=45.).text("half angle")); }
        } else if i.drawn.is_some() {
            ui.add(egui::Slider::new(&mut i.length, 0.4..=1.5).text("length"));
            ui.add(egui::Slider::new(&mut i.start, 5.0..=45.).text("start angle"));
        } else if i.bell {
            ui.checkbox(&mut i.chart, "Rao's best angles");
            if i.chart {
                ui.horizontal(|ui| for l in [0.6, 0.8, 0.9] { ui.selectable_value(&mut i.length, l, format!("{:.0}% length", l * 100.)); });
                if ![0.6, 0.8, 0.9].contains(&i.length) { i.length = 0.8; }
                if let Nozzle::Bell { start_deg, end_deg, .. } = rao_bell(i.expansion, i.length) { (i.start, i.end) = (start_deg, end_deg); }
            } else {
                ui.add(egui::Slider::new(&mut i.length, 0.5..=1.2).text("length"));
                ui.add(egui::Slider::new(&mut i.start, 15.0..=45.).text("start angle"));
                ui.add(egui::Slider::new(&mut i.end, 1.0..=20.).text("end angle"));
            }
        } else { ui.add(egui::Slider::new(&mut i.half, 5.0..=30.).text("half angle")); }
    });
    if !i.nuclear() { egui::CollapsingHeader::new("Injector").default_open(false).show(ui, |ui| injector(ui, i, lab.got.as_ref().and_then(|g| g.burn.as_ref()))); }
    egui::CollapsingHeader::new("Cooling").default_open(false).show(ui, |ui| cooling(ui, i));
    egui::CollapsingHeader::new("Surroundings").default_open(true).show(ui, |ui| {
        ui.add_enabled(!lab.vacuum, egui::Slider::new(&mut lab.km, 0.0..=80.).text("altitude km"));
        ui.horizontal(|ui| { ui.checkbox(&mut lab.vacuum, "vacuum"); let p = lab.p_air(); ui.colored_label(DIM, if p > 100. { format!("{:.1} kPa outside", p / 1e3) } else { format!("{p:.2} Pa outside") }); });
    });
    egui::CollapsingHeader::new("Compute").default_open(true).show(ui, |ui| compute(ui, lab));
}

/// A value the designer may set or leave to the program.
fn maybe(ui: &mut egui::Ui, v: &mut Option<f64>, start: f64, range: std::ops::RangeInclusive<f64>, name: &str) {
    ui.horizontal(|ui| {
        let mut on = v.is_some();
        if ui.checkbox(&mut on, "").on_hover_text("Off: chosen for you").changed() { *v = on.then_some(start); }
        match v { Some(x) => { ui.add(egui::Slider::new(x, range).text(name)); } None => { ui.colored_label(DIM, format!("{name}: chosen for you")); } }
    });
}
fn injector(ui: &mut egui::Ui, i: &mut Inputs, b: Option<&Burning>) {
    const E: [(Element, &str); 6] = [(Element::ShearCoax, "Shear coaxial"), (Element::SwirlCoax, "Swirl coaxial"), (Element::LikeDoublet, "Like doublet"), (Element::UnlikeDoublet, "Unlike doublet"), (Element::Triplet, "Triplet"), (Element::Pintle, "Pintle")];
    let hydrogen = i.kind == 0;
    let name = i.inj.map_or("Unknown (average of its class)", |j| E.iter().find(|e| e.0 == j.element).unwrap().1);
    egui::ComboBox::from_id_salt("element").width(230.).selected_text(name).show_ui(ui, |ui| {
        if ui.selectable_label(i.inj.is_none(), "Unknown (average of its class)").clicked() { i.inj = None; }
        for (e, n) in E {
            if ui.selectable_label(i.inj.is_some_and(|j| j.element == e), n).clicked() {
                let gas = if hydrogen { GasSide::Fuel } else { GasSide::None };
                i.inj = Some(InjectorIn { element: e, ..i.inj.unwrap_or(InjectorIn { element: e, elements: None, drop_ox: 0.2, drop_fuel: 0.2, gas, recessed: false }) });
            }
        }
    });
    let Some(j) = &mut i.inj else { ui.colored_label(DIM, "Burning efficiency comes from measured injectors of this class. Pick a type to compute it from the design."); return };
    let mut n = j.elements.map(|v| v as f64);
    maybe(ui, &mut n, b.map_or(200., |b| b.elements as f64), 1.0..=3000., "elements");
    j.elements = n.map(|v| v.round() as usize);
    for (v, t) in [(&mut j.drop_ox, "oxidizer drop %"), (&mut j.drop_fuel, "fuel drop %")] { let mut p = *v * 100.; if ui.add(egui::Slider::new(&mut p, 5.0..=60.).text(t)).changed() { *v = p / 100.; } }
    ui.horizontal(|ui| { ui.label("arrives as gas:"); for (g, t) in [(GasSide::None, "none"), (GasSide::Fuel, "fuel"), (GasSide::Oxidizer, "oxidizer")] { ui.selectable_value(&mut j.gas, g, t); } });
    if matches!(j.element, Element::ShearCoax | Element::SwirlCoax) { ui.checkbox(&mut j.recessed, "recessed post"); }
    if let Some(b) = b {
        ui.colored_label(DIM, format!("{} elements; burning {:.1}% of ideal (evaporation {:.1}%; evenness of mixing {:.0}%); {:.2}% still liquid at the throat", b.elements, 100. * b.isp_efficiency[0], 100. * b.vaporization_efficiency, 100. * b.mixing_efficiency, 100. * b.unburned_liquid));
    }
}
fn cooling(ui: &mut egui::Ui, i: &mut Inputs) {
    if i.spike.is_some() {
        ui.colored_label(DIM, "Cooling channels are not worked out for a spike yet: its walls are held at one temperature.");
        ui.add(egui::Slider::new(&mut i.wall_t, 300.0..=2200.).text("wall K"));
        ui.checkbox(&mut i.regen, "heat returns to the propellant");
        return;
    }
    let c = &mut i.cool;
    egui::ComboBox::from_id_salt("cool").width(230.).selected_text(CoolIn::NAMES[c.kind]).show_ui(ui, |ui| for (k, n) in CoolIn::NAMES.iter().enumerate() { ui.selectable_value(&mut c.kind, k, *n); });
    if c.kind == 0 {
        ui.add(egui::Slider::new(&mut i.wall_t, 300.0..=2200.).text("wall K"));
        ui.checkbox(&mut i.regen, "heat returns to the propellant");
        return;
    }
    if c.kind < 4 {
        // The highest number means: chosen for you, by the heat flux.
        let names: Vec<String> = crucible::cooling::metals().map(|m| m.name.replace('_', " ")).collect();
        egui::ComboBox::from_id_salt("metal").width(230.).selected_text(names.get(c.metal).map_or("metal: chosen for you", |n| n)).show_ui(ui, |ui| {
            ui.selectable_value(&mut c.metal, usize::MAX, "chosen for you");
            for (k, n) in names.iter().enumerate() { ui.selectable_value(&mut c.metal, k, n); }
        });
    }
    if matches!(c.kind, 1 | 2) {
        maybe(ui, &mut c.channels, 200., 20.0..=1000., "channels");
        maybe(ui, &mut c.width, 1., 0.3..=6., "width mm");
        maybe(ui, &mut c.height, 2.5, 0.3..=15., "height mm");
        maybe(ui, &mut c.wall, 0.9, 0.2..=5., "hot wall mm");
        maybe(ui, &mut c.inlet_mpa, i.p_mpa * 1.8, 1.0..=60., "inlet MPa");
    }
    if c.kind == 2 { ui.add(egui::Slider::new(&mut c.skirt, 4.0..=60.).text("skirt from area ratio")); }
    if c.kind == 4 { ui.add(egui::Slider::new(&mut c.burn_s, 5.0..=600.).logarithmic(true).text("burn time s")); }
    let mut f = c.film * 100.;
    if ui.add(egui::Slider::new(&mut f, 0.0..=20.).text("fuel as film %")).changed() { c.film = f / 100.; }
}

fn compute(ui: &mut egui::Ui, lab: &mut Lab) {
    let max = if lab.compute.away { crate::remote::CORES } else { std::thread::available_parallelism().map_or(4, |n| n.get()) };
    let fine = lab.fine_nr();
    let c = &mut lab.compute;
    ui.horizontal(|ui| { ui.selectable_value(&mut c.auto, true, "By time").on_hover_text("Say how long and on what; the grids and error runs are chosen to get the most out of it"); ui.selectable_value(&mut c.auto, false, "By hand"); });
    ui.horizontal(|ui| {
        let was = c.away;
        ui.label("numbers on"); ui.selectable_value(&mut c.away, false, "this Mac");
        ui.selectable_value(&mut c.away, true, "backhouse").on_hover_text("The job stays there if this Mac sleeps. The pictures are always made here.");
        if c.away != was { let n = if c.away { 16 } else { max.min(10).saturating_sub(2).max(1) }; (c.budget.cores, c.manual.cores) = (n, n); }
    });
    if c.auto {
        ui.add(egui::Slider::new(&mut c.budget.seconds, 3.0..=7200.).logarithmic(true).text("time").custom_formatter(|v, _| spell(v)));
    } else {
        ui.add(egui::Slider::new(&mut c.manual.nr, 8..=256).step_by(4.).text("grid, numbers"));
        ui.add(egui::Slider::new(&mut c.manual.band_nr, 0..=48).step_by(4.).text("grid, error runs"));
        c.manual.band_nr = c.manual.band_nr.min(c.manual.nr);
        ui.add(egui::Slider::new(&mut c.fine_nr, 0..=384).step_by(16.).text("grid, resolved flow"));
    }
    let cores = if c.auto { &mut c.budget.cores } else { &mut c.manual.cores };
    *cores = (*cores).min(max);
    ui.add(egui::Slider::new(cores, 1..=max).text("processor cores"));
    let mut pct = c.gpu_share * 100.;
    if ui.add(egui::Slider::new(&mut pct, 10.0..=100.).step_by(5.).text("% of graphics")).changed() { c.gpu_share = pct / 100.; }
    if lab.compute.away && lab.compute.auto { ui.colored_label(DIM, format!("backhouse measures this engine, then picks the grids for the numbers. Resolved flow on {fine} across, here.")); }
    else if let Some(p) = &lab.plan {
        ui.colored_label(DIM, format!("Numbers on {} cells across{}. Resolved flow on {fine} across{}.", p.nr, if p.band_nr > 0 { format!(", error runs on {}", p.band_nr) } else { ", no error runs".into() }, if lab.chip_name.is_empty() { String::new() } else { format!(" ({})", lab.chip_name) }));
    }
}

fn toolbar(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.horizontal(|ui| {
        crate::runs::tabs(ui, lab);
        if lab.desk.on && lab.desk.chart { return }
        ui.selectable_value(&mut lab.flat, true, "2D");
        ui.selectable_value(&mut lab.flat, false, "Slice");
        ui.separator();
        egui::ComboBox::from_id_salt("shown").width(170.).selected_text(lab.shown.name()).show_ui(ui, |ui| for s in Shown::ALL { ui.selectable_value(&mut lab.shown, s, s.name()); });
        if lab.shown != Shown::Schlieren {
            if lab.frame().is_some() {
                let (lo, hi) = lab.range;
                ui.label(lab.shown.label(lo));
                let (r, _) = ui.allocate_exact_size(egui::vec2(130., 12.), egui::Sense::hover());
                for k in 0..65 { let c = view::color(k as f32 / 64.); ui.painter().rect_filled(egui::Rect::from_min_size(r.min + egui::vec2(k as f32 * 2., 0.), egui::vec2(2.5, 12.)), 0., Color32::from_rgb((c[0] * 255.) as u8, (c[1] * 255.) as u8, (c[2] * 255.) as u8)); }
                ui.label(lab.shown.label(hi));
            }
        }
        ui.checkbox(&mut lab.tracers, "tracers");
        if lab.desk.on && lab.desk.opened.is_some() { return }
        ui.separator();
        // What the picture is, so that a coarse one is never taken for the final one.
        if lab.desk.on && lab.desk.opened.is_some() { return }
        if let Some(p) = lab.progress { ui.add(egui::ProgressBar::new(p).desired_width(90.).text("resolving")); }
        match lab.fine_now() { Some(f) => ui.colored_label(DIM, format!("resolved, {} across{}", f.nr, if f.settled { "" } else { ", NOT settled" })), None if lab.now.spike.is_some() => ui.colored_label(DIM, format!("{} cells", lab.frame().map_or(0, |f| f.nr()))), None => ui.colored_label(DIM, "quick look").on_hover_text("A coarse flow without friction, until the resolved one is ready") };
    });
}

/// The gas under the cursor.
fn probe(ctx: &egui::Context, lab: &Lab) {
    let (Some((z, r)), Some(f), Some(at)) = (lab.probe, lab.frame(), ctx.pointer_hover_pos()) else { return };
    let Some((i, j)) = f.net.find(z, r) else { return };
    let c = &f.cells[i * f.nr() + j];
    let v = c[1].hypot(c[2]);
    egui::Area::new("probe".into()).fixed_pos(at + egui::vec2(16., 14.)).order(egui::Order::Tooltip).interactable(false).show(ctx, |ui| egui::Frame::popup(ui.style()).show(ui, |ui| {
        ui.set_max_width(210.);
        ui.monospace(format!("{:.0} K\nMach {:.2}, {:.0} m/s\n{} bar\n{:.4} kg/m3", c[8], v / c[9], v, Shown::Pressure.label(Shown::Pressure.of(c)), c[0]));
        if c[5] > 0. && c[6] < 0.99 { ui.monospace(format!("mixture ratio {:.2}", 1. / c[5] - 1.)); }
        if c[6] > 0.01 { ui.monospace(format!("{:.0}% outside air", 100. * c[6])); }
        ui.colored_label(DIM, format!("{:.1} mm past the throat, {:.1} mm out", z * 1e3, r * 1e3));
    }));
}

fn sweep(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.strong("Vary one thing");
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt("knob").width(190.).selected_text(lab.knob.name()).show_ui(ui, |ui| for k in Knob::ALL { if !(k == Knob::Ratio && lab.now.nuclear()) { ui.selectable_value(&mut lab.knob, k, k.name()); } });
        if lab.sweeping.is_some() { ui.spinner(); } else if ui.button("Run").clicked() { lab.run_sweep(); }
    });
    let Some(s) = &lab.sweep else { return };
    if s.points.len() < 3 { ui.colored_label(WARN, "Too few of these engines could be solved."); return }
    if s.base != lab.now { ui.colored_label(DIM, "This sweep is around the engine you had before."); }
    let x: Vec<f64> = s.points.iter().map(|p| p.0).collect();
    let y: Vec<f64> = s.points.iter().map(|p| p.1).collect();
    curve(ui, "Isp in vacuum (s)", &x, &y);
    let here: Vec<(f64, f64)> = s.points.iter().filter_map(|p| p.2.map(|v| (p.0, v))).collect();
    if lab.p_air() > 100. && here.len() > 2 { curve(ui, "Isp at this altitude (s), where the flow stays on the wall", &here.iter().map(|p| p.0).collect::<Vec<_>>(), &here.iter().map(|p| p.1).collect::<Vec<_>>()); }
    curve(ui, "Peak heat flux (MW/m2)", &x, &s.points.iter().map(|p| p.4 / 1e6).collect::<Vec<_>>());
}
/// A labeled curve on its own scale, with its best point marked.
fn curve(ui: &mut egui::Ui, title: &str, x: &[f64], y: &[f64]) {
    let (lo, hi) = y.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
    let k = (0..y.len()).max_by(|a, b| y[*a].total_cmp(&y[*b])).unwrap();
    ui.label(title);
    let (r, resp) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 74.), egui::Sense::hover());
    let paint = ui.painter();
    paint.rect_filled(r, 3., Color32::from_gray(30));
    let px = |v: f64| r.left() + 6. + (r.width() - 12.) * ((v - x[0]) / (x[x.len() - 1] - x[0])) as f32;
    let py = |v: f64| r.bottom() - 14. - (r.height() - 28.) * ((v - lo) / (hi - lo).max(1e-9)) as f32;
    paint.add(egui::Shape::line(x.iter().zip(y).map(|(a, b)| egui::pos2(px(*a), py(*b))).collect(), egui::Stroke::new(1.6, LINE)));
    paint.circle_filled(egui::pos2(px(x[k]), py(y[k])), 3.5, Color32::from_rgb(110, 190, 140));
    let f = egui::FontId::proportional(10.);
    let t = |p, a, s: String| { paint.text(p, a, s, f.clone(), Color32::from_gray(170)); };
    t(egui::pos2(r.left() + 4., r.bottom() - 2.), egui::Align2::LEFT_BOTTOM, format!("{:.3}", x[0]));
    t(egui::pos2(r.right() - 4., r.bottom() - 2.), egui::Align2::RIGHT_BOTTOM, format!("{:.3}", x[x.len() - 1]));
    t(egui::pos2(r.right() - 4., r.top() + 2.), egui::Align2::RIGHT_TOP, format!("highest {:.1} at {:.2}, lowest {lo:.1}", y[k], x[k]));
    if let Some(p) = resp.hover_pos() {
        let i = (0..x.len()).min_by(|a, b| (px(x[*a]) - p.x).abs().total_cmp(&(px(x[*b]) - p.x).abs())).unwrap();
        resp.on_hover_text(format!("{:.3}: {:.2}", x[i], y[i]));
    }
}

fn steady_result(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.heading("Result");
    if let Some(e) = &lab.error { ui.colored_label(Color32::from_rgb(255, 150, 90), e); }
    let Some(s) = &lab.got else { ui.label("Solving the first engine..."); ui.spinner(); return };
    let (o, c): (&Outcome, &Card) = (&s.out, &s.card);
    let mut add = false;
    ui.horizontal(|ui| {
        if lab.job.is_some() { ui.spinner(); ui.label("solving..."); } else if lab.band.is_some() { ui.spinner(); ui.label(if lab.compute.away { "backhouse is working out the numbers and their error band..." } else { "refining and working out the error band..." }); } else if let Some(a) = &s.full { ui.colored_label(DIM, format!("{} cells across, {:.1} s{}", a.cells_across, a.seconds, if lab.compute.away { " on backhouse" } else { "" })); } else { ui.colored_label(DIM, format!("quick look, {:.1} s", s.seconds)); }
    });
    egui::Grid::new("numbers").num_columns(3).spacing([10., 3.]).show(ui, |ui| {
        let p = lab.pinned.as_ref();
        let mut row = |n: &str, v: f64, w: Option<f64>, band: Option<(f64, f64)>, d: usize, u: &str| {
            if !v.is_finite() { return }
            ui.label(n); ui.strong(format!("{v:.d$} {u}"));
            if let Some(w) = w { let x = v - w; ui.colored_label(if x >= 0. { Color32::from_rgb(120, 200, 140) } else { Color32::from_rgb(235, 130, 110) }, format!("{x:+.d$}")); }
            else if let Some((a, b)) = band { ui.colored_label(DIM, format!("{a:.d$} to {b:.d$}")); }
            ui.end_row();
        };
        for (n, q, k, d, u) in [("Specific impulse, vacuum", 0, 1., 1, "s"), ("Thrust, vacuum", 2, 1e-3, 2, "kN"), ("Propellant flow", 4, 1., 3, "kg/s"), ("Efficiency", 6, 100., 1, "%")] {
            row(n, k * c.values[q], p.map(|p| k * p.values[q]), c.bands.map(|b| (k * b[q].0, k * b[q].1)), d, u);
        }
        // Attached: the steady solver's thrust less the air's push. Separated: only the resolved flow knows.
        let attached = o.feels_air() || o.wall_p.last().is_some_and(|w| w.1 > 0.35 * lab.p_air());
        let f = match lab.fine_now() { Some(r) if r.settled && (r.leaves.is_some() || !attached) => Some((r.thrust - lab.p_air() * o.exit_area) * o.kinetic_factor), r if attached && r.is_none_or(|r| r.settled && r.leaves.is_none() || !r.settled) => (!o.feels_air() || (s.felt - lab.p_air()).abs() < 1.).then(|| c.values[2] - o.thrust_vac + o.thrust_at(lab.p_air())), _ => None };
        if let (Some(f), true) = (f, lab.p_air() > 1.) {
            row("Thrust at this altitude", f / 1e3, None, None, 2, "kN");
            row("Isp at this altitude", f / c.values[4] / 9.80665, None, None, 1, "s");
        }
        row("Chamber temperature", c.t, p.map(|p| p.t), None, 0, "K");
        row("Heat into the wall", c.heat / 1e6, p.map(|p| p.heat / 1e6), None, 2, "MW");
        if let Some(w) = &o.walls {
            row("Hottest wall", w.sites.iter().map(|s| s.t_peak).fold(0., f64::max), None, w.bands.get("peak_wall_k").map(|b| (b.lo(), b.hi())), 0, "K");
            if let Some(k) = w.circuits.first() { row("Coolant leaves at", k.t_out, None, None, 0, "K"); row("Coolant pressure lost", (k.p_in - k.p_out) / 1e6, None, None, 2, "MPa"); }
        }
        row("Perfect engine would give", c.ideal, p.map(|p| p.ideal), None, 1, "s");
    });
    ui.horizontal(|ui| {
        if ui.button("Pin this to compare").clicked() { lab.pinned = Some(c.clone()); }
        if lab.pinned.is_some() && ui.button("Clear").clicked() { lab.pinned = None; }
        if let Some(a) = &s.full { if ui.button("Save run").clicked() { lab.saved = a.save(&crate::runs::home()).ok(); } }
        if ui.button("Add to runs").on_hover_text("Put this engine on the list of runs, to sweep, map, compare or solve it again").clicked() { add = true; }
    });
    if add { crate::runs::add(lab); return }
    if let Some(f) = &lab.saved { ui.colored_label(DIM, format!("saved {}", f.display())); }
    match lab.fine_now() {
        Some(r) if r.settled => {
            if let Some(e) = r.leaves { ui.colored_label(WARN, format!("At this altitude the flow leaves the wall at area ratio {e:.1}; outside air fills the rest of the nozzle. In hot tests it left about 11% earlier than this solver says.")); }
            if r.wander > 2e-3 { ui.colored_label(DIM, format!("The separated flow sways: its thrust moves by {:.1}% either way.", 100. * r.wander)); }
            let edge = o.wall_p.last().map_or(1., |w| w.1) / lab.p_air();
            if r.leaves.is_none() && edge < 0.35 { ui.colored_label(WARN, format!("On the edge of separating: the wall pressure at the exit is {edge:.2} of the outside pressure. Tested nozzles let go at 0.28 to 0.35, and this solver ran about 11% late on hot ones, so do not rely on this nozzle staying full.")); }
            let isp = r.thrust / r.flow / 9.80665;
            if r.leaves.is_none() { ui.colored_label(DIM, format!("Cross-check: the resolved flow alone gives {isp:.1} s before {} and chemistry losses; the same from the steady solver is {:.1} s.", if s.burn.is_some() { "evaporation" } else { "burning" }, o.isp_vac / o.kinetic_factor * s.burn.as_ref().map_or(1., |b| b.isp_efficiency[0] / b.vaporization_efficiency))); }
        }
        None if !o.feels_air() && o.wall_p.last().is_some_and(|w| w.1 <= 0.35 * lab.p_air()) => { ui.colored_label(WARN, "The flow would leave the wall at this altitude. The resolved flow is working out where."); }
        _ => {}
    }
    if let Some(b) = &o.base { ui.colored_label(DIM, format!("The flat end of the cut spike pushes with {:.2} kN in vacuum.", b.force / 1e3)); }
    if s.burn.is_some() && lab.fine_now().is_some() { ui.colored_label(DIM, "Uneven mixing is drawn as rings, fuel-rich in the middle. A real injector scatters it in small streaks, so read the size of the unevenness from the picture, not its place."); }
    if let Some(t) = &lab.trouble { ui.colored_label(WARN, t); }
    if let Some(t) = &lab.band_error { ui.colored_label(WARN, format!("No error band: {t}. The numbers are the quick look's.")); }
    for n in s.notes.iter().filter(|n| !n.starts_with("At sea level")) { ui.colored_label(WARN, n); }
    if let Some(a) = &s.full {
        let mut v: Vec<_> = a.bands[QUANTITIES[0].0].sources.iter().map(|s| (s.name.as_str(), (s.low_end.abs()).max(s.high_end.abs()))).collect();
        v.sort_by(|a, b| b.1.total_cmp(&a.1));
        if v.len() > 1 { ui.colored_label(DIM, format!("Least certain: {} (up to {:.1} s), then {} ({:.1} s).", v[0].0, v[0].1, v[1].0, v[1].1)); }
    }
    ui.separator();
    ui.strong("Where the energy goes");
    for (n, w) in c.ledger.lines() {
        if n.starts_with("residual") || (n.starts_with("unmixed") && w.abs() < 1e-9 * c.ledger.available) || (n.starts_with("heat into") && w == 0.) { continue }
        let hue = if n == "directed jet" { Color32::from_rgb(110, 190, 140) } else if n.starts_with("exit") { Color32::from_rgb(110, 150, 210) } else { Color32::from_rgb(220, 130, 90) };
        bar(ui, n, w / c.ledger.available, hue);
    }
    ui.separator();
    if let Some(w) = &o.walls {
        let z: Vec<f64> = w.sites.iter().map(|s| s.z).collect();
        plot(ui, &format!("Wall temperature, gas side, peak {:.0} K", w.sites.iter().map(|s| s.t_peak).fold(0., f64::max)), &z, &w.sites.iter().map(|s| s.t_peak).collect::<Vec<_>>(), Some((0., "throat")), None);
    }
    let x: Vec<f64> = o.wall_p.iter().map(|w| w.0).collect();
    plot(ui, &format!("Heat flux along the wall, peak {:.1} MW/m2", o.peak_heat() / 1e6), &x, &o.layer.iter().map(|l| l.q).collect::<Vec<_>>(), Some((0., "throat")), None);
    plot(ui, &format!("Pressure along the wall, from {:.1} bar", o.wall_p[0].1 / 1e5), &x, &o.wall_p.iter().map(|w| w.1).collect::<Vec<_>>(), Some((0., "throat")), None);
}

pub fn panels(mut contexts: EguiContexts, mut lab: ResMut<Lab>) -> Result {
    all(contexts.ctx_mut()?, &mut lab);
    Ok(())
}
/// The whole interface for one frame.
pub fn all(ctx: &egui::Context, lab: &mut Lab) {
    let mut root = egui::Ui::new(ctx.clone(), "root".into(), egui::UiBuilder::new().layer_id(egui::LayerId::background()).max_rect(ctx.viewport_rect()));
    let before = (lab.now, lab.km, lab.vacuum);
    if lab.desk.on { lab.panels = crate::runs::panels(&mut root, lab, toolbar); if !lab.desk.chart { probe(ctx, lab); } return }
    let left = egui::Panel::left("inputs").resizable(false).exact_size(310.).show(&mut root, |ui| { egui::ScrollArea::vertical().show(ui, |ui| inputs(ui, lab)); }).response.rect.width();
    let right = egui::Panel::right("results").resizable(false).exact_size(370.).show(&mut root, |ui| { egui::ScrollArea::vertical().show(ui, |ui| { ui.add_space(6.); steady_result(ui, lab); ui.separator(); sweep(ui, lab); }); }).response.rect.width();
    let bottom = egui::Panel::bottom("shape").resizable(false).exact_size(146.).show(&mut root, |ui| {
        ui.colored_label(DIM, "Drag the dots to reshape the wall. In the picture: point to read values, drag to move, scroll to zoom, right-click to reset.");
        if lab.now.spike.is_none() { editor(ui, &mut lab.now) } else if let Some(g) = &lab.got { spike_editor(ui, &mut lab.now, &g.frame.net, &g.inputs) }
    }).response.rect.height();
    egui::Panel::top("tools").resizable(false).show(&mut root, |ui| toolbar(ui, lab));
    if (lab.now, lab.km, lab.vacuum) != before { lab.touch(); }
    lab.panels = [left, right, bottom];
    probe(ctx, lab);
}
