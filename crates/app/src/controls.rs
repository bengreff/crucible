//! The left side: everything that can be set about the engine, written straight into the engine format. What a file holds that has no
//! control here stays as it is.
use crate::{case::{self, plain}, feed, lab::*, panels::DIM, shape};
use bevy_egui::egui::{self, SliderClamping};
use crucible::{beam::BeamField, case::{Assumptions, Case, Family, Input}, coils::Coil, coolant::Coolant, cooling::*, injector::{Burning, Element, GasSide, Injector}, magnetic::GASES, spec::*};
use std::ops::RangeInclusive;

const LABEL: f32 = 122.;
/// A line with its name at the left and the controls beside it.
/// What a name on the left means, for someone who meets it for the first time.
fn hint(name: &str) -> Option<&'static str> {
    Some(match name {
        "Mixture ratio" => "Kilograms of oxidizer for each kilogram of fuel",
        "Chamber pressure" => "Pressure of the hot gas before it reaches the throat",
        "Gas temperature" => "How hot the reactor makes the gas",
        "Throat radius" => "Half the width of the narrowest place, where the gas reaches the speed of sound",
        "Contraction ratio" => "Area of the chamber over area of the throat",
        "Chamber length" => "Length of the straight part of the chamber, in throat radii",
        "Expansion ratio" => "Area of the exit over area of the throat. A larger one turns more heat into speed, but in air the flow may leave the wall",
        "Nozzle length" => "As a share of a 15 degree cone's with the same throat and exit",
        "Start angle" => "Angle of the wall just after the throat",
        "End angle" => "Angle of the wall at the exit",
        "Half angle" => "Angle between the wall and the axis",
        "Spike kept" => "How much of the full spike is built; the rest is cut off",
        "Throat tilt" => "How far the ring-shaped throat points toward the axis",
        "Converging angle" => "How steeply the chamber narrows toward the throat",
        "Throat curve before" => "How gently the wall curves on the chamber's side of the throat, as a radius",
        "Throat curve after" => "How gently the wall curves on the nozzle's side of the throat, as a radius",
        "Wall temperature" => "Temperature of the wall where the gas touches it",
        "Oxidizer drop" | "Fuel drop" => "Pressure lost on the way through the injector, as a share of the chamber pressure",
        "Elements" => "How many separate sprays the injector has",
        "Injector" => "What sprays the propellants into the chamber. It decides how completely they mix and burn",
        "Altitude" => "Height above the ground, for the pressure of the air outside",
        "Plasma temperature" => "Of ions and electrons together, where the plasma enters. 1 eV is 11,600 K",
        "Plasma radius" => "Half the width of the plasma where it enters",
        "Peak field on axis" => "The strongest magnetic field on the axis. With coils, changing it changes all their currents alike",
        "Field at entrance" => "The magnetic field where the plasma enters. Changing it changes all coil currents alike",
        "Plasma enters at" => "Its place on the axis, measured like the places of the coils",
        "Coil radius" => "Radius of the first coil. Its current changes with it, so that the field stays the same",
        "Length followed" => "How far downstream the plasma is followed",
        "Antiprotons used" => "Micrograms annihilated every second, each with as much ordinary hydrogen",
        "Place of annihilation" => "How far along the nozzle matter and antimatter meet, counted from the strong end of the field",
        "Inner radius" => "Radius of the open space inside the coils. Particles that go farther out are lost",
        "Grids chosen" => "Finer grids give better numbers and take longer",
        "Numbers on" => "Which computer works out the numbers and their band",
        "Time" => "How long the finer answer and its band may take",
        "Graphics chip" => "How much of it the finer picture may use",
        _ => return None,
    })
}
pub fn named<R>(ui: &mut egui::Ui, name: &str, f: impl FnOnce(&mut egui::Ui) -> R) -> R {
    ui.horizontal(|ui| {
        ui.allocate_ui_with_layout(egui::vec2(LABEL, 18.), egui::Layout::left_to_right(egui::Align::Center), |ui| { ui.set_min_width(LABEL); let r = ui.add(egui::Label::new(name).truncate().selectable(false).sense(egui::Sense::hover())); if let Some(t) = hint(name) { r.on_hover_text(t); } });
        f(ui)
    }).inner
}
/// A number to type or to slide. The slider covers the usual range; anything within `limits` can be typed. True if it changed.
pub fn number(ui: &mut egui::Ui, v: &mut f64, span: (f64, f64, bool), limits: RangeInclusive<f64>, unit: &str) -> bool {
    let was = *v;
    let speed = if span.2 { 0.01 * v.abs().max(1e-3) } else { (span.1 - span.0) / 300. };
    let drag = egui::DragValue::new(v).speed(speed).range(limits).clamp_existing_to_range(false).update_while_editing(false).custom_formatter(|v, _| plain(v)).suffix(if unit.is_empty() { String::new() } else { format!(" {unit}") });
    ui.add_sized([72., 18.], drag);
    ui.spacing_mut().slider_width = (ui.available_width() - 32.).max(40.);
    let mut s = *v;
    // Sliding gives round numbers: three digits are plenty for a hand.
    if ui.add(egui::Slider::new(&mut s, span.0..=span.1).logarithmic(span.2).show_value(false).clamping(SliderClamping::Never)).changed() { let d = 10f64.powf(s.abs().max(1e-9).log10().floor() - 2.); *v = (s / d).round() * d; }
    *v != was
}
fn short(i: &Input) -> &str { match i.key { "chamber_length" => "Chamber length", "nozzle_half_angle" => "Half angle", "spike_length" => "Spike kept", "spike_tilt" => "Throat tilt", "drop_oxidizer" => "Oxidizer drop", "drop_fuel" => "Fuel drop", "elements" => "Elements", "bell_start" => "Start angle", "bell_end" => "End angle", "temperature_ev" => "Plasma temperature", "plasma_radius_mm" => "Plasma radius", "coil_radius_mm" => "Coil radius", "field_t" if i.name.contains("enters") => "Field at entrance", "field_t" => "Peak field on axis", _ => i.name } }
/// One input of the engine, with its give-or-take.
pub fn input(ui: &mut egui::Ui, c: &mut Case, key: &str) {
    let Some((i, v)) = c.input(key).and_then(|i| Some((i, i.get(c)?))) else { return };
    let (f, unit) = case::people(i.unit);
    let unit = match unit { "throat radii" => "", "micrograms/s" => "ug/s", u => u };
    let span = case::span(i, c);
    named(ui, short(i), |ui| {
        let mut x = v * f;
        if number(ui, &mut x, (span.0 * f, span.1 * f, span.2), i.limits.0 * f..=i.limits.1 * f, unit) { i.set(c, x / f); }
        let on = c.uncertain().contains_key(key);
        if ui.selectable_label(on, "±").on_hover_text("Not known exactly? Give a range, and the error band takes it in.").clicked() { if on { c.uncertain_mut().remove(key); } else { let d = 10f64.powf((0.02 * v.abs()).max(1e-9).log10().floor()); c.uncertain_mut().insert(key.into(), (0.02 * v.abs() / d).round().max(1.) * d); } }
    });
    if let Some(d) = c.uncertain_mut().get_mut(key) {
        named(ui, "", |ui| {
            ui.colored_label(DIM, "give or take");
            let mut x = *d * f;
            if ui.add(egui::DragValue::new(&mut x).speed(0.002 * v.abs() * f).range(0.0..=0.9 * v.abs() * f).clamp_existing_to_range(false).update_while_editing(false).custom_formatter(|v, _| plain(v)).suffix(format!(" {unit}"))).changed() { *d = x / f; }
        });
    }
}
/// A value the designer may set or leave to the program.
pub fn maybe(ui: &mut egui::Ui, name: &str, v: &mut Option<f64>, start: f64, span: (f64, f64, bool), unit: &str) {
    named(ui, name, |ui| {
        let mut on = v.is_some();
        if ui.checkbox(&mut on, "").on_hover_text("Off: chosen for you").changed() { *v = on.then_some(start); }
        match v { Some(x) => { number(ui, x, span, 0.0..=1e5, unit); } None => { ui.colored_label(DIM, "chosen for you"); } }
    });
}
/// One of several, side by side.
pub fn choose<T: PartialEq + Copy>(ui: &mut egui::Ui, v: &mut T, from: &[(T, &str)]) { ui.horizontal_wrapped(|ui| for (k, n) in from { ui.selectable_value(v, *k, *n); }); }
fn section(ui: &mut egui::Ui, name: &str, open: bool, f: impl FnOnce(&mut egui::Ui)) { egui::CollapsingHeader::new(egui::RichText::new(name).strong()).id_salt(name).default_open(open).show_unindented(ui, f); }

pub fn all(ui: &mut egui::Ui, lab: &mut Lab) {
    ui.add_space(6.);
    ui.spacing_mut().item_spacing.y = 4.;
    let mut name = lab.now.name().to_string();
    if ui.add(egui::TextEdit::singleline(&mut name).font(egui::TextStyle::Heading).desired_width(f32::INFINITY).hint_text("Name this engine")).on_hover_text("The engine's name, as it appears in runs, files and figures").changed() { lab.now.rename(name); }
    let f = lab.now.family();
    let mut to = f;
    egui::ComboBox::from_id_salt("family").width(ui.available_width() - 8.).selected_text(f.name()).show_ui(ui, |ui| for k in Family::ALL { ui.selectable_value(&mut to, k, k.name()).on_hover_text(format!("{}. {}", crate::panels::capital(k.level().name()), k.level().meaning())); });
    if to != f { lab.family(to); }
    if lab.now.gas().is_some() { hot_gas(ui, lab); } else { other(ui, &mut lab.now); let at = every(ui, &lab.now); if let Some(k) = at { crate::rank::best_shapes(lab, k); } }
    let simple = !lab.assume.is_best();
    section(ui, if simple { "Physics (simplified)" } else { "Physics" }, false, |ui| {
        physics(ui, &lab.now, &mut lab.assume);
        if simple && ui.button("Back to the full physics").clicked() { lab.assume = Default::default(); }
    });
    if lab.now.gas().is_some() { section(ui, "Surroundings", true, |ui| {
        named(ui, "Altitude", |ui| { ui.add_enabled_ui(!lab.vacuum, |ui| number(ui, &mut lab.km, (0., 80., false), 0.0..=1000., "km")); });
        let p = lab.p_air();
        named(ui, "", |ui| { ui.checkbox(&mut lab.vacuum, "vacuum"); ui.colored_label(DIM, if p > 100. { format!("{:.1} kPa outside", p / 1e3) } else { format!("{p:.2} Pa outside") }); });
    }); }
    section(ui, "Compute", false, |ui| compute(ui, lab));
    ui.add_space(12.);
}
fn hot_gas(ui: &mut egui::Ui, lab: &mut Lab) {
    let (mut find, mut at) = (false, None);
    let c = &mut lab.now;
    section(ui, "Propellants", true, |ui| {
        if let Some(s) = c.gas_mut() { feed::editor(ui, s); }
        for k in ["mixture_ratio", "temperature_k", "pressure_mpa"] { input(ui, c, k); }
    });
    section(ui, "Shape", true, |ui| {
        for k in ["throat_radius_mm", "contraction", "chamber_length", "expansion"] { input(ui, c, k); }
        shape::nozzle(ui, c, &mut lab.memory);
        if crate::rank::walled(c) { ui.horizontal(|ui| { find = ui.button("Find the best wall").on_hover_text("Tries some hundreds of walls of this length and exit area, and compares the best one with yours. It takes some minutes; you can watch it under Runs.").clicked(); at = every(ui, c); }); }
        egui::CollapsingHeader::new("Throat and corners").show(ui, |ui| {
            let Some(s) = c.gas_mut().map(|s| &mut s.shape) else { return };
            named(ui, "Converging angle", |ui| number(ui, &mut s.converge_deg, (15., 60., false), 5.0..=80., "deg"));
            named(ui, "Throat curve before", |ui| number(ui, &mut s.upstream_radius, (0.4, 3., false), 0.05..=19., ""));
            named(ui, "Throat curve after", |ui| number(ui, &mut s.downstream_radius, (0.2, 2., false), 0.0..=19., ""));
            ui.colored_label(DIM, "Curves in throat radii.");
        });
    });
    if let Some(Feed::Burned { .. }) = c.gas().map(|s| &s.feed) { section(ui, "Injector and burning", false, |ui| injector(ui, c, lab.got.as_ref().and_then(|g| g.burn.as_ref()))); }
    section(ui, "Cooling", false, |ui| wall(ui, c));
    if find { crate::rank::best_wall(lab); }
    if let Some(k) = at { crate::rank::best_shapes(lab, k); }
}
/// The menu of inputs along which the best shapes can be looked for.
fn every(ui: &mut egui::Ui, c: &Case) -> Option<&'static str> {
    let mut at = None;
    ui.menu_button("Best shape at every ...", |ui| for i in crate::rank::steppable(c) { if ui.button(i.name.to_lowercase()).clicked() { at = Some(i.key); ui.close(); } }).response.on_hover_text("Takes one input through a range and looks for the best shape at each value. It takes a while; you can watch it under Runs.");
    at
}
/// One coil just outside the bore at the closed end, with the same peak field on the axis.
fn ring(peak: f64, bore: f64, (from, to): (f64, f64)) -> BeamField {
    let mut c = Coil { radius: 1.1 * bore, z: from, width: 0.1 * bore, length: 0.2 * bore, amp_turns: 1e6 };
    c.amp_turns *= peak / crucible::coils::CoilSet::new(std::slice::from_ref(&c)).field(0., from)[1];
    BeamField::Coils { coils: vec![c], from_m: from, to_m: to }
}
/// Any other family: its inputs as the core lists them, then what only it can choose from.
fn other(ui: &mut egui::Ui, c: &mut Case) {
    let of = |k: &str| c.input(k).and_then(|i| i.get(c)).unwrap_or(1.);
    let (peak, length) = (of("field_t"), of("length_m"));
    section(ui, "Engine", true, |ui| {
        match c {
            Case::MagneticNozzle(t) => { named(ui, "Plasma of", |ui| egui::ComboBox::from_id_salt("plasma").width(ui.available_width() - 8.).selected_text(GASES.iter().find(|g| g.0 == t.gas).map_or(t.gas.as_str(), |g| g.1)).show_ui(ui, |ui| for g in GASES { if ui.selectable_label(t.gas == g.0, g.1).clicked() { t.gas = g.0.into(); } })); }
            Case::Beam(b) => named(ui, "Magnetic field", |ui| {
                let even = matches!(b.field, BeamField::Linear { .. });
                if ui.selectable_label(even, "falls evenly").on_hover_text("From its peak to nothing at the exit, as published studies assume").clicked() && !even { b.field = BeamField::Linear { peak_t: peak, length_m: length }; }
                if ui.selectable_label(!even, "of real coils").clicked() && even { b.field = ring(peak, b.bore_m, (0., length)); }
            }),
            _ => {}
        }
        let keys: Vec<&'static str> = c.inputs().map(|i| i.key).collect();
        for k in keys { input(ui, c, k); }
        if let Case::MagneticNozzle(t) = c { named(ui, "Plasma enters at", |ui| ui.add(egui::DragValue::new(&mut t.entrance_m).speed(0.001).custom_formatter(|v, _| plain(v)).suffix(" m"))); }
    });
    if let Some(v) = shape::coils(c) { section(ui, "Coils", true, |ui| coils(ui, v)); }
}
fn coils(ui: &mut egui::Ui, v: &mut Vec<Coil>) {
    let mut gone = None;
    let many = v.len() > 1;
    egui::Grid::new("coils").num_columns(6).spacing([5., 4.]).show(ui, |ui| {
        for t in ["place", "radius", "length", "width", "ampere-turns", ""] { ui.colored_label(DIM, t); }
        ui.end_row();
        for (k, c) in v.iter_mut().enumerate() {
            let speed = 0.005 * c.radius;
            let one = |x, least: f64| egui::DragValue::new(x).speed(speed).range(least..=1e4).clamp_existing_to_range(false).update_while_editing(false).custom_formatter(|v, _| plain(v));
            ui.add(one(&mut c.z, -1e4)); ui.add(one(&mut c.radius, 1e-3)); ui.add(one(&mut c.length, 1e-4)); ui.add(one(&mut c.width, 1e-4));
            let amps = 0.005 * c.amp_turns.abs().max(1.);
            ui.add(egui::DragValue::new(&mut c.amp_turns).speed(amps).update_while_editing(false).custom_formatter(|v, _| plain(v)));
            if many && ui.small_button("x").on_hover_text("Take this coil away").clicked() { gone = Some(k); }
            ui.end_row();
        }
    });
    ui.colored_label(DIM, "Meters; the place is that of the coil's middle.");
    if let Some(k) = gone { v.remove(k); }
    if ui.button("Add a coil").clicked() { if let Some(l) = v.last().cloned() { v.push(Coil { z: l.z + 2. * l.length.max(0.3 * l.radius), ..l }); } }
}

/// The modeling assumptions this engine can be solved under.
pub fn physics(ui: &mut egui::Ui, c: &Case, a: &mut Assumptions) {
    for i in c.items().iter().filter(|i| (i.matters)(c)) {
        let now = a.get(i);
        named(ui, i.name, |ui| egui::ComboBox::from_id_salt(i.key).width(ui.available_width() - 8.).selected_text(i.choices[now].name).show_ui(ui, |ui| for (k, c) in i.choices.iter().enumerate() { if ui.selectable_label(k == now, c.name).on_hover_text(c.meaning).clicked() { a.set(i, k); } }));
    }
}

const ELEMENTS: [(Element, &str); 6] = [(Element::ShearCoax, "Shear coaxial"), (Element::SwirlCoax, "Swirl coaxial"), (Element::LikeDoublet, "Like doublet"), (Element::UnlikeDoublet, "Unlike doublet"), (Element::Triplet, "Triplet"), (Element::Pintle, "Pintle")];
fn injector(ui: &mut egui::Ui, c: &mut Case, b: Option<&Burning>) {
    let Some(s) = c.gas_mut() else { return };
    let hydrogen = matches!(&s.feed, Feed::Burned { fuel, .. } if fuel.keys().all(|k| k.starts_with("H2(") || k == "H2"));
    let (average, measured) = ("Not known: an average one", "Measured");
    let name = if s.burning.is_some() { measured } else { s.injector.as_ref().map_or(average, |j| ELEMENTS.iter().find(|e| e.0 == j.element).unwrap().1) };
    named(ui, "Injector", |ui| egui::ComboBox::from_id_salt("element").width(ui.available_width() - 8.).selected_text(name).show_ui(ui, |ui| {
        if ui.selectable_label(name == average, average).clicked() { (s.injector, s.burning) = (None, None); }
        ui.weak("Computed from the injector");
        for (e, n) in ELEMENTS { if ui.selectable_label(name == n, n).clicked() { s.burning = None; match &mut s.injector { Some(j) => j.element = e, None => s.injector = Some(Injector::new(e, if hydrogen { GasSide::Fuel } else { GasSide::None })) } } }
        ui.weak("Given");
        if ui.selectable_label(name == measured, measured).on_hover_text("The share of the ideal combustion performance is known from a test").clicked() && s.burning.is_none() { s.burning = Some(s.burning_range()); }
    }));
    if let Some(b) = &mut s.burning {
        for (k, n) in ["Share of ideal", "at the least", "at the most"].iter().enumerate() { named(ui, n, |ui| { let mut p = b[k] * 100.; if number(ui, &mut p, (80., 100., false), 5.0..=100., "%") { b[k] = p / 100.; } }); }
        (b[1], b[2]) = (b[1].min(b[0]), b[2].max(b[0]));
        return;
    }
    let Some(j) = &mut s.injector else { ui.colored_label(DIM, "Pick a type to work out how completely it burns."); return };
    let mut n = j.elements.map(|v| v as f64);
    maybe(ui, "Elements", &mut n, b.map_or(200., |b| b.elements as f64), (1., 3000., true), "");
    j.elements = n.map(|v| v.round().max(1.) as usize);
    let coax = matches!(j.element, Element::ShearCoax | Element::SwirlCoax);
    let mut gas = j.gas;
    named(ui, "Arrives as gas", |ui| choose(ui, &mut gas, &[(GasSide::None, "none"), (GasSide::Fuel, "fuel"), (GasSide::Oxidizer, "oxidizer")]));
    j.gas = gas;
    if coax { named(ui, "", |ui| ui.checkbox(&mut j.recessed, "post set back from the face")); }
    for k in ["drop_oxidizer", "drop_fuel"] { input(ui, c, k); }
    let Some(j) = c.gas_mut().and_then(|s| s.injector.as_mut()) else { return };
    egui::CollapsingHeader::new("Holes, temperatures, mixing").show(ui, |ui| {
        maybe(ui, "Oxidizer hole", &mut j.hole_oxidizer_mm, 2., (0.2, 10., true), "mm");
        maybe(ui, "Fuel hole", &mut j.hole_fuel_mm, 1.5, (0.2, 10., true), "mm");
        maybe(ui, "Oxidizer arrives at", &mut j.oxidizer_k, 90., (20., 600., false), "K");
        maybe(ui, "Fuel arrives at", &mut j.fuel_k, 200., (20., 1000., false), "K");
        let mut m = j.mixing.map(|m| 100. * m);
        maybe(ui, "Mixing (cold test)", &mut m, 85., (40., 100., false), "%");
        j.mixing = m.map(|m| (m / 100.).min(1.));
    });
    if let Some(b) = b { ui.colored_label(DIM, format!("{} elements burn {:.1}% of ideal: evaporation {:.1}%, evenness of mixing {:.0}%; {:.2}% still liquid at the throat.", b.elements, 100. * b.isp_efficiency[0], 100. * b.vaporization_efficiency, 100. * b.mixing_efficiency, 100. * b.unburned_liquid)); }
}

/// What the engine is fed with that has coolant data.
fn coolants(s: &Spec) -> Vec<String> {
    let v: Vec<String> = match &s.feed { Feed::Burned { oxidizer, fuel, .. } => fuel.keys().chain([oxidizer]).cloned().collect(), Feed::Heated { gas, .. } => vec![gas.clone()] };
    v.into_iter().filter(|n| Coolant::get(n).is_ok()).collect()
}
fn each_coolant(c: &mut Cooling, f: &mut dyn FnMut(&mut String, bool)) {
    match c { Cooling::Regenerative(r) => { let own = r.flow_kg_s.is_some(); f(&mut r.coolant, own) } Cooling::Film(m) => { f(&mut m.coolant, false); each_coolant(&mut m.wall, f) } Cooling::Regions(v) => for r in v { each_coolant(&mut r.cooling, f) }, _ => {} }
}
/// After a change of propellants: coolants that are gone give way to one that is there, and ranges on inputs that are gone are dropped.
pub fn follow_fuel(s: &mut Spec) {
    let have = coolants(s);
    let same = |a: &str, b: &str| a == b || Coolant::get(a).ok().zip(Coolant::get(b).ok()).is_some_and(|(a, b)| a.name == b.name);
    let mut lost = false;
    if let Some(c) = &mut s.wall.cooling { each_coolant(c, &mut |n, own| if !own && !have.iter().any(|h| same(h, n)) { match have.first() { Some(h) => *n = h.clone(), None => lost = true } }); }
    if lost { s.wall.cooling = None; }
    let c = Case::Gas(s.clone());
    s.uncertain.retain(|k, _| c.input(k).is_some());
}

const BASES: [&str; 5] = ["Held at a temperature", "Channels", "Channels, then a glowing skirt", "Glowing metal", "Ablative"];
fn glowing() -> Cooling { Cooling::Radiative { material: "niobium_c103".into(), emissivity: 0.8, thickness_mm: 0.8 } }
fn wall(ui: &mut egui::Ui, c: &mut Case) {
    let Some(s) = c.gas_mut() else { return };
    let spike = matches!(s.shape.nozzle, NozzleSpec::Spike { .. });
    let have = coolants(s);
    if spike { ui.colored_label(DIM, "Cooling is not worked out for a spike yet: its walls are held at one temperature."); }
    else {
        let film = matches!(s.wall.cooling, Some(Cooling::Film(_)));
        let base = match &s.wall.cooling { Some(Cooling::Film(f)) => Some(&*f.wall), c => c.as_ref() };
        let now = match base { None | Some(Cooling::Fixed { .. }) => 0, Some(Cooling::Regenerative(_)) => 1, Some(Cooling::Regions(v)) if v.len() == 2 && matches!((&v[0].cooling, &v[1].cooling), (Cooling::Regenerative(_), Cooling::Radiative { .. })) => 2, Some(Cooling::Radiative { .. }) => 3, Some(Cooling::Ablative { .. }) => 4, _ => 5 };
        let regen = || have.first().map(|c| Cooling::Regenerative(Regenerative::with(c)));
        let mut new = None;
        egui::ComboBox::from_id_salt("cool").width(ui.available_width() - 8.).selected_text(BASES.get(now).copied().unwrap_or("Several regions, from the file")).show_ui(ui, |ui| for (k, n) in BASES.iter().enumerate() {
            let can = !matches!(k, 1 | 2) || !have.is_empty();
            if ui.add_enabled(can, egui::Button::selectable(k == now, *n)).on_disabled_hover_text("There are no coolant data for these propellants").clicked() && k != now { new = Some(k); }
        });
        if let Some(k) = new {
            let c = match k { 1 => regen(), 2 => regen().map(|r| Cooling::Regions(vec![Region { until: Some(Place::Nozzle(10.)), cooling: r }, Region { until: None, cooling: glowing() }])), 3 => Some(glowing()), 4 => Some(Cooling::Ablative { material: ablators()[0].clone(), burn_time_s: 100. }), _ => None };
            match (&mut s.wall.cooling, c) { (Some(Cooling::Film(f)), Some(c)) => *f.wall = c, (_, c) => s.wall.cooling = c }
        }
        if let Some(c) = &mut s.wall.cooling {
            let p = s.pressure_mpa;
            match c {
                Cooling::Film(f) => part(ui, &mut f.wall, &have, p),
                c => part(ui, c, &have, p),
            }
            let mut on = film;
            if !have.is_empty() && ui.checkbox(&mut on, "with a cooling film along the wall").changed() {
                let c = s.wall.cooling.take().unwrap();
                s.wall.cooling = Some(match c { Cooling::Film(f) => *f.wall, c => Cooling::Film(Film { coolant: have[0].clone(), fraction: 0.05, inlet_temperature_k: None, slot: Place::Injector, velocity_ratio: 1., wall: Box::new(c) }) });
                if let Some(j) = &mut s.injector { j.film = if on { 0.05 } else { 0. }; }
            }
            if let Some(Cooling::Film(f)) = &mut s.wall.cooling {
                coolant(ui, "film", &mut f.coolant, None, &have);
                named(ui, "Share of its flow", |ui| { let mut x = 100. * f.fraction; if number(ui, &mut x, (0.5, 20., false), 0.0..=90., "%") { f.fraction = x / 100.; if let (Some(j), Place::Injector) = (&mut s.injector, f.slot) { j.film = f.fraction; } } });
                place(ui, "Enters at", &mut f.slot);
            }
            return;
        }
    }
    input(ui, c, "wall_k");
    let Some(s) = c.gas_mut() else { return };
    if matches!(s.feed, Feed::Burned { .. }) { ui.checkbox(&mut s.wall.regenerative, "the heat goes back into the propellant"); }
}
fn coolant(ui: &mut egui::Ui, id: &str, name: &mut String, own: Option<&mut Option<f64>>, have: &[String]) {
    named(ui, "Coolant", |ui| egui::ComboBox::from_id_salt((id, "coolant")).width(ui.available_width() - 8.).selected_text(feed::name(name)).show_ui(ui, |ui| {
        ui.weak("Propellants of this engine");
        let mut flow = own;
        for h in have { if ui.selectable_label(name == h, feed::name(h)).clicked() { *name = h.clone(); if let Some(f) = &mut flow { **f = None; } } }
        if let Some(f) = flow { ui.weak("With a flow of its own"); for n in Coolant::names() { if ui.selectable_label(name == n, n).clicked() { *name = n.into(); if f.is_none() { *f = Some(10.); } } } }
    }));
}
fn metal(ui: &mut egui::Ui, id: &str, m: &mut Option<String>) {
    named(ui, "Metal", |ui| egui::ComboBox::from_id_salt((id, "metal")).width(ui.available_width() - 8.).selected_text(m.as_ref().map_or("chosen for you".into(), |m| m.replace('_', " "))).show_ui(ui, |ui| {
        if ui.selectable_label(m.is_none(), "chosen for you").clicked() { *m = None; }
        for n in metals() { if ui.selectable_label(m.as_deref() == Some(&n.name), n.name.replace('_', " ")).on_hover_text(format!("Usable to about {:.0} K", n.limit)).clicked() { *m = Some(n.name.clone()); } }
    }));
}
fn place(ui: &mut egui::Ui, name: &str, p: &mut Place) {
    named(ui, name, |ui| {
        let t = match p { Place::Injector => "the injector", Place::Throat => "the throat", Place::Chamber(_) => "area ratio before the throat", Place::Nozzle(_) => "area ratio past the throat", Place::ZMm(_) => "mm from the throat" };
        egui::ComboBox::from_id_salt(name).width(104.).selected_text(t).show_ui(ui, |ui| for (k, n) in [(Place::Injector, "the injector"), (Place::Throat, "the throat"), (Place::Chamber(2.), "area ratio before the throat"), (Place::Nozzle(10.), "area ratio past the throat"), (Place::ZMm(0.), "mm from the throat")] { if ui.selectable_label(t == n, n).clicked() && t != n { *p = k; } });
        match p { Place::Chamber(v) | Place::Nozzle(v) => { ui.add(egui::DragValue::new(v).range(1.0..=1000.).speed(0.1)); } Place::ZMm(v) => { ui.add(egui::DragValue::new(v).speed(1.)); } _ => {} }
    });
}
/// A channel's size: one value everywhere, or one each at the chamber, the throat and the exit.
fn size(ui: &mut egui::Ui, name: &str, v: &mut Option<Size>, start: f64, span: (f64, f64, bool), unit: &str) {
    let speed = 0.004 * (span.1 - span.0);
    let drag = |ui: &mut egui::Ui, x: &mut f64, what: &str| { ui.add(egui::DragValue::new(x).range(0.01..=1e4).speed(speed).update_while_editing(false).max_decimals(2)).on_hover_text(what); };
    match v {
        None | Some(Size::One(_)) => {
            let mut x = if let Some(Size::One(x)) = v { Some(*x) } else { None };
            maybe(ui, name, &mut x, start, span, unit);
            *v = x.map(Size::One);
            if let Some(Size::One(x)) = *v { named(ui, "", |ui| if ui.small_button("different along the wall").clicked() { *v = Some(Size::Ends { chamber: x, throat: x, exit: x }); }); }
        }
        Some(Size::Ends { chamber, throat, exit }) => { let mean = *throat; let one = named(ui, name, |ui| { drag(ui, chamber, "At the chamber"); drag(ui, throat, "At the throat"); drag(ui, exit, "At the exit"); ui.small_button("one").on_hover_text("One value everywhere").clicked() }); if one { *v = Some(Size::One(mean)); } }
        Some(Size::Points(p)) => { let first = p.first().map_or(start, |p| p[1]); let one = named(ui, name, |ui| { ui.colored_label(DIM, format!("{} points from the file", p.len())); ui.small_button("one").on_hover_text("One value everywhere").clicked() }); if one { *v = Some(Size::One(first)); } }
    }
}
fn part(ui: &mut egui::Ui, c: &mut Cooling, have: &[String], p: f64) {
    match c {
        Cooling::Fixed { temperature_k } => { named(ui, "Wall temperature", |ui| number(ui, temperature_k, (300., 2200., false), 200.0..=3500., "K")); }
        Cooling::Regenerative(r) => {
            coolant(ui, "channels", &mut r.coolant, Some(&mut r.flow_kg_s), have);
            if let Some(f) = &mut r.flow_kg_s { named(ui, "Coolant flow", |ui| number(ui, f, (0.1, 500., true), 0.001..=1e4, "kg/s")); }
            metal(ui, "channels", &mut r.material);
            size(ui, "Channels", &mut r.channels, 200., (20., 1000., true), "");
            size(ui, "Width", &mut r.width_mm, 1., (0.3, 6., false), "mm");
            size(ui, "Height", &mut r.height_mm, 2.5, (0.3, 15., false), "mm");
            size(ui, "Hot wall", &mut r.wall_mm, 0.9, (0.2, 5., false), "mm");
            maybe(ui, "Inlet pressure", &mut r.inlet_pressure_mpa, (p * 18.).round() / 10., (1., 60., false), "MPa");
            egui::CollapsingHeader::new("More about the channels").show(ui, |ui| {
                maybe(ui, "Inlet temperature", &mut r.inlet_temperature_k, 100., (20., 400., false), "K");
                if r.flow_kg_s.is_none() { named(ui, "Share of its flow", |ui| { let mut x = 100. * r.share; if number(ui, &mut x, (5., 100., false), 0.1..=100., "%") { r.share = x / 100.; } }); }
                named(ui, "Roughness", |ui| number(ui, &mut r.roughness_um, (0.2, 30., true), 0.0..=500., "um"));
                named(ui, "", |ui| ui.checkbox(&mut r.tubes, "brazed tubes, not milled slots"));
                named(ui, "Flows", |ui| egui::ComboBox::from_id_salt("way").width(ui.available_width() - 8.).selected_text(match r.direction { Direction::Counter => "from the exit forward", Direction::Co => "with the gas", Direction::Entry(_) => "in partway, down and back" }).show_ui(ui, |ui| for (d, n) in [(Direction::Counter, "from the exit forward"), (Direction::Co, "with the gas"), (Direction::Entry(Place::Nozzle(5.)), "in partway, down and back")] { if ui.selectable_label(r.direction == d, n).clicked() { r.direction = d; } }));
                if let Direction::Entry(p) = &mut r.direction { place(ui, "Coolant enters at", p); }
            });
        }
        Cooling::Radiative { material, emissivity, thickness_mm } => {
            let mut m = Some(material.clone());
            metal(ui, "glow", &mut m);
            *material = m.unwrap_or("niobium_c103".into());
            named(ui, "Glows at", |ui| { let mut x = 100. * *emissivity; if number(ui, &mut x, (30., 100., false), 1.0..=100., "%") { *emissivity = x / 100.; } });
            named(ui, "Thickness", |ui| number(ui, thickness_mm, (0.2, 5., false), 0.05..=50., "mm"));
        }
        Cooling::Ablative { burn_time_s, .. } => { named(ui, "Burn time", |ui| number(ui, burn_time_s, (5., 600., true), 0.1..=1e4, "s")); }
        Cooling::Film(f) => { ui.colored_label(DIM, "A film from the file, over:"); part(ui, &mut f.wall, have, p); }
        Cooling::Regions(v) => for (k, r) in v.iter_mut().enumerate() { ui.push_id(k, |ui| {
            ui.colored_label(DIM, format!("Region {}", k + 1));
            part(ui, &mut r.cooling, have, p);
            if let Some(u) = &mut r.until { place(ui, "Ends at", u); }
        }); },
    }
}

fn compute(ui: &mut egui::Ui, lab: &mut Lab) {
    use crate::panels::spell;
    let max = if lab.compute.away { crate::remote::CORES } else { std::thread::available_parallelism().map_or(4, |n| n.get()) };
    let fine = lab.fine_nr();
    let c = &mut lab.compute;
    named(ui, "Grids chosen", |ui| choose(ui, &mut c.auto, &[(true, "by time"), (false, "by hand")]));
    let was = c.away;
    named(ui, "Numbers on", |ui| choose(ui, &mut c.away, &[(false, "this Mac"), (true, "backhouse")]));
    if c.away != was { let n = if c.away { 16 } else { max.min(10).saturating_sub(2).max(1) }; (c.budget.cores, c.manual.cores) = (n, n); }
    ui.spacing_mut().slider_width = 120.;
    if c.auto { named(ui, "Time", |ui| ui.add(egui::Slider::new(&mut c.budget.seconds, 3.0..=7200.).logarithmic(true).custom_formatter(|v, _| spell(v)))); } else {
        named(ui, "Cells, numbers", |ui| ui.add(egui::Slider::new(&mut c.manual.nr, 8..=256).step_by(4.)));
        named(ui, "Cells, error runs", |ui| ui.add(egui::Slider::new(&mut c.manual.band_nr, 0..=48).step_by(4.)));
        c.manual.band_nr = c.manual.band_nr.min(c.manual.nr);
        named(ui, "Cells, resolved flow", |ui| ui.add(egui::Slider::new(&mut c.fine_nr, 0..=384).step_by(16.)));
    }
    let cores = if c.auto { &mut c.budget.cores } else { &mut c.manual.cores };
    *cores = (*cores).min(max);
    named(ui, "Processor cores", |ui| ui.add(egui::Slider::new(cores, 1..=max)));
    let mut pct = c.gpu_share * 100.;
    if named(ui, "Graphics chip", |ui| ui.add(egui::Slider::new(&mut pct, 10.0..=100.).step_by(5.).custom_formatter(|v, _| format!("{v:.0}")).suffix("%"))).changed() { c.gpu_share = pct / 100.; }
    if lab.compute.away && lab.compute.auto { ui.colored_label(DIM, "backhouse measures this engine, then picks the grids. The job stays there if this Mac sleeps; the pictures are made here."); }
    else if let Some(p) = &lab.plan { ui.colored_label(DIM, format!("Numbers on {} cells across, {}. Resolved flow on {fine}.", p.nr, if p.band_nr > 0 { format!("error runs on {}", p.band_nr) } else { "no error runs".into() })); }
}
/// Every input of an engine that a run can vary, by its label.
pub fn vary_box(ui: &mut egui::Ui, salt: &str, v: &mut crucible::runs::Vary, c: &Case, width: f32) {
    egui::ComboBox::from_id_salt(salt).width(width).height(420.).selected_text(c.input(&v.input).map_or(v.input.clone(), |i| i.label())).show_ui(ui, |ui| for i in c.inputs() {
        if ui.selectable_label(v.input == i.key, i.label()).clicked() && v.input != i.key { if let Some(n) = crucible::runs::Vary::new(i, c, v.points) { *v = n; } }
    });
}
/// From and to.
pub fn ends(ui: &mut egui::Ui, v: &mut crucible::runs::Vary, c: &Case) {
    let Some(i) = c.input(&v.input) else { return };
    let one = |x: &mut f64, ui: &mut egui::Ui| { let speed = (x.abs() * 0.01).max(1e-9); ui.add(egui::DragValue::new(x).speed(speed).range(i.limits.0..=i.limits.1).clamp_existing_to_range(false).update_while_editing(false).custom_formatter(|v, _| plain(v))); };
    ui.label("from"); one(&mut v.from, ui);
    ui.label("to"); one(&mut v.to, ui);
}
/// From, to, and how many points.
pub fn vary_ends(ui: &mut egui::Ui, v: &mut crucible::runs::Vary, c: &Case, most: usize) {
    ends(ui, v, c);
    ui.label("in"); ui.add(egui::DragValue::new(&mut v.points).speed(0.1).range(2..=most)); ui.label("points");
}
