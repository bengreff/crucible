//! Propellants: every one the data know, by the names people use, and a sensible mixture ratio to start from.
use bevy_egui::egui;
use crucible::{case::plain, spec::{Feed, Spec}, thermo::{library, Species}};
use std::collections::BTreeMap;

const NAMES: [(&str, &str); 36] = [
    ("O2(L)", "Liquid oxygen"), ("H2(L)", "Liquid hydrogen"), ("CH4(L)", "Liquid methane"), ("RP-1", "Kerosene (RP-1)"), ("RP-1/alt", "Kerosene (RP-1, second set of data)"), ("Jet-A(L)", "Jet fuel (Jet-A)"),
    ("N2O4(L)", "Nitrogen tetroxide"), ("CH6N2(L)", "MMH"), ("C2H8N2(L),UDMH", "UDMH"), ("N2H4(L)", "Hydrazine"), ("H2O2(L)", "Hydrogen peroxide"), ("C2H5OH(L)", "Ethanol"),
    ("C3H8(L)", "Propane"), ("HNO3(L)", "Nitric acid"), ("C6H5NH2(L)", "Aniline"),
    ("O2", "Oxygen gas"), ("O3", "Ozone"), ("H2", "Hydrogen gas"), ("CH4", "Methane gas"), ("C2H2,acetylene", "Acetylene"), ("C2H4", "Ethylene"), ("C2H6", "Ethane"), ("CO", "Carbon monoxide"),
    ("CO2", "Carbon dioxide"), ("H2O", "Steam"), ("N2", "Nitrogen"), ("N2O", "Nitrous oxide"), ("NO", "Nitric oxide"), ("NO2", "Nitrogen dioxide"), ("NH3", "Ammonia gas"), ("He", "Helium"), ("Ar", "Argon"),
    ("HCHO,formaldehy", "Formaldehyde"), ("HCOOH", "Formic acid"), ("HCN", "Hydrogen cyanide"), ("H2O2", "Hydrogen peroxide vapor"),
];
pub fn name(key: &str) -> String { NAMES.iter().find(|n| n.0 == key).map_or(key.trim_end_matches("(L)").into(), |n| n.1.into()) }
/// Everything that can be fed to an engine: stable substances only, no fragments of molecules.
pub fn all() -> impl Iterator<Item = &'static Species> { let l = library(); l.reactants.iter().chain(&l.gas).filter(|s| NAMES.iter().any(|n| n.0 == s.name)) }
/// Oxygen a kilogram can still take up (positive) or give away (negative), burning to water and carbon dioxide [mol O].
fn hunger(s: &Species) -> f64 { let n = |e: &str| s.elements.get(e).copied().unwrap_or(0.); (2. * n("C") + 0.5 * n("H") - n("O")) / (s.mw * 1e-3) }
pub fn oxidizers() -> impl Iterator<Item = &'static Species> { all().filter(|s| hunger(s) < -1.) }
pub fn fuels() -> impl Iterator<Item = &'static Species> { all().filter(|s| hunger(s) > 1.) }
/// Gases that can be heated by a reactor: whatever does not burn by itself.
pub fn gases() -> impl Iterator<Item = &'static Species> { library().gas.iter().filter(|s| NAMES.iter().any(|n| n.0 == s.name) && hunger(s) > -1.) }
/// Mixture ratio at which everything could burn out.
pub fn complete(oxidizer: &str, fuel: &BTreeMap<String, f64>) -> Option<f64> {
    let of = |n: &str| all().find(|s| s.name == n).map(hunger);
    let sum = fuel.values().sum::<f64>();
    let need = fuel.iter().map(|(k, v)| Some(of(k)? * v / sum)).sum::<Option<f64>>()?;
    Some(need / -of(oxidizer)?).filter(|r| r.is_finite() && *r > 0.)
}
/// Pairs in common use: name, oxidizer, fuel with mass shares, usual mixture ratio.
type Pair = (&'static str, &'static str, &'static [(&'static str, f64)], f64);
const PAIRS: [Pair; 9] = [
    ("Hydrogen and oxygen", "O2(L)", &[("H2(L)", 1.)], 5.5),
    ("Methane and oxygen", "O2(L)", &[("CH4(L)", 1.)], 3.4),
    ("Kerosene and oxygen", "O2(L)", &[("RP-1", 1.)], 2.5),
    ("Ethanol and oxygen", "O2(L)", &[("C2H5OH(L)", 1.)], 1.6),
    ("Propane and oxygen", "O2(L)", &[("C3H8(L)", 1.)], 2.8),
    ("MMH and nitrogen tetroxide", "N2O4(L)", &[("CH6N2(L)", 1.)], 1.9),
    ("Aerozine-50 and nitrogen tetroxide", "N2O4(L)", &[("N2H4(L)", 0.5), ("C2H8N2(L),UDMH", 0.5)], 1.8),
    ("UDMH and nitrogen tetroxide", "N2O4(L)", &[("C2H8N2(L),UDMH", 1.)], 2.2),
    ("Kerosene and hydrogen peroxide", "H2O2(L)", &[("RP-1", 1.)], 7.),
];
fn blend(f: &[(&str, f64)]) -> BTreeMap<String, f64> { f.iter().map(|(k, v)| (k.to_string(), *v)).collect() }
fn pair(s: &Spec) -> Option<&'static Pair> {
    let Feed::Burned { oxidizer, fuel, .. } = &s.feed else { return None };
    let sum = fuel.values().sum::<f64>();
    PAIRS.iter().find(|p| p.1 == oxidizer && p.2.len() == fuel.len() && p.2.iter().all(|(k, v)| fuel.get(*k).is_some_and(|w| (w / sum - v).abs() < 1e-6)))
}
fn richest(s: &Spec) -> Option<f64> { if let Feed::Burned { oxidizer, fuel, .. } = &s.feed { complete(oxidizer, fuel) } else { None } }
/// The mixture ratio people use for these propellants, or three quarters of the complete one.
pub fn usual(s: &Spec) -> f64 {
    match (&s.feed, pair(s)) { (_, Some(p)) => p.3, (Feed::Burned { oxidizer, fuel, .. }, _) => complete(oxidizer, fuel).map_or(3., |c| 0.75 * c), _ => 3. }
}
/// The name of what is fed, for an engine that has none of its own.
pub fn title(s: &Spec) -> String {
    match (&s.feed, pair(s)) {
        (_, Some(p)) => p.0.into(),
        (Feed::Heated { gas, .. }, _) => format!("Heated {}", name(gas).to_lowercase()),
        (Feed::Burned { oxidizer, fuel, .. }, _) => format!("{} and {}", fuel.keys().map(|k| name(k)).collect::<Vec<_>>().join(" + "), name(oxidizer).to_lowercase()),
    }
}

fn pick(ui: &mut egui::Ui, id: impl std::hash::Hash + std::fmt::Debug, now: &str, width: f32, from: impl Iterator<Item = &'static Species>) -> Option<String> {
    let mut out = None;
    egui::ComboBox::from_id_salt(id).width(width).height(420.).selected_text(name(now)).show_ui(ui, |ui| {
        let (liquid, gas): (Vec<_>, Vec<_>) = from.partition(|s| s.intervals.is_empty());
        for (t, v) in [("Liquids", liquid), ("Gases, supplied at room temperature", gas)] {
            if v.is_empty() { continue }
            ui.weak(t);
            for s in v { if ui.selectable_label(s.name == now, name(&s.name)).on_hover_text(format!("In the data: {}", s.name)).clicked() { out = Some(s.name.clone()); } }
        }
    });
    out
}
/// Choose what the engine is fed with. The mixture ratio follows when the propellants change.
pub fn editor(ui: &mut egui::Ui, s: &mut Spec) {
    let was = (title(s), richest(s));
    let (mut changed, mut shares) = (false, false);
    let label = match &s.feed { Feed::Heated { .. } => "A gas heated by a reactor".to_string(), _ => pair(s).map_or("Your own combination".into(), |p| p.0.to_string()) };
    egui::ComboBox::from_id_salt("feed").width(ui.available_width() - 8.).height(420.).selected_text(label).show_ui(ui, |ui| {
        ui.weak("Burned");
        for p in &PAIRS { if ui.selectable_label(pair(s).is_some_and(|q| q.0 == p.0), p.0).clicked() { s.feed = Feed::Burned { oxidizer: p.1.into(), fuel: blend(p.2), mixture_ratio: p.3 }; changed = true; } }
        ui.weak("Heated from outside");
        let hot = matches!(s.feed, Feed::Heated { .. });
        if ui.selectable_label(hot, "A gas heated by a reactor").clicked() && !hot { s.feed = Feed::Heated { gas: "H2".into(), temperature_k: 2700. }; s.injector = None; changed = true; }
    });
    match &mut s.feed {
        Feed::Heated { gas, .. } => { crate::controls::named(ui, "Gas", |ui| if let Some(n) = pick(ui, "gas", gas, 168., gases()) { *gas = n; changed = true; }); }
        Feed::Burned { oxidizer, fuel, .. } => {
            crate::controls::named(ui, "Oxidizer", |ui| if let Some(n) = pick(ui, "oxidizer", oxidizer, 168., oxidizers()) { *oxidizer = n; changed = true; });
            let many = fuel.len() > 1;
            let sum: f64 = fuel.values().sum();
            let (mut swap, mut drop, mut share) = (None, None, None);
            for (k, (f, v)) in fuel.iter().enumerate() {
                crate::controls::named(ui, if k == 0 { "Fuel" } else { "" }, |ui| {
                    if let Some(n) = pick(ui, ("fuel", k), f, if many { 92. } else { 144. }, fuels()) { swap = Some((f.clone(), n)); }
                    if many {
                        let mut p = 100. * v / sum;
                        if ui.add(egui::DragValue::new(&mut p).range(0.1..=99.9).max_decimals(1).suffix("%").update_while_editing(false)).on_hover_text("Share of the fuel by mass; the others make room").changed() { share = Some((f.clone(), p / 100.)); }
                        if ui.small_button("x").on_hover_text("Take it out of the blend").clicked() { drop = Some(f.clone()); }
                    } else if ui.small_button("+").on_hover_text("Blend in a second fuel").clicked() { swap = Some((String::new(), fuels().find(|s| s.name != *f && s.intervals.is_empty()).unwrap().name.clone())); }
                });
            }
            if let Some((from, to)) = swap { if !fuel.contains_key(&to) { let v = if from.is_empty() { fuel.values_mut().for_each(|v| *v *= 0.5 / sum); 0.5 } else { fuel.remove(&from).unwrap_or(1.) }; fuel.insert(to, v); changed = true; } }
            if let Some(f) = drop { fuel.remove(&f); let sum: f64 = fuel.values().sum(); fuel.values_mut().for_each(|v| *v /= sum); changed = true; }
            // The other parts keep their proportions among themselves.
            if let Some((f, p)) = share { let rest = sum - fuel[&f]; for (k, v) in fuel.iter_mut() { *v = if *k == f { p } else { *v / rest * (1. - p) }; } shares = true; }
        }
    }
    if changed || shares {
        if s.name == was.0 { s.name = title(s); }
        // New propellants start at their usual ratio; another blend of the same ones stays as rich as it was.
        let (new, now) = (usual(s), richest(s));
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { let r = if changed { new } else if let (Some(a), Some(b)) = (was.1, now) { *mixture_ratio * b / a } else { *mixture_ratio }; *mixture_ratio = (r * 1000.).round() / 1000.; }
        // Channels and films keep to a fuel that is still there.
        crate::controls::follow_fuel(s);
    }
    if let Some(c) = richest(s) { ui.weak(format!("Everything burns out at a mixture ratio of {}.", plain((c * 100.).round() / 100.))); }
}
