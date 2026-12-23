//! Between the core's `Case` and what a person reads: files, units, slider ends, and an engine in one line. Nothing here solves anything.
pub use crucible::case::*;
use crate::figure::{Bar, Hue};
use std::sync::atomic::{AtomicBool, Ordering};
use crucible::{assess::Assessment, ledger::{Ledger, Stage}, runs::Record, spec::*};

/// A quantity's name inside a sentence.
pub fn said(q: &Quantity) -> String { q.name.to_lowercase().replace(", vacuum", " in vacuum").replace(", sea level", " at sea level") }
/// Thousands apart.
pub fn grouped(v: f64) -> String { let t = format!("{:.0}", v.abs()); let n = t.len(); let mut o: String = if v < 0. { "-".into() } else { String::new() }; for (k, c) in t.chars().enumerate() { if k > 0 && (n - k) % 3 == 0 { o.push(','); } o.push(c); } o }
pub fn digits(v: f64) -> usize { if v.abs() < 1. { 3 } else if v.abs() < 100. { 2 } else if v.abs() < 1000. { 1 } else { 0 } }
/// A number for reading: enough digits for its size, thousands apart, powers of ten only far out.
pub fn number(v: f64) -> String { if v != 0. && !(1e-3..1e9).contains(&v.abs()) { plain(v) } else if v.abs() >= 1e4 { grouped(v) } else { let d = digits(v); format!("{v:.d$}") } }
/// An end of a band, to about a hundredth of the band's width: finer digits would mean nothing.
pub fn rounded(v: f64, width: f64) -> String {
    if !(width > 0.) || v.abs() < 1e4 { return number(v) }
    let step = 10f64.powf((width * 0.03).log10().floor()).max(1.);
    number((v / step).round() * step)
}
/// Four digits, for a value read off a chart.
pub fn four(v: f64) -> String { if v.abs() >= 1e4 { let d = 10f64.powf(v.abs().log10().floor() - 3.); number((v / d).round() * d) } else { plain(v) } }
/// A shift with its sign, two decimals where they can mean something.
pub fn signed(v: f64) -> String { if v.abs() < 5e-3 { "+0.00".into() } else if v.abs() < 1e4 { format!("{v:+.2}") } else { format!("{}{}", if v > 0. { "+" } else { "-" }, rounded(v.abs(), v.abs())) } }
/// Small engines in small units: the factor and the unit a value of this quantity is shown with.
pub fn fitting(q: &Quantity, value: f64) -> (f64, &'static str) { let (f, unit) = q.shown; match unit { "kN" if (f * value).abs() < 0.5 => (1e3 * f, "N"), "MW" if (f * value).abs() < 0.5 => (1e3 * f, "kW"), _ => (f, unit) } }
/// Units as people read them.
pub fn people(unit: &'static str) -> (f64, &'static str) { match unit { "degrees" => (1., "deg"), u if u.starts_with("share") => (100., "%"), u => shown(u) } }
/// One number of an answer, in the unit it is shown in.
#[derive(Clone, Debug)]
pub struct Found { pub key: &'static str, pub name: &'static str, pub unit: &'static str, pub meaning: &'static str, pub value: f64, pub band: Option<(f64, f64)>, /** From the core's unit to this one. */ pub factor: f64 }
/// Every number there is, in the order of the core's own list, then what only cooled walls and cut spikes have.
pub fn found(o: &Answer, a: Option<&Assessment>) -> Vec<Found> {
    let mut v: Vec<Found> = QUANTITIES.iter().filter_map(|q| {
        let band = a.and_then(|a| a.bands.get(q.key));
        let value = band.map(|b| b.central).or_else(|| a.and_then(|a| a.get(q.key))).or_else(|| o.numbers.get(q.key).copied())?;
        let (f, unit) = fitting(q, value);
        Some(Found { factor: f, key: q.key, name: q.name, unit, meaning: q.meaning, value: f * value, band: band.map(|b| (f * b.lo(), f * b.hi())) })
    }).collect();
    let mut more = |key, name, unit, value, band| v.push(Found { key, name, unit, meaning: "", value, band, factor: 1. });
    if let Some(o) = o.gas() {
        if let Some(w) = &o.walls {
            more("peak_wall_k", "Hottest wall", "K", w.sites.iter().map(|s| s.t_peak).fold(0., f64::max), w.bands.get("peak_wall_k").map(|b| (b.lo(), b.hi())));
            if let Some(k) = w.circuits.first() { more("coolant_out", "Coolant leaves at", "K", k.t_out, None); more("coolant_drop", "Coolant pressure lost", "MPa", (k.p_in - k.p_out) / 1e6, None); }
        }
        if let Some(b) = &o.base { more("base", "Push on the cut spike's end", "kN", b.force / 1e3, None); }
    }
    v
}
/// The ledger as bars: the jet first, then what each of the four stages loses and how much it lets through.
pub fn energy(l: &Ledger) -> Vec<Bar> {
    let kept = l.kept();
    let mut out: Vec<Bar> = vec![];
    let mut stage: Option<Stage> = None;
    for q in l.lines() {
        if q.key == "residual" && q.watts.abs() < 1e-4 * l.available { continue }
        if let (Some(s), true) = (q.stage, q.stage != stage) { out.push(Bar { name: format!("{}: {:.1}% goes on", s.name(), 100. * kept[s as usize]), from: 0., to: 0., hue: Hue::Quiet, text: String::new() }); stage = q.stage; }
        let share = 100. * q.watts / l.available;
        out.push(Bar { name: crate::panels::capital(q.name), from: 0., to: share, hue: match q.key { "jet" => Hue::Good, "pressure_credit" => Hue::Second, _ => Hue::Loss }, text: format!("{share:.2}%") });
    }
    out
}

/// The slider's ends, and whether it runs in even factors: narrower than what may be typed.
pub fn span(i: &Input, c: &Case) -> (f64, f64, bool) {
    match (c.gas(), i.key) {
        (Some(s), "mixture_ratio") => { let r = crate::feed::usual(s); (0.4 * r, 1.8 * r, false) }
        (Some(_), k) => match k { "temperature_k" => (1000., 3300., false), "pressure_mpa" => (0.3, 25., true), "expansion" => (4., 200., true), "throat_radius_mm" => (3., 500., true), "contraction" => (1.8, 10., false), "chamber_length" => (0.5, 12., false), "wall_k" => (300., 2200., false), "elements" => (1., 3000., true), "drop_oxidizer" | "drop_fuel" => (0.05, 0.6, false), "nozzle_length" => (0.5, 1.2, false), "bell_start" => (15., 45., false), "bell_end" => (1., 20., false), _ => (i.limits.0, i.limits.1, false) },
        // Other families: thirty times to either side of what their example has.
        _ => match i.get(&c.family().example()).filter(|_| i.log()) { Some(v) => ((v / 30.).max(i.limits.0), (v * 30.).min(i.limits.1), true), None => (i.limits.0, i.limits.1, i.log()) },
    }
}

/// What a file dropped on the window or opened holds.
pub enum Opened { Engine(Box<Case>, Assumptions), Result(Box<Assessment>), Runs(Vec<Record>) }
pub fn read(bytes: &[u8]) -> Result<Opened, String> {
    // A figure this window made carries its engine.
    let text = crate::export::engine_in(bytes).unwrap_or_else(|| String::from_utf8_lossy(bytes).into_owned());
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| if text.trim_start().starts_with(['{', '[']) { format!("it is not written correctly: {e}") } else { "it holds no engine; engine files, saved runs and figures made here do".into() })?;
    let has = |k: &str| v.get(k).is_some();
    if has("run") && has("id") { return serde_json::from_str::<Record>(&text).map(|r| Opened::Runs(vec![r])).map_err(|e| format!("it is not a run this version can read: {e}")) }
    if has("moves") || has("bands") { return serde_json::from_str(&text).map(|a| Opened::Result(Box::new(a))).map_err(|e| format!("it is not a result this version can read: {e}")) }
    if v.is_array() { return Err("it is a list of runs for the command line (crucible queue)".into()) }
    Case::read(&text).map(|s| Opened::Engine(Box::new(s), Assumptions::default())).map_err(|e| format!("it is not an engine: {e}"))
}
pub fn write(c: &Case) -> String { serde_json::to_string_pretty(c).unwrap_or_default() + "\n" }

/// The quick steady answer, on `nr` cells across. A plasma may stop settling at a thousandth, which moves its specific impulse by about
/// 0.05% and takes a fifth of the steps; the other families do not look at that number.
pub fn quick(c: &Case, a: &Assumptions, outside: [f64; 4], nr: usize, stop: Option<&'static AtomicBool>) -> Result<Answer, String> {
    c.check()?;
    match crucible::assess::solve(c, a, &Solve { nr, outside, stop, model: vec![("tolerance", 1e-3)], ..Default::default() }) { Ok(o) if o.trouble().is_none() => Ok(o), _ if stop.is_some_and(|s| s.load(Ordering::Relaxed)) => Err("stopped".into()), Ok(o) => Err(o.trouble().unwrap_or_default()), Err(e) => Err(e) }
}
/// An engine in one line.
pub fn line(c: &Case) -> String {
    let Some(s) = c.gas() else { return c.inputs().map(|i| { let (f, u) = people(i.unit); format!("{} {} {u}", i.name.to_lowercase(), plain(f * i.get(c).unwrap())) }).collect::<Vec<_>>().join(", ") };
    let name = crate::feed::name;
    let feed = match &s.feed { Feed::Burned { oxidizer, fuel, mixture_ratio } => format!("{} and {} at {}", name(oxidizer), fuel.iter().map(|(k, v)| if fuel.len() > 1 { format!("{:.0}% {}", 100. * v / fuel.values().sum::<f64>(), name(k).to_lowercase()) } else { name(k).to_lowercase() }).collect::<Vec<_>>().join(" + "), plain(*mixture_ratio)), Feed::Heated { gas, temperature_k } => format!("{} heated to {temperature_k:.0} K", name(gas)) };
    let n = match &s.shape.nozzle { NozzleSpec::RaoBell { length } => format!("Rao bell, {:.0}% long", 100. * length), NozzleSpec::Bell { length, .. } => format!("bell, {:.0}% long", 100. * length), NozzleSpec::Cone { half_deg } => format!("{} degree cone", plain(*half_deg)), NozzleSpec::Drawn { .. } => "drawn wall".into(), NozzleSpec::Points { wall, .. } => format!("wall from {} measured points", wall.len()), NozzleSpec::Spike { length, .. } => format!("aerospike, {:.0}% of its spike", 100. * length) };
    format!("{feed}, {} MPa, throat {} mm, expansion {}, {n}", plain(s.pressure_mpa), plain(s.shape.throat_radius_mm), plain(s.shape.expansion))
}
