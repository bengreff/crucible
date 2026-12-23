//! Engine A against engine B, of any two families, with an error band on the difference itself.
//!
//! A cause that acts on both engines alike is moved in both at once, so most of it cancels. A cause that belongs to one engine moves
//! that engine alone. Which is which is written on the causes themselves (`case::Shared`): two causes with the same key move together.
//! What no cause explains is measured: see `PAIRS`.
use crate::{assess::{Assessment, Move}, case::{quantity, rounded, Numbers, QUANTITIES}, ledger::{Band, Source}, spec::NozzleSpec};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Share of thrust by which a computed difference between two nozzle shapes may miss the measured one, in nine cases of ten. From 40 measured
/// differences between nozzles in one rig (NASA TN D-293, D-467, D-3566), about 18 of them independent: 0.35% at one standard deviation. It
/// includes the tests' own error, so it is an upper limit on the model's. The miss does not shrink for shapes that differ less, as far as
/// these cases can tell. They cover throats of 120 mm or 27 kN and up, flowing full, area ratios 9 to 60, differences up to 5%.
pub const PAIRS: f64 = 0.006;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Comparison {
    pub a: String,
    pub b: String,
    /// The central values of each: A, B.
    pub values: BTreeMap<String, [f64; 2]>,
    /// A minus B. A source's class says whether it moved both engines ("together"), one ("A alone", "B alone"), or is the miss found in tests ("measured").
    pub difference: BTreeMap<String, Band>,
    /// The causes moved in both at once, and those moved in one, each with the reason.
    pub together: Vec<String>,
    pub apart: Vec<String>,
    pub notes: Vec<String>,
}

/// `one_injector`: whether both engines share one injector's unknown burning. None decides by class.
pub fn compare(a: &Assessment, b: &Assessment, one_injector: Option<bool>) -> Result<Comparison, String> {
    let (na, nb) = if a.engine.name() == b.engine.name() { ("A".to_string(), "B".to_string()) } else { (a.engine.name().to_string(), b.engine.name().to_string()) };
    for (x, n) in [(a, &na), (b, &nb)] { if x.moves.is_empty() { return Err(format!("{n} was saved before runs kept what a comparison needs. Run it again.")) } }
    let (mut together, mut apart, mut notes) = (vec![], vec![], vec![]);
    let one_engine = a.engine == b.engine;
    // Whether a cause acts on both at once, and why or why not.
    let shared = |x: Option<&Move>, y: Option<&Move>| -> (bool, String) {
        let key = x.or(y).unwrap().key.as_str();
        if key == "burning" { if let Some(one) = one_injector { return (one, if one { "you said both use the same injector" } else { "you said their injectors differ" }.into()) } }
        match (x.map(|m| &m.shared), y.map(|m| &m.shared)) {
            (Some(Some(p)), Some(Some(q))) if p.key == q.key => (true, p.why.clone()),
            _ if one_engine && key != "grid" => (true, "it is the same engine".into()),
            (Some(Some(p)), Some(Some(q))) => (false, format!("{na}: {}; {nb}: {}", p.key, q.key)),
            // A cause that one engine lacks because of what it is, or because the assumption behind it is switched off.
            (Some(_), None) => (false, format!("only {na} has it")),
            (None, Some(_)) => (false, format!("only {nb} has it")),
            _ => (false, "it differs from engine to engine".into()),
        }
    };
    let mut keys: Vec<&str> = a.moves.iter().map(|m| m.key.as_str()).collect();
    for m in &b.moves { if !keys.contains(&m.key.as_str()) { keys.push(&m.key); } }
    let mut sources: Vec<(String, String, Vec<Numbers>)> = vec![];
    for key in keys {
        let (x, y) = (a.moves.iter().find(|m| m.key == key), b.moves.iter().find(|m| m.key == key));
        let (as_one, why) = shared(x, y);
        let name = x.or(y).unwrap().name.clone();
        if as_one {
            let n = [x, y].into_iter().flatten().map(|m| m.runs.len()).max().unwrap_or(0);
            let of = |m: Option<&Move>, k: usize, q: &str| m.and_then(|m| m.runs.get(k)?.get(q).copied()).unwrap_or(0.);
            sources.push((name.clone(), "together".into(), (0..n).map(|k| QUANTITIES.iter().map(|q| (q.key.to_string(), of(x, k, q.key) - of(y, k, q.key))).collect()).collect()));
            together.push(format!("{name}: {why}"));
        } else {
            for (m, side, sign, who) in [(x, "A alone", 1., &na), (y, "B alone", -1., &nb)] {
                let Some(m) = m else { continue };
                sources.push((format!("{name}, {who}"), side.into(), m.runs.iter().map(|r| r.iter().map(|(k, v)| (k.clone(), sign * v)).collect()).collect()));
            }
            apart.push(format!("{name}: {why}"));
        }
    }
    // Two contours, or one cut at two area ratios. The same shape at two sizes is the same flow but for its boundary layer, which has a cause.
    let shapes = a.engine.gas().zip(b.engine.gas()).filter(|(x, y)| x.shape.nozzle != y.shape.nozzle || x.shape.expansion != y.shape.expansion);
    if let Some((x, y)) = shapes {
        apart.push("what tests of nozzle pairs missed: the shapes differ, and 40 measured differences between shapes were off by up to 0.6% of thrust, the tests' own error included".into());
        let spike = |s: &crate::spec::Spec| matches!(s.shape.nozzle, NozzleSpec::Spike { .. });
        if spike(x) != spike(y) { notes.push("No test used here measured a spike against a bell, so the band on this difference may be too narrow.".into()); }
    }
    let (mut values, mut difference): (BTreeMap<String, [f64; 2]>, _) = (BTreeMap::new(), BTreeMap::new());
    for (q, x) in &a.bands {
        let Some(y) = b.bands.get(q) else { continue };
        values.insert(q.clone(), [x.central, y.central]);
        let mut sources: Vec<Source> = sources.iter().map(|(n, class, runs)| {
            let ends = runs.iter().filter_map(|r| r.get(q)).fold((0f64, 0f64), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
            Source { name: n.clone(), class: class.clone(), low_end: ends.0, high_end: ends.1 }
        }).collect();
        if shapes.is_some() {
            // Air outside takes the same thrust from both, so there the miss is still a share of the thrust in vacuum. Efficiency goes as its square.
            let of = |k: &str| a.bands.get(k).zip(b.bands.get(k)).map_or(0., |(x, y)| 0.5 * (x.central + y.central));
            let off = match q.as_str() { "isp_vac" | "isp_sea_level" => PAIRS * of("isp_vac"), "thrust_vac" | "thrust_sea_level" => PAIRS * of("thrust_vac"), "efficiency" | "efficiency_steerable" => 2. * PAIRS * of(q), _ => 0. };
            if off > 0. { sources.push(Source { name: "what tests of nozzle pairs missed".into(), class: "measured".into(), low_end: -off, high_end: off }); }
        }
        difference.insert(q.clone(), Band { central: x.central - y.central, sources });
    }
    if a.engine.family() != b.engine.family() { notes.push(format!("They are engines of different families ({}: {}; {}: {}). Their bands cover the causes known in each, which is not the same as being equally sure of both.", na, a.engine.family().level().name(), nb, b.engine.family().level().name())); }
    if a.version != b.version { notes.push(format!("They were run with different versions of the program ({} and {}), so part of the difference may come from that.", a.version, b.version)); }
    if a.assume != b.assume { notes.push("They were run under different assumptions, so part of the difference comes from those.".into()); }
    if a.plan.band_nr == 0 || b.plan.band_nr == 0 { notes.push("At least one was run without its full error band, so the band on the difference is too narrow.".into()); }
    Ok(Comparison { a: na, b: nb, values, difference, together, apart, notes })
}

impl Comparison {
    /// The answer in one sentence, for one quantity.
    pub fn verdict(&self, key: &str) -> String {
        let (Some(d), Some(q)) = (self.difference.get(key), quantity(key)) else { return "This number is missing from one of the two.".into() };
        let (k, unit) = q.shown;
        let (lo, hi, mid) = (k * d.lo(), k * d.hi(), k * d.central);
        if lo == 0. && hi == 0. && mid == 0. { return "They are the same.".into() }
        let r = |v: f64| rounded(v, hi - lo);
        if lo > 0. { format!("{} is higher by {} {unit} ({} to {} with everything uncertain counted).", self.a, r(mid), r(lo), r(hi)) }
        else if hi < 0. { format!("{} is higher by {} {unit} ({} to {} with everything uncertain counted).", self.b, r(-mid), r(-hi), r(-lo)) }
        else { format!("Too close to call: {} minus {} is {} {unit}, but could be anything from {} to {} {unit}.", self.a, self.b, r(mid), r(lo), r(hi)) }
    }
}
