//! Engine A against engine B, with an error band on the difference itself.
//!
//! A cause that acts on both engines alike is moved in both at once, so most of it cancels. A cause that belongs to one engine moves
//! that engine alone. The rules, which every result repeats in words:
//! - together: reaction rates, the wall layer (mixing strength, calmed, laminar), and the grid when both ran on the same one;
//! - together: burning, when both injectors are of one class (or one computed type), because then one unknown stands behind both;
//! - together: an input with the same value and the same range in both, because then it is one shared condition;
//! - apart: everything else.
use crate::{assess::{Assessment, Move, QUANTITIES}, ledger::{Band, Source}, runs::INPUTS, spec::{Feed, Spec}};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Comparison {
    pub a: String,
    pub b: String,
    /// The central values of each: A, B.
    pub values: BTreeMap<String, [f64; 2]>,
    /// A minus B. A source's class says whether it moved both engines ("together") or one ("A alone", "B alone").
    pub difference: BTreeMap<String, Band>,
    /// The causes moved in both at once, and those moved in one, each with the reason.
    pub together: Vec<String>,
    pub apart: Vec<String>,
    pub notes: Vec<String>,
}

/// Engines whose burning is unknown for the same reason share this name.
fn burning_class(s: &Spec) -> String {
    if let Some(b) = &s.burning { return format!("given as {b:?} for {}", s.name) }
    if let Some(i) = &s.injector { return format!("the computed {:?} injector", i.element) }
    match &s.feed {
        Feed::Heated { .. } => "no burning".into(),
        Feed::Burned { oxidizer, fuel, .. } => {
            let is = |a: &str, b: &str| a.trim_end_matches("(L)") == b;
            if fuel.keys().all(|k| is(k, "H2")) { "the average of measured hydrogen injectors".into() } else if is(oxidizer, "O2") { "the average of measured hydrocarbon injectors".into() } else { "the average of measured storable-propellant injectors".into() }
        }
    }
}

/// `one_injector`: whether both engines share one injector's unknown burning. None decides by class.
pub fn compare(a: &Assessment, b: &Assessment, one_injector: Option<bool>) -> Result<Comparison, String> {
    let (na, nb) = if a.spec.name == b.spec.name { ("A".to_string(), "B".to_string()) } else { (a.spec.name.clone(), b.spec.name.clone()) };
    for (x, n) in [(a, &na), (b, &nb)] { if x.moves.is_empty() { return Err(format!("{n} was saved before runs kept what a comparison needs. Run it again.")) } }
    let (mut together, mut apart, mut notes) = (vec![], vec![], vec![]);
    let same_grid = a.cells_across == b.cells_across && a.plan.band_nr == b.plan.band_nr;
    let one_engine = a.spec == b.spec;
    let (ca, cb) = (burning_class(&a.spec), burning_class(&b.spec));
    let same_injector = one_engine || one_injector.unwrap_or(ca == cb);
    // For each cause: None if it acts on both at once, or else why not.
    let shared = |name: &str| -> (bool, String) {
        match name {
            "grid" => if same_grid { (true, "both ran on the same grids".into()) } else { (false, "they ran on different grids".into()) },
            "mixing and burning" => match (same_injector, one_injector) {
                (true, Some(true)) => (true, "you said both use the same injector".into()),
                (true, _) => (true, format!("both lean on {ca}")),
                (false, Some(false)) => (false, "you said their injectors differ".into()),
                (false, _) => (false, format!("{na} leans on {ca}, {nb} on {cb}")),
            },
            "chemical reaction rates" => (true, "both use the same measured rates".into()),
            "friction and heat at the wall" | "wall layer calmed or laminar" => (true, "both use the same model of the wall layer".into()),
            _ => {
                let key = name.replace(' ', "_");
                let of = |s: &Spec| (INPUTS.iter().find(|i| i.key == key).and_then(|i| i.get(s)), s.uncertain.get(&key).copied());
                let (x, y) = (of(&a.spec), of(&b.spec));
                if one_engine || (x == y && x.0.is_some() && x.1.is_some()) { (true, "the same value and range in both".into()) } else { (false, "an input of one engine".into()) }
            }
        }
    };
    let mut names: Vec<&str> = a.moves.iter().map(|m| m.name.as_str()).collect();
    for m in &b.moves { if !names.contains(&m.name.as_str()) { names.push(&m.name); } }
    let find = |x: &'_ [Move], n: &str| x.iter().find(|m| m.name == n).cloned();
    let mut sources: Vec<(String, String, Vec<[f64; 7]>)> = vec![];
    for name in names {
        let (x, y) = (find(&a.moves, name), find(&b.moves, name));
        let (as_one, why) = shared(name);
        let name = &INPUTS.iter().find(|i| i.key == name.replace(' ', "_")).map_or(name.to_string(), |i| i.name.to_lowercase());
        if as_one {
            let n = x.as_ref().or(y.as_ref()).unwrap().runs.len();
            // A cause that is absent in one engine (an assumption switched off) simply does not move it.
            let of = |m: &Option<Move>, k: usize, q: usize| m.as_ref().and_then(|m| m.runs.get(k)).map_or(0., |r| r[q]);
            sources.push((name.clone(), "together".into(), (0..n).map(|k| std::array::from_fn(|q| of(&x, k, q) - of(&y, k, q))).collect()));
            together.push(format!("{name}: {why}"));
        } else {
            for (m, side, sign, who) in [(x, "A alone", 1., &na), (y, "B alone", -1., &nb)] {
                let Some(m) = m else { continue };
                sources.push((format!("{name}, {who}"), side.into(), m.runs.iter().map(|r| r.map(|v| sign * v)).collect()));
            }
            apart.push(format!("{name}: {why}"));
        }
    }
    let (mut values, mut difference) = (BTreeMap::new(), BTreeMap::new());
    for (q, (name, _)) in QUANTITIES.iter().enumerate() {
        let (Some(x), Some(y)) = (a.bands.get(*name), b.bands.get(*name)) else { continue };
        values.insert(name.to_string(), [x.central, y.central]);
        let sources = sources.iter().map(|(n, class, runs)| {
            let ends = runs.iter().map(|r| r[q]).fold((0f64, 0f64), |(lo, hi), v| (lo.min(v), hi.max(v)));
            Source { name: n.clone(), class: class.clone(), low_end: ends.0, high_end: ends.1 }
        }).collect();
        difference.insert(name.to_string(), Band { central: x.central - y.central, sources });
    }
    if a.version != b.version { notes.push(format!("They were run with different versions of the program ({} and {}), so part of the difference may come from that.", a.version, b.version)); }
    if a.assume != b.assume { notes.push("They were run under different assumptions, so part of the difference comes from those.".into()); }
    if a.plan.band_nr == 0 || b.plan.band_nr == 0 { notes.push("At least one was run without its full error band, so the band on the difference is too narrow.".into()); }
    Ok(Comparison { a: na, b: nb, values, difference, together, apart, notes })
}

impl Comparison {
    /// The answer in one sentence, for one quantity.
    pub fn verdict(&self, quantity: &str) -> String {
        let Some(d) = self.difference.get(quantity) else { return "This number is missing from one of the two.".into() };
        let (lo, hi) = (d.lo(), d.hi());
        let unit = QUANTITIES.iter().find(|q| q.0 == quantity).map_or("", |q| q.1);
        if lo == 0. && hi == 0. && d.central == 0. { return "They are the same.".into() }
        if lo > 0. { format!("{} is higher by {:.2} {unit}, and by {lo:.2} to {hi:.2} {unit} with everything uncertain counted.", self.a, d.central) }
        else if hi < 0. { format!("{} is higher by {:.2} {unit}, and by {:.2} to {:.2} {unit} with everything uncertain counted.", self.b, -d.central, -hi, -lo) }
        else { format!("Too close to call: {} minus {} is {:+.2} {unit}, but could be anything from {lo:+.2} to {hi:+.2} {unit}.", self.a, self.b, d.central) }
    }
}
