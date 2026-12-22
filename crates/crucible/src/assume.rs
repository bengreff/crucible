//! What a run takes for granted: every modeling assumption by name, with the common simpler ones next to the best model here.
//! Choice 0 of each item is this program's best model; a run with nothing changed gives exactly the numbers of `engine::run`.
//!
//! To add an assumption: a field in `Assumptions`, an entry in `ITEMS`, and its effect in `solve`. Callers go through `ITEMS`.
use crate::{engine::{run, Engine, Outcome, Settings}, equilibrium::Mixture, ledger::{Element, Ledger}, rocket1d, spec::{Feed, Spec}, table::Isentrope, G0};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

macro_rules! choices {
    ($(#[$m:meta])* $name:ident { $first:ident $(, $rest:ident)* }) => {
        $(#[$m])*
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
        #[serde(rename_all = "snake_case")]
        pub enum $name { #[default] $first $(, $rest)* }
        impl $name { pub const ALL: &'static [$name] = &[$name::$first $(, $name::$rest)*]; }
    };
}
choices!(Dimensions { TwoDimensional, OneDimensional });
choices!(Chemistry { FiniteRate, Equilibrium, Frozen });
choices!(
    /// The gas slowed by the wall: friction, heat into the wall, and the room the slow gas takes up.
    Layer { Turbulent, Laminar, None });
choices!(Wall { AsDesigned, Insulated });
choices!(
    /// Whether the heat the coolant picks up comes back into the chamber.
    Heat { AsDesigned, Lost });
choices!(Burning { Modeled, Complete });

/// Left-out fields mean the best model, so runs saved before an assumption existed still read correctly.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Assumptions {
    pub flow: Dimensions,
    pub chemistry: Chemistry,
    pub layer: Layer,
    pub wall: Wall,
    pub heat: Heat,
    pub burning: Burning,
}

/// One assumption as a person sees it.
pub struct Item {
    pub key: &'static str,
    pub name: &'static str,
    /// Name, and what it means.
    pub choices: &'static [(&'static str, &'static str)],
    /// The choice a textbook or a quick tool makes.
    pub textbook: usize,
    get: fn(&Assumptions) -> usize,
    set: fn(&mut Assumptions, usize),
}
macro_rules! item {
    ($field:ident, $kind:ident, $name:expr, $textbook:expr, $choices:expr) => {
        Item { key: stringify!($field), name: $name, choices: $choices, textbook: $textbook, get: |a| $kind::ALL.iter().position(|c| *c == a.$field).unwrap(), set: |a, k| a.$field = $kind::ALL[k] }
    };
}
/// In the order the audit puts them back, from the textbook case to the full model.
pub const ITEMS: &[Item] = &[
    item!(flow, Dimensions, "Flow", 1, &[("two-dimensional", "The flow is solved over the nozzle's real shape"), ("one-dimensional", "The gas fills every cross-section evenly and leaves straight back, as NASA CEA assumes")]),
    item!(layer, Layer, "Wall layer", 2, &[("turbulent", "Friction and heat at the wall, with a turbulent layer"), ("laminar", "Friction and heat at the wall, with a smooth layer: right only for very small or low-pressure engines"), ("none", "The gas slides along the wall without friction or heat loss")]),
    item!(wall, Wall, "Wall", 1, &[("cooled, as designed", "The wall temperature and cooling given for the engine"), ("insulated", "No heat enters the wall; friction stays")]),
    item!(heat, Heat, "Heat into the wall", 1, &[("returned, as designed", "The coolant carries the heat back into the chamber where the engine is built that way"), ("lost", "The wall is as hot as designed, but the heat never comes back")]),
    item!(chemistry, Chemistry, "Chemistry", 1, &[("finite rates", "Molecules recombine as fast as measured rates allow"), ("equilibrium", "Molecules recombine instantly all the way out"), ("frozen", "No recombination from the throat on. The picture still shows the recombining flow")]),
    item!(burning, Burning, "Burning", 1, &[("as the injector burns", "Computed from the injector, or the average of measured injectors of its class"), ("complete", "Every drop mixes and burns")]),
];
impl Item {
    pub fn get(&self, a: &Assumptions) -> usize { (self.get)(a) }
    pub fn set(&self, a: &mut Assumptions, k: usize) { (self.set)(a, k.min(self.choices.len() - 1)) }
    /// Whether this choice can change anything for this engine.
    pub fn matters(&self, s: &Spec) -> bool {
        match self.key {
            "burning" => matches!(s.feed, Feed::Burned { .. }),
            "heat" => match &s.wall.cooling { Some(c) => returns(c), None => s.wall.regenerative && matches!(s.feed, Feed::Burned { .. }) },
            _ => true,
        }
    }
}
fn returns(c: &crate::cooling::Cooling) -> bool {
    use crate::cooling::Cooling::*;
    match c { Regenerative(r) => r.flow_kg_s.is_none(), Regions(v) => v.iter().any(|r| returns(&r.cooling)), _ => false }
}
impl Assumptions {
    pub fn textbook() -> Self {
        let mut a = Self::default();
        for i in ITEMS { i.set(&mut a, i.textbook); }
        a
    }
    pub fn is_best(&self) -> bool { *self == Self::default() }
    /// The simplifications in force, in words; empty for the full model.
    pub fn simplified(&self) -> Vec<String> {
        ITEMS.iter().filter(|i| i.get(self) > 0).map(|i| format!("{}: {}", i.name.to_lowercase(), i.choices[i.get(self)].0)).collect()
    }
    /// From the textbook case to these assumptions, one step at a time: what each step puts back, and the assumptions after it.
    pub fn ladder(&self, s: &Spec) -> Vec<(String, Self)> {
        let mut a = Self::textbook();
        let mut out = vec![("Textbook case".to_string(), a)];
        for i in ITEMS.iter().filter(|i| i.get(self) != i.textbook) {
            i.set(&mut a, i.get(self));
            if i.matters(s) { out.push((format!("{}: {}", i.name, i.choices[i.get(self)].0), a)); }
        }
        out
    }
    /// These assumptions with one of them swapped for each of its alternatives in turn.
    pub fn swapped(&self, s: &Spec) -> Vec<(String, Self)> {
        ITEMS.iter().filter(|i| i.matters(s)).flat_map(|i| (0..i.choices.len()).filter(|k| *k != i.get(self)).map(move |k| { let mut a = *self; i.set(&mut a, k); (format!("{}: {}", i.name, i.choices[k].0), a) })).collect()
    }
    /// Share of the ideal combustion performance delivered: central, low, high.
    pub fn burning_range(&self, s: &Spec) -> [f64; 3] {
        match self.burning { Burning::Modeled => s.burning_range(), Burning::Complete => [1.; 3] }
    }
    /// Which sources of uncertainty still act.
    pub fn has_rates(&self) -> bool { self.chemistry == Chemistry::FiniteRate }
    pub fn has_turbulence(&self) -> bool { self.layer == Layer::Turbulent }
}

/// Solve an engine under these assumptions.
pub fn solve(spec: &Spec, a: &Assumptions, s: &Settings) -> Outcome {
    let mut e = spec.engine();
    if a.is_best() { return run(&e, s) }
    let mut s = *s;
    s.kinetics &= a.chemistry == Chemistry::FiniteRate;
    match a.layer {
        Layer::Turbulent => {}
        Layer::Laminar => s.layer.turbulent = false,
        Layer::None => s.friction = false,
    }
    if a.wall == Wall::Insulated { (e.wall_t, e.regenerative, e.cooling) = (vec![], false, None); }
    let o = if a.heat == Heat::Lost && e.cooling.is_some() && s.friction {
        // The wall as hot as its cooling makes it, but with the heat gone: held at those temperatures.
        let o = run(&e, &s);
        match &o.walls { Some(w) => { (e.wall_t, e.regenerative, e.cooling) = (w.sites.iter().map(|q| (q.z, q.t_hot)).collect(), false, None); Outcome { walls: o.walls.clone(), ..run(&e, &s) } } None => o }
    } else {
        if a.heat == Heat::Lost { e.regenerative = false; }
        run(&e, &s)
    };
    let frozen = a.chemistry == Chemistry::Frozen;
    if a.flow == Dimensions::OneDimensional { return one_dimensional(&e, &s, o, frozen) }
    if !frozen { return o }
    // The share of the exhaust speed left when nothing recombines past the throat, from the exact one-dimensional pair at this area ratio.
    let gas = Mixture::new(&e.supply);
    let of = |frozen| rocket1d::ideal(&gas, e.p0, e.supply.h0, e.contour.expansion(), frozen).isp_vac;
    let k = of(true) / of(false);
    let mut o = o;
    o.ledger.book(o.thrust_vac * k, o.mdot, |l| &mut l.bound);
    Outcome { thrust_vac: o.thrust_vac * k, isp_vac: o.isp_vac * k, kinetic_factor: k, ..o }
}

/// The same engine with its flow taken as one-dimensional. The expansion is exact; friction, heat and reaction losses keep the share they
/// have in the two-dimensional flow, because they need a wall pressure to act on.
fn one_dimensional(e: &Engine, s: &Settings, o: Outcome, frozen: bool) -> Outcome {
    let gas = Mixture::new(&e.supply);
    let (rt, eps) = (e.contour.throat().1, e.contour.expansion());
    let at = PI * rt * rt;
    let one = rocket1d::ideal(&gas, e.p0, e.supply.h0, eps, frozen);
    let shifting = if frozen { rocket1d::ideal(&gas, e.p0, e.supply.h0, eps, false) } else { one.clone() };
    // What the wall does to the flow and the exhaust speed, from the two-dimensional pair with and without it.
    let (flow, speed) = if s.friction {
        let bare = run(e, &Settings { friction: false, kinetics: false, ..*s });
        (o.mdot / bare.mdot, o.isp_vac / o.kinetic_factor / bare.isp_vac)
    } else { (1., 1.) };
    let clean = e.p0 * at / one.cstar;
    let mdot = clean * flow;
    let chemistry = if frozen { one.isp_vac / shifting.isp_vac } else { o.kinetic_factor };
    let isp = shifting.isp_vac * speed;
    let dead = crate::engine::Dead::of(&gas, &one.chamber).h;
    let x = &shifting.exit;
    let bound = crate::engine::h_zero(&gas, &x.n) - dead;
    let mut ledger = Ledger::new(&[Element { dm: clean, uz: shifting.u_exit, ut: 0., force: x.p * at * eps, bound, thermal: x.h - dead - bound, unmixed: 0. }], clean * (e.supply.h0 - dead), 0.);
    if s.friction { ledger.book(isp * G0 * mdot, mdot, |l| &mut l.friction); }
    if chemistry != 1. { ledger.book(isp * chemistry * G0 * mdot, mdot, |l| &mut l.bound); }
    let thrust = isp * chemistry * G0 * mdot;

    // The picture: every plane even from the axis to the wall.
    let isen = Isentrope::build(&gas, &one.chamber, 1e-3);
    let after = if frozen { gas.freeze(&one.throat) } else { gas };
    let mut field = o.field.clone();
    let mut wall_p = o.wall_p.clone();
    // Shapes that are not one wall around an axis keep the two-dimensional picture.
    let plain = field.rw.len() == field.nz + 1 && field.z.len() == field.nz + 1;
    for i in 0..if plain { field.nz } else { 0 } {
        let r = 0.5 * (field.rw[i] + field.rw[i + 1]);
        let z = 0.5 * (field.z[i] + field.z[i + 1]);
        let wide = (r / rt).powi(2).max(1.0002);
        let c = if z < 0. {
            let p = isen.p_at_area(wide, false);
            let (rho, u, t, a) = isen.at(p);
            [rho, u, 0., p, t, u / a]
        } else {
            let q = rocket1d::expand(&after, &one.chamber, &one.throat, wide);
            let u = (2. * (one.chamber.h - q.h)).max(0.).sqrt();
            [q.rho, u, 0., q.p, q.t, u / q.a]
        };
        for j in 0..field.nr { field.cells[i * field.nr + j] = c; }
        if let Some(w) = wall_p.get_mut(i) { w.1 = c[3]; }
    }
    Outcome { thrust_vac: thrust, mdot, isp_vac: thrust / mdot / G0, cstar: e.p0 * at / mdot, ledger, ideal_isp: shifting.isp_vac, inviscid_isp: shifting.isp_vac, kinetic_factor: chemistry, field, wall_p, ..o }
}
