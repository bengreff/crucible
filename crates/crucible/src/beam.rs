//! The beamed-core antimatter engine: protons and antiprotons annihilate on the axis of a magnetic nozzle, and the charged pions they give
//! are turned toward the exit. No medium at all: every particle is followed on its own.
//!
//! **Source of the pions:** measured. Momentum spectrum of Crystal Barrel, 3.05 charged pions per annihilation (Klempt, Batty and Richard,
//! arXiv:hep-ex/0501020; data/reference/antiproton/data.md). **Left out:** kaons (5% of annihilations), the change of the spectrum when the
//! antiprotons arrive fast, the pions' own field, and what the gamma rays do to the coils.
//! **Checked:** the tracker against the old engine and exact cases (tests/particles.rs); the published nozzle of Keane and Zhang is worked
//! through in docs/validation/beamed_core. No engine of this kind has been built, so nothing tests it as a whole.
use crate::{case::*, coils::*, input, ledger::{Element, Ledger, Loss}, particles::{follow_all, follow_seen, End as Flown, Fate, FieldMap, Magnetic, Particle, Rng, Rules, PION, RIGIDITY}, G0};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, f64::consts::PI, sync::OnceLock};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BeamedCore {
    pub name: String,
    /// Antiprotons used up; as much ordinary hydrogen goes with them [micrograms per second].
    pub antimatter_ug_s: f64,
    pub field: BeamField,
    /// Inner radius of the coil or its shield: what crosses it is lost.
    pub bore_m: f64,
    /// Where the annihilation happens, as a share of the way from the front end, which is open too, to the exit.
    pub birth: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub uncertain: BTreeMap<String, f64>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum BeamField {
    /// Falling evenly to nothing at the exit, as published studies assume.
    Linear { peak_t: f64, length_m: f64 },
    /// The field of real coils, followed between two planes.
    Coils { coils: Vec<Coil>, from_m: f64, to_m: f64 },
}
impl Default for BeamedCore {
    fn default() -> Self { Self { name: "Beamed-core antimatter engine".into(), antimatter_ug_s: 100., field: BeamField::Linear { peak_t: 12.5, length_m: 3.8 }, bore_m: 1.5, birth: 0.75, uncertain: BTreeMap::new() } }
}

/// Released by one proton and one antiproton at rest [MeV], and the mean number of charged pions, with its error.
pub const RELEASED: f64 = 2. * 938.272_09;
pub const CHARGED: [f64; 2] = [3.05, 0.04];
const MEV: f64 = 1.602_176_634e-13;
const PROTON_KG: f64 = 1.672_621_92e-27;
/// How far the mean momentum may be off: 330 MeV/c here, 350 in gas (ASTERIX), and the detector's losses are not stated.
const MOMENTUM: [f64; 2] = [0.97, 1.06];
const PARTICLES: usize = 16_000;

/// The measured spectrum as evenly spaced shares of the pions against momentum [MeV/c].
fn spectrum() -> &'static Vec<f64> {
    static S: OnceLock<Vec<f64>> = OnceLock::new();
    S.get_or_init(|| {
        let of = |t: &str| t.lines().filter_map(|l| { let v: Vec<f64> = l.split(',').filter_map(|x| x.trim().parse().ok()).collect(); (v.len() == 4).then(|| (0.5 * (v[0] + v[1]), v[3].max(0.))) }).collect::<Vec<(f64, f64)>>();
        let (a, b) = (of(include_str!("../../../data/reference/antiproton/spectrum_cbarrel_pip.csv")), of(include_str!("../../../data/reference/antiproton/spectrum_cbarrel_pim.csv")));
        let pts: Vec<(f64, f64)> = a.iter().zip(&b).map(|(a, b)| (a.0, a.1 + b.1)).collect();
        let mut cum = vec![0.];
        for w in pts.windows(2) { cum.push(cum.last().unwrap() + 0.5 * (w[0].1 + w[1].1) * (w[1].0 - w[0].0)); }
        let total = *cum.last().unwrap();
        (0..=2000).map(|i| { let t = total * i as f64 / 2000.; let k = cum.partition_point(|c| *c < t).clamp(1, cum.len() - 1); pts[k - 1].0 + (t - cum[k - 1]) / (cum[k] - cum[k - 1]).max(1e-30) * (pts[k].0 - pts[k - 1].0) }).collect()
    })
}

struct Straight { b0: f64, l: f64, r: f64 }
impl Magnetic for Straight {
    fn at(&self, r: f64, z: f64) -> [f64; 2] { if z < 0. || z > self.l || r > self.r { [0.; 2] } else { [0.5 * r * self.b0 / self.l, self.b0 * (1. - z / self.l)] } }
}

const fn c(key: &'static str, name: &'static str, meaning: &'static str) -> Choice { Choice { key, name, meaning } }
fn always(_: &Case) -> bool { true }
pub const ITEMS: &[Item] = &[
    Item { key: "steering", name: "Nozzle", textbook: 1, matters: always, choices: &[c("solved", "every pion followed", "Each pion's path through the field is worked out"), c("perfect", "perfect", "Every charged pion leaves straight back")] },
    Item { key: "births", name: "Pions at birth", textbook: 1, matters: always, choices: &[c("measured", "measured spectrum", "Momenta as the Crystal Barrel detector measured them"), c("one_speed", "one speed, 0.81 of light", "What a published study used")] },
    Item { key: "backward", name: "Pions thrown backward", textbook: 1, matters: always, choices: &[c("counted", "count against the thrust", "They push the wrong way"), c("ignored", "not counted", "Left out of the sum, which flatters the nozzle")] },
    Item { key: "decay", name: "Decay in flight", textbook: 1, matters: always, choices: &[c("happens", "happens", "Pions turn into muons on the way and neutrinos take part of their energy"), c("ignored", "ignored", "Every pion lives until it has left")] },
];
pub const INPUTS: &[Input] = &[
    input!(Beam, "antimatter_ug_s", "Antiprotons used", "micrograms/s", (1e-9, 1e9), (0.1, 10.), |s: &BeamedCore| Some(s.antimatter_ug_s), |s: &mut BeamedCore, v| s.antimatter_ug_s = v),
    input!(Beam, "field_t", "Strongest field on the axis", "T", (0.01, 200.), (0.3, 3.), |s: &BeamedCore| Some(s.peak()), |s: &mut BeamedCore, v| { let k = v / s.peak(); match &mut s.field { BeamField::Linear { peak_t, .. } => *peak_t = v, BeamField::Coils { coils, .. } => for c in coils { c.amp_turns *= k } } }),
    input!(Beam, "length_m", "Length of the nozzle", "m", (0.05, 200.), (0.4, 2.5), |s: &BeamedCore| Some(s.ends().1 - s.ends().0), |s: &mut BeamedCore, v| match &mut s.field { BeamField::Linear { length_m, .. } => *length_m = v, BeamField::Coils { from_m, to_m, .. } => *to_m = *from_m + v }),
    input!(Beam, "bore_m", "Inner radius", "m", (0.02, 50.), (0.4, 2.5), |s: &BeamedCore| Some(s.bore_m), |s: &mut BeamedCore, v| s.bore_m = v),
    input!(Beam, "birth", "Place of annihilation", "share of the length", (0., 1.), (0.5, 1.3), |s: &BeamedCore| Some(s.birth), |s: &mut BeamedCore, v| s.birth = v),
];

#[derive(Clone, Debug)]
pub struct BeamOutcome {
    /// Shares of the pions that left by the exit, left the wrong way, struck the bore, and were still trapped at the end.
    pub shares: [f64; 4],
    /// Mean momentum at birth [MeV/c].
    pub momentum: f64,
    pub view: View,
}

impl BeamedCore {
    /// The planes between which the particles are followed [m].
    pub fn ends(&self) -> (f64, f64) { match &self.field { BeamField::Linear { length_m, .. } => (0., *length_m), BeamField::Coils { from_m, to_m, .. } => (*from_m, *to_m) } }
    /// The strongest field on the axis [T].
    pub fn peak(&self) -> f64 {
        match &self.field { BeamField::Linear { peak_t, .. } => *peak_t, BeamField::Coils { coils, from_m, to_m } => { let s = CoilSet::new(coils); (0..=200).map(|k| s.field(0., from_m + (to_m - from_m) * k as f64 / 200.)[1].abs()).fold(0., f64::max) } }
    }
    pub fn check(&self) -> Result<(), String> {
        let case = Case::Beam(self.clone());
        if let BeamField::Coils { coils, .. } = &self.field {
            if coils.is_empty() { return Err("the field needs at least one coil".into()) }
            if coils.iter().any(|c| !(c.radius > 0. && c.width >= 0. && c.length > 0. && c.amp_turns.is_finite())) { return Err("every coil needs a radius and a length above zero".into()) }
            if coils.iter().any(|c| c.radius - 0.5 * c.width < self.bore_m) { return Err(format!("a coil reaches inside the bore of {} m: the bore must fit within the coils", plain(self.bore_m))) }
        }
        for i in case.inputs() { let v = i.get(&case).unwrap(); if !(v >= i.limits.0 && v <= i.limits.1) { return Err(format!("{} is {}, but must be between {} and {} {}", i.name.to_lowercase(), plain(v), plain(i.limits.0), plain(i.limits.1), i.unit)) } }
        Ok(())
    }
    pub fn causes(&self, a: &Assumptions) -> Vec<Cause> {
        let same = |why: &str| Some(Shared { key: "one model".into(), why: why.into() });
        let mut v = vec![Cause { key: "yield".into(), name: "charged pions per annihilation".into(), class: "model", ends: vec![End::Model("charged", CHARGED[0] - CHARGED[1]), End::Model("charged", CHARGED[0] + CHARGED[1])], optional: false, shared: same("both use the same measured number") }];
        if !a.is("births", "one_speed") { v.push(Cause { key: "spectrum".into(), name: "momentum of the pions".into(), class: "model", ends: MOMENTUM.map(|k| End::Model("momentum", k)).into(), optional: false, shared: same("both use the same measured spectrum") }); }
        if !a.is("steering", "perfect") { v.push(Cause { key: "chance".into(), name: "number of pions followed".into(), class: "grid", ends: vec![End::Model("sample", 1.), End::Model("sample", 2.)], optional: false, shared: None }); }
        v
    }
    pub fn solve(&self, a: &Assumptions, s: &Solve) -> Answer {
        let clock = std::time::Instant::now();
        let (z0, z1) = self.ends();
        let (straight, map);
        let field: &dyn Magnetic = match &self.field {
            BeamField::Linear { peak_t, length_m } => { straight = Straight { b0: *peak_t, l: *length_m, r: self.bore_m }; &straight }
            BeamField::Coils { coils, .. } => { map = FieldMap::new(CoilSet::new(coils), self.bore_m, (z0, z1), (z1 - z0).min(self.bore_m) / 60.); &map }
        };
        let end = |r: f64, z: f64| if r > self.bore_m { Some(Fate::Absorbed) } else { (!(z0..=z1).contains(&z)).then_some(Fate::Escaped) };
        let decay = !a.is("decay", "ignored");
        // The finer the "grid", the shorter the steps along each path.
        let w = Rules { field, end: &end, stride: (z1 - z0).min(self.bore_m) / s.nr as f64, turn: 1.6 / s.nr as f64, path_limit: 800. * (z1 - z0), decay };
        let sample = s.constant("sample").unwrap_or(0.);
        let scale = s.constant("momentum").unwrap_or(1.);
        let one = a.is("births", "one_speed").then(|| PION * 0.81 / (1f64 - 0.81 * 0.81).sqrt());
        // Directions evenly spread, momenta evenly spread along another sequence: far less noise than chance would give.
        let spectrum = spectrum();
        let born = |k: usize| -> Particle {
            let u = ((k as f64 + 0.5) * 0.618_033_988_749_894_9 + 0.37 * sample).fract();
            let x = u * 2000.;
            let i = (x as usize).min(1999);
            let p = scale * one.unwrap_or(spectrum[i] + (x - i as f64) * (spectrum[i + 1] - spectrum[i]));
            let c = 2. * (k as f64 + (0.5 + 0.31 * sample).fract()) / PARTICLES as f64 - 1.;
            Particle { x: [0., 0., z0 + self.birth * (z1 - z0)], p: [p * (1. - c * c).max(0.).sqrt(), 0., p * c], mass: PION, charge: if k % 2 == 0 { 1. } else { -1. } }
        };
        let perfect = a.is("steering", "perfect");
        let all: Vec<(Particle, Flown)> = if perfect { (0..PARTICLES).map(|k| { let p = born(k); let m = p.p[0].hypot(p.p[2]); (p, Flown { fate: Fate::Escaped, last: Particle { p: [0., 0., m], x: [0., 0., z1 + 1.], ..p }, neutrinos: [0.; 3], neutrino_energy: 0., path: 0. }) }).collect() }
            else { follow_all(PARTICLES, 11 + sample as u64, &|k, _| born(k), &w) };

        // Everything below is per annihilation, then times their number each second.
        let rate = 1e-9 * self.antimatter_ug_s / PROTON_KG;
        let share = s.constant("charged").unwrap_or(CHARGED[0]) / PARTICLES as f64;
        let back = !a.is("backward", "ignored");
        let (mut elements, mut struck, mut neutrinos, mut push, mut energy, mut moving, mut born_p) = (vec![], 0., 0., 0., 0., 0., 0.);
        let mut shares = [0.; 4];
        for (b, e) in &all {
            energy += b.energy();
            moving += b.energy() - b.mass;
            born_p += b.p[0].hypot(b.p[1]).hypot(b.p[2]);
            neutrinos += e.neutrino_energy;
            let forward = e.last.x[2] > 0.5 * (z0 + z1);
            // The particles are born flying evenly in all directions, so what leaves, neutrinos included, is matched by the push on the engine.
            if back || e.neutrinos[2] > 0. { push += e.neutrinos[2]; }
            let k = match e.fate { Fate::Escaped => if forward { 0 } else { 1 }, Fate::Absorbed => 2, Fate::Trapped => 3 };
            shares[k] += 1. / PARTICLES as f64;
            if k > 1 { struck += e.last.energy(); continue }
            let p = e.last.p;
            let u = |x: f64| x / e.last.mass * crate::ledger::C;
            elements.push(Element { dm: rate * share * e.last.mass * MEV / crate::ledger::C.powi(2), uz: if k == 1 && !back { 0. } else { u(p[2]) }, ut: u(if k == 1 && !back { p[0].hypot(p[1]).hypot(p[2]) } else { p[0].hypot(p[1]) }), ..Default::default() });
        }
        let watts = |mev: f64| rate * share * mev * MEV;
        let released = rate * RELEASED * MEV;
        elements.push(Element { force: watts(push) / crate::ledger::C, ..Default::default() });
        let mut l = Ledger::fast(&elements, released, watts(moving));
        l.lost[Loss::Neutrals] = released - watts(energy);
        l.lost[Loss::RestMass] = elements.iter().map(|e| e.dm).sum::<f64>() * crate::ledger::C.powi(2);
        l.lost[Loss::Struck] = watts(struck);
        l.lost[Loss::Neutrinos] = watts(neutrinos);
        l.close();
        let mdot = 2e-9 * self.antimatter_ug_s;
        let numbers: Numbers = [("isp_vac", l.thrust / mdot / G0), ("thrust_vac", l.thrust), ("mdot", mdot), ("efficiency", l.eta()), ("efficiency_steerable", l.eta_steerable()), ("momentum_share", l.thrust * crate::ledger::C / watts(born_p)), ("energy_per_kg", released / mdot), ("power", released)].map(|(k, v)| (k.to_string(), v)).into();

        let b = self.peak();
        let mean = born_p / PARTICLES as f64;
        let orbit = mean / RIGIDITY / b;
        // Pressure of the pions if they fill the bore's middle out to one orbit, over the field's.
        let beta = watts(born_p) / crate::ledger::C / (PI * orbit * orbit) / (b * b / (2. * MU0));
        let v = |name: &str, value, from, to, meaning: &str| Validity { name: name.into(), value, from, to, meaning: meaning.into() };
        let validity = vec![v("Mean orbit of a pion over the bore", orbit / self.bore_m, 0., 0.5, "Above about half the bore many pions strike the wall before the field turns them"), v("Pions' pressure over the field's", beta, 0., 0.1, "Below about 0.1 the pions do not disturb the field, as this model assumes")];
        let mut notes = vec![Note::untested(format!("{:.0}% of the energy leaves at once as gamma rays, {} in all directions. What they do to the coils and how much shield that takes is not worked out.", 100. * l.lost[Loss::Neutrals] / released, power(l.lost[Loss::Neutrals])))];
        if l.lost[Loss::Struck] > 0.001 * released { notes.push(Note::untested(format!("{:.0}% of the pions strike the bore and leave {} there.", 100. * (shares[2] + shares[3]), power(l.lost[Loss::Struck])))) }
        if shares[3] > 0.01 { notes.push(Note::wrong(format!("{:.0}% of the pions were still caught in the field when their paths were cut off; they are counted as lost.", 100. * shares[3]))) }
        if beta > 0.1 { notes.push(Note::wrong(format!("The pions press on the field with {beta:.2} of its own pressure, and would push it aside. The model leaves that out."))) }
        if matches!(self.field, BeamField::Linear { .. }) { notes.push(Note::untested("The field is taken as falling evenly to nothing at the exit. Real coils leave a field outside; give the coils to see what that costs.")) }
        notes.push(Note::aside("Specific impulse counts the antimatter and the hydrogen it meets, and nothing else the ship may throw out."));
        let view = self.view(field, &w, &born, z0, z1);
        Answer { refused: None, numbers, ledger: l, converged: l.thrust.is_finite(), steps: PARTICLES, seconds: clock.elapsed().as_secs_f64(), profile: vec![], curves: self.curves(field, z0, z1), validity, notes, detail: Detail::Beam(Box::new(BeamOutcome { shares, momentum: mean, view })) }
    }
    fn view(&self, field: &dyn Magnetic, w: &Rules, born: &dyn Fn(usize) -> Particle, z0: f64, z1: f64) -> View {
        let (nz, nr) = (72, 32);
        let at = |i: usize, j: usize| [z0 + (z1 - z0) * i as f64 / nz as f64, self.bore_m * j as f64 / nr as f64];
        let size = |b: [f64; 2]| b[0].hypot(b[1]);
        let lines = (0..36).map(|k| {
            let mut path = vec![];
            let p = born((k * PARTICLES / 36 + 137 * k) % PARTICLES);
            path.push([p.x[2], 0.]);
            follow_seen(p, w, &mut Rng::new(11, k as u64), &mut |x| if path.len() < 4000 { path.push([x[2], x[0].hypot(x[1])]) });
            Path { kind: PathKind::Particle, name: "pion", at: path }
        }).collect();
        View {
            nz, nr, nodes: (0..=nz).flat_map(|i| (0..=nr).map(move |j| (i, j))).map(|(i, j)| at(i, j)).collect(), solid: [vec![false; nz], vec![true; nz]],
            layers: vec![Layer { key: "field", name: "Magnetic field", unit: "T", log: false, values: (0..nz * nr).map(|k| { let (a, b) = (at(k / nr, k % nr), at(k / nr + 1, k % nr + 1)); size(field.at(0.5 * (a[1] + b[1]), 0.5 * (a[0] + b[0]))) }).collect() }],
            velocity: vec![], lines,
            coils: if let BeamField::Coils { coils, .. } = &self.field { coils.iter().map(|c| [c.z, c.radius, c.length, c.width]).collect() } else { vec![] },
        }
    }
    fn curves(&self, field: &dyn Magnetic, z0: f64, z1: f64) -> Vec<Curve> {
        let x: Vec<f64> = (0..=100).map(|k| z0 + (z1 - z0) * k as f64 / 100.).collect();
        vec![Curve { key: "field", name: "Field on the axis", unit: "T", along: "distance from the front end (m)", y: x.iter().map(|z| field.at(0., *z)[1]).collect(), x, mark: Some((z0 + self.birth * (z1 - z0), "annihilation")) }]
    }
}
/// Watts as a person would say them.
fn power(w: f64) -> String { let (k, u) = if w >= 1e9 { (1e-9, "GW") } else if w >= 1e6 { (1e-6, "MW") } else { (1e-3, "kW") }; format!("{} {u}", plain((w * k * 10.).round() / 10.)) }
