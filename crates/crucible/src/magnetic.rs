//! A magnetic nozzle: plasma let into the field of a set of coils, widening and speeding up with nothing solid around it.
//!
//! The plasma's edge is not a wall. The grid follows the coils' field lines well past it, and the space between is filled with a trace of
//! plasma (`HALO`) so that one set of equations holds everywhere. The coils feel the plasma's currents, and that push is the thrust the
//! nozzle adds; it is worked out twice, from what leaves and from the currents themselves.
//!
//! **Valid for** a plasma dense enough to act as one fluid, tied to the field lines. **Left out:** resistance, so nothing diffuses across the
//! field; separate electron and ion behavior; conduction. How a real plasma lets go of the lines far downstream is therefore not decided here.
//! **Checked:** a slender plasma that pushes up to 29% of the field aside, against its exact answer: speed within 0.6%. Thrust from the exhaust against the push on the coils: 0.7 to 1.6% of the thrust apart at 48 cells, for plasma pressures of 1 to
//! 40% of the field's, falling with the cell size. Below about 0.3% the thrust keeps swaying a little; the answer is
//! then its mean, with the sway in the error band.
use crate::{case::*, coils::*, flow::*, input, ledger::*, mesh::*, plasma::*, G0};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, f64::consts::PI, sync::atomic::{AtomicBool, Ordering::Relaxed}};

/// Density of the filling between the plasma and the edge of the grid, over the plasma's own at the entrance.
/// Thinner than about 0.003 the magnetic waves in it outrun the plasma's sound so far that the solver no longer settles.
pub const HALO: f64 = 1e-2;

/// Steepest climb of the grid's edge away from the axis: 45 degrees.
const STEEPEST: f64 = 1.;

/// What arrives at the entrance plane, and the field it meets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MagneticNozzle {
    pub coils: Vec<Coil>,
    /// Entrance plane, and how far the calculation follows the plasma [m].
    pub from: f64,
    pub to: f64,
    /// Radius of the plasma at the entrance [m]. Its edge fades out over about a tenth of that either way.
    pub radius: f64,
    /// Density [kg/m^3], pressure of ions and electrons together [Pa], and Mach number, at least 1.
    pub density: f64,
    pub pressure: f64,
    pub mach: f64,
    #[serde(default = "bare")]
    pub gamma: f64,
    /// Density of the filling around the plasma over the plasma's own.
    #[serde(default = "halo")]
    pub halo: f64,
    /// The thrust counts as settled when it moves by less than this share between looks.
    #[serde(default = "tight")]
    pub tolerance: f64,
}
fn tight() -> f64 { 1e-6 }
fn bare() -> f64 { 5. / 3. }
fn halo() -> f64 { HALO }

#[derive(Clone, Debug)]
pub struct PlasmaOutcome {
    pub mdot: f64,
    /// Momentum and pressure of the plasma as it enters, and as it leaves [N].
    pub enters: f64,
    pub leaves: f64,
    /// Push on the coils along the axis against the exhaust, from the currents in the plasma [N].
    pub on_coils: f64,
    /// Pull of the plasma's own field across the edge of the calculation [N]: with the push of the coils it makes up `leaves - enters`.
    /// It is force still being handed over downstream, so where it is not small the calculation ends too early.
    pub own_field: f64,
    /// Plasma pressure over field pressure at the entrance.
    pub beta: f64,
    /// Largest speed over the magnetic waves' speed inside the plasma: above 1 the plasma can drag the field along.
    pub alfven_mach: f64,
    /// Power carried by the plasma along the axis over the power that enters.
    pub efficiency: f64,
    /// Power that enters with the plasma [W], and what of it leaves as the plasma's own magnetic field.
    pub power: f64,
    pub field_power: f64,
    /// The exhaust, piece by piece.
    pub elements: Vec<Element>,
    /// Half the range the thrust still swayed over, as a share of it. Zero when it came to rest.
    pub sway: f64,
    pub steps: usize,
    pub converged: bool,
    pub mesh: Mesh,
    pub w: Vec<W9>,
    pub gamma: f64,
    pub coils: Vec<Coil>,
    /// The coils' field (z, r) in each cell [T].
    pub at_cell: Vec<[f64; 2]>,
}
impl PlasmaOutcome {
    pub fn isp(&self) -> f64 { self.leaves / self.mdot / crate::G0 }
}

impl MagneticNozzle {
    /// Solve on `nr` cells from the axis to the edge of the grid.
    pub fn run(&self, nr: usize) -> PlasmaOutcome { self.run_until(nr, true, None) }
    /// The same, given up as soon as `stop` is set.
    pub fn run_until(&self, nr: usize, parallel: bool, stop: Option<&AtomicBool>) -> PlasmaOutcome {
        let set = CoilSet::new(&self.coils);
        let field = |z: f64, r: f64| { let [br, bz, _] = set.field(r, z); [bz, br] };
        let flux = |z: f64, r: f64| set.field(r, z)[2];
        // The outermost line starts at 1.8 plasma radii: a halo thick enough for the plasma to swell into.
        let out = 1.8 * self.radius;
        let nz = (nr as f64 * 1.6 * ((self.to - self.from) / (2.5 * out)).max(1.)) as usize;
        let z: Vec<f64> = (0..=nz).map(|i| self.from + (self.to - self.from) * (i as f64 / nz as f64).powf(1.3)).collect();
        // The edge of the grid: the line that starts at `out`, followed downstream. Every line loops back around the coils in the end, so where it
        // turns too far from the axis the edge leaves it and goes on straight, and the filling streams out across.
        let edge = {
            let want = flux(self.from, out);
            let mut last = [self.from, out];
            z.iter().map(|z| {
                let (mut lo, mut hi) = (0.9 * last[1], 1.02 * last[1]);
                while flux(*z, hi) < want && hi < 4. * last[1] { hi = 1.05 * hi }
                for _ in 0..50 { let m = 0.5 * (lo + hi); if flux(*z, m) < want { lo = m } else { hi = m } }
                last = [*z, (0.5 * (lo + hi)).min(last[1] + STEEPEST * (z - last[0]))];
                last
            }).collect::<Vec<_>>()
        };
        let axis: Vec<[f64; 2]> = z.iter().map(|z| [*z, 0.]).collect();
        let eta: Vec<f64> = (0..=nr).map(|j| j as f64 / nr as f64).collect();
        let mesh = Mesh::between(&axis, &edge, &eta, (0..=nz).map(|i| i as f64 / nz as f64).collect(), false, &|w, _| if w == 0 { Side::Axis } else { Side::Free });

        let g = self.gamma;
        let b0 = field(self.from, 0.)[0];
        let a = (g * self.pressure / self.density).sqrt();
        // The entering plasma: full inside, fading to the filling at its edge, at one temperature, its own field making up for its pressure.
        let entering = |r: f64| -> W9 {
            let share = self.halo + (1. - self.halo) * 0.5 * (1. - ((r / self.radius - 1.) / 0.1).tanh());
            let (rho, p) = (self.density * share, self.pressure * share);
            let b = field(self.from, r);
            let size = (b[0] * b[0] + b[1] * b[1]).sqrt();
            let own = (size * size - 2. * MU0 * p).max(0.).sqrt() - size;
            let u = self.mach * a;
            [rho, u * b[0] / size, u * b[1] / size, p / (g - 1.) / rho, 0., own * b[0] / size, own * b[1] / size, 0., 0.]
        };
        // The magnetic waves are fastest in the filling, but the cleaning only has to keep up inside the plasma.
        let p = Plasma::with_flux(&mesh, g, 1.5 * b0 / (MU0 * self.density).sqrt() + 3. * a, &field, &flux);
        let start: Vec<W9> = mesh.centers.iter().zip(&p.at_cell).map(|(c, b)| {
            // Along each line as in a nozzle whose area grows as the field weakens.
            let size = (b[0] * b[0] + b[1] * b[1]).sqrt();
            let f = flux(c[0], c[1]);
            let (mut lo, mut hi) = (0., out);
            for _ in 0..50 { let m = 0.5 * (lo + hi); if flux(self.from, m) < f { lo = m } else { hi = m } }
            let w = entering(lo);
            let area = |m: f64| (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m;
            let want = area(self.mach) * (field(self.from, lo)[0] / size).max(1.);
            let (mut lo, mut hi) = (1., 100.);
            for _ in 0..60 { let m = 0.5 * (lo + hi); if area(m) < want { lo = m } else { hi = m } }
            let t = (1. + (g - 1.) / 2. * self.mach * self.mach) / (1. + (g - 1.) / 2. * lo * lo);
            let u = lo * a * t.sqrt();
            [w[0] * t.powf(1. / (g - 1.)), u * b[0] / size, u * b[1] / size, w[3] * t, 0., 0., 0., 0., 0.]
        }).collect();
        let inlet: Vec<W9> = (0..nr).map(|j| entering(mesh.centers[j][1])).collect();
        let boundary: Boundary<9> = Box::new(|f, w, _| match f.side {
            Side::Inlet => p.flux(w, &inlet[f.l as usize], f.n, f.number as usize),
            Side::Axis | Side::Body | Side::Shell => p.physical_wall(w, f),
            _ => p.open(w, f),
        });
        let mut f = Flow::new(mesh, &p, boundary, start);
        f.sweeps = 20;
        // The step is counted in crossings by the fastest wave. Where the field presses far harder than the plasma, its waves outrun the flow, and
        // the same number of crossings would hardly move the plasma.
        let share = 2. * MU0 * self.pressure / (b0 * b0);
        f.cfl = (200. * (0.02 / share).sqrt()).clamp(200., 1000.);
        let mut s = f.settle(self.tolerance, 600, parallel, stop, &|f| vec![f.through(Side::Exit)[1]]);
        // In a wide or weakly pressing plasma the thin filling keeps swaying a little. Then the answer is the mean over the sway, and half its range is
        // an error like any other.
        let mut sway = 0.;
        if !s.converged && s.change < 0.05 && !stop.is_some_and(|x| x.load(Relaxed)) {
            let (n, mut sum, mut seen) = (300, vec![[0.; 9]; f.w.len()], vec![]);
            for k in 1..=n {
                f.step(20., k % 3 == 1, 20, parallel);
                for (s, w) in sum.iter_mut().zip(&f.w) { for q in 0..9 { s[q] += w[q] / n as f64 } }
                if k % 10 == 0 { seen.push(f.through(Side::Exit)[1] + f.through(Side::Free)[1]) }
            }
            f.w = sum;
            let (a, b) = seen.iter().fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(*x), b.max(*x)));
            sway = 0.5 * (b - a) / (0.5 * (a + b)).abs();
            (s.steps, s.converged) = (s.steps + n, sway < 0.01);
        }

        // What crosses the entrance and the open sides: the gas alone, then the push of the coils from the currents.
        let (mut enters, mut leaves, mut power_in, mut along, mut own_field) = (0., 0., 0., 0., 0.);
        let (mut elements, mut carried) = (vec![], 0.);
        for (k, q) in f.mesh.faces.iter().enumerate().filter(|(_, q)| q.r == NONE && q.s > 0. && matches!(q.side, Side::Inlet | Side::Exit | Side::Free)) {
            // Speeds, pressure and field just inside the edge on every side, where the currents below begin and end. Mass and energy are what the
            // solver itself passes through the face, so both balance exactly.
            let w = &f.w[q.l as usize];
            let area = 2. * PI * q.s;
            let through = f.face_flux(k);
            let (pr, dm, all) = (p.pressure(w), through[0] * area, through[3] * area);
            let push = dm * w[1] + pr * q.n[0] * area;
            let b = [w[5], w[6]];
            own_field += (b[0] * (b[0] * q.n[0] + b[1] * q.n[1]) - 0.5 * (b[0] * b[0] + b[1] * b[1]) * q.n[0]) / MU0 * area;
            if q.side == Side::Inlet {
                enters -= push;
                power_in -= all;
            } else {
                leaves += push;
                along += 0.5 * dm * w[1] * w[1];
                let heat = w[3] + pr / w[0];
                elements.push(Element { dm, uz: w[1], ut: w[2].hypot(w[4]), force: pr * q.n[0] * area, thermal: heat, ..Default::default() });
                carried += dm * (0.5 * (w[1] * w[1] + w[2] * w[2] + w[4] * w[4]) + heat);
            }
        }
        let on_coils = currents(&f.mesh, &f.w).iter().enumerate().map(|(k, i)| -i * 2. * PI * f.mesh.centers[k][1] * p.at_cell[k][1]).sum::<f64>();
        let alfven_mach = f.w.iter().zip(&p.at_cell).filter(|(w, _)| w[0] > 0.).map(|(w, b)| {
            let b = [b[0] + w[5], b[1] + w[6], w[7]];
            (w[1] * w[1] + w[2] * w[2]).sqrt() / ((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / (MU0 * w[0])).sqrt()
        }).fold(0., f64::max);
        let mdot = -f.through(Side::Inlet)[0];
        let field_power = power_in - carried;
        PlasmaOutcome { sway, power: power_in, field_power, elements, gamma: g, coils: self.coils.clone(), at_cell: p.at_cell.clone(), mdot, enters, leaves, on_coils, own_field, beta: self.pressure / (b0 * b0 / (2. * MU0)), alfven_mach, efficiency: along / power_in, steps: s.steps, converged: s.converged, w: f.w.clone(), mesh: f.mesh.clone() }
    }
}

/// Current around the axis through each cell [A]: the plasma's own field once around the cell's edge.
pub fn currents(m: &Mesh, w: &[W9]) -> Vec<f64> {
    let nj = m.nj;
    (0..m.cells.len()).map(|k| {
        let (i, j) = (k / nj, k % nj);
        let n = m.cells[k].map(|n| m.nodes[n as usize]);
        // Corners in order: this plane inner, next plane inner, next plane outer, this plane outer.
        let beside = [if j > 0 { k - 1 } else { k }, if i + 1 < m.ni { k + nj } else { k }, if j + 1 < nj { k + 1 } else { k }, if i > 0 { k - nj } else { k }];
        (0..4).map(|e| {
            let (a, b, o) = (n[e], n[(e + 1) % 4], &w[beside[e]]);
            0.5 * ((w[k][5] + o[5]) * (b[0] - a[0]) + (w[k][6] + o[6]) * (b[1] - a[1]))
        }).sum::<f64>() / MU0
    }).collect()
}

// ---- The same as an engine a person describes, and as one family among others ----

/// A magnetic nozzle by what a designer chooses. The plasma arrives just past the speed of sound where the field is strongest.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Thruster {
    pub name: String,
    /// What the plasma is made of: a key of `GASES`.
    pub gas: String,
    pub flow_g_s: f64,
    /// Temperature of ions and electrons added together [eV].
    pub temperature_ev: f64,
    /// Radius of the plasma where it enters.
    pub plasma_radius_mm: f64,
    pub coils: Vec<Coil>,
    /// Where the plasma enters [m], and how far the calculation follows it.
    #[serde(default)]
    pub entrance_m: f64,
    pub length_m: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub uncertain: BTreeMap<String, f64>,
}
impl Default for Thruster {
    fn default() -> Self {
        Self { name: "Hydrogen plasma in a magnetic nozzle".into(), gas: "H".into(), flow_g_s: 0.7, temperature_ev: 60., plasma_radius_mm: 20., coils: vec![Coil { radius: 0.1, z: 0., width: 0.01, length: 0.01, amp_turns: 2e5 }], entrance_m: 0., length_m: 0.15, uncertain: BTreeMap::from([("temperature_ev".into(), 6.)]) }
    }
}
/// Name, mass of an atom [u], energy to split the molecule and strip one electron, per atom [eV] (NIST).
pub const GASES: &[(&str, &str, f64, f64)] = &[("H", "Hydrogen", 1.00794, 13.598 + 2.239), ("D", "Deuterium", 2.01410, 13.602 + 2.278), ("He", "Helium", 4.00260, 24.587), ("Li", "Lithium", 6.94, 5.392), ("Ar", "Argon", 39.948, 15.760), ("Kr", "Krypton", 83.798, 13.9996), ("Xe", "Xenon", 131.293, 12.1298)];
const U: f64 = 1.660_539_07e-27;
const E: f64 = 1.602_176_634e-19;
/// Speed over that of sound where the plasma enters. It is 1 in a nozzle's throat; a little more keeps the entrance one-way. The momentum
/// that enters is flat there, so this costs about 0.1% of thrust.
const ENTRY: f64 = 1.05;

pub const INPUTS: &[Input] = &[
    input!(MagneticNozzle, "flow_g_s", "Propellant flow", "g/s", (1e-6, 1e6), (0.3, 3.), |s: &Thruster| Some(s.flow_g_s), |s: &mut Thruster, v| s.flow_g_s = v),
    input!(MagneticNozzle, "temperature_ev", "Plasma temperature, ions and electrons together", "eV", (0.5, 1e6), (0.3, 3.), |s: &Thruster| Some(s.temperature_ev), |s: &mut Thruster, v| s.temperature_ev = v),
    input!(MagneticNozzle, "plasma_radius_mm", "Plasma radius where it enters", "mm", (0.5, 5000.), (0.5, 2.), |s: &Thruster| Some(s.plasma_radius_mm), |s: &mut Thruster, v| s.plasma_radius_mm = v),
    input!(MagneticNozzle, "field_t", "Field where the plasma enters", "T", (1e-3, 50.), (0.5, 2.), |s: &Thruster| Some(s.field()), |s: &mut Thruster, v| { let k = v / s.field(); for c in &mut s.coils { c.amp_turns *= k } }),
    input!(MagneticNozzle, "coil_radius_mm", "Radius of the first coil, at the same field", "mm", (2., 20000.), (0.5, 2.), |s: &Thruster| s.coils.first().map(|c| 1e3 * c.radius), |s: &mut Thruster, v| { let b = s.field(); let k = 1e-3 * v / s.coils[0].radius; for c in &mut s.coils { c.radius *= k; c.z = s.entrance_m + (c.z - s.entrance_m) * k } let k = b / s.field(); for c in &mut s.coils { c.amp_turns *= k } }),
    input!(MagneticNozzle, "length_m", "Length followed", "m", (1e-3, 1000.), (0.5, 2.), |s: &Thruster| Some(s.length_m), |s: &mut Thruster, v| s.length_m = v),
];
const fn c(key: &'static str, name: &'static str, meaning: &'static str) -> Choice { Choice { key, name, meaning } }
fn always(_: &Case) -> bool { true }
pub const ITEMS: &[Item] = &[
    Item { key: "expansion", name: "Expansion", textbook: 2, matters: always, choices: &[c("solved", "solved in two dimensions", "The plasma spreads as the field and its own pressure make it"), c("one_dimensional", "one-dimensional", "The plasma fills the field lines evenly and leaves straight back"), c("perfect", "perfect", "All its heat becomes a straight jet, as many concept studies assume")] },
    Item { key: "own_field", name: "Plasma's own field", textbook: 1, matters: always, choices: &[c("solved", "solved", "The plasma's currents push the coils' field aside"), c("none", "ignored", "The coils' field stays as it is, as if the plasma were very thin")] },
    Item { key: "electron_heat", name: "Electron heat", textbook: 0, matters: always, choices: &[c("kept", "stays with the gas", "The plasma cools as it expands, like any gas"), c("conducted", "conducted from the source", "Heat runs along the field from the source and keeps the plasma warm (an exponent of 1.2, in the middle of what thin plasmas show). That heat is counted as power supplied")] },
    Item { key: "ionization", name: "Ionization energy", textbook: 1, matters: always, choices: &[c("lost", "lost", "The energy spent on stripping electrons leaves with the plasma"), c("ignored", "not counted", "The plasma's making is left out of the power")] },
];
impl Thruster {
    fn kind(&self) -> Option<&'static (&'static str, &'static str, f64, f64)> { GASES.iter().find(|g| g.0 == self.gas) }
    /// Field on the axis where the plasma enters [T].
    pub fn field(&self) -> f64 { CoilSet::new(&self.coils).field(0., self.entrance_m)[1] }
    pub fn check(&self) -> Result<(), String> {
        let case = Case::MagneticNozzle(self.clone());
        let Some(g) = self.kind() else { return Err(format!("no plasma of \"{}\"; there are {}", self.gas, GASES.iter().map(|g| g.0).collect::<Vec<_>>().join(", "))) };
        if self.coils.is_empty() { return Err("a magnetic nozzle needs at least one coil".into()) }
        if self.coils.iter().any(|c| !(c.radius > 0. && c.width > 0. && c.length > 0. && c.amp_turns.is_finite() && c.width < 2. * c.radius)) { return Err("every coil needs a radius, a width and a length above zero, and a width smaller than its diameter".into()) }
        for i in case.inputs() { let v = i.get(&case).unwrap(); if !(v >= i.limits.0 && v <= i.limits.1) { return Err(format!("{} is {}, but must be between {} and {} {}", i.name.to_lowercase(), plain(v), plain(i.limits.0), plain(i.limits.1), i.unit)) } }
        let set = CoilSet::new(&self.coils);
        let on_axis = |k: usize| set.field(0., self.entrance_m + self.length_m * k as f64 / 40.)[1];
        if (1..=40).any(|k| on_axis(k) >= on_axis(k - 1) || on_axis(k) <= 0.) { return Err("the field must weaken all the way from where the plasma enters: move the entrance to the strongest point, or shorten the length".into()) }
        let r = 1e-3 * self.plasma_radius_mm;
        if self.coils.iter().any(|c| c.z >= self.entrance_m - c.length && c.z <= self.entrance_m + self.length_m && c.radius - 0.5 * c.width < 1.9 * r) { return Err("a coil is in the plasma's way: it must clear almost twice the plasma's radius".into()) }
        let b = self.nozzle(5. / 3.).pressure / (self.field().powi(2) / (2. * MU0));
        if b >= 1. { return Err(format!("the plasma's pressure is {b:.2} times the field's, so the field cannot hold it: raise the field or lower the flow or temperature")) }
        if g.2 <= 0. { return Err("the gas needs a mass".into()) }
        Ok(())
    }
    /// What arrives, in the solver's terms.
    fn nozzle(&self, gamma: f64) -> MagneticNozzle {
        let r = 1e-3 * self.plasma_radius_mm;
        let per_mass = self.temperature_ev * E / (self.kind().map_or(1., |g| g.2) * U);
        let u = ENTRY * (gamma * per_mass).sqrt();
        // The edge is soft and the space around is filled a little: the whole must carry the flow asked for.
        let n = 400;
        let area: f64 = (0..n).map(|k| { let x = 1.8 * r * (k as f64 + 0.5) / n as f64; let share = HALO + (1. - HALO) * 0.5 * (1. - ((x / r - 1.) / 0.1).tanh()); share * 2. * PI * x * 1.8 * r / n as f64 }).sum();
        let density = 1e-3 * self.flow_g_s / (u * area);
        MagneticNozzle { coils: self.coils.clone(), from: self.entrance_m, to: self.entrance_m + self.length_m, radius: r, density, pressure: density * per_mass, mach: ENTRY, gamma, halo: HALO, tolerance: 1e-5 }
    }
    pub fn causes(&self, a: &Assumptions) -> Vec<Cause> {
        let same = |why: &str| Some(Shared { key: "one model".into(), why: why.into() });
        let mut v = vec![];
        let model = |key: &str, name: &str, ends: Vec<End>, shared| Cause { key: key.into(), name: name.into(), class: "model", ends, optional: false, shared };
        if a.is("expansion", "perfect") { return v }
        if !a.is("electron_heat", "conducted") { v.push(model("electron_heat", "heat conducted along the field", vec![End::Model("gamma", 1.2)], same("both leave out the same conduction"))); }
        let to = |k: f64| End::Case(Box::new(Case::MagneticNozzle(Thruster { length_m: k * self.length_m, ..self.clone() })));
        v.push(model("letting_go", "where the plasma lets go of the field", vec![to(0.7), to(1.4)], same("both are cut off by the same rule")));
        if !a.is("expansion", "one_dimensional") {
            v.push(model("halo", "thin filling around the plasma", vec![End::Model("halo", 0.5 * HALO), End::Model("halo", 2. * HALO)], same("both are filled alike")));
            v.push(model("sway", "thrust still swaying", vec![End::Model("sway", -1.), End::Model("sway", 1.)], None));
            v.push(Cause { class: "grid", ..model("two_sums", "two ways of adding up the thrust", vec![End::Model("by_currents", 1.)], None) });
        }
        v
    }
    pub fn solve(&self, a: &Assumptions, s: &Solve) -> Answer {
        let clock = std::time::Instant::now();
        let gamma = s.constant("gamma").unwrap_or(if a.is("electron_heat", "conducted") { 1.2 } else { 5. / 3. });
        let mut m = self.nozzle(gamma);
        if let Some(h) = s.constant("halo") { m.halo = h }
        // Looser for a quick look.
        if let Some(t) = s.constant("tolerance") { m.tolerance = t }
        let b0 = self.field();
        let beta = m.pressure / (b0 * b0 / (2. * MU0));
        // A plasma too thin to matter to the field: the same flow at a hundredth of the field's pressure, scaled back up.
        let thin = if a.is("own_field", "none") && beta > 0.01 { 0.01 / beta } else { 1. };
        (m.density, m.pressure) = (m.density * thin, m.pressure * thin);
        let (perfect, flat) = (a.is("expansion", "perfect"), a.is("expansion", "one_dimensional"));
        // The simple cases need no flow field; a coarse one is made for the picture.
        // The number of cells asked for goes across the plasma and its fading edge, 1.2 radii; the filling around it, to 1.8, comes on top.
        let mut o = m.run_until(if perfect || flat { 12 } else { s.nr * 3 / 2 }, s.parallel, s.stop);
        // The grid catches the soft edge of the plasma to a fraction of a percent; everything is scaled to the flow asked for.
        let flow = 1e-3 * self.flow_g_s;
        let k = flow / o.mdot;
        for x in [&mut o.mdot, &mut o.enters, &mut o.leaves, &mut o.on_coils, &mut o.own_field, &mut o.power, &mut o.field_power] { *x *= k }
        for x in &mut o.elements { x.dm *= k; x.force *= k }
        if perfect || flat {
            let c2 = gamma * m.pressure / m.density;
            (o.power, o.enters, o.converged) = (flow * c2 * (1. / (gamma - 1.) + 0.5 * ENTRY * ENTRY), flow * c2.sqrt() * (ENTRY + 1. / (gamma * ENTRY)), true);
        }
        o.beta = beta;
        let g = self.kind().unwrap_or(&GASES[0]);
        let ion = if a.is("ionization", "ignored") { 0. } else { g.3 * E / (g.2 * U) };
        for x in &mut o.elements { x.bound = ion }
        let of = |field: f64, r: f64| CoilSet::new(&self.coils).field(r, field);
        let ledger = if perfect || flat {
            let h = o.power / o.mdot;
            let (uz, heat, force) = if perfect { ((2. * h).sqrt(), 0., 0.) } else {
                // One stream that fills the field lines: its area grows as the field on the axis falls.
                let want = (b0 / of(m.to, 0.)[1]).max(1.) * area(ENTRY, gamma);
                let (mut lo, mut hi) = (1., 1e3);
                for _ in 0..80 { let x = 0.5 * (lo + hi); if area(x, gamma) < want { lo = x } else { hi = x } }
                let c2 = h / (1. / (gamma - 1.) + 0.5 * lo * lo);
                (lo * c2.sqrt(), c2 / (gamma - 1.), o.mdot * c2 / gamma / (lo * c2.sqrt()))
            };
            Ledger::new(&[Element { dm: o.mdot, uz, ut: 0., force, bound: ion, thermal: heat, unmixed: 0. }], o.power + o.mdot * ion)
        } else {
            let mut l = Ledger::new(&o.elements, o.power + o.mdot * ion);
            l.lost[Loss::Attached] = o.field_power;
            l.close();
            l
        };
        let mut l = ledger;
        l.steerable = l.available - o.mdot * ion;
        let numbers = self.numbers(&l, o.enters);
        // Numbers that say whether one perfectly conducting fluid is the right picture.
        let n = m.density / thin / (g.2 * U);
        let r = m.radius;
        let ions = (g.2 * U / (MU0 * n * E * E)).sqrt() / r;
        let orbit = (g.2 * U * 0.5 * self.temperature_ev * E).sqrt() / (E * b0) / r;
        let electrons = 0.5 * self.temperature_ev;
        let log = (23.5 - (1e-6 * n).sqrt().ln() + 1.25 * electrons.ln() - (1e-5 + (electrons.ln() - 2.).powi(2) / 16.).sqrt()).max(2.);
        let path = 1.44e17 * electrons * electrons / (n * log) / (m.to - m.from);
        let v = |name: &str, value, from, to, meaning: &str| Validity { name: name.into(), value, from, to, meaning: meaning.into() };
        let validity = vec![
            v("Ion inertial length over plasma radius", ions, 0., 0.1, "Below about 0.1 ions and electrons move as one fluid. Thin laboratory thrusters are far above it, and need a model with free ions"),
            v("Ion orbit over plasma radius", orbit, 0., 0.1, "Below about 0.1 the field holds the ions"),
            v("Free path of electrons over length", path, 0., 1., "Below 1 the plasma is a gas with collisions; above it, heat runs along the field almost freely"),
            v("Plasma pressure over field pressure", beta, 0.003, 1., "Above 1 the field cannot hold the plasma; below 0.003 the calculation does not settle fully"),
            v("Fastest flow over magnetic waves", o.alfven_mach, 1., f64::MAX, "Above 1 the plasma has outrun the field's grip and can leave. Below 1 at the end of the calculation it is still held, and where it lets go is a guess"),
        ];
        let mut notes = vec![];
        if ions > 1. { notes.push(Note::wrong(format!("This plasma is too thin for the model: ions would not follow the field as it assumes (ion inertial length {ions:.1} times the plasma's radius)."))) } else if ions > 0.1 { notes.push(Note::untested(format!("Ions are only loosely tied to the field here (ion inertial length {ions:.2} of the plasma's radius); the model ties them fully."))) }
        if path > 1. { notes.push(Note::untested("Electrons hardly collide here, so heat runs along the field from the source. The band reaches to that case.")) }
        if !(perfect || flat) && o.alfven_mach < 1. { notes.push(Note::untested("At the end of the calculation the field still holds the plasma. How a plasma lets go is not settled physics; the band shows what ending the nozzle earlier or later does.")) }
        notes.push(Note::aside("The power counted is what the plasma carries when it enters. What a source wastes in making the plasma is not included."));
        let apart = if perfect || flat { 0. } else { ((o.enters + o.on_coils + o.own_field) / o.leaves - 1.).abs() };
        let refused = (apart > 0.05).then(|| format!("two ways of adding up the thrust, from the exhaust and from the push on the coils, differ by {:.0}%: the grid is too coarse for this plasma, or it is too wide for its coils", 100. * apart));
        Answer { refused, numbers, ledger: l, converged: o.converged && l.thrust.is_finite(), steps: o.steps, seconds: clock.elapsed().as_secs_f64(), profile: vec![], curves: o.curves(), validity, notes, detail: Detail::Plasma(Box::new(o)) }
    }
    fn numbers(&self, l: &Ledger, enters: f64) -> Numbers {
        [("isp_vac", l.thrust / l.mdot / G0), ("thrust_vac", l.thrust), ("mdot", l.mdot), ("efficiency", l.eta()), ("efficiency_steerable", l.eta_steerable()), ("nozzle_gain", l.thrust / enters - 1.), ("energy_per_kg", l.available / l.mdot), ("power", l.available)].map(|(k, v)| (k.to_string(), v)).into()
    }
}
/// Cross-section over that where the speed is sonic.
fn area(m: f64, g: f64) -> f64 { (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m }
pub fn derived(model: &str) -> bool { matches!(model, "by_currents" | "sway") }
/// The thrust from the push on the coils instead of from the exhaust, or at one end of its sway.
pub fn quick(a: &Answer, model: &str, value: f64) -> Option<Numbers> {
    let Detail::Plasma(o) = &a.detail else { return None };
    let k = match model { "by_currents" => (o.enters + o.on_coils + o.own_field) / o.leaves, "sway" => 1. + value * o.sway, _ => return None };
    let mut n = a.numbers.clone();
    for (key, power) in [("isp_vac", 1), ("thrust_vac", 1), ("efficiency", 2), ("efficiency_steerable", 2)] { if let Some(x) = n.get_mut(key) { *x *= k.powi(power) } }
    if let Some(x) = n.get_mut("nozzle_gain") { *x = (1. + *x) * k - 1. }
    Some(n)
}
impl PlasmaOutcome {
    /// Field of coils and plasma together (z, r, around) in a cell [T].
    fn whole(&self, k: usize) -> [f64; 3] { let (w, b) = (&self.w[k], &self.at_cell[k]); [w[5] + b[0], w[6] + b[1], w[7]] }
    pub fn view(&self) -> View {
        let (m, g) = (&self.mesh, self.gamma);
        let of = |key, name, unit, log, f: &dyn Fn(usize) -> f64| Layer { key, name, unit, log, values: (0..self.w.len()).map(f).collect() };
        let p = |k: usize| (g - 1.) * self.w[k][0] * self.w[k][3];
        let v = |k: usize| (self.w[k][1].powi(2) + self.w[k][2].powi(2) + self.w[k][4].powi(2)).sqrt();
        let b = |k: usize| { let b = self.whole(k); (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt() };
        let i = currents(m, &self.w);
        // Field lines from evenly spaced places at the entrance, followed through the whole field.
        let lines = (1..=9).map(|q| {
            let edge = |i: usize| m.nodes[i * (m.nj + 1) + m.nj][1];
            let mut r = edge(0) * q as f64 / 9.5;
            let mut at = vec![[m.nodes[0][0], r]];
            for i in 0..m.ni {
                let (z0, z1) = (m.nodes[i * (m.nj + 1)][0], m.nodes[(i + 1) * (m.nj + 1)][0]);
                let mid = 0.5 * (edge(i) + edge(i + 1));
                let j = ((0..m.nj).filter(|j| m.centers[i * m.nj + j][1] < r).count()).clamp(1, m.nj - 1);
                let (a, c) = (i * m.nj + j - 1, i * m.nj + j);
                let f = ((r - m.centers[a][1]) / (m.centers[c][1] - m.centers[a][1])).clamp(0., 1.);
                let (x, y) = (self.whole(a), self.whole(c));
                let b = [x[0] + f * (y[0] - x[0]), x[1] + f * (y[1] - x[1])];
                if b[0] <= 0. { break }
                r += b[1] / b[0] * (z1 - z0);
                if r > 1.2 * mid { break }
                at.push([z1, r]);
            }
            Path { kind: PathKind::Field, name: "field line", at }
        }).collect();
        View {
            nz: m.ni, nr: m.nj, nodes: m.nodes.clone(), solid: solid(m),
            layers: vec![of("density", "Density", "kg/m3", true, &|k| self.w[k][0]), of("speed", "Speed", "m/s", false, &v), of("pressure", "Pressure", "Pa", true, &p), of("mach", "Mach number", "", false, &|k| v(k) / (g * p(k) / self.w[k][0]).sqrt()), of("field", "Magnetic field", "T", true, &b), of("beta", "Plasma pressure over field pressure", "", true, &|k| p(k) * 2. * MU0 / b(k).powi(2)), of("alfven_mach", "Speed over magnetic waves", "", false, &|k| v(k) / (b(k) / (MU0 * self.w[k][0]).sqrt())), of("current", "Current around the axis", "A/m2", false, &|k| i[k] / m.plan[k])],
            velocity: self.w.iter().map(|w| [w[1], w[2]]).collect(), lines,
            coils: self.coils.iter().map(|c| [c.z, c.radius, c.length, c.width]).collect(),
        }
    }
    fn curves(&self) -> Vec<Curve> {
        let (m, g) = (&self.mesh, self.gamma);
        let x: Vec<f64> = (0..m.ni).map(|i| m.centers[i * m.nj][0]).collect();
        let of = |key, name, unit, f: &dyn Fn(usize) -> f64| Curve { key, name, unit, along: "distance along the axis (m)", x: x.clone(), y: (0..m.ni).map(|i| f(i * m.nj)).collect(), mark: None };
        vec![of("speed", "Speed on the axis", "m/s", &|k| self.w[k][1]), of("mach", "Mach number on the axis", "", &|k| self.w[k][1] / (g * (g - 1.) * self.w[k][3]).sqrt()), of("field", "Field on the axis", "T", &|k| self.whole(k)[0])]
    }
}
