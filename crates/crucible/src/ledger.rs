//! Where the energy goes: one ledger for every engine family, in the four stages of Ben's review (its Fig. 7). docs/LEDGER.md defines the lines.
//!
//! Everything starts from the power released: what an ideal machine could turn into a directed jet if nothing were lost. Each stage hands
//! on what it does not lose, so the efficiency is the product of what the four stages keep.
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::ops::{Index, IndexMut};

/// Speed of light [m/s].
pub const C: f64 = 299_792_458.;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    /// Energy set free: burning, a reactor, fusion, annihilation.
    Release,
    /// Energy put into the medium that will leave: hot gas, plasma, charged particles.
    Convert,
    /// Energy turned into directed motion by a wall or a magnetic field.
    Expand,
    /// The exhaust leaving the nozzle or the field for good.
    Detach,
}
impl Stage {
    pub const ALL: [Stage; 4] = [Stage::Release, Stage::Convert, Stage::Expand, Stage::Detach];
    pub fn name(self) -> &'static str { match self { Stage::Release => "Release", Stage::Convert => "Convert", Stage::Expand => "Expand", Stage::Detach => "Detach" } }
}

macro_rules! losses {
    ($($name:ident, $key:literal, $stage:ident, $words:literal, $meaning:literal;)*) => {
        /// The ways to lose energy. Every family books on these same lines and leaves out those it does not have.
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub enum Loss { $($name),* }
        impl Loss {
            pub const ALL: &'static [Loss] = &[$(Loss::$name),*];
            pub fn key(self) -> &'static str { match self { $(Loss::$name => $key),* } }
            pub fn stage(self) -> Stage { match self { $(Loss::$name => Stage::$stage),* } }
            pub fn name(self) -> &'static str { match self { $(Loss::$name => $words),* } }
            pub fn meaning(self) -> &'static str { match self { $(Loss::$name => $meaning),* } }
        }
    };
}
losses! {
    Unmixed, "unmixed", Release, "unmixed or unburned", "Propellants that left without meeting their partner";
    Neutrals, "neutrals", Release, "neutral particles and gamma rays", "Released in a form no magnetic field can steer";
    Neutrons, "neutrons", Release, "neutrons", "Fusion energy carried by neutrons that nothing caught";
    XRays, "x_rays", Convert, "X-rays", "Light given off by hot electrons";
    Bound, "bound", Convert, "locked in broken molecules or ions", "Energy spent on splitting or ionizing the propellant and not given back before it left";
    RestMass, "rest_mass", Convert, "mass of the exhaust particles", "Released energy that is still the mass of the particles leaving";
    WallHeat, "wall_heat", Convert, "heat into the walls", "Heat that left through the walls and did not come back";
    Struck, "struck", Convert, "particles into walls and coils", "Particles that hit the structure, with all they carried";
    Neutrinos, "neutrinos", Expand, "neutrinos", "Energy of particles that decayed on the way out";
    Thermal, "thermal", Expand, "heat left in the exhaust", "Not expanded out by the end of the nozzle";
    Transverse, "transverse", Expand, "motion off the axis", "Exhaust moving sideways";
    Uneven, "uneven", Expand, "uneven speed", "The same push from an even jet would take less power; includes exhaust thrown the wrong way";
    Friction, "friction", Expand, "friction at the walls", "Drag, and the cooler gas it leaves along the walls";
    Attached, "attached", Detach, "still held by the field", "Motion the magnetic field takes back while the exhaust breaks free";
}
const N: usize = Loss::ALL.len();

/// Losses [W] by line, written to files by name with the empty lines left out.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Losses([f64; N]);
impl Index<Loss> for Losses { type Output = f64; fn index(&self, l: Loss) -> &f64 { &self.0[l as usize] } }
impl IndexMut<Loss> for Losses { fn index_mut(&mut self, l: Loss) -> &mut f64 { &mut self.0[l as usize] } }
impl Serialize for Losses {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> { s.collect_map(Loss::ALL.iter().filter(|l| self[**l] != 0.).map(|l| (l.key(), self[*l]))) }
}
impl<'de> Deserialize<'de> for Losses {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let m = std::collections::BTreeMap::<String, f64>::deserialize(d)?;
        let mut o = Self::default();
        for (k, v) in m { o[*Loss::ALL.iter().find(|l| l.key() == k).ok_or_else(|| serde::de::Error::custom(format!("no ledger line called {k}")))?] = v; }
        Ok(o)
    }
}

/// One piece of exhaust crossing the exit station.
#[derive(Clone, Copy, Debug, Default)]
pub struct Element {
    /// Mass flow; for particles their rest mass [kg/s].
    pub dm: f64,
    /// Speed along the axis and across it; for particles near the speed of light, momentum per rest mass [m/s].
    pub uz: f64,
    pub ut: f64,
    /// Pressure force on this piece of the exit plane [N].
    pub force: f64,
    /// Enthalpy above the dead state: held in the composition, and as heat [J/kg].
    pub bound: f64,
    pub thermal: f64,
    pub unmixed: f64,
}

/// All in watts.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct Ledger {
    /// Released by the supplies.
    pub available: f64,
    /// Of that, what a perfect nozzle of this kind could steer: all of it for a gas, only the charged particles' motion for a magnetic field.
    pub steerable: f64,
    /// Power of an even, straight jet with this thrust and mass flow.
    pub jet: f64,
    pub lost: Losses,
    /// Thrust from the pressure left at the exit is worth this much more than the exhaust's momentum alone.
    pub pressure_credit: f64,
    /// Power that goes round inside the engine, out of the walls and back in with the propellant. Neither a loss nor a gain.
    #[serde(default)]
    pub recirculated: f64,
    /// What the books fail to account for.
    pub residual: f64,
    pub mdot: f64,
    pub thrust: f64,
}

impl Ledger {
    /// An exhaust far slower than light.
    pub fn new(elements: &[Element], available: f64) -> Self {
        let mut l = Ledger { available, steerable: available, ..Default::default() };
        let (mut mom, mut axial) = (0., 0.);
        for e in elements {
            l.mdot += e.dm;
            mom += e.dm * e.uz;
            axial += e.dm * e.uz * e.uz / 2.;
            l.thrust += e.dm * e.uz + e.force;
            l.lost[Loss::Unmixed] += e.dm * e.unmixed;
            l.lost[Loss::Bound] += e.dm * e.bound;
            l.lost[Loss::Thermal] += e.dm * e.thermal;
            l.lost[Loss::Transverse] += e.dm * e.ut * e.ut / 2.;
        }
        let m = mom * mom / (2. * l.mdot);
        l.lost[Loss::Uneven] = axial - m;
        l.jet = l.thrust * l.thrust / (2. * l.mdot);
        l.pressure_credit = l.jet - m;
        l.close();
        l
    }
    /// An exhaust of any speed below that of light. `mdot` in the result is the rest mass of the exhaust, which is less than what the
    /// supplies used up where mass itself was released.
    pub fn fast(elements: &[Element], available: f64, steerable: f64) -> Self {
        let mut l = Ledger { available, steerable, ..Default::default() };
        let gamma = |u: f64| (1. + (u / C).powi(2)).sqrt();
        let (mut mom, mut axial) = (0., 0.);
        for e in elements {
            l.mdot += e.dm;
            mom += e.dm * e.uz;
            let (gz, g) = (gamma(e.uz), gamma(e.uz.hypot(e.ut)));
            axial += e.dm * e.uz * e.uz / (gz + 1.);
            l.thrust += e.dm * e.uz + e.force;
            l.lost[Loss::Unmixed] += e.dm * e.unmixed;
            l.lost[Loss::Bound] += e.dm * e.bound;
            l.lost[Loss::Thermal] += e.dm * e.thermal;
            l.lost[Loss::Transverse] += e.dm * e.ut * e.ut / (g + gz);
        }
        let power = |f: f64, m: f64| f * f / m / (gamma(f / m) + 1.);
        let m = power(mom, l.mdot);
        l.lost[Loss::Uneven] = axial - m;
        l.jet = power(l.thrust, l.mdot);
        l.pressure_credit = l.jet - m;
        l.close();
        l
    }
    pub fn losses(&self) -> f64 { Loss::ALL.iter().map(|l| self.lost[*l]).sum() }
    pub fn close(&mut self) { self.residual = self.available - self.jet - self.losses() + self.pressure_credit; }
    /// Efficiency: the share of the released power that leaves as directed jet power.
    pub fn eta(&self) -> f64 { self.jet / self.available }
    /// The same measured from what the nozzle could have steered: how good the nozzle is, whatever the source wastes.
    pub fn eta_steerable(&self) -> f64 { self.jet / self.steerable }
    /// Replace thrust and mass flow after a reduced model has changed them, booking the lost jet power on `line`.
    pub fn book(&mut self, thrust: f64, mdot: f64, line: Loss) {
        // Scale to the new mass flow first: every line is proportional to it.
        let s = mdot / self.mdot;
        for v in [&mut self.available, &mut self.steerable, &mut self.jet, &mut self.pressure_credit, &mut self.recirculated].into_iter().chain(&mut self.lost.0) { *v *= s; }
        let jet = thrust * thrust / (2. * mdot);
        self.lost[line] += self.jet - jet;
        self.jet = jet;
        self.mdot = mdot;
        self.thrust = thrust;
        self.close();
    }
    /// Heat [W] that left through the walls for good. The wall layers' whole toll was booked as friction; what the walls did not take away is
    /// still in the exhaust. Where the walls took more than the jet lost, the exhaust leaves that much cooler.
    pub fn through_walls(&mut self, heat: f64) {
        self.lost[Loss::WallHeat] += heat;
        let left = self.lost[Loss::Friction] - heat;
        self.lost[Loss::Friction] = left.max(0.);
        self.lost[Loss::Thermal] += left.min(0.);
        self.close();
    }
    /// What each stage lets through, as a share of what reached it. Their product is the efficiency, but for the residual.
    pub fn kept(&self) -> [f64; 4] {
        let mut in_ = self.available;
        Stage::ALL.map(|s| {
            let gone: f64 = Loss::ALL.iter().filter(|l| l.stage() == s).map(|l| self.lost[*l]).sum::<f64>() - if s == Stage::Expand { self.pressure_credit } else { 0. };
            let out = in_ - gone;
            let k = if in_ > 0. { out / in_ } else { 0. };
            in_ = out;
            k
        })
    }
    /// The lines worth showing, in the order the energy meets them: what is lost at each stage [W].
    pub fn lines(&self) -> Vec<Line> {
        let mut v: Vec<Line> = Loss::ALL.iter().filter(|l| self.lost[**l].abs() > 1e-9 * self.available).map(|l| Line { key: l.key(), name: l.name(), meaning: l.meaning(), stage: Some(l.stage()), watts: self.lost[*l] }).collect();
        if self.pressure_credit.abs() > 1e-9 * self.available { v.push(Line { key: "pressure_credit", name: if self.lost[Loss::Neutrinos] != 0. { "push of the neutrinos" } else { "exit pressure credit" }, meaning: "What still pushes without being in the jet's motion: pressure left at the exit, or neutrinos flying off", stage: Some(Stage::Expand), watts: -self.pressure_credit }) }
        v.sort_by_key(|l| l.stage);
        v.insert(0, Line { key: "jet", name: "directed jet", meaning: "What pushes the ship: an even, straight jet with this thrust and flow", stage: None, watts: self.jet });
        v.push(Line { key: "residual", name: "not accounted for", meaning: "Error of the bookkeeping itself", stage: None, watts: self.residual });
        v
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Line { pub key: &'static str, pub name: &'static str, pub meaning: &'static str, pub stage: Option<Stage>, pub watts: f64 }

/// One named source of uncertainty: the change it makes to the central value at the two ends of its range.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Source {
    pub name: String,
    /// "input", "model", or "grid" for the calculation's own errors: the grid's, and what does not add up.
    pub class: String,
    pub low_end: f64,
    pub high_end: f64,
}
/// The band: the central value, with every source's worst fall summed below it and worst rise above it.
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
pub struct Band {
    pub central: f64,
    pub sources: Vec<Source>,
}
impl Band {
    /// The source behind most of the band's width.
    pub fn widest(&self) -> Option<&Source> {
        self.sources.iter().zip(self.sides()).filter(|(_, (a, b))| b > a).max_by(|(_, a), (_, b)| (a.1 - a.0).total_cmp(&(b.1 - b.0))).map(|s| s.0)
    }
    fn sides(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.sources.iter().map(|s| (s.low_end.min(s.high_end).min(0.), s.low_end.max(s.high_end).max(0.)))
    }
    pub fn lo(&self) -> f64 {
        self.central + self.sides().map(|s| s.0).sum::<f64>()
    }
    pub fn hi(&self) -> f64 {
        self.central + self.sides().map(|s| s.1).sum::<f64>()
    }
    /// The same sources combined as if independent: root sum of squares on each side.
    pub fn rss(&self) -> (f64, f64) {
        let (a, b) = self.sides().fold((0., 0.), |(a, b), s| (a + s.0 * s.0, b + s.1 * s.1));
        (self.central - a.sqrt(), self.central + b.sqrt())
    }
}
