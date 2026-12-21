//! Where the energy goes: the shared performance ledger of docs/LEDGER.md. Every engine family reports these same lines.
use serde::{Deserialize, Serialize};

/// One piece of exhaust crossing the exit station.
#[derive(Clone, Copy, Debug, Default)]
pub struct Element {
    pub dm: f64,
    pub uz: f64,
    pub ut: f64,
    /// Pressure force on this piece of the exit plane [N].
    pub force: f64,
    /// Enthalpy above the dead state: held in the composition, and as heat [J/kg].
    pub bound: f64,
    pub thermal: f64,
    pub unmixed: f64,
}

/// Watts, each line as docs/LEDGER.md defines it. The last two are what the reduced models add to the resolved flow.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct Ledger {
    pub available: f64,
    pub jet: f64,
    pub unmixed: f64,
    pub bound: f64,
    pub thermal: f64,
    pub transverse: f64,
    pub uneven: f64,
    pub wall_heat: f64,
    pub friction: f64,
    pub pressure_credit: f64,
    pub residual: f64,
    pub mdot: f64,
    pub thrust: f64,
}

impl Ledger {
    pub fn new(elements: &[Element], available: f64, wall_heat: f64) -> Self {
        let mut l = Ledger { available, wall_heat, ..Default::default() };
        let (mut mom, mut axial) = (0., 0.);
        for e in elements {
            l.mdot += e.dm;
            mom += e.dm * e.uz;
            axial += e.dm * e.uz * e.uz / 2.;
            l.thrust += e.dm * e.uz + e.force;
            l.unmixed += e.dm * e.unmixed;
            l.bound += e.dm * e.bound;
            l.thermal += e.dm * e.thermal;
            l.transverse += e.dm * e.ut * e.ut / 2.;
        }
        let m = mom * mom / (2. * l.mdot);
        l.uneven = axial - m;
        l.jet = l.thrust * l.thrust / (2. * l.mdot);
        l.pressure_credit = l.jet - m;
        l.close();
        l
    }
    pub fn losses(&self) -> f64 {
        self.unmixed + self.bound + self.thermal + self.transverse + self.uneven + self.wall_heat + self.friction
    }
    fn close(&mut self) {
        self.residual = self.available - self.jet - self.losses() + self.pressure_credit;
    }
    /// Efficiency: the share of the available power that leaves as directed jet power.
    pub fn eta(&self) -> f64 {
        self.jet / self.available
    }
    /// Replace thrust and mass flow after a reduced model has changed them, booking the lost jet power on `line`.
    pub fn book(&mut self, thrust: f64, mdot: f64, line: fn(&mut Ledger) -> &mut f64) {
        // Scale to the new mass flow first: every line is proportional to it.
        let s = mdot / self.mdot;
        for v in [&mut self.available, &mut self.jet, &mut self.unmixed, &mut self.bound, &mut self.thermal, &mut self.transverse, &mut self.uneven, &mut self.wall_heat, &mut self.friction, &mut self.pressure_credit] {
            *v *= s;
        }
        let jet = thrust * thrust / (2. * mdot);
        *line(self) += self.jet - jet;
        self.jet = jet;
        self.mdot = mdot;
        self.thrust = thrust;
        self.close();
    }
    pub fn lines(&self) -> [(&'static str, f64); 10] {
        [
            ("directed jet", self.jet),
            ("unmixed or unburned", self.unmixed),
            ("locked in broken molecules", self.bound),
            ("heat left in the exhaust", self.thermal),
            ("motion off the axis", self.transverse),
            ("uneven speed", self.uneven),
            ("heat into the walls", self.wall_heat),
            ("friction and cooling at the walls", self.friction),
            ("exit pressure credit", -self.pressure_credit),
            ("residual (bookkeeping error)", self.residual),
        ]
    }
}

/// One named source of uncertainty: the change it makes to the central value at the two ends of its range.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Source {
    pub name: String,
    /// "input", "model" or "grid".
    pub class: String,
    pub low_end: f64,
    pub high_end: f64,
}
/// The protocol's band: the central value, with every source's worst fall summed below it and worst rise above it.
#[derive(Clone, Debug, Serialize, Deserialize, Default)]
pub struct Band {
    pub central: f64,
    pub sources: Vec<Source>,
}
impl Band {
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
