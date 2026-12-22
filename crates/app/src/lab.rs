//! What the user has set up, and the solver runs it leads to.
use crate::{resolve::*, runs::Desk, view::{Frame, Shown}};
use bevy::prelude::Resource;
use crucible::{assess::*, contour::Nozzle, cooling::{Cooling, Film, Place, Region, Regenerative, Size}, engine::*, injector::{Burning, Element, GasSide, Injector}, ledger::Ledger, plan::*, spec::*, spike::Profile};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, path::PathBuf, sync::{atomic::{AtomicBool, Ordering}, mpsc, Mutex}, time::Instant};

#[derive(Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Inputs { pub kind: usize, pub ratio: f64, pub t_core: f64, pub p_mpa: f64, pub rt_mm: f64, pub contraction: f64, pub expansion: f64, pub chamber: f64, pub bell: bool, pub length: f64, pub start: f64, pub end: f64, pub half: f64, pub chart: bool, pub drawn: Option<[f64; 4]>, pub wall_t: f64, pub regen: bool, pub inj: Option<InjectorIn>, pub cool: CoolIn, #[serde(default)] pub spike: Option<SpikeIn> }
/// A plug nozzle: share of the full spike kept, tilt of the throat [deg] if set by hand, and its profile if not the ideal one.
#[derive(Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpikeIn { pub length: f64, pub tilt: Option<f64>, pub profile: Profile }
#[derive(Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct InjectorIn { pub element: Element, pub elements: Option<usize>, pub drop_ox: f64, pub drop_fuel: f64, pub gas: GasSide, pub recessed: bool }
/// How the wall is cooled: 0 held at a temperature, 1 channels, 2 channels then a glowing skirt, 3 glowing, 4 ablative.
#[derive(Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CoolIn { pub kind: usize, pub metal: usize, pub channels: Option<f64>, pub width: Option<f64>, pub height: Option<f64>, pub wall: Option<f64>, pub inlet_mpa: Option<f64>, pub film: f64, pub skirt: f64, pub burn_s: f64 }
impl CoolIn {
    pub const NAMES: [&'static str; 5] = ["Held at a temperature", "Channels", "Channels, then a glowing skirt", "Glowing metal", "Ablative"];
    fn build(&self, fuel: &str) -> Option<Cooling> {
        let metal = crucible::cooling::metals().nth(self.metal).map(|m| m.name.clone());
        let one = |v: Option<f64>| v.map(Size::One);
        let regen = || Cooling::Regenerative(Regenerative { channels: one(self.channels), width_mm: one(self.width), height_mm: one(self.height), wall_mm: one(self.wall), inlet_pressure_mpa: self.inlet_mpa, material: metal.clone(), ..Regenerative::with(fuel) });
        let glow = |m: Option<String>| Cooling::Radiative { material: m.unwrap_or("niobium_c103".into()), emissivity: 0.8, thickness_mm: 0.8 };
        let base = match self.kind {
            1 => regen(),
            2 => Cooling::Regions(vec![Region { until: Some(Place::Nozzle(self.skirt)), cooling: regen() }, Region { until: None, cooling: glow(None) }]),
            3 => glow(metal.clone()),
            4 => Cooling::Ablative { material: crucible::cooling::ablators()[0].clone(), burn_time_s: self.burn_s },
            _ => return None,
        };
        Some(if self.film > 0. { Cooling::Film(Film { coolant: fuel.into(), fraction: self.film, inlet_temperature_k: None, slot: Place::Injector, velocity_ratio: 1., wall: Box::new(base) }) } else { base })
    }
}
/// Name, oxidizer, fuel, usual mixture ratio.
pub const KINDS: [(&str, &str, &str, f64); 6] = [
    ("Hydrogen and oxygen", "O2(L)", "H2(L)", 5.5),
    ("Methane and oxygen", "O2(L)", "CH4(L)", 3.4),
    ("Kerosene and oxygen", "O2(L)", "RP-1", 2.5),
    ("N2O4 and MMH", "N2O4(L)", "CH6N2(L)", 1.9),
    ("Alcohol and oxygen", "O2(L)", "C2H5OH(L)", 1.6),
    ("Nuclear thermal (hot hydrogen)", "", "", 0.),
];
impl Default for Inputs {
    fn default() -> Self { Self { kind: 0, ratio: 5.5, t_core: 2700., p_mpa: 7., rt_mm: 60., contraction: 3.5, expansion: 20., chamber: 4., bell: true, length: 0.8, start: 28.8, end: 9., half: 15., chart: true, drawn: None, wall_t: 700., regen: true, inj: None, cool: CoolIn { kind: 1, metal: usize::MAX, channels: None, width: None, height: None, wall: None, inlet_mpa: None, film: 0., skirt: 10., burn_s: 100. }, spike: None } }
}
impl Inputs {
    pub fn nuclear(&self) -> bool { self.kind == KINDS.len() - 1 }
    pub fn spec(&self) -> Spec {
        let k = KINDS[self.kind];
        let feed = if self.nuclear() { Feed::Heated { gas: "H2".into(), temperature_k: self.t_core } } else { Feed::Burned { oxidizer: k.1.into(), fuel: BTreeMap::from([(k.2.into(), 1.)]), mixture_ratio: self.ratio } };
        let nozzle = if let Some(k) = self.spike { NozzleSpec::Spike { length: k.length, tilt_deg: k.tilt, profile: k.profile } } else if let Some(radii) = self.drawn { NozzleSpec::Drawn { start_deg: self.start, length: self.length, radii } } else if !self.bell { NozzleSpec::Cone { half_deg: self.half } } else if self.chart { NozzleSpec::RaoBell { length: self.length } } else { NozzleSpec::Bell { start_deg: self.start, end_deg: self.end, length: self.length } };
        Spec {
            name: k.0.into(), feed, pressure_mpa: self.p_mpa, burning: None, uncertain: BTreeMap::new(),
            shape: Shape { throat_radius_mm: self.rt_mm, contraction: self.contraction, expansion: self.expansion, cylinder: self.chamber, converge_deg: 30., upstream_radius: 1.5, downstream_radius: 0.382, nozzle },
            wall: WallSpec { temperature_k: self.wall_t, regenerative: self.regen && (self.cool.kind == 0 || self.spike.is_some()), cooling: self.cool.build(if self.nuclear() { "H2(L)" } else { k.2 }).filter(|_| self.spike.is_none()) },
            injector: self.inj.filter(|_| !self.nuclear()).map(|j| Injector { elements: j.elements, drop_oxidizer: j.drop_ox, drop_fuel: j.drop_fuel, recessed: j.recessed, film: self.cool.film, ..Injector::new(j.element, j.gas) }),
        }
    }
    /// Keep the present wall, but as one that can be pulled about.
    pub fn draw_by_hand(&mut self) {
        if let Nozzle::Drawn { start_deg, length, radii } = self.spec().chamber().drawn() { (self.start, self.length, self.drawn) = (start_deg, length, Some(radii)); }
    }
}
/// Pressure of the standard atmosphere [Pa] at a height [km], by its seven layers (US Standard Atmosphere 1976).
pub fn air(km: f64) -> f64 {
    const L: [(f64, f64, f64); 7] = [(0., 288.15, -6.5), (11., 216.65, 0.), (20., 216.65, 1.), (32., 228.65, 2.8), (47., 270.65, 0.), (51., 270.65, -2.8), (71., 214.65, -2.)];
    let h = 6356.766 * km / (6356.766 + km);
    let mut p = 101_325.;
    for (k, (b, t, a)) in L.iter().enumerate() {
        let top = L.get(k + 1).map_or(f64::MAX, |n| n.0).min(h);
        if h <= *b { break }
        let g = 34.163_2;
        p *= if *a == 0. { (-g * (top - b) / t).exp() } else { (t / (t + a * (top - b))).powf(g / a) };
    }
    p
}

/// The numbers on show, for the current engine and the pinned one alike.
#[derive(Clone)]
pub struct Card { pub values: [f64; 7], pub bands: Option<[(f64, f64); 7]>, pub t: f64, pub heat: f64, pub ideal: f64, pub ledger: Ledger }
impl Card {
    pub fn quick(spec: &Spec, o: &Outcome) -> Self {
        let b = spec.burning_range()[0];
        Card { values: numbers(o, b), bands: None, t: o.chamber.t, heat: o.heat, ideal: o.ideal_isp, ledger: ledger(o, b) }
    }
    pub fn assessed(a: &Assessment) -> Self {
        let b = QUANTITIES.map(|q| a.bands.get(q.0));
        Card { values: b.map(|b| b.map_or(f64::NAN, |b| b.central)), bands: Some(b.map(|b| b.map_or((f64::NAN, f64::NAN), |b| (b.lo(), b.hi())))), t: a.chamber_temperature, heat: a.wall_heat_w, ideal: a.ideal_isp, ledger: a.ledger }
    }
}
pub struct Solved { pub inputs: Inputs, pub out: Outcome, pub frame: Frame, pub seconds: f64, pub card: Card, pub full: Option<Assessment>, pub notes: Vec<String>, pub burn: Option<Burning>, /** Outside pressure the picture is for: 0 unless the inside feels it. */ pub felt: f64 }
pub type Wait<T> = Option<Mutex<mpsc::Receiver<T>>>;

/// The compute the user allows, and what is done with it.
#[derive(Clone, Copy, PartialEq)]
pub struct Compute {
    pub auto: bool,
    pub budget: Budget,
    pub manual: Plan,
    /// Cells across for the resolved flow when set by hand (0 leaves it out), and the share of the graphics chip.
    pub fine_nr: usize,
    pub gpu_share: f64,
    /// Where the numbers and their error band are worked out: here or on backhouse. The pictures are always made here.
    pub away: bool,
}
/// Something to vary, and what came of it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Knob { Ratio, Pressure, Expansion, Contraction, Chamber, Throat, Length }
impl Knob {
    pub const ALL: [Knob; 7] = [Knob::Ratio, Knob::Pressure, Knob::Expansion, Knob::Contraction, Knob::Chamber, Knob::Throat, Knob::Length];
    pub fn name(self) -> &'static str { match self { Knob::Ratio => "Mixture ratio", Knob::Pressure => "Chamber pressure (MPa)", Knob::Expansion => "Expansion ratio", Knob::Contraction => "Contraction ratio", Knob::Chamber => "Chamber length (throat radii)", Knob::Throat => "Throat radius (mm)", Knob::Length => "Nozzle length (% of a cone, or of the full spike)" } }
    fn get(self, i: &Inputs) -> f64 { match self { Knob::Ratio => i.ratio, Knob::Pressure => i.p_mpa, Knob::Expansion => i.expansion, Knob::Contraction => i.contraction, Knob::Chamber => i.chamber, Knob::Throat => i.rt_mm, Knob::Length => i.spike.map_or(i.length, |k| k.length) * 100. } }
    fn set(self, i: &mut Inputs, v: f64) { match self { Knob::Ratio => i.ratio = v, Knob::Pressure => i.p_mpa = v, Knob::Expansion => { i.expansion = v; if i.bell && i.chart && i.drawn.is_none() { if let Nozzle::Bell { start_deg, end_deg, .. } = crucible::design::rao_bell(v, 0.8) { (i.start, i.end) = (start_deg, end_deg); } } } Knob::Contraction => i.contraction = v, Knob::Chamber => i.chamber = v, Knob::Throat => i.rt_mm = v, Knob::Length => if let Some(k) = &mut i.spike { k.length = v / 100. } else { i.length = v / 100.; i.chart = false; } } }
    fn range(self, i: &Inputs) -> (f64, f64) { let v = self.get(i); match self { Knob::Ratio => (0.6 * v, 1.5 * v), Knob::Length => if i.spike.is_some() { (10., 100.) } else { (55., 110.) }, Knob::Contraction => (1.8, 8.), Knob::Chamber => (1., 10.), Knob::Expansion => ((0.3 * v).max(4.), (3. * v).min(200.)), _ => (0.35 * v, (2.5 * v).min(if self == Knob::Pressure { 25. } else { 500. })) } }
}
/// One point of a sweep: the setting, vacuum Isp, Isp at the chosen altitude (none if the flow would separate), thrust, peak heat flux.
pub type Point = (f64, f64, Option<f64>, f64, f64);
#[derive(Clone)]
pub struct Sweep { pub base: Inputs, pub points: Vec<Point> }

#[derive(Resource)]
pub struct Lab {
    pub now: Inputs, pub compute: Compute, pub flat: bool, pub shown: Shown, pub tracers: bool, pub km: f64, pub vacuum: bool,
    sent: Option<(Inputs, f64)>, pub job: Wait<Result<Solved, String>>, pub band: Wait<(Inputs, Result<(Assessment, Option<Outcome>), String>)>, stop: &'static AtomicBool, pub band_error: Option<String>, band_for: Option<(Inputs, Compute)>, moved: Instant, pub plan: Option<Plan>, pilot: Option<f64>,
    pub got: Option<Solved>, pub pinned: Option<Card>, pub error: Option<String>, pub saved: Option<PathBuf>,
    /// The resolved flow: the chip's worker, what it was asked for, and its newest answer for the engine on show.
    chip: Mutex<Chip>, asked: Vec<Task>, pub fine: Option<Resolved>, fine_for: Option<Inputs>, pub progress: Option<f32>, pub trouble: Option<String>, pub chip_name: String, next_id: u64, pace: f64,
    pub knob: Knob, pub sweep: Option<Sweep>, pub sweeping: Wait<Sweep>,
    /// Where the cursor points in the engine: z and r in meters.
    pub probe: Option<(f64, f64)>,
    /// Set when the picture must be redrawn.
    pub dirty: bool, pub panels: [f32; 3],
    /// Color range of the picture on show, worked out when it is drawn.
    pub range: (f32, f32),
    /// The list of runs, and what of it is on show.
    pub desk: Desk,
}
impl Default for Lab {
    fn default() -> Self {
        let cores = std::thread::available_parallelism().map_or(4, |n| n.get());
        let cores = cores.saturating_sub(2).max(1);
        Self {
            now: Inputs::default(), compute: Compute { auto: true, budget: Budget { seconds: 20., cores }, manual: Plan { nr: 24, band_nr: 12, cores, seconds: 0. }, fine_nr: 64, gpu_share: 0.7, away: false },
            flat: true, shown: Shown::Temperature, tracers: true, km: 0., vacuum: false,
            sent: None, job: None, band: None, stop: Box::leak(Box::new(AtomicBool::new(false))), band_error: None, band_for: None, moved: Instant::now(), plan: None, pilot: None, got: None, pinned: None, error: None, saved: None,
            chip: Mutex::new(Chip::start()), asked: vec![], fine: None, fine_for: None, progress: None, trouble: None, chip_name: String::new(), next_id: 1, pace: 5e7,
            knob: Knob::Ratio, sweep: None, sweeping: None, probe: None, dirty: false, panels: [0.; 3], range: (0., 1.), desk: Desk::default(),
        }
    }
}
impl Lab {
    pub fn p_air(&self) -> f64 { if self.vacuum { 0. } else { air(self.km) } }
    /// The picture on show: the resolved flow once it is there, the quick one until then.
    pub fn frame(&self) -> Option<&Frame> {
        if let (true, Some(o)) = (self.desk.on, &self.desk.opened) { return Some(&o.frame) }
        match (&self.fine, self.fine_for == Some(self.now)) { (Some(f), true) => Some(&f.frame), _ => self.got.as_ref().map(|g| &g.frame) }
    }
    /// Cells across for the resolved flow that the budget allows on this chip.
    pub fn fine_nr(&self) -> usize {
        if !self.compute.auto { return self.compute.fine_nr }
        let ring = self.got.as_ref().map_or(5., |g| g.out.field.nz as f64 / g.out.field.nr as f64 * 2. / 1.5);
        (3..=24).map(|k| 16 * k).filter(|n| work_for(ring, *n) < self.pace * self.compute.gpu_share * self.compute.budget.seconds).max().unwrap_or(48)
    }
    fn ask(&mut self, nr: usize) {
        let Some(g) = &self.got else { return };
        let o = &g.out;
        let theta = o.wall_p.iter().zip(&o.layer).map(|(w, l)| (w.0, l.theta)).collect();
        // What the time allows on this grid, within reason: a separated flow can use several times what an attached one needs.
        let nz = o.field.nz as f64 / o.field.nr as f64 * 2. / 1.5 * nr as f64;
        let time = if self.compute.auto { self.compute.budget.seconds } else { 600. };
        let patience = (self.pace * self.compute.gpu_share * time / (nz * nz * nr as f64)).clamp(120., 800.) as u64;
        let returned = match &o.walls { Some(w) => w.circuits.iter().filter(|k| k.propellant).map(|k| k.dh * k.mdot).sum::<f64>() / o.mdot, None if self.now.regen && self.now.cool.kind == 0 => o.heat / o.mdot, None => 0. };
        let t = Task { id: 0, spec: self.now.spec(), nr, p_air: self.p_air(), share: self.compute.gpu_share, theta, wall_t: o.walls.as_ref().map_or(vec![], |w| w.sites.iter().map(|s| (s.z, s.t_hot)).collect()), returned, patience };
        if self.asked.iter().any(|a| a.nr == t.nr && a.spec == t.spec && a.p_air == t.p_air) { return }
        // A new engine or altitude forgets what was asked before.
        self.asked.retain(|a| a.spec == t.spec && a.p_air == t.p_air);
        self.asked.push(t.clone());
        self.next_id += 1;
        let _ = self.chip.lock().unwrap().tx.send(Task { id: self.next_id, ..t });
    }
    /// Solve a row of engines that differ in one thing.
    pub fn run_sweep(&mut self) {
        let (tx, rx) = mpsc::channel();
        let (knob, base, p_air, cores) = (self.knob, self.now, self.p_air(), self.compute.budget.cores);
        std::thread::spawn(move || {
            use rayon::prelude::*;
            let (a, b) = knob.range(&base);
            let pool = rayon::ThreadPoolBuilder::new().num_threads(cores.max(1)).build().unwrap();
            let points = pool.install(|| (0..15).into_par_iter().with_max_len(1).filter_map(|k| {
                let v = a + (b - a) * k as f64 / 14.;
                let mut i = base;
                knob.set(&mut i, v);
                let spec = i.spec();
                let o = std::panic::catch_unwind(|| run(&spec.engine(), &Settings { nr: 12, outside: air_for(p_air), ..Default::default() })).ok().filter(|o| o.converged)?;
                let n = numbers(&o, spec.burning_range()[0]);
                let here = (o.feels_air() || o.wall_p.last()?.1 > 0.35 * p_air).then(|| o.thrust_at(p_air) / n[4] / 9.80665);
                Some((v, n[0], here, n[2], o.peak_heat()))
            }).collect());
            let _ = tx.send(Sweep { base, points });
        });
        self.sweeping = Some(Mutex::new(rx));
    }

    /// Collect finished work and start what is missing.
    pub fn tick(&mut self) {
        if self.desk.tick() { self.dirty = true; }
        // The resolved flow and the sweep.
        let shared = self.chip.lock().unwrap().shared.clone();
        {
            let mut sh = shared.lock().unwrap();
            if let Some(d) = sh.done.take() {
                if d.id == self.next_id { (self.fine, self.fine_for, self.dirty) = (Some(d), Some(self.now), true); }
            }
            self.progress = sh.progress.filter(|p| p.0 == self.next_id).map(|p| p.1);
            (self.trouble, self.chip_name, self.pace) = (sh.trouble.clone(), sh.chip.clone(), sh.pace);
        }
        if let Some(s) = self.sweeping.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok()) { (self.sweep, self.sweeping) = (Some(s), None); }
        // The quick steady answer.
        let done = self.job.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
        if let Some(r) = done {
            self.job = None;
            match r {
                Ok(mut s) => {
                    self.pilot = Some(s.seconds / (12f64.powi(3)));
                    // Only the altitude changed: the numbers in vacuum and at sea level, and their bands, still stand.
                    if let Some(old) = self.got.take().filter(|o| o.inputs == s.inputs && o.full.is_some()) { (s.card, s.full, s.notes) = (old.card, old.full, old.notes); }
                    self.got = Some(s); self.error = None; self.dirty = true; }
                Err(e) => self.error = Some(e),
            }
        }
        if self.job.is_none() && self.sent != Some((self.now, self.felt())) {
            let (tx, rx) = mpsc::channel();
            let (i, felt) = (self.now, self.felt());
            std::thread::spawn(move || {
                let t = Instant::now();
                let spec = i.spec();
                let r = std::panic::catch_unwind(|| run(&spec.engine(), &Settings { nr: 12, outside: air_for(felt), ..Default::default() }));
                let _ = tx.send(match r {
                    Ok(o) if o.converged && o.isp_vac.is_finite() => Ok(Solved { inputs: i, seconds: t.elapsed().as_secs_f64(), card: Card::quick(&spec, &o), notes: warnings(&spec, &o), frame: Frame::steady(&o, felt), burn: spec.burn(), out: o, full: None, felt }),
                    Ok(_) => Err("The flow did not settle for this shape. The picture shows the last engine that did.".into()),
                    Err(_) => Err("This combination is outside what the gas model covers. The picture shows the last engine that worked.".into()),
                });
            });
            (self.job, self.sent, self.moved, self.saved) = (Some(Mutex::new(rx)), Some((i, felt)), Instant::now(), None);
        }
        // Once the shape has been left alone, spend the budget on it.
        let done = self.band.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
        if let Some((i, r)) = done {
            self.band = None;
            match (&mut self.got, r) {
                (Some(s), Ok((a, o))) if s.inputs == i => {
                    (s.card, s.notes) = (Card::assessed(&a), a.warnings.clone());
                    // A plug nozzle's picture stays the quick one unless this run knows the altitude on show.
                    if let Some(o) = o.filter(|o| !o.feels_air() || o.outside.iter().any(|q| (q.0 - s.felt).abs() < 1.)) { (s.frame, s.out) = (Frame::steady(&o, s.felt), o); }
                    (s.full, self.band_error, self.dirty) = (Some(a), None, true);
                }
                (_, Err(e)) if i == self.now && e != "stopped" => self.band_error = Some(e),
                _ => {}
            }
        }
        let want = (self.now, self.compute);
        let ready = self.got.as_ref().is_some_and(|s| s.inputs == self.now) && self.job.is_none();
        // The resolved flow knows one wall around an axis, no spike.
        if ready && self.now.spike.is_none() && self.moved.elapsed().as_secs_f64() > 0.8 {
            // First a coarse resolved flow within seconds, then the one the budget allows.
            let full = self.fine_nr();
            let have = self.fine.as_ref().filter(|f| self.fine_for == Some(self.now) && f.p_air == self.p_air()).map_or(0, |f| f.nr);
            if full >= 48 && have == 0 { self.ask(48.min(full)); } else if full > have && have > 0 { self.ask(full); }
        }
        // A solve for an engine or a budget no longer wanted gives up its cores.
        if self.band.is_some() && self.band_for.is_some_and(|w| w.0 != want.0 || !same(&w.1, &want.1)) { self.stop.store(true, Ordering::Relaxed); }
        if ready && self.job.is_none() && self.band.is_none() && !self.band_for.is_some_and(|w| w.0 == want.0 && same(&w.1, &want.1)) && self.moved.elapsed().as_secs_f64() > 1.2 {
            let p = if self.compute.auto { plan(&self.compute.budget, self.pilot.unwrap_or(2e-4), 3) } else { self.compute.manual };
            let (tx, rx) = mpsc::channel();
            let i = self.now;
            // One small flag per solve, never freed, so that an old solve cannot hear a new one's.
            self.stop = Box::leak(Box::new(AtomicBool::new(false)));
            let (stop, c) = (self.stop, self.compute);
            std::thread::spawn(move || {
                let r = if c.away { crate::remote::solve(&Request { spec: i.spec(), budget: c.budget, plan: (!c.auto).then_some(c.manual) }, stop).map(|a| (a, None)) } else { assess_until(&i.spec(), &p, Some(stop)).map(|(a, o)| (a, Some(o))) };
                let _ = tx.send((i, r));
            });
            (self.band, self.band_for, self.plan, self.band_error) = (Some(Mutex::new(rx)), Some(want), (!c.away || !c.auto).then_some(p), None);
        }
    }
    /// The outside pressure the engine's inside feels: a plug nozzle's jet is shaped by it, a full bell's is not.
    pub fn felt(&self) -> f64 { if self.now.spike.is_some() { self.p_air() } else { 0. } }
    pub fn touch(&mut self) { self.moved = Instant::now(); }
    /// The resolved answer, if it is for the engine and altitude on show.
    pub fn fine_now(&self) -> Option<&Resolved> { self.fine.as_ref().filter(|f| self.fine_for == Some(self.now) && f.p_air == self.p_air()) }
}
/// Outside pressures to solve a plug nozzle at: sea level always, for its numbers, and the one on show.
fn air_for(felt: f64) -> [f64; 4] { [101_325., if felt > 1. && (felt - 101_325.).abs() > 1. { felt } else { 0. }, 0., 0.] }
/// Whether two compute settings lead to the same steady run (the live ones do not matter).
fn same(a: &Compute, b: &Compute) -> bool { a.auto == b.auto && a.away == b.away && if a.auto { a.budget == b.budget } else { a.manual == b.manual } }
