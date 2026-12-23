//! What the user has set up, and the solver runs it leads to.
use crate::{case::{self, Found}, doc::*, export::Paper, resolve::*, runs::Desk, view::{Frame, SHOCKS}};
use bevy::prelude::Resource;
use crucible::{assess::*, case::{Answer, Assumptions, Case, Family, Note, Weight}, compare::{compare, Comparison}, injector::Burning, plan::*, runs::{Effort, Kind, Machine, Record, Run, Vary}, spec::*};
use serde::{Deserialize, Serialize};
use std::{path::PathBuf, sync::{atomic::{AtomicBool, Ordering}, mpsc, Mutex}, time::Instant};

/// The engine a new window starts with.
pub fn start() -> Case {
    let mut s = Spec {
        name: String::new(), feed: Feed::Burned { oxidizer: "O2(L)".into(), fuel: [("H2(L)".to_string(), 1.)].into(), mixture_ratio: 5.5 }, pressure_mpa: 7., burning: None, uncertain: Default::default(), injector: None,
        shape: Shape { throat_radius_mm: 60., contraction: 3.5, expansion: 20., cylinder: 4., converge_deg: 30., upstream_radius: 1.5, downstream_radius: 0.382, nozzle: NozzleSpec::RaoBell { length: 0.8 } },
        wall: WallSpec { temperature_k: 700., regenerative: true, cooling: Some(crucible::cooling::Cooling::Regenerative(crucible::cooling::Regenerative::with("H2(L)"))) },
    };
    s.name = crate::feed::title(&s);
    Case::Gas(s)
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

/// Cells across for the quick look, and for the rougher one of engines that take long.
const LOOK: usize = 12;
const ROUGH: usize = 8;
pub struct Solved { /** Whether a better quick look is still to come. */ pub rough: bool, pub case: Case, pub assume: Assumptions, pub out: Answer, pub frame: Frame, pub found: Vec<Found>, pub full: Option<Assessment>, /** Whether that came from a file or another version of the program. */ pub old: bool, pub burn: Option<Burning>, /** Outside pressure the picture is for: 0 unless the inside feels it. */ pub felt: f64 }
/// An engine set aside to compare with.
#[derive(Clone)]
pub struct Pinned { pub case: Case, pub assume: Assumptions, pub found: Vec<Found>, pub full: Option<Assessment> }
pub type Wait<T> = Option<Mutex<mpsc::Receiver<T>>>;
pub struct Said { pub text: String, pub bad: bool, pub at: Instant }
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Dock { Shape, Wall, Vary }

/// The compute the user allows, and what is done with it.
#[derive(Clone, Copy, PartialEq, Serialize, Deserialize)]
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

#[derive(Resource)]
pub struct Lab {
    pub now: Case, pub assume: Assumptions, pub compute: Compute, pub flat: bool, /** What the picture shows, by its key. */ pub shown: String, pub tracers: bool, pub km: f64, pub vacuum: bool,
    pub doc: Doc, pub session: Option<PathBuf>, pub remembered: String, pub asked: Option<Asked>, /** Files to answer dialogs with, last first: for tests. */ pub answers: Vec<PathBuf>, pub said: Option<Said>, pub shown_file: Option<PathBuf>, pub paper: Paper,
    sent: Option<(Case, Assumptions, f64)>, /** Cells across of the quick look under way, how long the last one took, and the way to call it off. */ looking: usize, slow: f64, halt: &'static AtomicBool, pub job: Wait<Result<Solved, String>>, pub band: Wait<(Case, Assumptions, Result<(Assessment, Option<Answer>), String>)>, stop: &'static AtomicBool, pub band_error: Option<String>, band_for: Option<(Case, Assumptions, Compute)>, moved: Instant, pub plan: Option<Plan>, pilot: Option<f64>,
    pub got: Option<Solved>, pub pinned: Option<Pinned>, pub versus: Option<Comparison>, pub error: Option<String>,
    /// The resolved flow: the chip's worker, what it was asked for, and its newest answer for the engine on show.
    chip: Mutex<Chip>, asked_chip: Vec<Task>, pub fine: Option<Resolved>, fine_for: Option<Case>, pub progress: Option<f32>, pub trouble: Option<String>, pub chip_name: String, next_id: u64, pace: f64,
    pub dock: Dock, /** The curve along the wall on show, or all of them. */ pub curve: Option<&'static str>, /** One input to vary around the engine on the controls, and the run that did it last. */ pub vary: Option<Vary>, pub vary_band: bool, pub varied: Option<String>,
    /// Where the cursor points in the engine: z and r in meters.
    pub probe: Option<(f64, f64)>,
    /// Set when the picture must be redrawn.
    pub dirty: bool, pub panels: [f32; 4],
    /// Color range of the picture on show, worked out when it is drawn.
    pub range: (f32, f32),
    /// The part of the flat picture on show when zoomed in, and a wish to see all of it again.
    pub seen: Option<[f64; 4]>, pub refit: bool, /** The mouse is busy with the interface, not the picture. */ pub taken: bool,
    /// A picture of the cut-open engine wanted for a figure.
    pub snap: Option<Paper>,
    pub memory: crate::shape::Memory, families: Vec<(Case, Assumptions)>, pub help: bool, pub guide: bool, pub overview: crate::overview::Overview, /** Whether to greet someone new. */ pub welcome: bool,
    /// A finished answer from a file or the last window, and whether this very version worked it out.
    pub kept: Option<(Assessment, bool)>,
    /// The list of runs, and what of it is on show.
    pub desk: Desk,
}
impl Default for Lab { fn default() -> Self { Self::with(Desk::default()) } }
impl Lab {
    pub fn with(desk: Desk) -> Self {
        let cores = std::thread::available_parallelism().map_or(4, |n| n.get());
        let cores = cores.saturating_sub(2).max(1);
        Self {
            now: start(), assume: Assumptions::default(), compute: Compute { auto: true, budget: Budget { seconds: 20., cores }, manual: Plan { nr: 24, band_nr: 12, cores, seconds: 0. }, fine_nr: 64, gpu_share: 0.7, away: false },
            flat: true, shown: "temperature".into(), tracers: true, km: 0., vacuum: false,
            doc: Doc::default(), session: None, remembered: String::new(), asked: None, answers: vec![], said: None, shown_file: None, paper: Paper::default(),
            sent: None, looking: LOOK, slow: 0., halt: Box::leak(Box::new(AtomicBool::new(false))), job: None, band: None, stop: Box::leak(Box::new(AtomicBool::new(false))), band_error: None, band_for: None, moved: Instant::now(), plan: None, pilot: None, got: None, pinned: None, versus: None, error: None,
            chip: Mutex::new(Chip::start()), asked_chip: vec![], fine: None, fine_for: None, progress: None, trouble: None, chip_name: String::new(), next_id: 1, pace: 5e7,
            dock: Dock::Shape, curve: None, vary: None, vary_band: false, varied: None, probe: None, dirty: false, panels: [0.; 4], range: (0., 1.), seen: None, refit: false, taken: false, snap: None, memory: Default::default(), families: vec![], guide: false, overview: Default::default(), welcome: false, kept: None, help: false, desk,
        }
    }
    pub fn p_air(&self) -> f64 { if self.vacuum { 0. } else { air(self.km) } }
    pub fn current(&self, s: &Solved) -> bool { s.case == self.now && s.assume == self.assume }
    /// The picture on show: the resolved flow once it is there, the quick one until then.
    pub fn frame(&self) -> Option<&Frame> {
        if let (true, Some(o)) = (self.desk.on, &self.desk.opened) { return Some(&o.frame) }
        match (&self.fine, self.fine_for.as_ref() == Some(&self.now) && self.resolves()) { (Some(f), true) => Some(&f.frame), _ => self.got.as_ref().map(|g| &g.frame) }
    }
    /// What the picture shows, where the engine on show has it.
    pub fn key(&self) -> String { match self.frame() { Some(f) if self.shown != SHOCKS && f.layer(&self.shown).is_none() => f.layers.first().map_or(SHOCKS.into(), |l| l.key.to_string()), _ => self.shown.clone() } }
    /// Whether the resolved flow can take this engine on: one wall around an axis, and the full physics.
    pub fn resolves(&self) -> bool { self.now.gas().is_some_and(|s| !matches!(s.shape.nozzle, NozzleSpec::Spike { .. })) && self.assume.is_best() }
    /// Cells across for the resolved flow that the budget allows on this chip.
    pub fn fine_nr(&self) -> usize {
        if !self.compute.auto { return self.compute.fine_nr }
        let ring = self.got.as_ref().and_then(|g| g.out.gas()).map_or(5., |o| o.field.nz as f64 / o.field.nr as f64 * 2. / 1.5);
        (3..=24).map(|k| 16 * k).filter(|n| work_for(ring, *n) < self.pace * self.compute.gpu_share * self.compute.budget.seconds).max().unwrap_or(48)
    }
    fn ask_chip(&mut self, nr: usize) {
        let (Some(o), Some(spec)) = (self.got.as_ref().and_then(|g| g.out.gas()), self.now.gas()) else { return };
        let theta = o.wall_p.iter().zip(&o.layer).map(|(w, l)| (w.0, l.theta)).collect();
        // What the time allows on this grid, within reason: a separated flow can use several times what an attached one needs.
        let nz = o.field.nz as f64 / o.field.nr as f64 * 2. / 1.5 * nr as f64;
        let time = if self.compute.auto { self.compute.budget.seconds } else { 600. };
        let patience = (self.pace * self.compute.gpu_share * time / (nz * nz * nr as f64)).clamp(120., 800.) as u64;
        let returned = match &o.walls { Some(w) => w.circuits.iter().filter(|k| k.propellant).map(|k| k.dh * k.mdot).sum::<f64>() / o.mdot, None if spec.wall.regenerative && spec.wall.cooling.is_none() => o.heat / o.mdot, None => 0. };
        let t = Task { id: 0, spec: spec.clone(), nr, p_air: self.p_air(), share: self.compute.gpu_share, theta, wall_t: o.walls.as_ref().map_or(vec![], |w| w.sites.iter().map(|s| (s.z, s.t_hot)).collect()), returned, patience };
        if self.asked_chip.iter().any(|a| a.nr == t.nr && a.spec == t.spec && a.p_air == t.p_air) { return }
        // A new engine or altitude forgets what was asked before.
        self.asked_chip.retain(|a| a.spec == t.spec && a.p_air == t.p_air);
        self.asked_chip.push(t.clone());
        self.next_id += 1;
        let _ = self.chip.lock().unwrap().tx.send(Task { id: self.next_id, ..t });
    }

    /// The input to vary and its values, kept to what the engine on the controls has.
    pub fn vary_now(&mut self) -> Vary {
        let s = &self.now;
        if self.vary.as_ref().and_then(|v| s.input(&v.input)).is_none() { self.vary = s.input("expansion").or_else(|| s.input("field_t")).or_else(|| s.inputs().next()).and_then(|i| Vary::new(i, s, 11)); }
        self.vary.clone().unwrap()
    }
    /// Put a sweep around the engine on the controls onto the list of runs, and start it.
    pub fn sweep(&mut self) {
        let vary = self.vary_now();
        let name = format!("{}: {}", self.now.name(), self.now.input(&vary.input).unwrap().name.to_lowercase());
        let run = Run { name, engine: self.now.clone(), assume: self.assume.clone(), kind: Kind::Sweep { vary, band: self.vary_band }, effort: Effort::Quick, machine: Machine::ThisMac, cores: 0 };
        if let Some(id) = self.start(run) { self.varied = Some(id); }
    }
    /// Put a run on the list and start it.
    fn start(&mut self, run: Run) -> Option<String> {
        if let Err(e) = run.engine.check().and_then(|_| run.check()) { self.complain(format!("This cannot be run: {e}.")); return None }
        let r = Record::new(run);
        let id = r.id.clone();
        self.desk.shelf.add(r);
        self.desk.shelf.proceed(&id);
        Some(id)
    }
    /// The same, and go and watch it.
    pub fn launch(&mut self, run: Run) { if let Some(id) = self.start(run) { self.desk.choose(&id); (self.desk.on, self.dirty) = (true, true); } }
    /// Go to another family of engines: to the one used there last, or that family's example.
    pub fn family(&mut self, f: Family) {
        if self.now.family() == f { return }
        self.families.retain(|c| c.0.family() != self.now.family());
        self.families.push((self.now.clone(), self.assume.clone()));
        let (c, a) = self.families.iter().find(|c| c.0.family() == f).cloned().unwrap_or_else(|| (if f == Family::Gas { start() } else { f.example() }, Assumptions::default()));
        self.put_on(c, a);
    }
    /// Set the present engine aside to compare with.
    pub fn pin(&mut self) { if let Some(g) = self.got.as_ref().filter(|g| self.current(g)) { self.pinned = Some(Pinned { case: g.case.clone(), assume: g.assume.clone(), found: g.found.clone(), full: g.full.clone() }); self.weigh(); } }
    /// The present engine against the pinned one, once both have their error bands.
    fn weigh(&mut self) { self.versus = match (&self.pinned, &self.got) { (Some(p), Some(g)) => match (&g.full, &p.full) { (Some(a), Some(b)) if a.engine != b.engine || a.assume != b.assume => compare(a, b, None).ok(), _ => None }, _ => None }; }
    /// Bring the pinned engine back to the controls, and pin the present one instead.
    pub fn swap(&mut self) { if let Some(p) = self.pinned.take() { self.pin(); let (f, s) = (self.doc.file.clone(), self.doc.saved.clone()); self.put_on(p.case, p.assume); (self.doc.file, self.doc.saved) = (f, s); } }

    /// Collect finished work and start what is missing.
    pub fn tick(&mut self) {
        self.answered();
        if self.desk.tick() { self.dirty = true; }
        // The resolved flow.
        let shared = self.chip.lock().unwrap().shared.clone();
        {
            let mut sh = shared.lock().unwrap();
            if let Some(d) = sh.done.take() {
                if d.id == self.next_id { (self.fine, self.fine_for, self.dirty) = (Some(d), self.asked_chip.last().map(|a| Case::Gas(a.spec.clone())), true); }
            }
            self.progress = sh.progress.filter(|p| p.0 == self.next_id).map(|p| p.1);
            (self.trouble, self.chip_name, self.pace) = (sh.trouble.clone(), sh.chip.clone(), sh.pace);
        }
        // The quick steady answer.
        let done = self.job.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
        if let Some(r) = done {
            self.job = None;
            match r {
                Ok(mut s) => {
                    self.pilot = Some(s.out.seconds / work(self.looking));
                    self.slow = s.out.seconds * work(LOOK) / work(self.looking);
                    s.rough = self.looking < LOOK;
                    // Only the altitude changed: the numbers in vacuum and at sea level, and their bands, still stand.
                    if let Some(old) = self.got.take().filter(|o| o.case == s.case && o.assume == s.assume && o.full.is_some()) { (s.found, s.full, s.old) = (old.found, old.full, old.old); }
                    // A finished answer from before stands until there is a new one, or for good if this version worked it out.
                    if let Some((a, same)) = self.kept.take_if(|k| k.0.engine == s.case && k.0.assume == s.assume) {
                        s.found = case::found(&s.out, Some(&a));
                        (s.full, s.old) = (Some(a), !same);
                        if same { self.band_for = Some((s.case.clone(), s.assume.clone(), self.compute)); }
                    }
                    (self.got, self.error, self.dirty) = (Some(s), None, true);
                    self.weigh();
                }
                Err(e) if e == "stopped" => {}
                // Not asked again: the rougher look stands, with what went wrong beside it.
                Err(e) => { self.error = Some(e); if let Some(g) = &mut self.got { g.rough = false; } }
            }
        }
        let felt = self.felt();
        let asked = self.sent.as_ref().is_some_and(|s| s.0 == self.now && s.1 == self.assume && s.2 == felt);
        // An engine that takes long gets a rougher look while it is being changed, and the usual one as soon as it is left alone. That one
        // is called off when the changes go on, since there is an answer already.
        let again = asked && self.got.as_ref().is_some_and(|g| g.rough && self.current(g));
        if self.job.is_some() && !asked && self.looking == LOOK && self.got.as_ref().is_some_and(|g| g.rough) { self.halt.store(true, Ordering::Relaxed); }
        if self.job.is_none() && (!asked || again) {
            // How long a kind of engine takes is not known before its first look.
            let new = self.got.as_ref().is_none_or(|g| g.case.family() != self.now.family());
            self.looking = if (new || self.slow > 0.7) && !again { ROUGH } else { LOOK };
            self.halt = Box::leak(Box::new(AtomicBool::new(false)));
            let (nr, halt) = (self.looking, self.halt);
            let (tx, rx) = mpsc::channel();
            let (c, assume) = (self.now.clone(), self.assume.clone());
            self.sent = Some((c.clone(), assume.clone(), felt));
            std::thread::spawn(move || {
                let _ = tx.send(case::quick(&c, &assume, air_for(felt), nr, Some(halt)).map(|o| Solved { rough: false, found: case::found(&o, None), frame: Frame::of(&o, felt), out: o, full: None, old: false, burn: c.gas().and_then(|s| s.burn()), felt, case: c, assume }));
            });
            (self.job, self.moved) = (Some(Mutex::new(rx)), Instant::now());
        }
        // Once the shape has been left alone, spend the budget on it.
        let done = self.band.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
        if let Some((i, assume, r)) = done {
            self.band = None;
            match (&mut self.got, r) {
                (Some(s), Ok((a, o))) if s.case == i && s.assume == assume => {
                    // A plug nozzle's picture stays the quick one unless this run knows the altitude on show.
                    if let Some(o) = o.filter(|o| o.gas().is_none_or(|o| !o.feels_air() || o.outside.iter().any(|q| (q.0 - s.felt).abs() < 1.))) { (s.frame, s.out) = (Frame::of(&o, s.felt), o); }
                    s.found = case::found(&s.out, Some(&a));
                    (s.full, s.old, self.band_error, self.dirty) = (Some(a), false, None, true);
                    self.weigh();
                }
                (_, Err(e)) if i == self.now && e != "stopped" => self.band_error = Some(e),
                _ => {}
            }
        }
        let want = (&self.now, &self.assume, self.compute);
        let same_job = |w: &(Case, Assumptions, Compute)| w.0 == *want.0 && w.1 == *want.1 && same(&w.2, &want.2);
        let ready = self.got.as_ref().is_some_and(|s| self.current(s) && !s.rough) && self.job.is_none();
        let settled = self.moved.elapsed().as_secs_f64();
        // A solve for an engine or a budget no longer wanted gives up its cores.
        if self.band.is_some() && self.band_for.as_ref().is_some_and(|w| !same_job(w)) { self.stop.store(true, Ordering::Relaxed); }
        if ready && self.band.is_none() && !self.band_for.as_ref().is_some_and(same_job) && settled > 1.2 {
            let p = if self.compute.auto { plan(&self.compute.budget, self.pilot.unwrap_or(1e-3), pairs(&self.now, &self.assume)) } else { self.compute.manual };
            let (tx, rx) = mpsc::channel();
            let (i, assume, c) = (self.now.clone(), self.assume.clone(), self.compute);
            // One small flag per solve, never freed, so that an old solve cannot hear a new one's.
            self.stop = Box::leak(Box::new(AtomicBool::new(false)));
            let stop = self.stop;
            self.band_for = Some((i.clone(), assume.clone(), c));
            let away = c.away;
            std::thread::spawn(move || {
                let r = if away { crate::remote::solve(&Request { engine: i.clone(), assume: assume.clone(), budget: c.budget, plan: (!c.auto).then_some(c.manual) }, stop).map(|a| (a, None)) } else { std::panic::catch_unwind(|| assess_as(&i, &assume, &p, Watch { stop: Some(stop), tell: None })).unwrap_or_else(|_| Err("outside what the gas model covers".into())).map(|(a, o)| (a, Some(o))) };
                let _ = tx.send((i, assume, r));
            });
            (self.band, self.plan, self.band_error) = (Some(Mutex::new(rx)), (!away || !c.auto).then_some(p), None);
        }
        if ready && self.resolves() && settled > 0.8 {
            // First a coarse resolved flow within seconds, then the one the budget allows.
            let full = self.fine_nr();
            let have = self.fine.as_ref().filter(|f| self.fine_for.as_ref() == Some(&self.now) && f.p_air == self.p_air()).map_or(0, |f| f.nr);
            if full >= 48 && have == 0 { self.ask_chip(48.min(full)); } else if full > have && have > 0 { self.ask_chip(full); }
        }
    }
    /// The outside pressure the engine's inside feels: a plug nozzle's jet is shaped by it, a full bell's is not.
    pub fn felt(&self) -> f64 { if self.now.gas().is_some_and(|s| matches!(s.shape.nozzle, NozzleSpec::Spike { .. })) { self.p_air() } else { 0. } }
    pub fn touch(&mut self) { self.moved = Instant::now(); }
    /// Whether nothing is being refined any more.
    pub fn quiet(&self) -> bool { self.job.is_none() && self.band.is_none() && self.band_for.is_some() }
    /// Whether every answer for the engine on the controls is in.
    pub fn done(&self) -> bool { self.got.as_ref().is_some_and(|s| s.full.is_some() && self.current(s)) && (self.fine_now().is_some() || !self.resolves()) }
    /// Whether at least the quick answer is for the engine on the controls.
    pub fn fresh_answer(&self) -> bool { self.got.as_ref().is_some_and(|s| self.current(s) && !s.rough) }
    /// Whether there is any answer for it, a rougher one included.
    pub fn any_answer(&self) -> bool { self.got.as_ref().is_some_and(|s| self.current(s)) }
    /// The resolved answer, if it is for the engine and altitude on show.
    pub fn fine_now(&self) -> Option<&Resolved> { self.fine.as_ref().filter(|f| self.resolves() && self.fine_for.as_ref() == Some(&self.now) && f.p_air == self.p_air()) }
    /// Thrust [N] and specific impulse [s] at the altitude on show. Attached: the steady solver's thrust less the air's push. Separated: only
    /// the resolved flow knows.
    pub fn here(&self) -> Option<(f64, f64)> {
        let (s, p) = (self.got.as_ref()?, self.p_air());
        let o = s.out.gas()?;
        if p <= 1. { return None }
        let of = |k: &str| s.found.iter().find(|f| f.key == k).map(|f| f.value);
        let (thrust, flow) = (of("thrust_vac")? * 1e3, of("mdot")?);
        let attached = o.feels_air() || o.wall_p.last().is_some_and(|w| w.1 > 0.35 * p);
        let f = match self.fine_now() {
            Some(r) if r.settled && (r.leaves.is_some() || !attached) => (r.thrust - p * o.exit_area) * o.kinetic_factor,
            r if attached && r.is_none_or(|r| !r.settled || r.leaves.is_none()) && (!o.feels_air() || (s.felt - p).abs() < 1.) => thrust - o.thrust_vac + o.thrust_at(p),
            _ => return None,
        };
        Some((f, f / flow / crucible::G0))
    }
    /// Everything to know before using the numbers on show, worst first.
    pub fn notes(&self) -> Vec<Note> {
        let Some(s) = &self.got else { return vec![] };
        let mut n = vec![];
        let mut say = |weight, t: String| n.push(Note { weight, text: t });
        if let Some(t) = &self.band_error { say(Weight::Wrong, format!("No error band: {t}. The numbers are the quick look's.")); }
        if !self.assume.is_best() { say(Weight::Wrong, format!("Simplified on purpose ({}). This shows what those assumptions do, not what the engine would do.", self.assume.simplified(&self.now).join("; "))); }
        let p = self.p_air();
        if let Some(o) = s.out.gas() { match self.fine_now() {
            Some(r) if r.settled => {
                if let Some(e) = r.leaves { say(Weight::Wrong, format!("At this altitude the flow leaves the wall at area ratio {e:.1}; outside air fills the rest of the nozzle. In hot tests it left about 11% earlier than this solver says.")); }
                if r.wander > 2e-3 { say(Weight::Aside, format!("The separated flow sways: its thrust moves by {:.1}% either way.", 100. * r.wander)); }
                let edge = o.wall_p.last().map_or(1., |w| w.1) / p.max(1e-9);
                if r.leaves.is_none() && edge < 0.35 { say(Weight::Untested, format!("On the edge of separating: the wall pressure at the exit is {edge:.2} of the outside pressure. Tested nozzles let go at 0.28 to 0.35, and this solver ran about 11% late on hot ones, so do not rely on this nozzle staying full.")); }
                let isp = r.thrust / r.flow / crucible::G0;
                if r.leaves.is_none() { say(Weight::Aside, format!("Cross-check: the resolved flow alone gives {isp:.1} s before {} and chemistry losses; the same from the steady solver is {:.1} s.", if s.burn.is_some() { "evaporation" } else { "burning" }, o.isp_vac / o.kinetic_factor * s.burn.as_ref().map_or(1., |b| b.isp_efficiency[0] / b.vaporization_efficiency))); }
                if s.burn.is_some() { say(Weight::Aside, "Uneven mixing is drawn as rings, fuel-rich in the middle. A real injector scatters it in small streaks, so read the size of the unevenness from the picture, not its place.".into()); }
            }
            Some(_) => {
                say(Weight::Untested, "The picture had not settled when the resolved flow was stopped, so do not read values off it.".into());
                if !o.feels_air() && o.wall_p.last().is_some_and(|w| w.1 <= 0.35 * p) { say(Weight::Wrong, "The flow would leave the wall at this altitude. The resolved flow did not settle, so where it leaves and the thrust here are not known.".into()); }
            }
            None if !o.feels_air() && o.wall_p.last().is_some_and(|w| w.1 <= 0.35 * p) => say(Weight::Wrong, if self.resolves() { "The flow would leave the wall at this altitude. The resolved flow is working out where.".into() } else { "The flow would leave the wall at this altitude, which only the resolved flow of the full physics can work out.".into() }),
            _ => {}
        } }
        if let Some(t) = &self.trouble { if self.resolves() { say(Weight::Aside, t.clone()); } }
        // The altitude slider says more about sea level than the general note does; the simplifications stand above.
        n.extend(s.full.as_ref().map_or(&s.out.notes, |a| &a.notes).iter().filter(|n| !n.text.starts_with("At sea level the flow would separate") && !n.text.contains("simplified on purpose")).map(|n| Note { text: crate::panels::capital(&n.text), ..n.clone() }));
        n.sort_by_key(|n| n.weight);
        n
    }
}
/// Outside pressures to solve a plug nozzle at: sea level always, for its numbers, and the one on show.
fn air_for(felt: f64) -> [f64; 4] { [101_325., if felt > 1. && (felt - 101_325.).abs() > 1. { felt } else { 0. }, 0., 0.] }
/// Whether two compute settings lead to the same steady run (the live ones do not matter).
fn same(a: &Compute, b: &Compute) -> bool { a.auto == b.auto && a.away == b.away && if a.auto { a.budget == b.budget } else { a.manual == b.manual } }
