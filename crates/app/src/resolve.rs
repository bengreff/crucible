//! The resolved flow: friction, turbulence, mixing and separation computed cell by cell on the graphics chip until the engine
//! has settled. It runs behind the window with the share of the chip it is given and reports only finished answers.
use crate::view::{Frame, Net};
use crucible::spec::Spec;
use crucible_live::{settle::{engine, leaves, Want}, Gpu};
use std::{sync::{mpsc, Arc, Mutex}, thread, time::Instant};

#[derive(Clone, PartialEq, Debug)]
pub struct Task {
    pub id: u64,
    pub spec: Spec,
    pub nr: usize,
    pub p_air: f64,
    pub share: f64,
    /// Momentum thickness of the wall layer against z, from the quick solver.
    pub theta: Vec<(f64, f64)>,
    /// Wall temperature along the engine.
    pub wall_t: Vec<(f64, f64)>,
    /// Heat the coolant returns, per kilogram of propellant [J/kg].
    pub returned: f64,
    /// Steps the finest grid may take, in planes.
    pub patience: u64,
}
#[derive(Clone, Debug)]
pub struct Resolved {
    pub id: u64,
    pub nr: usize,
    pub p_air: f64,
    pub frame: Frame,
    /// Vacuum thrust and mass flow, averaged over the last stretch, and how far the thrust still wandered in it.
    pub thrust: f64,
    pub flow: f64,
    pub wander: f64,
    /// Whether it came to rest with as much gas leaving as entering. If not, its numbers must not be used.
    pub settled: bool,
    /// Area ratio where the flow leaves the wall.
    pub leaves: Option<f64>,
}
#[derive(Default)]
pub struct Shared { pub done: Option<Resolved>, pub progress: Option<(u64, f32)>, pub trouble: Option<String>, pub chip: String, pub pace: f64 }
pub struct Chip { pub tx: mpsc::Sender<Task>, pub shared: Arc<Mutex<Shared>> }

impl Chip {
    pub fn start() -> Self {
        let (tx, rx) = mpsc::channel();
        let shared = Arc::new(Mutex::new(Shared { pace: 5e7, ..Default::default() }));
        let s = shared.clone();
        thread::spawn(move || work(rx, s));
        Self { tx, shared }
    }
}
/// Cell-steps to settle an engine: sixty times over its planes on the finest grid, and a sixth more on the coarser ones.
pub fn work_for(planes_per_ring: f64, nr: usize) -> f64 {
    let nz = planes_per_ring * nr as f64;
    70. * nz * nz * nr as f64
}
fn work(rx: mpsc::Receiver<Task>, shared: Arc<Mutex<Shared>>) {
    let gpu = match Gpu::open() {
        Ok(g) => { shared.lock().unwrap().chip = g.name.clone(); g }
        Err(e) => { shared.lock().unwrap().trouble = Some(e); return }
    };
    let mut next: Option<Task> = None;
    loop {
        let Some(mut t) = next.take().or_else(|| rx.recv().ok()) else { return };
        while let Ok(n) = rx.try_recv() { t = n; }
        let clock = Instant::now();
        let want = Want { nr: t.nr, p_air: t.p_air, theta: t.theta.clone(), wall_t: t.wall_t.clone(), returned: t.returned, patience: t.patience };
        let made = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| engine(&gpu, &t.spec, &want, &mut |part, took| {
            if let Ok(n) = rx.try_recv() { next = Some(n); return false }
            if t.share < 0.98 { thread::sleep(took.mul_f64((1. - t.share) / t.share)); }
            shared.lock().unwrap().progress = Some((t.id, part));
            true
        })));
        let mut sh = shared.lock().unwrap();
        sh.progress = None;
        let r = match made {
            Ok(Ok(Some(r))) => r,
            Ok(Ok(None)) => continue,
            Ok(Err(e)) => { sh.trouble = Some(format!("The resolved flow failed: {e}. The quick solver's answer stands.")); continue }
            Err(_) => { sh.trouble = Some("This engine could not be set up for the resolved flow.".into()); continue }
        };
        let net = Arc::new(Net { z: r.live.grid.z.clone(), rw: r.live.grid.rw.clone(), s: r.live.s.clone() });
        sh.pace = r.work / clock.elapsed().as_secs_f64() / t.share;
        sh.trouble = (!r.settled).then(|| format!("The resolved flow has not settled ({:.1}% of the gas is unaccounted for, thrust swaying by {:.1}%), so no number is taken from it. Give it more time under Compute.", 100. * r.balance().abs(), 100. * r.wander));
        sh.done = Some(Resolved { id: t.id, nr: t.nr, p_air: t.p_air, thrust: r.thrust, flow: r.flow, wander: r.wander, settled: r.settled, leaves: leaves(&r.live.case.contour, &r.wall_p), frame: Frame { net, cells: Arc::new(r.last.cells) } });
    }
}
