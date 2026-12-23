//! Run an engine until it has truly settled: coarse grids first, each handing its flow to the next, and no answer counts as
//! settled unless as much gas leaves as enters. The flow is looked at after fixed numbers of steps, so a busy machine takes longer but
//! arrives at the same answer.
use crate::{case::Setup, *};
use crucible::spec::Spec;

pub struct Want {
    pub nr: usize,
    pub p_air: f64,
    /// Momentum thickness of the wall layer against z, for the grid at the wall.
    pub theta: Vec<(f64, f64)>,
    pub wall_t: Vec<(f64, f64)>,
    /// Heat the coolant brings back to the injector, per kilogram of propellant [J/kg].
    pub returned: f64,
    /// Steps the finest grid may take, in planes; `PATIENCE` unless there is time for more.
    pub patience: u64,
}
pub struct Settled {
    pub live: Live,
    pub last: Snapshot,
    /// Vacuum thrust, mass flow out, mass flow fed in and face pressure, averaged over the last stretch.
    pub thrust: f64,
    pub flow: f64,
    pub fed: f64,
    pub face: f64,
    /// Half the range the thrust moved over in that stretch, as a share of it.
    pub wander: f64,
    pub settled: bool,
    pub wall_p: Vec<(f64, f64)>,
    /// Heat into the wall [W], from the energy that does not reach the exit.
    pub heat: f64,
    /// Cell-steps spent, for judging the chip's pace.
    pub work: f64,
}
impl Settled {
    /// Gas leaving over gas fed, less one.
    pub fn balance(&self) -> f64 { self.flow / self.fed - 1. }
}
/// Halve the grid down to about 24 cells across.
pub fn levels(nr: usize) -> Vec<usize> {
    let mut v = vec![nr];
    while v[0] >= 48 { v.insert(0, v[0] / 2); }
    v
}
/// Steps the finest grid may take, in planes, when nothing else is asked for. Attached flows need about 60, separated ones up to several hundred.
pub const PATIENCE: u64 = 120;

/// `build` makes the case on a grid of the given fineness; `watch` hears the progress and stops the run by returning false.
pub fn run(build: &mut dyn FnMut(usize) -> Live, nr: usize, patience: u64, watch: &mut dyn FnMut(f32, Duration) -> bool) -> Result<Option<Settled>, String> {
    let all = levels(nr);
    let cost: Vec<f64> = all.iter().map(|n| (*n as f64).powi(3)).collect();
    let total: f64 = cost.iter().sum();
    let (mut done, mut work) = (0., 0.);
    let mut before: Option<(Live, Snapshot)> = None;
    for (k, n) in all.iter().enumerate() {
        let finest = k + 1 == all.len();
        let mut l = build(*n);
        if let Some((old, q)) = &before { l.carry(old, q); }
        let nz = l.grid.nz as u64;
        let every = 2 * nz;
        let mut look = every;
        let mut seen: Vec<[f64; 4]> = vec![];
        let mut walls: Vec<Vec<(f64, f64)>> = vec![];
        loop {
            let (_, took) = l.advance_to(look);
            let part = (l.steps as f64 / (60 * nz) as f64).min(0.98);
            if !watch(((done + part * cost[k]) / total) as f32, took) { return Ok(None) }
            if l.steps < look { continue }
            look += every;
            let q = l.read();
            if !l.healthy(&q) { return Err(format!("the flow broke down on {n} cells across after {} steps", l.steps)) }
            let (f, m, pc) = l.sums(&q);
            seen.push([f, m, pc, l.fed(&q)]);
            walls.push(l.wall_pressure(&q));
            let calm = |count: usize, tol: f64| seen.len() >= count && (0..3).all(|c| { let (a, b) = seen[seen.len() - count..].iter().fold((f64::MAX, f64::MIN), |(a, b), s| (a.min(s[c]), b.max(s[c]))); b - a < tol * b.abs() });
            let s = seen[seen.len() - 1];
            let even = (s[1] / s[3] - 1.).abs();
            let quiet = if finest { calm(8, 5e-4) && even < 3e-3 } else { calm(5, 2e-3) && even < 1e-2 };
            if !quiet && l.steps < (if finest { patience } else { patience * 2 / 3 }) * nz { continue }
            if !finest { work += l.steps as f64 * l.cells() as f64; before = Some((l, q)); break }
            // A flow that has come to rest needs a short average; one that sways, the last half of its run.
            let window = if quiet { 12 } else { (seen.len() / 2).max(12) }.min(seen.len());
            let t = &seen[seen.len() - window..];
            let mean = |c: usize| t.iter().map(|s| s[c]).sum::<f64>() / t.len() as f64;
            let (a, b) = t.iter().fold((f64::MAX, f64::MIN), |(a, b), s| (a.min(s[0]), b.max(s[0])));
            let w = &walls[walls.len() - window..];
            let wall_p = (0..w[0].len()).map(|i| (w[0][i].0, w.iter().map(|v| v[i].1).sum::<f64>() / w.len() as f64)).collect();
            let (thrust, flow, fed) = (mean(0), mean(1), mean(3));
            let heat = l.lost(&q);
            let wander = 0.5 * (b - a) / thrust.abs();
            // A separated flow may keep swaying. It has settled if its mean conserves mass, the two halves of the stretch agree, and it
            // sways little.
            let half = |c: usize| { let (a, b) = t.split_at(t.len() / 2); let m = |v: &[[f64; 4]]| v.iter().map(|s| s[c]).sum::<f64>() / v.len() as f64; (m(b) / m(a) - 1.).abs() };
            let settled = (flow / fed - 1.).abs() < 5e-3 && half(0) < 5e-3 && half(1) < 1e-2 && wander < 3e-2;
            // A separated flow now and then swings wide, and which run catches such a swing at its end is chance. It gets as long again to calm down.
            if !settled && l.steps < 2 * patience * nz { continue }
            work += l.steps as f64 * l.cells() as f64;
            return Ok(Some(Settled { live: l, last: q, thrust, flow, fed, face: mean(2), wander, settled, wall_p, heat, work }))
        }
        done += cost[k];
    }
    unreachable!()
}

/// An engine from its specification.
pub fn engine(gpu: &Arc<Gpu>, spec: &Spec, w: &Want, watch: &mut dyn FnMut(f32, Duration) -> bool) -> Result<Option<Settled>, String> {
    let s = Setup::new(spec);
    // The wall cell is a quarter of the layer's momentum thickness where that is hardest to reach.
    let thin = w.theta.iter().filter(|q| q.0 > 0.).map(|q| 0.25 * q.1 / s.case.contour.radius(q.0)).fold(f64::MAX, f64::min);
    let from = s.detached_from(w.p_air);
    run(&mut |n| {
        let mut c = s.case.clone();
        if !w.wall_t.is_empty() { c.wall_t = w.wall_t.clone(); }
        for r in &mut c.rings { r.h += w.returned; }
        c.wall_cell = if thin < 1. { (thin * n as f64).clamp(0.02, 0.9) } else { 0.2 };
        (c.nr, c.p_air, c.local_time, c.ramp, c.start, c.air_from) = (n, w.p_air.max(20.), true, 0., Start::Running, from);
        s.start(gpu.clone(), c)
    }, w.nr, w.patience, watch)
}

/// Where the flow leaves the wall, as an area ratio: the lowest wall pressure before it has climbed by a third. A rise within
/// the last few hundredths of the nozzle is the lip's own and does not count.
pub fn leaves(contour: &Contour, wall: &[(f64, f64)]) -> Option<f64> {
    let rt = contour.throat().1;
    let mut low = (0., f64::MAX);
    for (z, p) in wall.iter().filter(|q| q.0 > 0.5 * rt) {
        if *p < low.1 { low = (*z, *p); }
        if *p > 1.35 * low.1 {
            let e = (contour.radius(low.0) / rt).powi(2);
            return (e < 0.95 * contour.expansion()).then_some(e)
        }
    }
    None
}
