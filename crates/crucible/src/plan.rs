//! Spending a compute budget: from how long, on how many cores, to which grids and how many error runs.
//! A short pilot on the engine itself measures its cost, so the plan holds on any machine and for any shape.
use crate::case::{Assumptions, Case, End, Solve};
use serde::{Deserialize, Serialize};

/// What the user is willing to spend.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Budget {
    pub seconds: f64,
    pub cores: usize,
}
/// How it is spent. Every field can also be set by hand.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Plan {
    /// Cells across for the central answer; it is also solved on half as many to measure the grid's error.
    pub nr: usize,
    /// Cells across for the runs that measure each source of uncertainty (0 leaves them out).
    pub band_nr: usize,
    pub cores: usize,
    /// Expected time [s].
    pub seconds: f64,
}

const GRIDS: [usize; 15] = [8, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256];
/// Work grows with the number of cells, the square of the cells across, and somewhat with the steps they take to settle. Measured from 12 to 96
/// cells: 224 times for a hydrogen-oxygen bell, 412 for a nuclear engine that settles badly on fine grids, against 64 by cells alone.
pub fn work(nr: usize) -> f64 {
    (nr as f64).powf(2.6)
}
/// Longest-job-first time on `cores` for jobs of the given single-core lengths; the largest may split over spare cores.
fn wall(mut jobs: Vec<f64>, cores: usize) -> f64 {
    jobs.sort_by(|a, b| b.total_cmp(a));
    let mut load = vec![0f64; cores.max(1)];
    for j in jobs {
        let k = (0..load.len()).min_by(|a, b| load[*a].total_cmp(&load[*b])).unwrap();
        load[k] += j;
    }
    load.into_iter().fold(0., f64::max)
}

/// The finest grids that fit: the central answer gets the finest one, and the error runs get at least half its resolution when
/// they can. `pilot` is the single-core cost per unit of work, `pairs` the number of uncertain things.
pub fn plan(b: &Budget, pilot: f64, pairs: usize) -> Plan {
    let mut best = Plan { nr: 8, band_nr: 0, cores: b.cores, seconds: pilot * (work(8) + work(4)) };
    for nr in GRIDS {
        for band_nr in [0].into_iter().chain(GRIDS.into_iter().filter(|m| *m <= nr && *m <= 48)) {
            let mut jobs = vec![pilot * work(nr), pilot * work(nr / 2)];
            if band_nr > 0 && pairs > 0 {
                jobs.extend(vec![pilot * work(band_nr); 2 * pairs + 1]);
            }
            let seconds = wall(jobs, b.cores);
            if seconds > b.seconds { continue }
            // Error bands first (from 12 across), then a central grid good to about 0.01%, then finer bands, then the finest grid.
            let score = |p: &Plan| (p.band_nr.min(12), p.nr.min(64), p.band_nr, p.nr);
            let p = Plan { nr, band_nr, cores: b.cores, seconds };
            if score(&p) > score(&best) { best = p }
        }
    }
    best
}
/// A question for another computer: this engine, and either a budget to spend as well as possible or a plan set by hand.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Request {
    #[serde(alias = "spec")]
    pub engine: Case,
    #[serde(default, skip_serializing_if = "Assumptions::is_best")]
    pub assume: Assumptions,
    pub budget: Budget,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plan: Option<Plan>,
}
/// Single-core seconds per unit of work for this engine, measured at 12 cells across.
pub fn pilot(case: &Case, a: &Assumptions) -> f64 { case.solve(a, &Solve { nr: 12, ..Default::default() }).seconds / work(12) }
/// Pairs of error runs this engine's band takes.
pub fn pairs(case: &Case, a: &Assumptions) -> usize { case.causes(a).iter().flat_map(|c| &c.ends).filter(|e| !matches!(e, End::Model(k, _) if case.derived(k))).count().div_ceil(2) }

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn more_time_never_buys_less() {
        let mut last = 0;
        for s in [1., 5., 20., 60., 300., 3600.] {
            let p = plan(&Budget { seconds: s, cores: 8 }, 1e-3, 5);
            println!("{s} s: {p:?}");
            assert!(p.nr >= last && p.seconds <= s);
            last = p.nr;
        }
        assert!(last >= 64);
    }
}
