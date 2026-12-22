//! Incomplete burning from a described injector, and flow leaving the wall of an overexpanded nozzle.
use crate::{csv, firings::firings, json, num, Case, Point};
use crucible::injector::*;
use rayon::prelude::*;
use serde_json::Value;

pub fn cases() -> Vec<Case> {
    vec![
        Case { folder: "injector", title: "Injector and burning", source: "96 firings from six NASA reports (1959 to 1979), 2.5 to 60 cm chambers, 0.7 to 13 MPa; data/calibration/injector_firings.csv.", learned: &[("c* efficiency, fitted", "yes: its seven numbers"), ("c* efficiency of stubs", "yes: its seven numbers"), ("", "its form, not its numbers")], solve: |_| injectors() },
        Case { folder: "separation", title: "Where the flow leaves the wall", source: "Hunter, AIAA 98-3107 (1998), flat cold-air nozzle; JPL PR 4-103, nitric acid and aniline cones. Ours is the live solver's stored result, not solved again here.", learned: &[("", "faults in the solver were found here; no constant set")], solve: |_| separation() },
    ]
}
fn injectors() -> Vec<Point> {
    let all = firings();
    all.par_iter().filter(|c| !c.name.contains("CR2")).map(|c| {
        let ours = c.predict(&TUNED).0;
        let what = match (c.measured >= 90., c.held()) { (true, false) => "c* efficiency, fitted firings", (true, true) => "c* efficiency, firings left out of the fit", (false, _) => "c* efficiency of stubs that burn less than 90%" };
        let b = burn_with(&c.inj, &c.prop, &c.gas, c.pc, c.mdot, &c.contour, &TUNED, true);
        let k = ours / b.efficiency[0];
        Point::new(what, c.name.as_str(), "pt", c.measured, ours).within(b.efficiency[1] * k, b.efficiency[2] * k)
    }).collect()
}
/// The first place past the throat where the wall pressure stands 5% above the attached curve, which is the run at the highest pressure. In that
/// run itself, the place of its lowest wall pressure.
fn separation() -> Vec<Point> {
    let rows = csv("separation/measured.csv");
    [("cold", "cold.json", "x_over_xt", "p_over_p0", "npr"), ("hot", "hot.json", "area_ratio", "p_over_pc", "pc_psia")].into_iter().flat_map(|(test, file, kx, kp, ka)| {
        let d = json(&format!("separation/{file}"));
        let list = |r: &Value, k: &str| -> Vec<f64> { r[k].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect() };
        let runs: Vec<(f64, Vec<f64>, Vec<f64>)> = d.as_array().unwrap().iter().map(|r| (r[ka].as_f64().unwrap(), list(r, kx), list(r, kp))).collect();
        let full = runs.iter().max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        let start = (0..full.1.len()).min_by(|a, b| (full.1[*a] - 1.).abs().total_cmp(&(full.1[*b] - 1.).abs())).unwrap();
        rows.iter().filter(|r| r["test"] == test).filter_map(|r| {
            let asked = num(r, "pressure");
            let run = runs.iter().min_by(|a, b| (a.0 - asked).abs().total_cmp(&(b.0 - asked).abs())).unwrap();
            let ours = if std::ptr::eq(run, full) { full.1[(start..full.1.len()).min_by(|a, b| full.2[*a].total_cmp(&full.2[*b]))?] } else {
                let over = |i: usize| run.2[i] / full.2[i] - 1.05;
                let s = (start + 1..run.1.len()).find(|i| over(*i) > 0.)?;
                let t = -over(s - 1) / (over(s) - over(s - 1));
                run.1[s - 1] + t * (run.1[s] - run.1[s - 1])
            };
            let (what, at) = if test == "cold" { ("place of separation, cold air", format!("pressure ratio {asked}")) } else { ("area ratio of separation, hot cones", format!("{asked} psia")) };
            Some(Point::new(what, at, "", num(r, "separation"), ours))
        }).collect::<Vec<_>>()
    }).collect()
}
