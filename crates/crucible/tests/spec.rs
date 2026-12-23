//! The input format people write, and the band built on it.
use crucible::{assess::*, case::*, contour::*, engine::*, gas::{ledger, numbers}, spec::*};
use std::path::Path;

fn example(name: &str) -> Spec {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../engines").join(name);
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

#[test]
fn files_round_trip_and_reject_typos() {
    for name in ["hydrogen-oxygen.json", "nuclear-thermal.json"] {
        let s = example(name);
        let again: Spec = serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert_eq!(s, again);
    }
    let text = serde_json::to_string(&example("hydrogen-oxygen.json")).unwrap();
    assert!(serde_json::from_str::<Spec>(&text.replace("pressure_mpa\":7", "presure_mpa\":7")).is_err(), "a misspelled input must not pass silently");
    assert!(Case::from(example("nuclear-thermal.json")).shifted("mixture_ratio", 0.1).is_err());
}

/// The mixing loss takes exactly its share: Isp scales with it, jet efficiency with its square, and the ledger still closes.
#[test]
fn mixing_loss_is_booked_once() {
    let s = example("hydrogen-oxygen.json");
    let o = run(&s.engine(), &Settings { nr: 8, ..Default::default() });
    let (a, b) = (numbers(&o, 1.), numbers(&o, 0.97));
    assert!((b["isp_vac"] / a["isp_vac"] - 0.97).abs() < 1e-12);
    let l = ledger(&o, 0.97);
    assert!((l.eta() / o.ledger.eta() - 0.97 * 0.97).abs() < 1e-9, "{} {}", l.eta(), o.ledger.eta());
    assert!((l.residual - o.ledger.residual / 0.97).abs() < 1e-6 * l.available);
}

/// Every source of uncertainty is inside the total, and the central value sits inside the band.
#[test]
fn band_is_complete() {
    let s = example("hydrogen-oxygen.json");
    let (a, _) = assess(&s, 12).unwrap();
    let b = &a.bands["isp_vac"];
    assert_eq!(b.sources.len(), 7, "grid, mixing, friction, the two sums, chemistry and the two uncertain inputs");
    assert!(b.lo() < b.central && b.central < b.hi());
    let r = b.rss();
    assert!(r.0 >= b.lo() && r.1 <= b.hi());
}

/// Turning a bell into a drawn wall keeps its shape and its performance, so editing starts from where the bell was.
#[test]
fn drawn_wall_starts_as_the_bell() {
    let c = example("hydrogen-oxygen.json").chamber();
    let d = Chamber { nozzle: c.drawn(), ..c.clone() };
    let (a, b) = (c.contour(), d.contour());
    let gap = (0..=200).map(|k| a.exit().0 * k as f64 / 200.).map(|z| (a.radius(z) - b.radius(z)).abs() / c.rt).fold(0., f64::max);
    println!("largest gap {gap:.4} throat radii");
    assert!(gap < 0.03);
    assert!((a.exit().0 - b.exit().0).abs() < 1e-9 && (a.exit().1 - b.exit().1).abs() < 1e-9);
}

/// The class of burning follows from what the propellants are, not from whether they were stored cold.
#[test]
fn burning_class_ignores_storage() {
    let class = |ox: &str, fu: &str| {
        let s: crucible::spec::Spec = serde_json::from_str(&format!(r#"{{"name":"t","feed":{{"burned":{{"oxidizer":"{ox}","fuel":{{"{fu}":1.0}},"mixture_ratio":4.0}}}},"pressure_mpa":2.0,"shape":{{"throat_radius_mm":12,"contraction":4,"expansion":20,"nozzle":{{"rao_bell":{{"length":0.8}}}}}},"wall":{{"temperature_k":500,"regenerative":false}}}}"#)).unwrap();
        s.burning_range()
    };
    assert_eq!(class("O2", "H2"), class("O2(L)", "H2(L)"));
    assert_eq!(class("O2", "CH4"), class("O2(L)", "CH4(L)"));
    assert_ne!(class("O2(L)", "H2"), class("N2O4(L)", "CH6N2(L)"));
}

/// A solve no longer wanted must let go of the processor at once, whatever its budget.
#[test]
fn a_long_solve_can_be_stopped() {
    use std::{sync::atomic::{AtomicBool, Ordering}, time::{Duration, Instant}};
    let spec: crucible::spec::Spec = serde_json::from_str(include_str!("../../../engines/hydrogen-oxygen.json")).unwrap();
    let go = |nr, stop| { let t = Instant::now(); (assess_as(&(&spec).into(), &Assumptions::default(), &crucible::plan::Plan { nr, band_nr: 0, cores: 2, seconds: 0. }, Watch { stop, tell: None }), t.elapsed()) };
    // The gas tables are built first: they are shared, and take their time whoever asks. Then a small solve is the yardstick, so that a machine
    // busy with other things is held to its own pace.
    go(8, None).0.unwrap();
    let small = go(24, None).1;
    let stop: &'static AtomicBool = Box::leak(Box::new(AtomicBool::new(false)));
    std::thread::spawn(move || { std::thread::sleep(Duration::from_millis(800)); stop.store(true, Ordering::Relaxed); });
    let (r, took) = go(96, Some(stop));
    assert_eq!(r.err().as_deref(), Some("stopped"));
    // Left alone it would take some sixty times the small one.
    println!("small {small:.1?}, stopped after {took:.1?}");
    assert!(took < Duration::from_secs(1) + 5 * small, "took {took:?}, a small solve {small:?}");
}

/// A known bell measured at a few places and given back as points: the same wall and the same engine. With the reading error of a
/// traced drawing in the points, smoothing by that error still gives the engine back.
#[test]
fn a_bell_given_back_as_points() {
    let mut s = example("hydrogen-oxygen.json");
    s.shape.expansion = 40.;
    let set = Settings { nr: 16, kinetics: false, ..Default::default() };
    let (c, bell) = (s.chamber().contour(), run(&s.engine(), &set));
    let rt = c.throat().1;
    let end = c.exit().0 / rt;
    // From one place just past the throat's arc on, closer together near the throat.
    let clean: Vec<[f64; 2]> = (0..24).map(|k| 0.3 + (end - 0.3) * (k as f64 / 23.).powf(1.5)).map(|x| [x, c.radius(x * rt) / rt]).collect();
    // Scatter without a random generator: 0.004 throat radii RMS.
    let noisy: Vec<[f64; 2]> = clean.iter().enumerate().map(|(k, q)| [q[0], q[1] + 0.004 * 2f64.sqrt() * (2.4 * (k + 1) as f64).sin()]).collect();
    let mut whole: Vec<[f64; 2]> = (0..160).map(|k| (c.inlet().0 + (c.exit().0 - c.inlet().0) * k as f64 / 159.) / rt).chain([0.]).map(|x| [x, c.radius(x * rt) / rt]).collect();
    whole.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut miss = |what: &str, wall: Vec<[f64; 2]>, error: f64| {
        s.shape.nozzle = NozzleSpec::Points { wall, error };
        let d = s.chamber().contour();
        let gap = (0..=400).map(|k| c.exit().0 * k as f64 / 400.).map(|z| (c.radius(z) - d.radius(z)).abs() / rt).fold(0., f64::max);
        let o = run(&s.engine(), &set);
        assert!(o.converged && (d.expansion() / 40. - 1.).abs() < 1e-3 && (d.throat().1 / rt - 1.).abs() < 1e-6, "{what}: {} {}", d.expansion(), d.throat().1);
        let e = 100. * (o.isp_vac / bell.isp_vac - 1.);
        println!("{what}: widest gap {gap:.4} throat radii, Isp {e:+.3}%");
        (gap, e.abs())
    };
    let a = miss("clean", clean, 0.);
    let b = miss("0.004 scatter, smoothed", noisy, 0.004);
    let w = miss("chamber and nozzle", whole, 0.);
    assert!(a.0 < 0.01 && a.1 < 0.02);
    assert!(b.0 < 0.02 && b.1 < 0.05);
    assert!(w.0 < 0.01 && w.1 < 0.05);
    // The format refuses points out of order and radii below the throat's.
    for bad in ["[[0.5,1.2],[0.4,1.3],[1,1.5],[2,2]]", "[[0.5,0.6],[0.6,1.3],[1,1.5],[2,2]]", "[[0.5,1.2],[1,1.5]]"] {
        assert!(serde_json::from_str::<NozzleSpec>(&format!(r#"{{"points":{{"wall":{bad}}}}}"#)).is_err());
    }
}
