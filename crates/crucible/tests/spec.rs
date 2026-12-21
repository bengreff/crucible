//! The input format people write, and the band built on it.
use crucible::{assess::*, contour::*, engine::*, spec::*};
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
    assert!(example("nuclear-thermal.json").shifted("mixture_ratio", 0.1).is_err());
}

/// The mixing loss takes exactly its share: Isp scales with it, jet efficiency with its square, and the ledger still closes.
#[test]
fn mixing_loss_is_booked_once() {
    let s = example("hydrogen-oxygen.json");
    let o = run(&s.engine(), &Settings { nr: 8, ..Default::default() });
    let (a, b) = (numbers(&o, 1.), numbers(&o, 0.97));
    assert!((b[0] / a[0] - 0.97).abs() < 1e-12);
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
    assert_eq!(b.sources.len(), 6, "grid, mixing, friction, chemistry and the two uncertain inputs");
    assert!(b.lo() < b.central && b.central < b.hi());
    let r = b.rss();
    assert!(r.0 >= b.lo() && r.1 <= b.hi());
}

/// Turning a bell into a drawn wall keeps its shape and its performance, so editing starts from where the bell was.
#[test]
fn drawn_wall_starts_as_the_bell() {
    let c = example("hydrogen-oxygen.json").chamber();
    let d = Chamber { nozzle: c.drawn(), ..c };
    let (a, b) = (c.contour(), d.contour());
    let gap = (0..=200).map(|k| a.exit().0 * k as f64 / 200.).map(|z| (a.radius(z) - b.radius(z)).abs() / c.rt).fold(0., f64::max);
    println!("largest gap {gap:.4} throat radii");
    assert!(gap < 0.03);
    assert!((a.exit().0 - b.exit().0).abs() < 1e-9 && (a.exit().1 - b.exit().1).abs() < 1e-9);
}
