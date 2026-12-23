//! Every engine family through the one format: files, checks, answers, bands and comparisons.
use crucible::{assess::*, case::*, compare::compare, ledger::*, plan::Plan};
const PLAN: Plan = Plan { nr: 16, band_nr: 16, cores: 4, seconds: 0. };

/// What is written is read back, and a file without a family is a gas engine.
#[test]
fn files_come_back() {
    for f in Family::ALL {
        let c = f.example();
        c.check().unwrap();
        let text = serde_json::to_string_pretty(&c).unwrap();
        assert_eq!(Case::read(&text).unwrap(), c);
        assert_eq!(serde_json::from_str::<Case>(&text).unwrap(), c);
    }
    assert_eq!(Case::read(include_str!("../../../engines/hydrogen-oxygen.json")).unwrap().family(), Family::Gas);
    assert!(Case::read(r#"{"family":"warp"}"#).unwrap_err().contains("warp"));
    assert!(serde_json::from_str::<Assumptions>(r#"{"flow":"three_dimensional"}"#).is_err());
}

/// Every input reads back what was set, stays inside its own suggested range, and moves nothing else.
#[test]
fn inputs_read_back() {
    let mut all: Vec<Case> = Family::ALL.map(|f| f.example()).into();
    all[0].gas_mut().unwrap().injector = Some(serde_json::from_str(r#"{"element":"shear_coax","elements":100}"#).unwrap());
    for c in all {
        let mut n = 0;
        for i in c.inputs() {
            let (a, b) = i.range(&c).unwrap();
            assert!(a < b && a >= i.limits.0 && b <= i.limits.1, "{}", i.key);
            let mut t = c.clone();
            i.set(&mut t, b);
            assert!((i.get(&t).unwrap() / b - 1.).abs() < 1e-9, "{}", i.key);
            for j in c.inputs().filter(|j| j.key != i.key) { assert!((j.get(&t).unwrap() / j.get(&c).unwrap() - 1.).abs() < 1e-9 || j.get(&c) == Some(0.), "{} moved {}", i.key, j.key); }
            n += 1;
        }
        println!("{}: {n} inputs", c.name());
        assert!(n >= 5);
    }
}

/// Every engine that comes with the program or stands behind a comparison with a measurement is a shape the checks let through.
#[test]
fn real_engines_pass_the_checks() {
    fn walk(d: &std::path::Path, found: &mut Vec<std::path::PathBuf>) { for f in std::fs::read_dir(d).unwrap().flatten().map(|f| f.path()) { if f.is_dir() { walk(&f, found) } else if f.extension().is_some_and(|e| e == "json") { found.push(f) } } }
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut files = vec![];
    for d in ["engines", "docs/validation"] { walk(&root.join(d), &mut files) }
    let mut n = 0;
    for f in files {
        let Ok(v) = serde_json::from_str::<serde_json::Value>(&std::fs::read_to_string(&f).unwrap()) else { continue };
        for v in v.as_array().cloned().unwrap_or_else(|| vec![v]) { if let Ok(c) = serde_json::from_value::<Case>(v) { if let Err(e) = c.check() { panic!("{}: {}: {e}", f.display(), c.name()) } n += 1; } }
    }
    println!("{n} engines");
    assert!(n >= 5);
}

/// The same numbers, to the last bit, on one core and on several: the answer must not depend on the computer.
#[test]
fn cores_do_not_matter() {
    let mut engines: Vec<Case> = ["hydrogen-oxygen", "aerospike"].iter().map(|n| Case::read(&std::fs::read_to_string(format!("{}/../../engines/{n}.json", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap()).collect();
    engines.push(Family::MagneticNozzle.example());
    for (c, nr) in engines.iter().zip([32, 24, 12]) {
        let on = |cores: usize| rayon::ThreadPoolBuilder::new().num_threads(cores).build().unwrap().install(|| { let o = c.solve(&Assumptions::default(), &Solve { nr, parallel: cores > 1, ..Default::default() }); (o.get("isp_vac").to_bits(), o.steps) });
        let one = on(1);
        println!("{}: {} s in {} steps", c.name(), f64::from_bits(one.0), one.1);
        assert_eq!([on(3), on(8)], [one; 2], "{}", c.name());
    }
}

/// The same numbers whatever was solved before: tables are shared between engines, so they must not carry traces of the one that asked first.
#[test]
fn earlier_engines_do_not_matter() {
    let solve = |input: &str, v: f64| {
        let mut e = Family::Gas.example();
        e.input(input).unwrap().set(&mut e, v);
        e.solve(&Assumptions::default(), &Solve { nr: 8, ..Default::default() }).get("isp_vac").to_bits()
    };
    let first = solve("expansion", 40.);
    // Enough other mixtures to push the shared tables out, then a neighbor that makes them anew. This one used to change the last digits, and
    // where a flow has two near-equal ways to come to rest, last digits decide.
    for k in 0..14 { solve("mixture_ratio", 3. + 0.1 * k as f64); }
    solve("expansion", 42.);
    assert_eq!(solve("expansion", 40.), first);
}

/// Numbers are shown as finely as they are known.
#[test]
fn numbers_are_rounded_to_what_is_known() {
    let r = rounded;
    assert_eq!([r(704678.44, 503563.), r(3.4012, 5.63), r(-0.0123, 0.05), r(18570.1, 1500.), r(0.3, 200.), r(1234.5, 0.)], ["700,000", "3.4", "-0.012", "18,600", "0", "1234.5"]);
    assert_eq!([plain(1e-6), plain(6.98e-4), plain(437.), plain(1.1541e7)], ["1e-6", "0.000698", "437", "1.154e7"]);
}

/// Mistakes are caught before a solver sees them, and named.
#[test]
fn mistakes_are_named() {
    let gas = |f: &dyn Fn(&mut crucible::spec::Spec)| { let mut c = Family::Gas.example(); f(c.gas_mut().unwrap()); c.check().unwrap_err() };
    use crucible::spec::*;
    let burned = |o: &str, f: &str, r: f64| Feed::Burned { oxidizer: o.into(), fuel: [(f.to_string(), 1.)].into(), mixture_ratio: r };
    assert!(gas(&|s| s.feed = burned("LOX", "CH4(L)", 3.4)).contains("did you mean \"O2(L)\""));
    assert!(gas(&|s| s.feed = burned("O2(L)", "CH4(L)", -1.)).contains("mixture ratio is -1"));
    assert!(gas(&|s| { s.uncertain.insert("mixture_ratio".into(), 50.); }).contains("give or take 50"));
    assert!(gas(&|s| s.shape.nozzle = NozzleSpec::Points { wall: vec![[0., 1.], [1., 1.5], [0.5, 2.], [3., 3.]], error: 0. }).contains("does not lie past"));
    assert!(gas(&|s| (s.shape.expansion, s.shape.nozzle) = (300., NozzleSpec::Bell { start_deg: 43.2, end_deg: 13.2, length: 1.357 })).contains("the straight line to its exit climbs at"));
    assert!(gas(&|s| s.shape.nozzle = NozzleSpec::Drawn { start_deg: 30., length: 0.8, radii: [2.7, 4., 3.2, 5.8] }).contains("narrows again"));
    assert!(gas(&|s| s.shape.contraction = 0.8).contains("contraction"));
    assert!(gas(&|s| s.shape.expansion = f64::NAN).contains("expansion"));
    assert!(gas(&|s| { s.uncertain.clear(); s.feed = Feed::Heated { gas: "H2".into(), temperature_k: 12_000. } }).contains("plasma"));
    let plasma = |f: &dyn Fn(&mut crucible::magnetic::Thruster)| { let mut t = crucible::magnetic::Thruster::default(); f(&mut t); t.check().unwrap_err() };
    assert!(plasma(&|t| t.gas = "Unobtainium".into()).contains("Unobtainium"));
    assert!(plasma(&|t| t.flow_g_s = 70.).contains("times the field's"));
    assert!(plasma(&|t| t.entrance_m = -0.1).contains("weaken"));
    let beam = |f: &dyn Fn(&mut crucible::beam::BeamedCore)| { let mut t = crucible::beam::BeamedCore::default(); f(&mut t); t.check().unwrap_err() };
    assert!(beam(&|t| t.birth = 2.).contains("place of annihilation"));
}

/// The books of every family close, and what the four stages keep multiplies to the efficiency.
#[test]
fn books_close() {
    for f in Family::ALL {
        let c = f.example();
        let a = c.solve(&Assumptions::default(), &Solve::default());
        assert!(a.converged);
        let l = &a.ledger;
        let k = l.kept();
        println!("{}: efficiency {:.4}, of the steerable part {:.4}, kept {k:.4?}, not accounted for {:+.1e}", c.name(), l.eta(), l.eta_steerable(), l.residual / l.available);
        assert!((l.residual / l.available).abs() < 1e-5, "{}", l.residual / l.available);
        assert!((k.iter().product::<f64>() - l.eta() - l.residual / l.available).abs() < 1e-9);
        let back: Ledger = serde_json::from_str(&serde_json::to_string(l).unwrap()).unwrap();
        assert!((back.losses() / l.losses() - 1.).abs() < 1e-12);
    }
}

/// Bands, and comparisons across families, need nothing of their own from a family.
#[test]
fn any_two_can_be_compared() {
    let of = |f: Family| assess_as(&f.example(), &Assumptions::default(), &PLAN, Watch::default()).unwrap().0;
    let (a, b) = (of(Family::Beam), of(Family::Gas));
    for x in [&a, &b] { let i = &x.bands["isp_vac"]; assert!(i.lo() < i.central && i.central < i.hi()); }
    let c = compare(&a, &b, None).unwrap();
    println!("{}", c.verdict("efficiency"));
    assert!(c.together.is_empty() || c.together.iter().all(|t| t.starts_with("grid")), "{:?}", c.together);
    assert!(c.notes.iter().any(|n| n.contains("different families")));
    let same = compare(&a, &a, None).unwrap();
    assert!(same.difference.values().all(|d| d.lo() == 0. && d.hi() == 0.));
}

/// Two shapes differ by no less than what tests of such pairs missed; one shape against itself, or in another gas, has no such miss.
#[test]
fn shapes_carry_the_miss_found_in_tests() {
    let of = |f: &dyn Fn(&mut crucible::spec::Spec)| { let mut c = Family::Gas.example(); f(c.gas_mut().unwrap()); assess_as(&c, &Assumptions::default(), &PLAN, Watch::default()).unwrap().0 };
    let (a, b, hot) = (of(&|_| {}), of(&|s| s.shape.nozzle = crucible::spec::NozzleSpec::Cone { half_deg: 15. }), of(&|s| s.pressure_mpa *= 0.8));
    let miss = |x: &Assessment, y: &Assessment, q: &str| compare(x, y, None).unwrap().difference[q].sources.iter().find(|s| s.class == "measured").map(|s| s.high_end - s.low_end);
    assert!((miss(&a, &b, "isp_vac").unwrap() / a.bands["isp_vac"].central - 2. * crucible::compare::PAIRS).abs() < 2e-4);
    assert!(miss(&a, &b, "mdot").is_none() && miss(&a, &a, "isp_vac").is_none() && miss(&a, &hot, "isp_vac").is_none());
}

/// An even cone of particles near the speed of light, against its closed form.
#[test]
fn a_fast_cone_has_its_closed_form() {
    let (alpha, beta, n) = (15f64.to_radians(), 0.81f64, 400);
    let u = beta / (1. - beta * beta).sqrt() * C;
    let e: Vec<Element> = (0..n).map(|k| { let (a, b) = (alpha * k as f64 / n as f64, alpha * (k + 1) as f64 / n as f64); let m = 0.5 * (a + b); Element { dm: (a.cos() - b.cos()) / (1. - alpha.cos()), uz: u * m.cos(), ut: u * m.sin(), ..Default::default() } }).collect();
    let g = |u: f64| (1. + (u / C).powi(2)).sqrt();
    let l = Ledger::fast(&e, (g(u) - 1.) * C * C, (g(u) - 1.) * C * C);
    let lambda = 0.5 * (1. + alpha.cos());
    let eta = (g(lambda * u) - 1.) / (g(u) - 1.);
    println!("efficiency {:.8} against {eta:.8}", l.eta());
    assert!((l.eta() - eta).abs() < 1e-5 && (l.residual / l.available).abs() < 1e-12);
    // Far below the speed of light it is the ordinary ledger.
    let slow: Vec<Element> = e.iter().map(|e| Element { uz: e.uz * 1e-5, ut: e.ut * 1e-5, thermal: 1e5, ..*e }).collect();
    let (a, b) = (Ledger::fast(&slow, 1e9, 1e9), Ledger::new(&slow, 1e9));
    assert!((a.jet / b.jet - 1.).abs() < 1e-9 && (a.lost[Loss::Transverse] / b.lost[Loss::Transverse] - 1.).abs() < 1e-9);
}

/// The published nozzle with its own assumptions lands where the separate study of it did (docs/validation/beamed_core): 0.734 of the momentum
/// with the measured spectrum when a pion that crosses the bore still counts, less without those.
#[test]
fn beamed_core_agrees_with_the_study() {
    let c = Family::Beam.example();
    let a = c.solve(&Assumptions::default(), &Solve { nr: 32, ..Default::default() });
    let Detail::Beam(o) = &a.detail else { unreachable!() };
    println!("momentum turned into thrust {:.4}, mean momentum {:.0} MeV/c, shares {:.3?}", a.get("momentum_share"), o.momentum, o.shares);
    assert!((o.momentum - 330.).abs() < 4.);
    assert!(a.get("momentum_share") > 0.68 && a.get("momentum_share") < 0.734);
    let perfect = c.solve(&Assumptions::default().with(&c, "steering", "perfect"), &Solve::default());
    assert!((perfect.get("momentum_share") - 1.).abs() < 1e-9);
}

/// Told nothing but "more thrust per propellant", and started from a straight cone, a search draws the bell that Rao worked out by theory. The bell
/// it is held against is the parabola engineers use in place of Rao's exact curve, with angles read from his chart, so a little better is right
/// (0.09% here) and much better would be wrong.
#[test]
fn a_search_finds_raos_bell() {
    use crucible::{contour::Nozzle, runs::*, spec::NozzleSpec};
    let mut cone = Family::Gas.example();
    let g = cone.gas_mut().unwrap();
    // As long as an 80% bell.
    g.shape.nozzle = NozzleSpec::Cone { half_deg: 18.6134 };
    g.uncertain.clear();
    let mut rao = cone.clone();
    rao.gas_mut().unwrap().shape.nozzle = NozzleSpec::RaoBell { length: 0.8 };
    // Without the bells it would try first: here it has to get there from the cone alone.
    let (start, over, _) = wall_search(&cone).unwrap();
    let assume = Assumptions::default().with(&start, "layer", "none").with(&start, "chemistry", "equilibrium");
    let run = Run { name: "wall".into(), engine: start, assume: assume.clone(), kind: Kind::Search { over, by: Goal::default(), tries: 210, seeds: vec![] }, effort: Effort::ByHand { nr: 16, band_nr: 16 }, machine: Machine::ThisMac, cores: 4 };
    let folder = std::env::temp_dir().join(format!("crucible-test-search-{}", std::process::id()));
    let shelf = Shelf::open(&folder).unwrap();
    let (r, theirs) = std::thread::scope(|s| {
        let theirs = s.spawn(|| assess_as(&rao, &assume, &PLAN, Watch::default()).unwrap().0);
        let r = Record::new(run);
        let id = r.id.clone();
        shelf.add(r);
        shelf.finish(&mut |_| {});
        (shelf.one(&id).unwrap(), theirs.join().unwrap())
    });
    let _ = std::fs::remove_dir_all(&folder);
    let climb = r.climb();
    // The start and the wall it found, both solved in full, against Rao's bell solved the same way.
    let full = |k: &str| r.parts[k].central("isp_vac").unwrap();
    let (from, to, bell) = (full("b"), full("a"), theirs.bands["isp_vac"].central);
    // What it goes by on the way only ever rises, and promises no more than the full solve keeps.
    assert!(climb.windows(2).all(|w| w[1] >= w[0]) && *climb.last().unwrap() < to + 0.2);
    let dots = |c: &Case| match c.gas().unwrap().chamber().drawn() { Nozzle::Drawn { start_deg, radii, .. } => (start_deg, radii), _ => unreachable!() };
    let (mine, his) = (dots(&r.steps().iter().find(|s| s.key == "a").unwrap().engine), dots(&rao));
    println!("cone {from:.2} s, found {to:.2} s in {} tries, Rao's bell {bell:.2} s\nfound {mine:.3?}\nRao's {his:.3?}", climb.len());
    assert!(from < bell - 5. && to > bell - 0.2 && to < bell + 0.9, "{from} {to} {bell}");
    for (a, b) in mine.1.iter().zip(&his.1) { assert!((a / b - 1.).abs() < 0.08, "{a} against {b}"); }
}

/// Cut off halfway and taken up again, a frontier goes on where it was and ends with the same numbers.
#[test]
fn a_frontier_goes_on_where_it_was() {
    use crucible::runs::*;
    let engine = Family::Beam.example();
    let span = |input: &str, from, to| Span { input: input.into(), from, to };
    let run = Run { name: "best nozzles".into(), engine, assume: Assumptions::default(), kind: Kind::Frontier { along: Vary { input: "field_t".into(), from: 6., to: 24., points: 3 }, over: vec![span("length_m", 1., 10.), span("birth", 0.3, 0.95)], by: Goal { quantity: "efficiency".into(), least: false }, tries: 40, seeds: vec![] }, effort: Effort::ByHand { nr: 16, band_nr: 16 }, machine: Machine::ThisMac, cores: 4 };
    run.check().unwrap();
    let folder = std::env::temp_dir().join(format!("crucible-test-frontier-{}", std::process::id()));
    let _ = std::fs::create_dir_all(&folder);
    let file = folder.join("x.json");
    let work = |r: &Record| { std::fs::write(&file, serde_json::to_string(r).unwrap()).unwrap(); work_file(&file).unwrap(); serde_json::from_str::<Record>(&std::fs::read_to_string(&file).unwrap()).unwrap() };
    let whole = work(&Record { id: "x".into(), ..Record::new(run.clone()) });
    let mut half = whole.clone();
    half.parts.retain(|k, _| k.starts_with("field_t 0") || k.ends_with("try 5") || k.ends_with("try 0"));
    assert!(!half.finished());
    let again = work(&half);
    let of = |r: &Record| r.frontier().iter().map(|(v, s, p)| (*v, s.at.clone(), p.central("efficiency").unwrap())).collect::<Vec<_>>();
    println!("{:.4?}", of(&whole));
    assert!(whole.finished() && of(&whole).len() == 3 && of(&whole) == of(&again));
    // What an earlier version tried is shown as it was solved, and its best is the best of what was solved; cut off, it starts over.
    assert!(!whole.foreign());
    let mut old = whole.clone();
    for (k, p) in old.parts.iter_mut().filter(|(k, _)| k.contains("try ")) { if !k.ends_with("try 0") { p.at[0] += 0.5; } }
    assert!(old.foreign() && old.finished());
    assert!(old.frontier().iter().zip(whole.frontier()).all(|(a, b)| (a.1.at[1] - b.1.at[1] - 0.5).abs() < 1e-9 && a.1.engine.input("length_m").unwrap().get(&a.1.engine) == Some(a.1.at[1])));
    old.parts.retain(|k, _| k.starts_with("field_t 0"));
    assert_eq!(of(&work(&old)), of(&whole));
    // A stronger field steers better.
    assert!(of(&whole).windows(2).all(|w| w[1].2 > w[0].2));
    let _ = std::fs::remove_dir_all(&folder);
}
