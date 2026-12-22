//! Runs, assumptions and comparisons: what a person relies on when they close the window or put two engines side by side.
use crucible::{assess::*, case::*, compare::compare, engine::{run, Settings}, plan::Plan, runs::*, spec::*};
use std::{path::PathBuf, sync::atomic::Ordering, time::Duration};

fn gas() -> Spec { serde_json::from_str(include_str!("../../../engines/hydrogen-oxygen.json")).unwrap() }
fn example() -> Case { gas().into() }
fn folder(name: &str) -> PathBuf {
    let f = std::env::temp_dir().join(format!("crucible-test-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&f);
    f
}
fn sweep(points: usize) -> Run {
    Run { name: "test".into(), engine: example(), assume: Assumptions::default(), kind: Kind::Sweep { vary: Vary { input: "expansion".into(), from: 10., to: 60., points }, band: false }, effort: Effort::ByHand { nr: 8, band_nr: 8 }, machine: Machine::ThisMac, cores: 2 }
}
const PLAN: Plan = Plan { nr: 8, band_nr: 8, cores: 4, seconds: 0. };

/// A sweep paused, its window closed, and gone on with later ends with the numbers of one that was never touched.
#[test]
fn a_cut_off_sweep_ends_the_same() {
    let whole = { let s = Shelf::open(&folder("whole")).unwrap(); s.add(Record::new(sweep(6))); s.finish(&mut |_| {}); s.read(|v| v[0].clone()) };
    assert_eq!((whole.state, whole.parts.len()), (State::Done, 6));
    let f = folder("cut");
    let id = {
        let s = Shelf::open(&f).unwrap();
        let r = Record::new(sweep(6));
        let id = r.id.clone();
        s.add(r);
        s.tick();
        while s.read(|v| v[0].parts.is_empty()) { std::thread::sleep(Duration::from_millis(5)); }
        s.pause(&id);
        while s.busy() { std::thread::sleep(Duration::from_millis(5)); }
        id
    };
    let s = Shelf::open(&f).unwrap();
    let had = s.read(|v| (v[0].state, v[0].parts.len()));
    println!("paused after {} of 6", had.1);
    assert!(had.0 == State::Paused && had.1 > 0 && had.1 < 6);
    s.proceed(&id);
    s.finish(&mut |_| {});
    let again = s.read(|v| v[0].clone());
    assert_eq!(again.state, State::Done);
    for (k, p) in &whole.parts {
        for (q, v) in &p.values { for n in 0..3 { let w = again.parts[k].values[q][n]; assert!((v[n] - w).abs() <= 1e-14 * v[n].abs(), "{k} {q}: {} and {w}", v[n]); } }
    }
}

/// A window that dies in the middle of a run leaves it waiting, and the list held until someone lets it go.
#[test]
fn a_crash_leaves_the_run_waiting() {
    let f = folder("crash");
    std::fs::create_dir_all(&f).unwrap();
    let r = Record { state: State::Running, ..Record::new(sweep(3)) };
    std::fs::write(f.join(format!("{}.json", r.id)), serde_json::to_string(&r).unwrap()).unwrap();
    let s = Shelf::open(&f).unwrap();
    assert_eq!(s.read(|v| v[0].state), State::Waiting);
    assert!(s.held.load(Ordering::Relaxed));
    s.tick();
    assert!(!s.busy(), "a held list starts nothing");
    s.proceed(&r.id);
    s.tick();
    assert!(s.busy(), "but a run asked for by name does start");
    s.pause(&r.id);
    while s.busy() { std::thread::sleep(Duration::from_millis(5)); }
}

/// Two programs on one folder: each leaves the other's runs alone, and takes over only when the other is gone.
#[test]
fn two_programs_share_a_folder() {
    let f = folder("two");
    std::fs::create_dir_all(&f).unwrap();
    let r = Record { state: State::Running, ..Record::new(sweep(3)) };
    std::fs::write(f.join(format!("{}.json", r.id)), serde_json::to_string(&r).unwrap()).unwrap();
    // The other program is a sleeping one, still alive.
    let mut other = std::process::Command::new("sleep").arg("60").spawn().unwrap();
    std::fs::write(f.join(format!("{}.busy", r.id)), other.id().to_string()).unwrap();
    let s = Shelf::open(&f).unwrap();
    s.tick();
    s.refresh();
    s.pause(&r.id);
    assert_eq!((s.read(|v| v[0].state), s.busy()), (State::Running, false));
    assert!(s.delete(&r.id).is_err() && s.take_problems().len() == 1);
    other.kill().unwrap();
    other.wait().unwrap();
    s.refresh();
    assert_eq!(s.read(|v| v[0].state), State::Paused);
}

#[test]
fn the_list_can_be_rearranged() {
    let f = folder("order");
    let s = Shelf::open(&f).unwrap();
    s.held.store(true, Ordering::Relaxed);
    for n in ["one", "two", "three"] { s.add(Record::new(Run { name: n.into(), ..sweep(3) })); }
    let names = |s: &Shelf| s.read(|v| v.iter().map(|r| r.run.name.clone()).collect::<Vec<_>>());
    let id = s.read(|v| v[2].id.clone());
    s.shift(&id, false);
    let copy = s.duplicate(&id).unwrap();
    assert_eq!(names(&s), ["one", "three", "three (copy)", "two"]);
    s.delete(&copy).unwrap();
    assert_eq!(names(&Shelf::open(&f).unwrap()), ["one", "three", "two"]);
}

/// Widening a sweep keeps its finished points; changing the engine throws them away.
#[test]
fn editing_keeps_what_is_still_true() {
    let f = folder("edit");
    let s = Shelf::open(&f).unwrap();
    s.add(Record::new(Run { kind: Kind::Sweep { vary: Vary { input: "expansion".into(), from: 10., to: 30., points: 3 }, band: false }, ..sweep(3) }));
    s.finish(&mut |_| {});
    let mut r = s.read(|v| v[0].clone());
    let wider = Run { kind: Kind::Sweep { vary: Vary { input: "expansion".into(), from: 10., to: 40., points: 4 }, band: false }, ..r.run.clone() };
    r.edit(wider.clone());
    assert_eq!((r.count(), r.state), ((3, 4), State::Paused));
    let mut other = wider;
    other.engine.gas_mut().unwrap().pressure_mpa = 5.;
    r.edit(other);
    assert_eq!(r.count(), (0, 4));
}

#[test]
fn an_engine_against_itself_is_exactly_zero() {
    let (a, _) = assess_as(&example(), &Assumptions::default(), &PLAN, Watch::default()).unwrap();
    let c = compare(&a, &a.clone(), None).unwrap();
    for (q, d) in &c.difference { assert_eq!((d.central, d.lo(), d.hi()), (0., 0., 0.), "{q}"); }
    assert!(c.apart.is_empty(), "{:?}", c.apart);
}

/// Two nozzles on one engine: what they share cancels, so what is left is small beside what tests of nozzle pairs missed.
#[test]
fn shared_causes_cancel() {
    let long = gas();
    let mut short = gas();
    short.name = "short nozzle".into();
    short.shape.nozzle = NozzleSpec::RaoBell { length: 0.6 };
    let of = |s: &Spec| assess_as(&s.into(), &Assumptions::default(), &PLAN, Watch::default()).unwrap().0;
    let (a, b) = (of(&long), of(&short));
    let c = compare(&a, &b, None).unwrap();
    let (d, own) = (&c.difference["isp_vac"], &a.bands["isp_vac"]);
    println!("{}\n{} {} {}", c.verdict("isp_vac"), d.central, d.lo(), d.hi());
    assert!((d.central - (own.central - b.bands["isp_vac"].central)).abs() < 1e-12);
    // All but what tests of such pairs missed, which nothing cancels.
    let causes: f64 = d.sources.iter().filter(|s| s.class != "measured").map(|s| s.high_end - s.low_end).sum();
    assert!(causes < 0.3 * own.sources.iter().map(|s| s.high_end - s.low_end).sum::<f64>(), "{causes}");
    // Told that the injectors differ, the burning no longer cancels.
    let apart = compare(&a, &b, Some(false)).unwrap();
    let e = &apart.difference["isp_vac"];
    assert!(e.hi() - e.lo() > own.hi() - own.lo());
    // Turned around, everything changes sign.
    let r = &compare(&b, &a, None).unwrap().difference["isp_vac"];
    assert!((r.lo() + d.hi()).abs() < 1e-12 && (r.hi() + d.lo()).abs() < 1e-12);
}

#[test]
fn assumptions_do_what_they_say() {
    let (s, c) = (gas(), example());
    let set = Settings { nr: 12, ..Default::default() };
    let go = |a: Assumptions| crucible::gas::outcome(&s, &a, &set);
    let full = go(Assumptions::default());
    let plain = run(&s.engine(), &set);
    assert_eq!((full.thrust_vac, full.mdot), (plain.thrust_vac, plain.mdot));
    // The textbook case is the ideal rocket.
    let book = go(Assumptions::textbook(&c));
    assert!((book.isp_vac - full.ideal_isp).abs() < 1e-9, "{} {}", book.isp_vac, full.ideal_isp);
    assert!((book.ledger.residual / book.ledger.available).abs() < 1e-6, "{}", book.ledger.residual / book.ledger.available);
    // Each simplification of the flow or the chemistry has its known sign.
    let with = |l: &[(&str, &str)]| go(l.iter().fold(Assumptions::default(), |a, (i, k)| a.with(&c, i, k)));
    let one = with(&[("flow", "one_dimensional")]);
    let eq = with(&[("chemistry", "equilibrium")]);
    let fr = with(&[("chemistry", "frozen")]);
    let slip = with(&[("layer", "none")]);
    let lam = with(&[("layer", "laminar")]);
    let lost = with(&[("heat", "lost")]);
    println!("full {:.2}, one-dimensional {:.2}, equilibrium {:.2}, frozen {:.2}, no layer {:.2}, laminar {:.2}, heat lost {:.2}", full.isp_vac, one.isp_vac, eq.isp_vac, fr.isp_vac, slip.isp_vac, lam.isp_vac, lost.isp_vac);
    assert!(one.isp_vac > full.isp_vac && eq.isp_vac > full.isp_vac && fr.isp_vac < full.isp_vac && slip.isp_vac > full.isp_vac && lam.isp_vac > full.isp_vac && lost.isp_vac < full.isp_vac);
    for (n, o) in [("one", &one), ("frozen", &fr), ("none", &slip)] { assert!((o.ledger.residual / o.ledger.available).abs() < 2e-3, "{n} {}", o.ledger.residual / o.ledger.available); }
    // Freezing costs the same share in both flows.
    let f1 = with(&[("flow", "one_dimensional"), ("chemistry", "frozen")]);
    println!("kept by freezing: along the flow {:.4}, one-dimensional {:.4}", fr.kinetic_factor, f1.kinetic_factor);
    assert!((fr.kinetic_factor - f1.kinetic_factor).abs() < 1e-9 && fr.kinetic_factor < 0.99);
}

/// The audit's steps add up from the textbook case to the full model.
#[test]
fn the_audit_adds_up() {
    let s = Shelf::open(&folder("audit")).unwrap();
    s.add(Record::new(Run { kind: Kind::Audit, ..sweep(1) }));
    s.finish(&mut |_| {});
    let r = s.read(|v| v[0].clone());
    let (up, swap) = r.audit();
    for (l, v, d) in &up { println!("{l:50} {v:8.2} {d:+7.2}"); }
    for (l, d) in &swap { println!("  {l:48} {d:+7.2}"); }
    let (full, _) = assess_with(&example(), &Plan { band_nr: 0, ..PLAN }).unwrap();
    let sum = up[0].1 + up.iter().map(|u| u.2).sum::<f64>();
    assert!((sum - full.bands["isp_vac"].central).abs() < 1e-9);
    assert_eq!(up.len(), 7);
    assert!(swap.len() >= 8);
}

/// The other computer's side: it works on a file in place, going on from the parts already there. And the table has a row for each point.
#[test]
fn a_file_is_worked_on_in_place() {
    let f = folder("file");
    std::fs::create_dir_all(&f).unwrap();
    let whole = { let s = Shelf::open(&f.join("whole")).unwrap(); s.add(Record::new(sweep(3))); s.finish(&mut |_| {}); s.read(|v| v[0].clone()) };
    let mut half = Record { state: State::Running, ..whole.clone() };
    let first = half.parts.keys().next().unwrap().clone();
    half.parts.retain(|k, _| *k == first);
    let file = f.join("half.json");
    std::fs::write(&file, serde_json::to_string(&half).unwrap()).unwrap();
    work_file(&file).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("\n  \"state\": \"done\""), "tools/backhouse_runs.sh looks for exactly this line");
    let done: Record = serde_json::from_str(&text).unwrap();
    for (k, p) in &whole.parts { assert!((p.central("isp_vac").unwrap() / done.parts[k].central("isp_vac").unwrap() - 1.).abs() < 1e-14); }
    let csv = whole.csv();
    println!("{csv}");
    let rows: Vec<&str> = csv.lines().collect();
    assert_eq!(rows.len(), 4);
    assert!(rows.iter().all(|r| r.matches(',').count() == rows[0].matches(',').count()));
}

/// Pause and go on with a run on backhouse. Needs it to be reachable and up to date: cargo test --release -p crucible --test runs -- --ignored
#[test]
#[ignore]
fn a_run_on_backhouse_can_be_paused() {
    let s = Shelf::open(&folder("far")).unwrap();
    let r = Record::new(Run { machine: Machine::Backhouse, cores: 2, ..sweep(5) });
    let id = r.id.clone();
    s.add(r);
    s.tick();
    let t = std::time::Instant::now();
    let wait = |what: &str, f: &dyn Fn() -> bool| while !f() { assert!(t.elapsed().as_secs() < 400, "waited too long for {what}"); std::thread::sleep(Duration::from_millis(200)); };
    wait("the first point", &|| s.read(|v| !v[0].parts.is_empty()));
    s.pause(&id);
    wait("the pause", &|| !s.busy());
    let had = s.read(|v| (v[0].parts.len(), v[0].state));
    println!("paused with {had:?} after {:?}", t.elapsed());
    s.proceed(&id);
    s.finish(&mut |_| {});
    println!("done after {:?}", t.elapsed());
    s.read(|v| { assert_eq!((v[0].state, v[0].parts.len()), (State::Done, 5)); assert!(v[0].trouble.is_none()); });
}
