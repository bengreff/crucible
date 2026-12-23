//! A hand on the mouse and the keys without a window: words are found on the drawn page and clicked. `cargo test --profile app -p crucible-app`.
use crate::{case, export::{self, version, write, Paper, Tag}, feed, figure, lab::*, runs::Desk};
use bevy_egui::egui::{self, Event, Key, Modifiers, PointerButton, Pos2, RawInput, Rect, Shape};
use crucible::{case::{Case, Family}, runs::*, spec::*};
use std::{path::{Path, PathBuf}, time::Instant};

/// The gas engine on the controls.
fn gas(h: &Hand) -> &Spec { h.lab.now.gas().unwrap() }
/// An empty folder of its own for each test.
fn scratch(name: &str) -> PathBuf {
    let f = std::env::temp_dir().join(format!("crucible-window-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&f);
    std::fs::create_dir_all(&f).unwrap();
    f
}

struct Hand { ctx: egui::Context, lab: Lab, time: f64, page: Vec<(String, Rect)>, /** Whether the engine on the controls is solved too. */ solving: bool, tall: f32 }
impl Hand {
    fn new(folder: &Path) -> Self {
        let mut h = Hand { ctx: egui::Context::default(), lab: Lab::with(Desk::at(folder.into())), time: 0., page: vec![], solving: false, tall: 900. };
        for _ in 0..3 { h.frame(vec![]); }
        h
    }
    fn key(&mut self, key: Key, shift: bool) {
        let m = Modifiers { shift, command: true, mac_cmd: true, ..Default::default() };
        self.frame(vec![Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: m }]);
        self.frame(vec![]);
    }
    /// Click a number, type another and press return.
    fn enter(&mut self, was: &str, new: &str) {
        self.click(was);
        self.frame(vec![Event::Key { key: Key::A, physical_key: None, pressed: true, repeat: false, modifiers: Modifiers { command: true, mac_cmd: true, ..Default::default() } }]);
        self.frame(vec![Event::Text(new.into())]);
        self.frame(vec![Event::Key { key: Key::Enter, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() }]);
        for _ in 0..3 { self.frame(vec![]); }
    }
    fn frame(&mut self, events: Vec<Event>) {
        self.time += 0.05;
        let input = RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1500., self.tall))), time: Some(self.time), events, ..Default::default() };
        if self.solving { self.lab.tick(); } else { self.lab.answered(); self.lab.desk.tick(); }
        let (ctx, lab) = (self.ctx.clone(), &mut self.lab);
        let out = ctx.run_ui(input, |ui| crate::panels::all(ui.ctx(), lab));
        fn walk(s: &Shape, page: &mut Vec<(String, Rect)>) { match s { Shape::Text(t) => page.push((t.galley.text().into(), t.visual_bounding_rect())), Shape::Vec(v) => for s in v { walk(s, page) }, _ => {} } }
        self.page.clear();
        for s in &out.shapes { walk(&s.shape, &mut self.page); }
    }
    fn find(&self, text: &str) -> Option<Rect> { self.page.iter().rev().find(|p| p.0 == text).map(|p| p.1) }
    fn press(&mut self, at: Pos2) {
        self.frame(vec![Event::PointerMoved(at)]);
        for pressed in [true, false] { self.frame(vec![Event::PointerButton { pos: at, button: PointerButton::Primary, pressed, modifiers: Default::default() }]); }
        self.frame(vec![]);
    }
    fn click(&mut self, text: &str) {
        let r = self.find(text).unwrap_or_else(|| panic!("no \"{text}\" on the page: {:?}", self.page.iter().map(|p| &p.0).collect::<Vec<_>>()));
        self.press(r.center());
    }
    fn until(&mut self, what: &str, f: impl Fn(&Self) -> bool) {
        let t = Instant::now();
        while !f(self) { assert!(t.elapsed().as_secs() < 90, "waited too long for {what}"); std::thread::sleep(std::time::Duration::from_millis(30)); self.frame(vec![]); }
    }
    fn names(&self) -> Vec<String> { self.lab.desk.shelf.read(|v| v.iter().map(|r| r.run.name.clone()).collect()) }
    fn run(&self) -> Record { self.lab.desk.shelf.one(self.lab.desk.pick.as_ref().unwrap()).unwrap() }
}

#[test]
fn a_run_from_first_click_to_last() {
    let folder = scratch("runs");
    let mut h = Hand::new(&folder);
    h.click("Runs");
    assert!(h.lab.desk.on);
    h.click("New run");
    assert_eq!(h.names(), ["Hydrogen and oxygen"]);
    // A sweep, quick, without bands.
    h.click("one engine");
    h.click("sweep");
    assert!(matches!(h.run().run.kind, Kind::Sweep { band: true, .. }));
    h.click("with an error band at every point (several times the work)");
    h.click("Quick");
    assert!(h.run().run.effort == Effort::Quick && matches!(h.run().run.kind, Kind::Sweep { band: false, .. }));
    // Without friction.
    h.click("Physics: the full model");
    for _ in 0..12 { h.frame(vec![]); }
    h.click("turbulent");
    h.click("none");
    assert!(h.run().run.assume.is("layer", "none"));
    h.click("Start");
    h.until("the first point", |h| h.run().parts.len() > 1);
    h.click("Pause");
    h.until("the pause", |h| !h.lab.desk.shelf.busy());
    let had = h.run().parts.len();
    assert!(h.run().state == State::Paused || h.run().state == State::Done);
    println!("paused with {had} of 11");
    if h.run().state == State::Paused { h.click("Go on"); }
    h.until("the end", |h| h.run().state == State::Done);
    assert_eq!(h.run().parts.len(), 11);
    // A point in the chart: the middle of the plotting area belongs to the sixth.
    for _ in 0..3 { h.frame(vec![]); }
    h.press(egui::pos2(735., 450.));
    println!("point {:?}", h.lab.desk.point);
    assert!(h.lab.desk.point.as_ref().is_some_and(|p| h.run().run.steps()[5].key == *p));
    h.click("See the slice");
    h.until("the flow", |h| !h.lab.desk.chart);
    assert!(!h.lab.flat && h.lab.frame().is_some());
    h.click("Results");
    assert!(h.lab.desk.chart);
    // A new name, a copy, a new order, and away with the copy.
    h.press(egui::pos2(1300., 46.));
    h.frame(vec![Event::Key { key: Key::End, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() }, Event::Text(" slick".into())]);
    h.frame(vec![]);
    assert!(h.run().run.name.contains(" slick"), "{}", h.run().run.name);
    let name = h.run().run.name;
    h.click("Duplicate");
    assert_eq!(h.names(), [name.clone(), format!("{name} (copy)")]);
    h.click("Up");
    assert_eq!(h.names(), [format!("{name} (copy)"), name.clone()]);
    h.click("Delete");
    assert_eq!(h.names().len(), 2, "deleting asks first");
    h.click("Keep it");
    h.click("Delete");
    h.click("Delete it");
    assert_eq!(h.names(), [name.clone()]);
    // Everything is still there for the next window.
    let next = Desk::at(folder.clone());
    assert!(next.shelf.read(|v| v[0].state == State::Done && v[0].parts.len() == 11));
    let _ = std::fs::remove_dir_all(&folder);
}

/// The finished answer of the first screen is still what the program gives. If not: `crucible new gas > e.json`, then `crucible run e.json`,
/// and that run's file is the new first.json.
#[test]
fn the_first_answer_is_current() {
    let old = crate::guide::first();
    let (new, _) = crucible::assess::assess_with(old.engine.clone(), &old.plan).unwrap();
    assert_eq!(old.engine, Family::Gas.example());
    assert!(old.bands.keys().eq(new.bands.keys()));
    for (k, a) in &old.bands {
        let b = &new.bands[k];
        let near = |x: f64, y: f64| (x - y).abs() < 1e-5 * b.central.abs();
        assert!(near(a.central, b.central) && near(a.lo(), b.lo()) && near(a.hi(), b.hi()), "{k}: {} ({} to {}), saved as {} ({} to {})", b.central, b.lo(), b.hi(), a.central, a.lo(), a.hi());
    }
}

/// Typing, undoing, saving, opening and coming back the next day.
#[test]
fn an_engine_is_a_document() {
    let folder = scratch("document");
    let mut h = Hand::new(&folder.join("queue"));
    h.enter("7", "9.5");
    assert_eq!(gas(&h).pressure_mpa, 9.5);
    h.enter("5.5", "6");
    let changed = h.lab.now.clone();
    h.key(Key::Z, false);
    assert!(gas(&h).pressure_mpa == 9.5 && matches!(gas(&h).feed, Feed::Burned { mixture_ratio, .. } if mixture_ratio == 5.5));
    h.key(Key::Z, false);
    assert_eq!(h.lab.now, start());
    h.key(Key::Z, true);
    h.key(Key::Z, true);
    assert_eq!(h.lab.now, changed);
    // Save asks where the first time only.
    let file = folder.join("mine.json");
    h.lab.answers.push(file.clone());
    h.key(Key::S, false);
    for _ in 0..3 { h.frame(vec![]); }
    assert_eq!(Case::read(&std::fs::read_to_string(&file).unwrap()).unwrap(), changed);
    h.click("Aerospike");
    assert!(h.lab.doc.edited(&h.lab.now) && matches!(gas(&h).shape.nozzle, NozzleSpec::Spike { .. }) && gas(&h).wall.cooling.is_none());
    h.click("Best bell");
    assert_eq!(h.lab.now, changed, "going to another kind of nozzle and back loses nothing");
    h.click("File");
    h.click("New engine");
    assert_eq!(h.lab.now, start());
    h.lab.answers.push(file.clone());
    h.key(Key::O, false);
    for _ in 0..3 { h.frame(vec![]); }
    assert_eq!(h.lab.now, changed);
    // The next window starts where this one stopped.
    let memory = folder.join("session.json");
    h.lab.session = Some(memory.clone());
    h.enter("20", "33");
    h.lab.remember();
    let mut next = Lab::with(Desk::at(folder.join("queue")));
    next.resume(memory);
    assert!(next.now.gas().unwrap().shape.expansion == 33. && next.doc.file == Some(file) && next.doc.edited(&next.now) && next.doc.recent.len() == 1);
    // A file that is no engine is refused in words, and changes nothing.
    let bad = folder.join("bad.json");
    std::fs::write(&bad, "{ \"name\": 3 }").unwrap();
    next.open(&bad);
    assert!(next.said.as_ref().is_some_and(|s| s.bad && s.text.contains("not an engine")) && next.now.gas().unwrap().shape.expansion == 33.);
    let _ = std::fs::remove_dir_all(folder);
}

/// Every example engine opens and saves without losing anything, and a range can be put on an input.
#[test]
fn files_come_back_as_they_were() {
    let folder = scratch("files");
    let mut h = Hand::new(&folder);
    let engines = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../engines");
    // Everything a file can hold, more than the controls would write themselves.
    let full = r#"{ "name": "All of it", "feed": { "burned": { "oxidizer": "N2O4(L)", "fuel": { "N2H4(L)": 0.51, "C2H8N2(L),UDMH": 0.49 }, "mixture_ratio": 1.65 } }, "pressure_mpa": 0.72,
        "shape": { "throat_radius_mm": 95.5, "contraction": 1.9, "expansion": 47.5, "cylinder": 1.234, "converge_deg": 42, "upstream_radius": 0.9, "downstream_radius": 0.5, "nozzle": { "drawn": { "start_deg": 33, "length": 0.72, "radii": [2.5, 4, 5.2, 6.1] } } },
        "wall": { "temperature_k": 2500, "regenerative": false, "cooling": { "film": { "coolant": "N2H4(L)", "fraction": 0.031, "slot": { "chamber": 1.8 }, "velocity_ratio": 0.7, "wall": { "regions": [
            { "until": { "z_mm": 60 }, "cooling": { "regenerative": { "coolant": "water", "flow_kg_s": 3.3, "share": 0.8, "channels": 77, "width_mm": { "chamber": 2, "throat": 1, "exit": 3 }, "height_mm": [[-100, 2], [0, 1.5], [90, 4]], "roughness_um": 3.1, "tubes": true, "direction": { "entry": { "nozzle": 4 } } } } },
            { "until": { "nozzle": 20 }, "cooling": { "ablative": { "material": "silica_phenolic", "burn_time_s": 333 } } }, { "cooling": { "radiative": { "material": "l605", "emissivity": 0.71, "thickness_mm": 0.55 } } } ] } } } },
        "injector": { "element": "unlike_doublet", "elements": 484, "drop_oxidizer": 0.71, "drop_fuel": 0.03, "hole_fuel_mm": 0.8, "film": 0.02, "fuel_k": 300, "mixing": 0.81 }, "burning": [0.97, 0.95, 0.98], "uncertain": { "wall_k": 40, "mixture_ratio": 0.03 } }"#;
    std::fs::write(folder.join("full.json"), full).unwrap();
    h.tall = 3000.;
    h.frame(vec![]);
    for section in ["Throat and corners", "Injector and burning", "Cooling", "Physics", "Compute"] { h.click(section); for _ in 0..12 { h.frame(vec![]); } }
    let mut n = 0;
    for f in std::fs::read_dir(engines).unwrap().flatten().map(|f| f.path()).chain([folder.join("full.json")]) {
        let Ok(s) = Case::read(&std::fs::read_to_string(&f).unwrap()) else { continue };
        h.lab.open(&f);
        for _ in 0..14 { h.frame(vec![]); }
        for more in ["Holes, temperatures, mixing", "More about the channels"] { if h.find(more).is_some() { h.click(more); for _ in 0..12 { h.frame(vec![]); } } }
        assert_eq!(h.lab.now, s, "looking at {} changed it", f.display());
        n += 1;
    }
    assert!(n >= 4);
    h.lab.fresh();
    for _ in 0..3 { h.frame(vec![]); }
    let first = h.page.iter().find(|p| p.0 == "±").unwrap().1;
    h.press(first.center());
    assert_eq!(gas(&h).uncertain.get("mixture_ratio"), Some(&0.1));
    // A second fuel takes half, then a tenth; the mixture stays as rich as it was.
    h.click("+");
    let rich = |s: &Spec| match &s.feed { Feed::Burned { oxidizer, fuel, mixture_ratio } => mixture_ratio / feed::complete(oxidizer, fuel).unwrap(), _ => 0. };
    let was = rich(gas(&h));
    h.enter("50", "10");
    let Feed::Burned { fuel, .. } = &gas(&h).feed else { panic!() };
    let mut shares: Vec<f64> = fuel.values().copied().collect();
    shares.sort_by(f64::total_cmp);
    assert!(fuel.len() == 2 && (shares[0] - 0.1).abs() < 1e-9 && (shares[1] - 0.9).abs() < 1e-9 && (rich(gas(&h)) / was - 1.).abs() < 2e-3, "{:?}", gas(&h).feed);
    // A reactor's gas has no mixture ratio to be unsure of, and no fuel to cool with but itself.
    h.click("Your own combination");
    h.click("A gas heated by a reactor");
    assert!(gas(&h).uncertain.is_empty() && matches!(&gas(&h).wall.cooling, Some(crucible::cooling::Cooling::Regenerative(r)) if r.coolant == "H2(L)"), "{:?}", h.lab.now);
    let _ = std::fs::remove_dir_all(folder);
}

/// Change a run without starting it anew by hand: fewer tries and coarse grids, so that a test does not take minutes.
fn smaller(h: &mut Hand, f: impl Fn(&mut Run)) {
    let id = h.lab.desk.pick.clone().unwrap();
    h.lab.desk.shelf.stop(&id);
    h.until("the stop", |h| !h.lab.desk.shelf.busy());
    let mut run = h.run().run;
    (run.effort, run.cores) = (Effort::ByHand { nr: 8, band_nr: 8 }, 4);
    f(&mut run);
    h.lab.desk.shelf.change(&id, |r| r.edit(run.clone()));
    h.lab.desk.shelf.proceed(&id);
}
/// From a straight cone to a better wall, then a ranking of what came of it, all by mouse.
#[test]
fn a_better_wall_and_a_ranking() {
    let folder = scratch("wall");
    let mut h = Hand::new(&folder.join("queue"));
    (h.solving, h.tall) = (true, 1400.);
    h.click("Cone");
    h.until("the cone", |h| h.lab.fresh_answer());
    h.click("Pin to compare");
    h.click("Find the best wall");
    assert!(h.lab.desk.on && matches!(&h.run().run.kind, Kind::Search { over, .. } if over.len() == 5));
    smaller(&mut h, |r| if let Kind::Search { over, tries, seeds, .. } = &mut r.kind { (*tries, *over) = (50, over[2..4].to_vec()); seeds.clear(); });
    h.until("the first tries", |h| h.run().parts.len() > 1);
    h.until("the first try that worked", |h| h.find("Put the best on the controls").is_some());
    h.until("the end of the search", |h| h.run().state == State::Done);
    for _ in 0..3 { h.frame(vec![]); }
    let c = h.run().comparison().unwrap().unwrap();
    println!("{}", c.verdict("isp_vac"));
    assert!(c.difference["isp_vac"].central > 0.);
    h.click("Put the best on the controls");
    assert!(!h.lab.desk.on && matches!(gas(&h).shape.nozzle, NozzleSpec::Drawn { .. }) && h.lab.now.name().ends_with("best found"));
    h.until("the better wall", |h| h.lab.fresh_answer());
    // Against the pinned cone, and a third engine by way of the settings.
    h.click("Rank");
    smaller(&mut h, |_| {});
    h.until("the ranking", |h| h.run().state == State::Done);
    for _ in 0..3 { h.frame(vec![]); }
    let v = h.run().ranking();
    assert!(v.len() == 2 && v[0].value.is_some() && h.find(&v[1].name).is_some());
    h.click(&v[1].name.clone());
    assert_eq!(h.lab.desk.point.as_ref(), Some(&v[1].key));
    // By thrust, without solving again.
    let had = h.run().seconds;
    h.click("least");
    assert_eq!(h.lab.desk.places(&h.lab.desk.shelf.one(&h.run().id).map(std::sync::Arc::new).unwrap(), &Goal { least: true, ..Default::default() })[0].name, v[1].name);
    assert!(h.run().seconds == had && h.run().state == State::Done);
    let _ = std::fs::remove_dir_all(folder);
}
/// A wall that is no nozzle says what is wrong beside its dots, which stay there to be dragged back, and the last answer stays on show.
#[test]
fn a_bad_wall_says_why() {
    let mut h = Hand::new(&scratch("bad"));
    h.solving = true;
    h.until("the first answer", |h| h.lab.fresh_answer());
    let isp = h.lab.got.as_ref().unwrap().found[0].value;
    let mut c = h.lab.now.clone();
    c.gas_mut().unwrap().shape.nozzle = NozzleSpec::Drawn { start_deg: 30., length: 0.8, radii: [3., 0.7, 4., 5.] };
    h.lab.now = c;
    h.until("the refusal", |h| h.lab.error.is_some());
    for _ in 0..3 { h.frame(vec![]); }
    let said = h.page.iter().find(|p| p.0.contains("the last wall that worked")).map(|p| p.0.clone());
    println!("{}", said.as_deref().unwrap_or("nothing"));
    assert!(said.is_some() && h.lab.got.as_ref().unwrap().found[0].value == isp);
}
/// The best shapes along an input, from the button to the chart of all engines, where the engine on the controls stands too.
#[test]
fn all_engines_on_one_chart() {
    let folder = scratch("chart");
    let mut h = Hand::new(&folder.join("queue"));
    (h.solving, h.tall) = (true, 1400.);
    h.lab.put_on(Family::Beam.example(), Default::default());
    h.until("the first answer", |h| h.lab.fresh_answer());
    h.click("Best shape at every ...");
    h.frame(vec![]);
    let field = h.lab.now.input("field_t").unwrap().name.to_lowercase();
    h.click(&field);
    assert!(h.lab.desk.on && matches!(&h.run().run.kind, Kind::Frontier { along, .. } if along.input == "field_t"));
    smaller(&mut h, |r| if let Kind::Frontier { along, tries, .. } = &mut r.kind { (along.points, *tries) = (3, 20); });
    h.until("the best shapes", |h| h.run().state == State::Done);
    for _ in 0..3 { h.frame(vec![]); }
    assert_eq!(h.run().frontier().len(), 3);
    h.click("Show it among all engines");
    for _ in 0..3 { h.frame(vec![]); }
    assert!(h.lab.desk.whole && h.find("All engines").is_some());
    let name = format!("On the controls: {}", h.lab.now.name());
    h.until("the band of the engine on the controls", |h| h.lab.got.as_ref().unwrap().full.is_some());
    for _ in 0..3 { h.frame(vec![]); }
    // Point along the right side, where antimatter stands, until something is under the mouse.
    let read = (0..600).find_map(|k| { h.frame(vec![Event::PointerMoved(egui::pos2(1440. + 6. * (k % 6) as f32, 150. + 12. * (k / 6) as f32))]); h.time += 1.; h.frame(vec![]); h.page.iter().find(|p| p.0.contains("MJ/kg (") || p.0.contains("MJ/kg\n")).map(|p| p.0.clone()) });
    println!("{}", read.as_deref().unwrap_or("nothing under the mouse"));
    assert!(read.is_some_and(|t| t.contains("efficiency") && t.contains("checked, not tested")));
    assert!(h.page.iter().any(|p| p.0 == name), "the engine on the controls is not listed");
    h.click("what the nozzle could steer");
    assert!(h.lab.overview.steer);
    h.click("none");
    h.frame(vec![]);
    assert!(h.page.iter().any(|p| p.0.starts_with("Nothing is chosen")));
    h.click("all");
    h.click("Engine");
    assert!(!h.lab.desk.on);
    let _ = std::fs::remove_dir_all(folder);
}
/// Every family can be picked, looked at from all sides, solved, varied and saved, and going back finds the engine as it was.
#[test]
fn every_family_works() {
    let folder = scratch("families");
    let mut h = Hand::new(&folder.join("queue"));
    (h.solving, h.tall) = (true, 2400.);
    h.enter("7", "8.25");
    let first = h.lab.now.clone();
    for f in Family::ALL.into_iter().skip(1) {
        let now = h.lab.now.family().name();
        h.click(now);
        h.click(f.name());
        assert_eq!(h.lab.now, f.example());
        for _ in 0..12 { h.frame(vec![]); }
        assert_eq!(h.lab.now, f.example(), "looking at it changed it");
        h.until("the first answer", |h| h.lab.fresh_answer());
        assert!(h.lab.error.is_none() && h.lab.got.as_ref().unwrap().found.len() > 4);
        assert!(h.lab.panels[1] < 372., "the results do not fit their column: {}", h.lab.panels[1]);
        for tab in ["Along the engine", "Vary one input", "Shape"] { h.click(tab); h.frame(vec![]); }
        let frame = h.lab.frame().unwrap().clone();
        // The front and the back of every picture are flat planes: what looks bent in the cut-open view is the view from the side.
        let n = &frame.net;
        for i in [0, n.nz].into_iter().filter(|_| n.nz > 0) { let z: Vec<f64> = (0..=n.nr).map(|j| n.node(i, j)[0]).collect(); let (a, b) = z.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v))); println!("{}: edge {i} from {a} to {b}", f.name()); assert!(b - a < 1e-6 * n.top()); }
        let fig = figure::flow(&Paper::default().space(0.5), &frame, &h.lab.key(), None, 1.);
        assert!(fig.marks.len() > 20 && fig.h > 50. && fig.h.is_finite());
        h.lab.sweep();
        h.until("a point of the sweep", |h| h.lab.varied.as_ref().and_then(|id| h.lab.desk.shelf.one(id)).is_some_and(|r| r.parts.values().any(|p| p.trouble.is_none())));
        h.lab.desk.shelf.stop(&h.lab.varied.clone().unwrap());
        assert_eq!(Case::read(&case::write(&h.lab.now)).unwrap(), h.lab.now);
    }
    let now = h.lab.now.family().name();
    h.click(now);
    h.click(Family::Gas.name());
    assert_eq!(h.lab.now, first);
    h.until("the end of the sweeps", |h| !h.lab.desk.shelf.busy());
    let _ = std::fs::remove_dir_all(folder);
}

/// A figure of each kind can be read back, and carries its engine.
#[test]
fn figures_carry_their_engine() {
    let folder = scratch("figures");
    let l = figure::Lines { x: "Expansion ratio".into(), y: "Specific impulse (s)".into(), curves: vec![figure::Curve { name: "one".into(), hue: figure::Hue::First, band: true, dots: true, at: (0..9).map(|k| (k as f64, [400. + k as f64, 398., 411.])).collect() }], best: Some((Some((8., 408.)), "highest 408 s at 8".into())), ..Default::default() };
    for kind in export::Kind::ALL {
        let paper = Paper { kind, caption: true, ..Default::default() };
        let mut s = start();
        s.rename("Engine <1> & \"two\"");
        let tag = Tag { name: s.name().into(), settings: case::line(&s), version: version(), engine: case::write(&s) };
        let f = folder.join(format!("figure.{}", kind.ending()));
        write(&f, &figure::lines(&paper.space(0.6), &l).0, &paper, &tag).unwrap();
        let mut lab = Lab::with(Desk::at(folder.join("queue")));
        lab.open(&f);
        assert_eq!(lab.now, s, "{kind:?}");
        assert!(lab.doc.file.is_none(), "saving must not go into a figure");
    }
    let _ = std::fs::remove_dir_all(folder);
}

/// Every pair of propellants the window offers has to give an answer. Slow, so only on request: `-- --ignored --nocapture`.
#[test]
#[ignore]
fn every_propellant_works() {
    let mut bad = vec![];
    let mut all = vec![];
    for o in feed::oxidizers() { for f in feed::fuels() { all.push(Feed::Burned { oxidizer: o.name.clone(), fuel: [(f.name.clone(), 1.)].into(), mixture_ratio: 1. }); } }
    for g in feed::gases() { all.push(Feed::Heated { gas: g.name.clone(), temperature_k: 2500. }); }
    for feed in &all {
        let mut s = Spec { feed: feed.clone(), ..start().gas().unwrap().clone() };
        let r = feed::usual(&s);
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = r; }
        crate::controls::follow_fuel(&mut s);
        let t = Instant::now();
        match case::quick(&Case::Gas(s.clone()), &Default::default(), [101_325., 0., 0., 0.], 12, None) { Ok(o) => println!("{:60} ratio {r:6.2}  Isp {:6.1} s  chamber {:5.0} K  cooled {}  {:.1} s", feed::title(&s), o.get("isp_vac"), o.get("chamber_k"), s.wall.cooling.is_some(), t.elapsed().as_secs_f64()), Err(e) => { println!("{:60} ratio {r:6.2}  {e}", feed::title(&s)); bad.push(feed::title(&s)); } }
    }
    println!("{} of {} give no answer: {bad:?}", bad.len(), all.len());
    assert!(bad.is_empty());
}

/// How long the quick look takes, as the window asks for it, by family and grid: the best of three. Run it alone: cargo test ... quick_looks -- --ignored --nocapture
#[test]
#[ignore]
fn quick_looks() {
    for (name, text) in crate::guide::EXAMPLES {
        let c = Case::read(text).unwrap();
        for nr in [12, 8] {
            let took = (0..3).map(|_| { let t = Instant::now(); let o = case::quick(&c, &Default::default(), [101_325., 0., 0., 0.], nr, None).unwrap(); (t.elapsed().as_secs_f64(), o) }).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
            println!("{name:34} {nr:2} cells {:6.0} ms, Isp {:.2} s, {} steps", 1e3 * took.0, took.1.numbers["isp_vac"], took.1.steps);
        }
    }
}
