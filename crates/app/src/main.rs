//! The CRUCIBLE window: set an engine's shape and supplies, see the solved flow inside it, and where its energy goes.
//! `crucible-app --shot FILE.png [--drag x0,y0,x1,y1]` runs the starting engine, pulls the mouse from one point to the other
//! with real input events if asked, waits for the result, saves one picture and quits.
mod view;
use bevy::{camera::{visibility::RenderLayers, CameraOutputMode, Viewport}, input::{mouse::{AccumulatedMouseMotion, AccumulatedMouseScroll, MouseButtonInput}, ButtonState}, prelude::*, render::{render_resource::BlendState, view::screenshot::{save_to_disk, Screenshot}}, window::{PrimaryWindow, WindowEvent}};
use bevy_egui::{egui, EguiContexts, EguiGlobalSettings, EguiPlugin, EguiPrimaryContextPass, PrimaryEguiContext};
use crucible::{assess::*, contour::Nozzle, design::rao_bell, engine::*, ledger::Ledger, spec::*};
use std::{collections::BTreeMap, path::PathBuf, sync::{mpsc, Mutex}, time::Instant};
use view::{Shown, Tracers};

#[derive(Clone, Copy, PartialEq)]
struct Inputs { kind: usize, ratio: f64, t_core: f64, p_mpa: f64, rt_mm: f64, contraction: f64, expansion: f64, chamber: f64, bell: bool, length: f64, start: f64, end: f64, half: f64, chart: bool, drawn: Option<[f64; 4]>, wall_t: f64, regen: bool }
const KINDS: [(&str, &str, &str, f64); 6] = [
    ("Hydrogen and oxygen", "O2(L)", "H2(L)", 5.5),
    ("Methane and oxygen", "O2(L)", "CH4(L)", 3.4),
    ("Kerosene and oxygen", "O2(L)", "RP-1", 2.5),
    ("N2O4 and MMH", "N2O4(L)", "CH6N2(L)", 1.9),
    ("Alcohol and oxygen", "O2(L)", "C2H5OH(L)", 1.6),
    ("Nuclear thermal (hot hydrogen)", "", "", 0.),
];
impl Default for Inputs {
    fn default() -> Self { Self { kind: 0, ratio: 5.5, t_core: 2700., p_mpa: 7., rt_mm: 60., contraction: 3.5, expansion: 40., chamber: 4., bell: true, length: 0.8, start: 31., end: 8., half: 15., chart: true, drawn: None, wall_t: 700., regen: true } }
}
impl Inputs {
    fn nuclear(&self) -> bool { self.kind == KINDS.len() - 1 }
    fn spec(&self) -> Spec {
        let k = KINDS[self.kind];
        let feed = if self.nuclear() { Feed::Heated { gas: "H2".into(), temperature_k: self.t_core } } else { Feed::Burned { oxidizer: k.1.into(), fuel: BTreeMap::from([(k.2.into(), 1.)]), mixture_ratio: self.ratio } };
        let nozzle = if let Some(radii) = self.drawn { NozzleSpec::Drawn { start_deg: self.start, length: self.length, radii } } else if !self.bell { NozzleSpec::Cone { half_deg: self.half } } else if self.chart { NozzleSpec::RaoBell { length: self.length } } else { NozzleSpec::Bell { start_deg: self.start, end_deg: self.end, length: self.length } };
        Spec {
            name: k.0.into(), feed, pressure_mpa: self.p_mpa, burning: None, uncertain: BTreeMap::new(),
            shape: Shape { throat_radius_mm: self.rt_mm, contraction: self.contraction, expansion: self.expansion, cylinder: self.chamber, converge_deg: 30., upstream_radius: 1.5, downstream_radius: 0.382, nozzle },
            wall: WallSpec { temperature_k: self.wall_t, regenerative: self.regen },
        }
    }
}
impl Inputs {
    /// Keep the present wall, but as one that can be pulled about.
    fn draw_by_hand(&mut self) {
        if let Nozzle::Drawn { start_deg, length, radii } = self.spec().chamber().drawn() { (self.start, self.length, self.drawn) = (start_deg, length, Some(radii)); }
    }
}

/// The wall in profile, to scale, with handles: chamber corner, the four dots on the nozzle, and the exit.
fn editor(ui: &mut egui::Ui, i: &mut Inputs) {
    let c = i.spec().chamber();
    let k = c.contour();
    let rt = c.rt;
    let (za, ze) = (k.inlet().0 / rt, k.exit().0 / rt);
    let top = k.r.iter().copied().fold(0., f64::max) / rt;
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 128.), egui::Sense::hover());
    let paint = ui.painter().clone();
    let sc = ((r.width() - 24.) as f64 / (ze - za)).min((r.height() - 14.) as f64 / (top * 1.05));
    let x0 = r.center().x as f64 - 0.5 * sc * (ze + za);
    let at = |z: f64, q: f64| egui::pos2((x0 + sc * z) as f32, r.bottom() - 6. - (sc * q) as f32);
    paint.line_segment([at(za, 0.), at(ze, 0.)], (1., egui::Color32::from_gray(70)));
    let line: Vec<_> = k.z.iter().zip(&k.r).step_by(8).map(|(z, q)| at(z / rt, q / rt)).chain([at(ze, k.exit().1 / rt)]).collect();
    paint.add(egui::Shape::line(line, egui::Stroke::new(2., egui::Color32::from_rgb(205, 210, 220))));
    let handle = |id: &str, z: f64, q: f64, tip: &str| -> Option<egui::Vec2> {
        let p = at(z, q);
        let h = ui.interact(egui::Rect::from_center_size(p, egui::vec2(18., 18.)), ui.id().with(id), egui::Sense::drag()).on_hover_text(tip);
        let hot = h.hovered() || h.dragged();
        paint.circle_filled(p, if hot { 6. } else { 4.5 }, if hot { egui::Color32::from_rgb(255, 200, 120) } else { egui::Color32::from_rgb(245, 160, 70) });
        h.dragged().then(|| h.drag_delta())
    };
    let zb = -(i.contraction.sqrt() - 1.) * 1.7;
    if let Some(d) = handle("chamber", 0.5 * (za + zb.max(za)), i.contraction.sqrt(), "Chamber: up and down for width, sideways for length") {
        i.contraction = (i.contraction.sqrt() - d.y as f64 / sc).max(1.).powi(2).clamp(1.8, 10.);
        i.chamber = (i.chamber - 2. * d.x as f64 / sc).clamp(1., 12.);
    }
    let z2 = c.r_down * i.start.to_radians().sin();
    let now = i.drawn.unwrap_or_else(|| [0.2, 0.4, 0.6, 0.8].map(|f| k.radius((z2 + f * (ze - z2)) * rt) / rt));
    for n in 0..4 {
        let f = 0.2 * (n + 1) as f64;
        if let Some(d) = handle(&format!("wall{n}"), z2 + f * (ze - z2), now[n], "Wall: drag up or down") {
            if i.drawn.is_none() { i.draw_by_hand(); }
            if let Some(w) = &mut i.drawn { w[n] = (w[n] - d.y as f64 / sc).clamp(1.02, 1.3 * i.expansion.sqrt()); }
        }
    }
    if let Some(d) = handle("exit", ze, i.expansion.sqrt(), "Exit: up and down for area, sideways for length") {
        let old = i.expansion.sqrt();
        i.expansion = (old - d.y as f64 / sc).max(1.).powi(2).clamp(4., 200.);
        // The dots keep their place between the throat and the exit.
        if let Some(w) = &mut i.drawn { for q in w.iter_mut() { *q = 1. + (*q - 1.) * (i.expansion.sqrt() - 1.) / (old - 1.); } }
        if d.x != 0. && (i.drawn.is_some() || (i.bell && !i.chart)) { i.length = (i.length * (1. + d.x as f64 / sc / ze)).clamp(0.4, 1.5); }
    }
}

/// The numbers on show, for the current engine and the pinned one alike.
#[derive(Clone)]
struct Card { values: [f64; 7], bands: Option<[(f64, f64); 7]>, t: f64, heat: f64, ideal: f64, ledger: Ledger }
impl Card {
    fn quick(spec: &Spec, o: &Outcome) -> Self {
        let b = spec.burning_range()[0];
        Card { values: numbers(o, b), bands: None, t: o.chamber.t, heat: o.heat, ideal: o.ideal_isp, ledger: ledger(o, b) }
    }
    fn assessed(a: &Assessment) -> Self {
        let b = QUANTITIES.map(|q| a.bands.get(q.0));
        Card { values: b.map(|b| b.map_or(f64::NAN, |b| b.central)), bands: Some(b.map(|b| b.map_or((f64::NAN, f64::NAN), |b| (b.lo(), b.hi())))), t: a.chamber_temperature, heat: a.wall_heat_w, ideal: a.ideal_isp, ledger: a.ledger }
    }
}
struct Solved { inputs: Inputs, out: Outcome, seconds: f64, card: Card, full: Option<Assessment>, notes: Vec<String> }
type Wait<T> = Option<Mutex<mpsc::Receiver<T>>>;

#[derive(Resource)]
struct Lab { now: Inputs, sent: Option<Inputs>, job: Wait<Result<Solved, String>>, band: Wait<(Inputs, Result<Assessment, String>)>, band_for: Option<Inputs>, moved: Instant, saved: Option<PathBuf>, got: Option<Solved>, pinned: Option<Card>, shown: Shown, drawn: Option<Shown>, error: Option<String>, tracers: bool, panels: [f32; 3] }
#[derive(Resource)]
struct Shot { path: Option<String>, frames: u32, drag: Option<[f32; 4]>, held: u32 }
#[derive(Component)]
struct Part;
#[derive(Component)]
struct Orbit { yaw: f32, pitch: f32, far: f32 }

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.iter().position(|a| a == "--shot").and_then(|i| args.get(i + 1)).cloned();
    let drag = args.iter().position(|a| a == "--drag").and_then(|i| args.get(i + 1)).map(|t| t.split(',').map(|v| v.parse().expect("--drag x0,y0,x1,y1")).collect::<Vec<f32>>().try_into().expect("four numbers"));
    App::new()
        .insert_resource(ClearColor(Color::srgb(0.055, 0.06, 0.07)))
        .insert_resource(GlobalAmbientLight { brightness: 260., ..default() })
        .insert_resource(Lab { now: Inputs::default(), sent: None, job: None, band: None, band_for: None, moved: Instant::now(), saved: None, got: None, pinned: None, shown: Shown::Temperature, drawn: None, error: None, tracers: true, panels: [0.; 3] })
        .insert_resource(Shot { path, frames: 0, drag, held: 0 })
        .init_resource::<Tracers>()
        .add_plugins(DefaultPlugins.set(WindowPlugin { primary_window: Some(Window { title: "CRUCIBLE".into(), resolution: (1500, 900).into(), ..default() }), ..default() }))
        .add_plugins(EguiPlugin::default())
        .add_systems(Startup, setup)
        .add_systems(Update, (mouse, solve, draw, orbit, tracers, shoot).chain())
        .add_systems(EguiPrimaryContextPass, panels)
        .run();
}

fn setup(mut commands: Commands, mut egui: ResMut<EguiGlobalSettings>) {
    egui.auto_create_primary_context = false;
    commands.spawn((Camera3d::default(), Transform::default(), Orbit { yaw: 0.35, pitch: 0.30, far: 8.2 }));
    // The interface has its own camera, laid over the engine's view.
    let over = CameraOutputMode::Write { blend_state: Some(BlendState::ALPHA_BLENDING), clear_color: ClearColorConfig::None };
    commands.spawn((Camera2d, PrimaryEguiContext, Camera { order: 1, output_mode: over, clear_color: ClearColorConfig::Custom(Color::NONE), ..default() }, RenderLayers::none()));
    commands.spawn((DirectionalLight { illuminance: 5500., ..default() }, Transform::from_xyz(3., 5., 6.).looking_at(Vec3::ZERO, Vec3::Y)));
}

/// Runs the solver on its own thread whenever the inputs have changed and it is free.
fn solve(mut lab: ResMut<Lab>) {
    let done = lab.job.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
    if let Some(r) = done {
        lab.job = None;
        match r {
            Ok(s) => { lab.got = Some(s); lab.drawn = None; lab.error = None; }
            Err(e) => lab.error = Some(e),
        }
    }
    if lab.job.is_none() && lab.sent != Some(lab.now) {
        let (tx, rx) = mpsc::channel();
        let i = lab.now;
        std::thread::spawn(move || {
            let t = Instant::now();
            let spec = i.spec();
            let r = std::panic::catch_unwind(|| run(&spec.engine(), &Settings::default()));
            let _ = tx.send(match r {
                Ok(o) if o.converged && o.isp_vac.is_finite() => Ok(Solved { inputs: i, seconds: t.elapsed().as_secs_f64(), card: Card::quick(&spec, &o), notes: warnings(&spec, &o), out: o, full: None }),
                Ok(_) => Err("The flow did not settle for this shape. The picture shows the last engine that did.".into()),
                Err(_) => Err("This combination is outside what the gas model covers. The picture shows the last engine that worked.".into()),
            });
        });
        lab.job = Some(Mutex::new(rx));
        lab.sent = Some(i);
        lab.moved = Instant::now();
        lab.saved = None;
    }
    // Once the shape has been left alone for a moment, work out the error band: six more solutions.
    let done = lab.band.as_ref().and_then(|j| j.lock().unwrap().try_recv().ok());
    if let Some((i, r)) = done {
        lab.band = None;
        if let (Some(s), Ok(a)) = (&mut lab.got, r) {
            if s.inputs == i { s.card = Card::assessed(&a); s.full = Some(a); }
        }
    }
    let ready = lab.got.as_ref().is_some_and(|s| s.inputs == lab.now && s.full.is_none());
    if ready && lab.job.is_none() && lab.band.is_none() && lab.band_for != Some(lab.now) && lab.moved.elapsed().as_secs_f64() > 1.5 {
        let (tx, rx) = mpsc::channel();
        let i = lab.now;
        std::thread::spawn(move || { let _ = tx.send((i, assess(&i.spec(), 16).map(|a| a.0))); });
        lab.band = Some(Mutex::new(rx));
        lab.band_for = Some(i);
    }
}

fn draw(mut commands: Commands, mut lab: ResMut<Lab>, old: Query<Entity, With<Part>>, mut meshes: ResMut<Assets<Mesh>>, mut mats: ResMut<Assets<StandardMaterial>>, mut tr: ResMut<Tracers>) {
    if lab.drawn == Some(lab.shown) { return }
    let shown = lab.shown;
    let Some(s) = &lab.got else { return };
    for e in &old { commands.entity(e).despawn(); }
    let metal = mats.add(StandardMaterial { base_color: Color::WHITE, metallic: 0.35, perceptual_roughness: 0.55, cull_mode: None, double_sided: true, ..default() });
    let flat = mats.add(StandardMaterial { base_color: Color::WHITE, unlit: true, cull_mode: None, ..default() });
    commands.spawn((Part, Mesh3d(meshes.add(view::wall(&s.out))), MeshMaterial3d(metal)));
    commands.spawn((Part, Mesh3d(meshes.add(view::section(&s.out.field, shown))), MeshMaterial3d(flat)));
    if lab.drawn.is_none() { tr.reset(&s.out.field); }
    lab.drawn = Some(shown);
}

fn tracers(lab: Res<Lab>, mut tr: ResMut<Tracers>, time: Res<Time>, mut gizmos: Gizmos) {
    if let (true, Some(s)) = (lab.tracers, &lab.got) { tr.step(&s.out.field, time.delta_secs_f64().min(0.05), &mut gizmos); }
}

fn orbit(lab: Res<Lab>, window: Single<&Window, With<PrimaryWindow>>, buttons: Res<ButtonInput<MouseButton>>, motion: Res<AccumulatedMouseMotion>, scroll: Res<AccumulatedMouseScroll>, mut cam: Single<(&mut Transform, &mut Camera, &mut Orbit)>) {
    let (t, camera, o) = &mut *cam;
    let k = window.scale_factor();
    let (l, r, b) = (lab.panels[0] * k, lab.panels[1] * k, lab.panels[2] * k);
    let size = window.physical_size();
    let width = (size.x as f32 - l - r).max(64.) as u32;
    if size.y > 0 { camera.viewport = Some(Viewport { physical_position: UVec2::new((l as u32).min(size.x.saturating_sub(width)), 0), physical_size: UVec2::new(width.min(size.x), (size.y as f32 - b).max(64.) as u32), ..default() }); }
    let inside = window.cursor_position().is_some_and(|p| p.x > lab.panels[0] && p.x < window.width() - lab.panels[1] && p.y < window.height() - lab.panels[2]);
    if inside {
        if buttons.pressed(MouseButton::Left) { o.yaw -= motion.delta.x * 0.006; o.pitch = (o.pitch + motion.delta.y * 0.006).clamp(-1.5, 1.5); }
        o.far = (o.far * (1. - scroll.delta.y * 0.02)).clamp(2., 30.);
    }
    let q = Quat::from_rotation_y(o.yaw) * Quat::from_rotation_x(-o.pitch);
    **t = Transform::from_translation(q * Vec3::Z * o.far).looking_at(Vec3::ZERO, Vec3::Y);
}

/// The scripted drag of `--drag`: the same messages a hand on the mouse produces.
fn mouse(mut shot: ResMut<Shot>, lab: Res<Lab>, window: Single<Entity, With<PrimaryWindow>>, mut all: MessageWriter<WindowEvent>, mut moved: MessageWriter<CursorMoved>) {
    let Some([x0, y0, x1, y1]) = shot.drag else { return };
    if lab.got.is_none() { return }
    shot.held += 1;
    let k = shot.held;
    let f = ((k as f32 - 20.) / 30.).clamp(0., 1.);
    let m = CursorMoved { window: *window, position: Vec2::new(x0 + f * (x1 - x0), y0 + f * (y1 - y0)), delta: None };
    moved.write(m.clone());
    all.write(WindowEvent::CursorMoved(m));
    let press = |state| WindowEvent::MouseButtonInput(MouseButtonInput { button: MouseButton::Left, state, window: *window });
    if k == 10 { all.write(press(ButtonState::Pressed)); }
    if k == 60 { all.write(press(ButtonState::Released)); shot.drag = None; }
}

fn shoot(mut shot: ResMut<Shot>, lab: Res<Lab>, mut commands: Commands, mut exit: MessageWriter<AppExit>) {
    let Some(p) = shot.path.clone() else { return };
    if shot.drag.is_none() && lab.got.as_ref().is_some_and(|s| s.full.is_some() && s.inputs == lab.now) { shot.frames += 1; }
    if shot.frames == 90 { commands.spawn(Screenshot::primary_window()).observe(save_to_disk(p)); }
    if shot.frames == 150 { exit.write(AppExit::Success); }
}

/// Secondary text: quieter than the labels but still easy to read.
const DIM: egui::Color32 = egui::Color32::from_gray(165);
fn bar(ui: &mut egui::Ui, name: &str, share: f64, hue: egui::Color32) {
    ui.horizontal(|ui| {
        ui.allocate_ui_with_layout(egui::vec2(184., 16.), egui::Layout::left_to_right(egui::Align::Center), |ui| { ui.set_min_width(184.); ui.label(name) });
        let (r, _) = ui.allocate_exact_size(egui::vec2(86., 12.), egui::Sense::hover());
        ui.painter().rect_filled(r, 2., egui::Color32::from_gray(44));
        let w = r.width() * (share.abs() as f32).min(1.);
        ui.painter().rect_filled(egui::Rect::from_min_size(r.min, egui::vec2(w, r.height())), 2., hue);
        ui.monospace(format!("{:6.2}%", 100. * share));
    });
}
fn plot(ui: &mut egui::Ui, title: &str, x: &[f64], y: &[f64]) {
    ui.label(title);
    let (r, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 74.), egui::Sense::hover());
    ui.painter().rect_filled(r, 3., egui::Color32::from_gray(30));
    let (a, b) = (x[0], x[x.len() - 1]);
    let top = y.iter().copied().fold(1e-12, f64::max);
    let at = |i: usize| egui::pos2(r.left() + r.width() * ((x[i] - a) / (b - a)) as f32, r.bottom() - 3. - (r.height() - 8.) * (y[i].max(0.) / top) as f32);
    let t = r.left() + r.width() * ((0. - a) / (b - a)) as f32;
    ui.painter().line_segment([egui::pos2(t, r.top()), egui::pos2(t, r.bottom())], (1., egui::Color32::from_gray(75)));
    ui.painter().text(egui::pos2(t + 3., r.top() + 2.), egui::Align2::LEFT_TOP, "throat", egui::FontId::proportional(10.), egui::Color32::from_gray(130));
    ui.painter().add(egui::Shape::line((0..x.len()).map(at).collect(), egui::Stroke::new(1.6, egui::Color32::from_rgb(245, 170, 80))));
}

fn panels(mut contexts: EguiContexts, mut lab: ResMut<Lab>) -> Result {
    let ctx = contexts.ctx_mut()?;
    let mut root = egui::Ui::new(ctx.clone(), "root".into(), egui::UiBuilder::new().layer_id(egui::LayerId::background()).max_rect(ctx.viewport_rect()));
    let lab = &mut *lab;
    let left = egui::Panel::left("inputs").resizable(false).exact_size(300.).show(&mut root, |ui| {
        ui.add_space(6.);
        ui.heading("Engine");
        let i = &mut lab.now;
        let before = i.kind;
        egui::ComboBox::from_id_salt("kind").width(250.).selected_text(KINDS[i.kind].0).show_ui(ui, |ui| for (k, n) in KINDS.iter().enumerate() { ui.selectable_value(&mut i.kind, k, n.0); });
        if i.kind != before && !i.nuclear() { i.ratio = KINDS[i.kind].3; }
        ui.spacing_mut().slider_width = 130.;
        if i.nuclear() { ui.add(egui::Slider::new(&mut i.t_core, 1000.0..=3300.).text("hydrogen K")); } else { let c = KINDS[i.kind].3; ui.add(egui::Slider::new(&mut i.ratio, 0.5 * c..=1.6 * c).text("mixture ratio")); }
        ui.add(egui::Slider::new(&mut i.p_mpa, 0.3..=25.).logarithmic(true).text("pressure MPa"));
        ui.separator();
        ui.strong("Shape");
        ui.add(egui::Slider::new(&mut i.rt_mm, 5.0..=500.).logarithmic(true).text("throat mm"));
        ui.add(egui::Slider::new(&mut i.contraction, 1.8..=10.).text("contraction"));
        ui.add(egui::Slider::new(&mut i.chamber, 1.0..=12.).text("chamber length"));
        ui.add(egui::Slider::new(&mut i.expansion, 4.0..=200.).logarithmic(true).text("expansion"));
        ui.horizontal(|ui| {
            if ui.selectable_label(i.drawn.is_none() && i.bell, "Bell").clicked() { (i.bell, i.drawn) = (true, None); }
            if ui.selectable_label(i.drawn.is_none() && !i.bell, "Cone").clicked() { (i.bell, i.drawn) = (false, None); }
            if ui.selectable_label(i.drawn.is_some(), "Drawn").clicked() { i.draw_by_hand(); }
        });
        if i.drawn.is_some() {
            ui.add(egui::Slider::new(&mut i.length, 0.4..=1.5).text("length"));
            ui.add(egui::Slider::new(&mut i.start, 5.0..=45.).text("start angle"));
            ui.colored_label(DIM, "Drag the dots on the wall below.");
        } else if i.bell {
            ui.checkbox(&mut i.chart, "Rao's best angles");
            if i.chart {
                ui.horizontal(|ui| for l in [0.6, 0.8, 0.9] { ui.selectable_value(&mut i.length, l, format!("{:.0}% length", l * 100.)); });
                if ![0.6, 0.8, 0.9].contains(&i.length) { i.length = 0.8; }
                if let Nozzle::Bell { start_deg, end_deg, .. } = rao_bell(i.expansion, i.length) { (i.start, i.end) = (start_deg, end_deg); }
            } else {
                ui.add(egui::Slider::new(&mut i.length, 0.5..=1.2).text("length"));
                ui.add(egui::Slider::new(&mut i.start, 15.0..=45.).text("start angle"));
                ui.add(egui::Slider::new(&mut i.end, 1.0..=20.).text("end angle"));
            }
        } else { ui.add(egui::Slider::new(&mut i.half, 5.0..=30.).text("half angle")); }
        ui.separator();
        ui.strong("Wall");
        ui.add(egui::Slider::new(&mut i.wall_t, 300.0..=2200.).text("wall K"));
        if !i.nuclear() { ui.checkbox(&mut i.regen, "cooled by its own propellant"); }
        ui.separator();
        ui.strong("Color shows");
        for s in Shown::ALL { ui.radio_value(&mut lab.shown, s, s.name()); }
        ui.checkbox(&mut lab.tracers, "moving tracers");
        if let Some(s) = &lab.got {
            let (lo, hi) = lab.shown.range(&s.out.field);
            let (r, _) = ui.allocate_exact_size(egui::vec2(250., 14.), egui::Sense::hover());
            for k in 0..125 { let c = view::color(k as f64 / 124.); ui.painter().rect_filled(egui::Rect::from_min_size(r.min + egui::vec2(k as f32 * 2., 0.), egui::vec2(2.5, 14.)), 0., egui::Color32::from_rgb((c[0] * 255.) as u8, (c[1] * 255.) as u8, (c[2] * 255.) as u8)); }
            ui.horizontal(|ui| { ui.label(lab.shown.label(lo)); ui.add_space(190.); ui.label(lab.shown.label(hi)); });
        }
        ui.add_space(6.);
        ui.colored_label(DIM, "Drag to turn, scroll to zoom.");
    }).response.rect.width();
    let right = egui::Panel::right("results").resizable(false).exact_size(360.).show(&mut root, |ui| {
        ui.add_space(6.);
        ui.heading("Result");
        if let Some(e) = &lab.error { ui.colored_label(egui::Color32::from_rgb(255, 150, 90), e); }
        let Some(s) = &lab.got else { ui.label("Solving the first engine..."); ui.spinner(); return };
        let (o, c) = (&s.out, &s.card);
        ui.horizontal(|ui| {
            if lab.job.is_some() { ui.spinner(); ui.label("solving..."); } else if lab.band.is_some() { ui.spinner(); ui.label("working out the error band..."); } else { ui.colored_label(DIM, format!("solved in {:.1} s", s.seconds)); }
        });
        egui::Grid::new("numbers").num_columns(3).spacing([10., 3.]).show(ui, |ui| {
            let p = lab.pinned.as_ref();
            let mut row = |n: &str, v: f64, w: Option<f64>, band: Option<(f64, f64)>, d: usize, u: &str| {
                ui.label(n); ui.strong(format!("{v:.d$} {u}"));
                if let Some(w) = w { let x = v - w; ui.colored_label(if x >= 0. { egui::Color32::from_rgb(120, 200, 140) } else { egui::Color32::from_rgb(235, 130, 110) }, format!("{x:+.d$}")); }
                else if let Some((a, b)) = band { ui.colored_label(DIM, format!("{a:.d$} to {b:.d$}")); }
                ui.end_row();
            };
            for (n, q, k, d, u) in [("Specific impulse, vacuum", 0, 1., 1, "s"), ("Thrust, vacuum", 2, 1e-3, 2, "kN"), ("Thrust, sea level", 3, 1e-3, 2, "kN"), ("Propellant flow", 4, 1., 3, "kg/s"), ("Efficiency", 6, 100., 1, "%")] {
                if q == 3 && separated(o) { continue }
                row(n, k * c.values[q], p.map(|p| k * p.values[q]), c.bands.map(|b| (k * b[q].0, k * b[q].1)), d, u);
            }
            row("Chamber temperature", c.t, p.map(|p| p.t), None, 0, "K");
            row("Heat into the wall", c.heat / 1e6, p.map(|p| p.heat / 1e6), None, 2, "MW");
            row("Perfect engine would give", c.ideal, p.map(|p| p.ideal), None, 1, "s");
        });
        ui.horizontal(|ui| {
            if ui.button("Pin this to compare").clicked() { lab.pinned = Some(c.clone()); }
            if lab.pinned.is_some() && ui.button("Clear").clicked() { lab.pinned = None; }
            if let Some(a) = &s.full { if ui.button("Save run").clicked() { lab.saved = a.save(&PathBuf::from("runs")).ok(); } }
        });
        if let Some(f) = &lab.saved { ui.colored_label(DIM, format!("saved {}", f.display())); }
        for n in &s.notes { ui.colored_label(egui::Color32::from_rgb(240, 200, 110), n); }
        if let Some(a) = &s.full {
            let mut v: Vec<_> = a.bands["isp_vac"].sources.iter().map(|s| (s.name.as_str(), (s.low_end.abs()).max(s.high_end.abs()))).collect();
            v.sort_by(|a, b| b.1.total_cmp(&a.1));
            ui.colored_label(DIM, format!("Least certain: {} (up to {:.1} s), then {} ({:.1} s).", v[0].0, v[0].1, v[1].0, v[1].1));
        }
        ui.separator();
        ui.strong("Where the energy goes");
        for (n, w) in c.ledger.lines() {
            if n.starts_with("residual") || (n.starts_with("unmixed") && w.abs() < 1e-9 * c.ledger.available) || (n.starts_with("heat into") && w == 0.) { continue }
            let hue = if n == "directed jet" { egui::Color32::from_rgb(110, 190, 140) } else if n.starts_with("exit") { egui::Color32::from_rgb(110, 150, 210) } else { egui::Color32::from_rgb(220, 130, 90) };
            bar(ui, n, w / c.ledger.available, hue);
        }
        ui.separator();
        let x: Vec<f64> = o.wall_p.iter().map(|w| w.0).collect();
        plot(ui, &format!("Heat flux along the wall, peak {:.1} MW/m2", o.layer.iter().map(|l| l.q).fold(0., f64::max) / 1e6), &x, &o.layer.iter().map(|l| l.q).collect::<Vec<_>>());
        plot(ui, &format!("Pressure along the wall, from {:.1} bar", o.wall_p[0].1 / 1e5), &x, &o.wall_p.iter().map(|w| w.1).collect::<Vec<_>>());
    }).response.rect.width();
    let bottom = egui::Panel::bottom("shape").resizable(false).exact_size(150.).show(&mut root, |ui| { ui.add_space(4.); editor(ui, &mut lab.now); }).response.rect.height();
    lab.panels = [left, right, bottom];
    Ok(())
}
