//! The CRUCIBLE window: set an engine's shape and supplies, watch it run, and see where its energy goes.
//! `crucible-app --shot FILE.png [--slice] [--still] [--early] [--tall PIXELS] [--show N] [--injector] [--sweep] [--engine N] [--film SHARE] [--expansion E] [--wait SECONDS] [--drag x0,y0,x1,y1]
//! [--runs FOLDER [--pick NAME] [--beside NAME] [--point N [--flow]] [--quantity N] [--new] [--ask-delete] [--go]]` runs the starting engine, pulls the mouse from
//! one point to the other with real input events if asked, saves one picture and quits.
mod lab;
mod panels;
mod remote;
mod resolve;
mod runs;
mod view;
use bevy::{camera::{visibility::RenderLayers, CameraOutputMode, ImageRenderTarget, RenderTarget, ScalingMode, Viewport}, input::{mouse::{AccumulatedMouseMotion, AccumulatedMouseScroll, MouseButtonInput}, ButtonState}, prelude::*, render::{render_resource::{BlendState, TextureFormat}, view::screenshot::{save_to_disk, Screenshot, ScreenshotCaptured}}, window::{PrimaryWindow, WindowEvent}, winit::WinitSettings};
use bevy_egui::{EguiGlobalSettings, EguiPlugin, EguiPrimaryContextPass, PrimaryEguiContext};
use lab::Lab;
use std::{sync::Arc, time::Duration};
use view::{FlowMaterial, Look, Net, Shown, Tracers};

#[derive(Resource)]
struct Shot { path: Option<String>, frames: u32, drag: Option<[f32; 4]>, held: u32, wait: f32, image: Option<Handle<Image>>, early: bool }
/// Size of an off-screen picture, at two pixels per point.
static OFF: std::sync::OnceLock<UVec2> = std::sync::OnceLock::new();
fn off_size() -> UVec2 { *OFF.get_or_init(|| UVec2::new(3000, std::env::args().skip_while(|a| a != "--tall").nth(1).map_or(1800, |v| v.parse().unwrap()))) }
/// The off-screen target. Cameras and the picture must name it with the same scale, or the picture comes out blank.
fn off(handle: Handle<Image>) -> RenderTarget { RenderTarget::Image(ImageRenderTarget { handle, scale_factor: 2. }) }
#[derive(Component)]
struct Part;
#[derive(Component)]
struct Orbit { yaw: f32, pitch: f32, far: f32, pan: Vec2, zoom: f32 }
/// What is drawn now, so that only what changed is rebuilt.
#[derive(Resource, Default)]
struct Drawn { net: Option<Arc<Net>>, flat: bool, shown: Option<Shown>, image: Handle<Image>, material: Handle<FlowMaterial>, pub range: (f32, f32), gain: f32 }

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let after = |f: &str| args.iter().position(|a| a == f).and_then(|i| args.get(i + 1)).cloned();
    let has = |f: &str| args.iter().any(|a| a == f);
    let path = after("--shot");
    let drag = after("--drag").map(|t| t.split(',').map(|v| v.parse().expect("--drag x0,y0,x1,y1")).collect::<Vec<f32>>().try_into().expect("four numbers"));
    let mut lab = Lab::default();
    if let Some(v) = after("--engine") { lab.now.kind = v.parse().unwrap(); lab.now.ratio = lab::KINDS[lab.now.kind].3; }
    if let Some(v) = after("--film") { lab.now.cool.film = v.parse().unwrap(); }
    lab.now.expansion = after("--expansion").map_or(lab.now.expansion, |v| v.parse().unwrap());
    // `--spike SHARE`: an aerospike with this share of its spike kept; `--km KM`: the altitude.
    if let Some(v) = after("--spike") { lab.now.spike = Some(lab::SpikeIn { length: v.parse().unwrap(), tilt: None, profile: Default::default() }); }
    if let Some(v) = after("--km") { lab.km = v.parse().unwrap(); }
    if let Some(v) = after("--show") { lab.shown = Shown::ALL[v.parse::<usize>().unwrap()]; }
    if has("--injector") { lab.now.inj = Some(lab::InjectorIn { element: crucible::injector::Element::ShearCoax, elements: Some(120), drop_ox: 0.2, drop_fuel: 0.2, gas: crucible::injector::GasSide::Fuel, recessed: false }); }
    if has("--away") { lab.compute.away = true; }
    if has("--sweep") { lab.run_sweep(); }
    // The list of runs: which folder, which run, which second run, which point of a sweep, and the flow inside it.
    if let Some(f) = after("--runs") {
        lab.desk = runs::Desk::at(f.into());
        lab.desk.on = true;
        let find = |n: String| lab.desk.shelf.read(|v| v.iter().find(|r| r.run.name == n).map(|r| r.id.clone())).unwrap_or_else(|| panic!("no run called {n}"));
        let (pick, other) = (after("--pick").map(find), after("--beside").map(find));
        if let Some(id) = pick { lab.desk.choose(&id); }
        lab.desk.other = other;
        if let Some(q) = after("--quantity") { lab.desk.quantity = q.parse().unwrap(); }
        if has("--ask-delete") { lab.desk.asking = lab.desk.pick.clone(); }
        if has("--new") { runs::add(&mut lab); }
        if let Some(k) = after("--point") { let r = lab.desk.picked().unwrap(); let k = r.run.steps()[k.parse::<usize>().unwrap()].key.clone(); lab.desk.point = Some(k.clone()); if has("--flow") { lab.desk.look_inside(&r, &k); } }
        if has("--go") { lab.desk.shelf.held.store(false, std::sync::atomic::Ordering::Relaxed); }
    }
    if has("--slice") { lab.flat = false; }
    if has("--still") { lab.tracers = false; }
    let mut app = App::new();
    app.insert_resource(ClearColor(Color::srgb(0.012, 0.016, 0.045)))
        .insert_resource(GlobalAmbientLight { brightness: 260., ..default() })
        .insert_resource(lab)
        .insert_resource(Shot { wait: after("--wait").map_or(0., |v| v.parse().unwrap()), path: path.clone(), frames: 0, drag, held: 0, image: None, early: has("--early") })
        .init_resource::<Tracers>()
        .init_resource::<Drawn>()
        .add_plugins(DefaultPlugins.set(WindowPlugin { primary_window: Some(Window { title: "CRUCIBLE".into(), resolution: (1500, 900).into(), visible: path.is_none() || drag.is_some(), ..default() }), ..default() }))
        .add_plugins((EguiPlugin::default(), view::FlowPlugin))
        .add_systems(Startup, setup)
        .add_systems(Last, (breathe, leave))
        .add_systems(Update, (mouse, |mut l: ResMut<Lab>| l.tick(), draw, orbit, tracers, shoot).chain())
        .add_systems(EguiPrimaryContextPass, panels::panels);
    if path.is_none() {
        // Out of sight, the window only looks in twice a second.
        let mut w = WinitSettings::game();
        w.unfocused_mode = bevy::winit::UpdateMode::reactive_low_power(Duration::from_millis(500));
        app.insert_resource(w);
    } else {
        app.insert_resource(WinitSettings::continuous());
    }
    app.run();
}

/// End at once when asked to. Bevy 0.19 sometimes waits forever for its drawing thread on the way out, with the solvers still working behind a
/// window that is gone. Nothing is lost: every finished step of a run is already on disk.
fn leave(mut asked: MessageReader<AppExit>) { if asked.read().next().is_some() { std::process::exit(0) } }

/// Hold the frame rate down. A window that is covered gets no pacing from the screen and would otherwise draw as fast as it can.
fn breathe(shot: Res<Shot>, window: Query<&Window, With<PrimaryWindow>>, mut hidden: MessageReader<bevy::window::WindowOccluded>, mut state: Local<(bool, Option<std::time::Instant>)>) {
    for h in hidden.read() { state.0 = h.occluded; }
    if shot.path.is_some() { return }
    let watched = window.single().is_ok_and(|w| w.focused) && !state.0;
    let least = Duration::from_millis(if watched { 16 } else { 250 });
    if let Some(rest) = state.1.and_then(|t| least.checked_sub(t.elapsed())) { std::thread::sleep(rest); }
    state.1 = Some(std::time::Instant::now());
}

fn setup(mut commands: Commands, mut egui: ResMut<EguiGlobalSettings>, mut shot: ResMut<Shot>, mut images: ResMut<Assets<Image>>) {
    egui.auto_create_primary_context = false;
    // Pictures are drawn off screen: a window hidden behind others is not drawn at all.
    if shot.path.is_some() && shot.drag.is_none() {
        shot.image = Some(images.add(Image::new_target_texture(off_size().x, off_size().y, TextureFormat::Rgba8UnormSrgb, None)));
    }
    let target = || shot.image.clone().map_or_else(RenderTarget::default, off);
    commands.spawn((target(), Camera3d::default(), Transform::default(), Orbit { yaw: 0.35, pitch: 0.30, far: 8.2, pan: Vec2::ZERO, zoom: 1. }));
    // The interface has its own camera, laid over the engine's view.
    let over = CameraOutputMode::Write { blend_state: Some(BlendState::ALPHA_BLENDING), clear_color: ClearColorConfig::None };
    commands.spawn((target(), Camera2d, PrimaryEguiContext, Camera { order: 1, output_mode: over, clear_color: ClearColorConfig::Custom(Color::NONE), ..default() }, RenderLayers::none()));
    commands.spawn((DirectionalLight { illuminance: 5500., ..default() }, Transform::from_xyz(3., 5., 6.).looking_at(Vec3::ZERO, Vec3::Y)));
}

#[allow(clippy::too_many_arguments)]
fn draw(mut commands: Commands, mut lab: ResMut<Lab>, mut d: ResMut<Drawn>, old: Query<Entity, With<Part>>, mut meshes: ResMut<Assets<Mesh>>, mut mats: ResMut<Assets<StandardMaterial>>, mut flows: ResMut<Assets<FlowMaterial>>, mut images: ResMut<Assets<Image>>, mut tr: ResMut<Tracers>) {
    if !lab.dirty && d.flat == lab.flat && d.shown == Some(lab.shown) { return }
    let Some(f) = lab.frame().cloned() else { return };
    let new_net = d.net.as_ref().is_none_or(|n| !Arc::ptr_eq(n, &f.net) && **n != *f.net);
    (d.range, d.gain) = (lab.shown.range(&f), view::gain(&f));
    lab.range = d.range;
    let look = Look { lo: d.range.0, hi: d.range.1, gain: d.gain, schlieren: (lab.shown == Shown::Schlieren) as u32 as f32 };
    let pic = view::image(&f, lab.shown);
    if new_net || d.flat != lab.flat || d.shown.is_none() {
        for e in &old { commands.entity(e).despawn(); }
        d.image = images.add(pic);
        d.material = flows.add(FlowMaterial { look, cells: d.image.clone() });
        let metal = mats.add(StandardMaterial { base_color: Color::WHITE, metallic: 0.35, perceptual_roughness: 0.55, cull_mode: None, double_sided: true, unlit: lab.flat, ..default() });
        commands.spawn((Part, Mesh3d(meshes.add(view::wall(&f.net, lab.flat))), MeshMaterial3d(metal)));
        commands.spawn((Part, Mesh3d(meshes.add(view::section(&f.net, lab.flat))), MeshMaterial3d(d.material.clone())));
        if new_net { tr.reset(&f.net); }
    } else {
        d.image = images.add(pic);
        let image = d.image.clone();
        if let Some(mut m) = flows.get_mut(&d.material) { (m.look, m.cells) = (look, image); }
    }
    (d.net, d.flat, d.shown) = (Some(f.net.clone()), lab.flat, Some(lab.shown));
    lab.dirty = false;
}

fn tracers(lab: Res<Lab>, mut tr: ResMut<Tracers>, time: Res<Time>, mut gizmos: Gizmos) {
    if let (true, Some(f)) = (lab.tracers && lab.shown != Shown::Schlieren, lab.frame()) { tr.step(f, lab.flat, time.delta_secs_f64().min(0.05), &mut gizmos); }
}

fn orbit(shot: Res<Shot>, mut lab: ResMut<Lab>, window: Single<&Window, With<PrimaryWindow>>, buttons: Res<ButtonInput<MouseButton>>, motion: Res<AccumulatedMouseMotion>, scroll: Res<AccumulatedMouseScroll>, mut cam: Single<(&mut Transform, &mut Camera, &mut Projection, &mut Orbit, &GlobalTransform)>) {
    let (t, camera, projection, o, seen) = &mut *cam;
    let k = if shot.image.is_some() { 2. } else { window.scale_factor() };
    let (l, r, b) = (lab.panels[0] * k, lab.panels[1] * k, lab.panels[2] * k);
    let size = if shot.image.is_some() { off_size() } else { window.physical_size() };
    let width = (size.x as f32 - l - r).max(64.) as u32;
    let height = (size.y as f32 - b).max(64.) as u32;
    if size.y > 0 { camera.viewport = Some(Viewport { physical_position: UVec2::new((l as u32).min(size.x.saturating_sub(width)), 0), physical_size: UVec2::new(width.min(size.x), height.min(size.y)), ..default() }); }
    let inside = window.cursor_position().is_some_and(|p| p.x > lab.panels[0] && p.x < window.width() - lab.panels[1] && p.y > 40. && p.y < window.height() - lab.panels[2]);
    // Scene units per logical pixel in the flat view: the engine is 6 units long.
    let unit = (6.7 / (width as f32 / k)).max(3.4 / (height as f32 / k)) * o.zoom;
    // Where the cursor points in the engine, in meters.
    let probe = window.cursor_position().filter(|_| inside && lab.flat).and_then(|p| camera.viewport_to_world_2d(seen, p).ok()).and_then(|w| lab.frame().map(|f| { let (s, zc) = view::scale(&f.net); (w.x as f64 / s as f64 + zc, w.y.abs() as f64 / s as f64) }));
    if lab.probe != probe { lab.bypass_change_detection().probe = probe; }
    if inside {
        if buttons.pressed(MouseButton::Left) {
            if lab.flat { o.pan += Vec2::new(-motion.delta.x, motion.delta.y) * unit; } else { o.yaw -= motion.delta.x * 0.006; o.pitch = (o.pitch + motion.delta.y * 0.006).clamp(-1.5, 1.5); }
        }
        if lab.flat { o.zoom = (o.zoom * (1. - scroll.delta.y * 0.02)).clamp(0.02, 3.); } else { o.far = (o.far * (1. - scroll.delta.y * 0.02)).clamp(2., 30.); }
        if buttons.just_pressed(MouseButton::Right) { (o.pan, o.zoom, o.yaw, o.pitch, o.far) = (Vec2::ZERO, 1., 0.35, 0.30, 8.2); }
    }
    if lab.flat {
        **t = Transform::from_translation(Vec3::new(o.pan.x, o.pan.y, 10.)).looking_at(Vec3::new(o.pan.x, o.pan.y, 0.), Vec3::Y);
        **projection = Projection::Orthographic(OrthographicProjection { scaling_mode: ScalingMode::AutoMin { min_width: 6.7 * o.zoom, min_height: 3.4 * o.zoom }, ..OrthographicProjection::default_3d() });
    } else {
        let q = Quat::from_rotation_y(o.yaw) * Quat::from_rotation_x(-o.pitch);
        // A narrow view stands further back, so that the exit stays in the picture.
        let back = (1.09 * height as f32 / width as f32).max(1.);
        **t = Transform::from_translation(q * Vec3::Z * o.far * back).looking_at(Vec3::ZERO, Vec3::Y);
        if !matches!(**projection, Projection::Perspective(_)) { **projection = Projection::default(); }
    }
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
    let shape = |when: &str| { let c = lab.now.spec().shape; println!("{when} the drag: exit area ratio {:.3}, nozzle {:?}", c.expansion, c.nozzle); };
    if k == 9 { shape("before"); }
    if k == 10 { all.write(press(ButtonState::Pressed)); }
    if k == 75 { shape("after"); shot.drag = None; }
    if k == 60 { all.write(press(ButtonState::Released)); }
}
fn shoot(mut shot: ResMut<Shot>, lab: Res<Lab>, time: Res<Time>, mut commands: Commands) {
    let Some(p) = shot.path.clone() else { return };
    let ready = lab.got.as_ref().is_some_and(|s| s.full.is_some() && s.inputs == lab.now) && (lab.fine_now().is_some() || lab.now.spike.is_some()) || shot.early && lab.got.is_some() || lab.desk.on && lab.desk.settled();
    if shot.drag.is_some() || !ready || shot.frames > 0 { return }
    // Counted in seconds: off screen, frames go by as fast as they can be drawn.
    shot.wait -= time.delta_secs();
    if shot.wait > -1. { return }
    shot.frames = 1;
    let mut save = save_to_disk(p);
    commands.spawn(shot.image.clone().map_or_else(Screenshot::primary_window, |h| Screenshot(off(h)))).observe(move |got: On<ScreenshotCaptured>, mut exit: MessageWriter<AppExit>| { save(got); exit.write(AppExit::Success); });
}
