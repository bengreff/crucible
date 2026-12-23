//! The CRUCIBLE window: set an engine's shape and supplies, watch it run, and see where its energy goes.
//! `crucible-app [FILE]` opens an engine, a saved run or a figure made here.
//! `crucible-app [FILE] --shot FILE.png [--slice] [--still] [--early] [--finish] [--time] [--cores N] [--tall PIXELS] [--show LAYER] [--dock shape|wall|vary] [--sweep] [--against FILE] [--do COMMAND,...] [--km KM] [--wait SECONDS] [--drag x0,y0,x1,y1]
//! [--figure FILE.pdf|svg|png] [--runs FOLDER [--pick NAME] [--beside NAME] [--point N [--flow]] [--quantity N] [--new] [--ask-delete] [--go]]` works the engine out,
//! pulls the mouse from one point to the other with real input events if asked, saves one picture of the window (and the flow as a figure) and quits. `--against`: this engine is then pinned and FILE is put on the controls.
//! `--do`: menu commands by their names in `bar.rs`.
//! A window that takes pictures neither reads nor writes what the last window remembered.
mod bar;
mod case;
mod controls;
mod doc;
mod export;
mod feed;
mod figure;
mod guide;
mod lab;
mod overview;
mod panels;
mod rank;
mod remote;
mod resolve;
mod results;
mod runs;
mod shape;
#[cfg(test)]
mod tests;
mod view;
use bevy::{camera::{visibility::RenderLayers, CameraOutputMode, ImageRenderTarget, RenderTarget, ScalingMode, Viewport}, input::{mouse::{AccumulatedMouseMotion, AccumulatedMouseScroll, MouseButtonInput}, ButtonState}, prelude::*, render::{render_resource::{BlendState, TextureFormat}, view::screenshot::{save_to_disk, Screenshot, ScreenshotCaptured}}, window::{PrimaryWindow, WindowEvent}, winit::WinitSettings};
use bevy_egui::{EguiGlobalSettings, EguiPlugin, EguiPrimaryContextPass, PrimaryEguiContext};
use lab::Lab;
use std::{sync::Arc, time::{Duration, Instant}};
use view::{FlowMaterial, Look, Net, Tracers, SHOCKS};

#[derive(Resource)]
struct Shot { path: Option<String>, figure: Option<std::path::PathBuf>, frames: u32, drag: Option<[f32; 4]>, held: u32, wait: f32, image: Option<Handle<Image>>, early: bool, finish: bool, against: Option<std::path::PathBuf>, act: Vec<bar::Do> }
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
struct Drawn { net: Option<Arc<Net>>, flat: bool, shown: Option<String>, image: Handle<Image>, material: Handle<FlowMaterial>, pub range: (f32, f32), gain: f32 }

fn main() {
    let start = Instant::now();
    let args: Vec<String> = std::env::args().collect();
    let after = |f: &str| args.iter().position(|a| a == f).and_then(|i| args.get(i + 1)).cloned();
    let has = |f: &str| args.iter().any(|a| a == f);
    let path = after("--shot");
    let drag = after("--drag").map(|t| t.split(',').map(|v| v.parse().expect("--drag x0,y0,x1,y1")).collect::<Vec<f32>>().try_into().expect("four numbers"));
    // Pictures never touch the real list of runs or the last window's memory.
    let folder = after("--runs").map(std::path::PathBuf::from).or_else(|| path.as_ref().map(|_| std::env::temp_dir().join(format!("crucible-shot-{}", std::process::id()))));
    let mut lab = Lab::with(folder.clone().map_or_else(runs::Desk::default, runs::Desk::at));
    // A window with a list of its own has a memory of its own too, beside that list.
    if path.is_none() { if let Some(f) = folder.map(|f| f.with_extension("session.json")).or_else(doc::session_file) { lab.resume(f); } }
    if let Some(f) = args.get(1).filter(|a| !a.starts_with("--")) { lab.open(std::path::Path::new(f)); if let (true, Some(s)) = (path.is_some(), lab.said.as_ref().filter(|s| s.bad)) { panic!("{}", s.text) } }
    if let Some(v) = after("--km") { lab.km = v.parse().unwrap(); }
    if let Some(v) = after("--show") { lab.shown = v; }
    if let Some(v) = after("--dock") { lab.dock = match v.as_str() { "wall" => lab::Dock::Wall, "vary" => lab::Dock::Vary, _ => lab::Dock::Shape }; }
    if let Some(n) = after("--cores").and_then(|n| n.parse().ok()) { (lab.compute.budget.cores, lab.compute.manual.cores) = (n, n); }
    if has("--all") { bar::act(&mut lab, bar::Do::All); }
    if has("--away") { lab.compute.away = true; }
    if has("--sweep") { lab.dock = lab::Dock::Vary; lab.sweep(); }
    // The list of runs: which folder, which run, which second run, which point of a sweep, and the flow inside it.
    if after("--runs").is_some() {
        lab.desk.on = ["--pick", "--new", "--go", "--all"].iter().any(|f| has(f));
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
    // As on the first start of all.
    if has("--first") { let a = guide::first(); (lab.now, lab.assume, lab.welcome, lab.vacuum, lab.kept) = (a.engine.clone(), a.assume.clone(), true, true, Some((a, false))); }
    if has("--slice") { lab.flat = false; }
    if has("--still") { lab.tracers = false; }
    let mut app = App::new();
    app.insert_resource(ClearColor(Color::srgb(0.012, 0.016, 0.045)))
        .insert_resource(GlobalAmbientLight { brightness: 260., ..default() })
        .insert_resource(lab)
        .insert_resource(Shot { wait: after("--wait").map_or(0., |v| v.parse().unwrap()), path: path.clone(), figure: after("--figure").map(Into::into), frames: 0, drag, held: 0, image: None, early: has("--early"), finish: has("--finish"), against: after("--against").map(Into::into), act: after("--do").map_or(vec![], |t| t.split(',').map(|n| bar::named(n).unwrap_or_else(|| panic!("no command called {n}"))).collect()) })
        .init_resource::<Tracers>()
        .init_resource::<Drawn>()
        .add_plugins(DefaultPlugins.set(WindowPlugin { primary_window: Some(Window { title: "CRUCIBLE".into(), resolution: (1500, 900).into(), visible: path.is_none() || drag.is_some(), ..default() }), ..default() }))
        .add_plugins((EguiPlugin::default(), view::FlowPlugin))
        .add_systems(Startup, setup)
        .add_systems(Last, (breathe, leave).chain())
        .add_systems(PreUpdate, dropped)
        .insert_resource(Watch { on: has("--time"), start, from: start, full: false, band: false, took: vec![], key: String::new() })
        .add_systems(Update, (timing.before(shoot), mouse, |mut l: ResMut<Lab>| l.tick(), draw, orbit, tracers, snap, title, shoot).chain())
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
fn leave(mut asked: MessageReader<AppExit>, mut lab: ResMut<Lab>, mut last: Local<Option<std::time::Instant>>) {
    let end = asked.read().next().is_some();
    if end || last.is_none_or(|t| t.elapsed().as_secs_f64() > 2.) { lab.bypass_change_detection().remember(); *last = Some(std::time::Instant::now()); }
    if end { std::process::exit(0) }
}
/// Files dropped on the window.
fn dropped(mut files: MessageReader<FileDragAndDrop>, mut lab: ResMut<Lab>) {
    for f in files.read() { match f {
        FileDragAndDrop::DroppedFile { path_buf, .. } => lab.open(path_buf),
        FileDragAndDrop::HoveredFile { path_buf, .. } => { let n = path_buf.file_name().map_or(String::new(), |n| n.to_string_lossy().into()); lab.say(format!("Drop to open {n}")); }
        FileDragAndDrop::HoveredFileCanceled { .. } => lab.said = None,
    } }
}
fn title(lab: Res<Lab>, mut window: Single<&mut Window, With<PrimaryWindow>>) {
    let t = format!("{}{} - CRUCIBLE", lab.now.name(), if lab.doc.file.is_some() && lab.doc.edited(&lab.now) { " (edited)" } else { "" });
    if window.title != t { window.title = t; }
}
/// The cut-open engine for a figure: a second camera in the same place looks at it on a white ground, large, for one picture.
fn snap(mut commands: Commands, mut lab: ResMut<Lab>, mut images: ResMut<Assets<Image>>, cam: Single<(&Transform, &Projection, &Camera, &Orbit)>, mut busy: Local<Option<(Entity, Handle<Image>, export::Paper, u32)>>) {
    if let Some((_, h, paper, n)) = &mut *busy {
        *n += 1;
        // The new camera needs a moment before its picture is whole.
        if *n == 6 {
            let paper = *paper;
            commands.spawn(Screenshot(RenderTarget::Image(h.clone().into()))).observe(move |got: On<ScreenshotCaptured>, mut lab: ResMut<Lab>| {
                let Ok(p) = got.image.clone().try_into_dynamic() else { lab.complain("The picture could not be taken."); return };
                let p = p.to_rgba8();
                let pic = Arc::new(figure::Raster { w: p.width() as usize, h: p.height() as usize, rgba: p.into_raw() }.trimmed());
                let (Some(f), key) = (lab.frame().cloned(), lab.key()) else { return };
                let (fig, t) = (figure::slice(&paper.space(0.6), pic, &f, &key), panels::picture_tag(&lab));
                lab.keep(&format!("{key}, cut open"), fig, t);
            });
        }
        if *n > 12 { let (e, ..) = busy.take().unwrap(); commands.entity(e).despawn(); }
        return
    }
    let Some(paper) = lab.snap.take() else { return };
    let (at, projection, camera, _) = *cam;
    let shape = camera.logical_viewport_size().map_or(1.6, |s| s.x / s.y);
    let w = (paper.mm / 25.4 * 450.).clamp(800., 6000.);
    let h = images.add(Image::new_target_texture(w as u32, (w / shape) as u32, TextureFormat::Rgba8UnormSrgb, None));
    let ground = if paper.dark { Color::srgb_u8(24, 24, 24) } else { Color::WHITE };
    let e = commands.spawn((RenderTarget::Image(h.clone().into()), Camera3d::default(), Camera { order: -1, clear_color: ClearColorConfig::Custom(ground), ..default() }, *at, projection.clone())).id();
    *busy = Some((e, h, paper, 0));
}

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
    let key = lab.key();
    if !lab.dirty && d.flat == lab.flat && d.shown.as_ref() == Some(&key) { return }
    let Some(f) = lab.frame().cloned() else { return };
    let new_net = d.net.as_ref().is_none_or(|n| !Arc::ptr_eq(n, &f.net) && **n != *f.net);
    (d.range, d.gain) = (f.range(&key), view::gain(&f));
    lab.range = d.range;
    let look = Look { lo: d.range.0, hi: d.range.1, gain: d.gain, schlieren: (key == SHOCKS) as u32 as f32 };
    let cells = f.nz() > 0;
    if new_net || d.flat != lab.flat || d.shown.is_none() {
        for e in &old { commands.entity(e).despawn(); }
        d.image = if cells { images.add(view::image(&f, &key)) } else { Handle::default() };
        d.material = flows.add(FlowMaterial { look, cells: d.image.clone() });
        let metal = mats.add(StandardMaterial { base_color: Color::WHITE, metallic: 0.35, perceptual_roughness: 0.55, cull_mode: None, double_sided: true, unlit: lab.flat, ..default() });
        if f.net.solid.iter().flatten().any(|s| *s) { commands.spawn((Part, Mesh3d(meshes.add(view::wall(&f.net, lab.flat))), MeshMaterial3d(metal.clone()))); }
        if let Some(m) = view::coils(&f.net, lab.flat) { commands.spawn((Part, Mesh3d(meshes.add(m)), MeshMaterial3d(metal))); }
        if cells { commands.spawn((Part, Mesh3d(meshes.add(view::section(&f.net, lab.flat))), MeshMaterial3d(d.material.clone()))); }
        if new_net { tr.reset(&f.net); }
    } else if cells {
        d.image = images.add(view::image(&f, &key));
        let image = d.image.clone();
        if let Some(mut m) = flows.get_mut(&d.material) { (m.look, m.cells) = (look, image); }
    }
    (d.net, d.flat, d.shown) = (Some(f.net.clone()), lab.flat, Some(key));
    lab.dirty = false;
}

fn tracers(lab: Res<Lab>, mut tr: ResMut<Tracers>, time: Res<Time>, mut gizmos: Gizmos) {
    let Some(f) = lab.frame() else { return };
    view::lines(f, lab.flat, &mut gizmos);
    if lab.tracers && lab.shown != SHOCKS && !f.velocity.is_empty() { tr.step(f, lab.flat, time.delta_secs_f64().min(0.05), &mut gizmos); }
}

fn orbit(shot: Res<Shot>, mut lab: ResMut<Lab>, window: Single<&Window, With<PrimaryWindow>>, buttons: Res<ButtonInput<MouseButton>>, motion: Res<AccumulatedMouseMotion>, scroll: Res<AccumulatedMouseScroll>, mut cam: Single<(&mut Transform, &mut Camera, &mut Projection, &mut Orbit, &GlobalTransform)>) {
    let (t, camera, projection, o, seen) = &mut *cam;
    let k = if shot.image.is_some() { 2. } else { window.scale_factor() };
    let [l, r, b, top] = lab.panels.map(|p| p * k);
    let size = if shot.image.is_some() { off_size() } else { window.physical_size() };
    let width = (size.x as f32 - l - r).max(64.) as u32;
    let height = (size.y as f32 - b - top).max(64.) as u32;
    if size.y > 0 { camera.viewport = Some(Viewport { physical_position: UVec2::new((l as u32).min(size.x.saturating_sub(width)), (top as u32).min(size.y.saturating_sub(height))), physical_size: UVec2::new(width.min(size.x), height.min(size.y)), ..default() }); }
    let inside = !(lab.desk.on && lab.desk.chart) && !lab.taken && window.cursor_position().is_some_and(|p| p.x > lab.panels[0] && p.x < window.width() - lab.panels[1] && p.y > lab.panels[3] && p.y < window.height() - lab.panels[2]);
    // Scene units per logical pixel in the flat view: the engine is 6 units long.
    let tall = lab.frame().map_or(3.4, |f| (2.2 * f.net.top() as f32 * view::scale(&f.net).0).max(1.));
    let unit = (6.7 / (width as f32 / k)).max(tall / (height as f32 / k)) * o.zoom;
    // Where the cursor points in the engine, in meters.
    let probe = window.cursor_position().filter(|_| inside && lab.flat).and_then(|p| camera.viewport_to_world_2d(seen, p).ok()).and_then(|w| lab.frame().map(|f| { let (s, zc) = view::scale(&f.net); (w.x as f64 / s as f64 + zc, w.y.abs() as f64 / s as f64) }));
    if lab.probe != probe { lab.bypass_change_detection().probe = probe; }
    if inside {
        if buttons.pressed(MouseButton::Left) {
            if lab.flat { o.pan += Vec2::new(-motion.delta.x, motion.delta.y) * unit; } else { o.yaw -= motion.delta.x * 0.006; o.pitch = (o.pitch + motion.delta.y * 0.006).clamp(-1.5, 1.5); }
        }
        if lab.flat { o.zoom = (o.zoom * (1. - scroll.delta.y * 0.02)).clamp(0.02, 3.); } else { o.far = (o.far * (1. - scroll.delta.y * 0.02)).clamp(2., 30.); }
        if buttons.just_pressed(MouseButton::Right) { lab.bypass_change_detection().refit = true; }
    }
    if lab.refit { lab.bypass_change_detection().refit = false; (o.pan, o.zoom, o.yaw, o.pitch, o.far) = (Vec2::ZERO, 1., 0.35, 0.30, 8.2); }
    // The part of the engine on show, for a figure of just that part.
    let half = 0.5 * unit * Vec2::new(width as f32, height as f32) / k;
    let seen = if lab.flat && (o.zoom < 0.95 || o.pan.length() > 0.1) { lab.frame().map(|f| { let (s, zc) = view::scale(&f.net); [(o.pan.x - half.x) as f64 / s as f64 + zc, (o.pan.x + half.x) as f64 / s as f64 + zc, (o.pan.y - half.y) as f64 / s as f64, (o.pan.y + half.y) as f64 / s as f64] }) } else { None };
    if lab.seen != seen { lab.bypass_change_detection().seen = seen; }
    if lab.flat {
        **t = Transform::from_translation(Vec3::new(o.pan.x, o.pan.y, 10.)).looking_at(Vec3::new(o.pan.x, o.pan.y, 0.), Vec3::Y);
        **projection = Projection::Orthographic(OrthographicProjection { scaling_mode: ScalingMode::AutoMin { min_width: 6.7 * o.zoom, min_height: tall * o.zoom }, ..OrthographicProjection::default_3d() });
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
    let shape = |when: &str| { let Some(c) = lab.now.gas().map(|s| &s.shape) else { return }; println!("{when} the drag: exit area ratio {:.3}, nozzle {:?}", c.expansion, c.nozzle); };
    if k == 9 { shape("before"); }
    if k == 10 { all.write(press(ButtonState::Pressed)); }
    if k == 75 { shape("after"); shot.drag = None; }
    if k == 60 { all.write(press(ButtonState::Released)); }
}
/// `--time`: how long after the start the window is there, the first answer and its band are in, and how long a changed input takes to give
/// its new number. Off screen, with `--shot`, which waits for it.
#[derive(Resource)]
struct Watch { on: bool, start: Instant, from: Instant, full: bool, band: bool, took: Vec<f64>, key: String }
fn timing(mut w: ResMut<Watch>, mut lab: ResMut<Lab>, mut frames: Local<u32>) {
    if !w.on { return }
    *frames += 1;
    let since = w.start.elapsed().as_secs_f64();
    if *frames == 2 { println!("window after {since:.2} s"); }
    if !lab.any_answer() || *frames < 2 { return }
    if w.key.is_empty() { println!("first number after {since:.2} s{}", if lab.got.as_ref().unwrap().full.is_some() { ", with a band" } else { "" }); w.key = lab.vary_now().input; }
    // The band and the finer picture come once the engine is left alone.
    if !w.band {
        let full = lab.quiet() && lab.got.as_ref().is_some_and(|g| g.full.is_some() && !g.old);
        if full && !w.full { println!("band after {since:.2} s"); w.full = true; }
        if full && lab.done() { if lab.resolves() { println!("finer picture after {since:.2} s"); } w.band = true; w.took = vec![f64::NAN]; } else { return } } else { let t = w.from.elapsed().as_secs_f64(); w.took.push(t); }
    if w.took.len() > 12 {
        let mut t: Vec<f64> = w.took.iter().copied().filter(|t| t.is_finite()).collect();
        t.sort_by(f64::total_cmp);
        println!("a new number {:.0} ms after {} changes (median of {}; slowest {:.0} ms)", 1e3 * t[t.len() / 2], w.key, t.len(), 1e3 * t[t.len() - 1]);
        w.on = false;
        return
    }
    let up = if w.took.len() % 2 == 0 { 1.013 } else { 0.99 };
    let mut c = lab.now.clone();
    if let Some((i, v)) = c.input(&w.key).and_then(|i| Some((i, i.get(&c)?))) { i.set(&mut c, v * up); }
    lab.now = c;
    lab.touch();
    w.from = Instant::now();
}
fn shoot(mut shot: ResMut<Shot>, mut lab: ResMut<Lab>, time: Res<Time>, watch: Res<Watch>, mut commands: Commands) {
    if watch.on { return }
    // Commands from the command line wait for the first answer.
    if lab.fresh_answer() { for d in std::mem::take(&mut shot.act) { bar::act(&mut lab, d); } }
    let Some(p) = shot.path.clone() else { return };
    let ready = lab.done() && lab.progress.is_none() || lab.error.is_some() && lab.got.is_none() || shot.early && lab.fresh_answer() || lab.desk.on && lab.desk.settled();
    if shot.finish && lab.desk.picked().is_some_and(|r| r.state != crucible::runs::State::Done) { return }
    if shot.drag.is_some() || !ready || shot.frames > 0 { return }
    if let Some(f) = shot.against.take() { lab.pin(); lab.open(&f); return }
    // Counted in seconds: off screen, frames go by as fast as they can be drawn.
    shot.wait -= time.delta_secs();
    if shot.wait > -1. { return }
    // The figure first, through the same button a person would press.
    if let Some(f) = shot.figure.take() { lab.answers.push(f); bar::picture(&mut lab); shot.wait = 1.5; return }
    shot.frames = 1;
    let mut save = save_to_disk(p);
    commands.spawn(shot.image.clone().map_or_else(Screenshot::primary_window, |h| Screenshot(off(h)))).observe(move |got: On<ScreenshotCaptured>, mut exit: MessageWriter<AppExit>| { save(got); exit.write(AppExit::Success); });
}
