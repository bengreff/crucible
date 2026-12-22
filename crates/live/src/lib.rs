//! The engine as it runs: a time-accurate flow solver on the graphics chip. Propellant enters ring by ring at the injector,
//! burns along the chamber, and leaves through the exit plane into whatever pressure surrounds the engine.
pub mod case;
pub mod gas;
pub mod settle;
use bytemuck::{Pod, Zeroable};
pub mod grid;
use crucible::contour::Contour;
use grid::Grid;
use gas::{GasTable, NT};
use std::{f64::consts::PI, sync::Arc, time::{Duration, Instant}};
use wgpu::util::DeviceExt;

/// One ring of propellant from the injector, center outward.
#[derive(Clone, Copy, Debug)]
pub struct Ring {
    /// Share of the propellant flow (and of the chamber's area).
    pub share: f64,
    /// Fuel share of the ring's mass, and its enthalpy [J/kg].
    pub z: f64,
    pub h: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Start {
    /// Everything filled with outside air at rest; the valves open over `ramp`.
    Ignition,
    /// The running engine's one-dimensional flow, to settle quickly.
    Running,
}
#[derive(Clone)]
pub struct Case {
    pub contour: Contour,
    /// A flat two-dimensional nozzle (the contour is its half height, forces are per meter of width) instead of a round one.
    pub planar: bool,
    /// Cells across, their length-to-width ratio, and how much thinner the outermost cell is than an even one.
    pub nr: usize,
    pub aspect: f64,
    pub wall_cell: f64,
    /// Propellant flow when the chamber is at `p_design` [kg/s], and the injector's pressure drop there [Pa].
    pub mdot: f64,
    pub p_design: f64,
    pub dp_inj: f64,
    pub rings: Vec<Ring>,
    /// Share burned by each axial position (z, 0 to 1), rising.
    pub release: Vec<(f64, f64)>,
    pub ramp: f64,
    pub p_air: f64,
    pub t_air: f64,
    /// Wall temperature against z [m, K].
    pub wall_t: Vec<(f64, f64)>,
    pub friction: bool,
    pub turbulence: bool,
    pub local_time: bool,
    pub cfl: f64,
    pub start: Start,
    /// `Start::Running` only: from here on the nozzle starts full of outside air, so a separated flow is approached as in a real start.
    pub air_from: Option<f64>,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Par { nz: u32, nr: u32, nt: u32, nd: u32, nf: u32, stage: u32, flags: u32, pad: u32, t0: f32, dt_t: f32, d0: f32, dd: f32, cfl: f32, p_air: f32, t_air: f32, dp_inj: f32, p_feed: f32, ramp: f32, r_gas_air: f32, e_shift: f32 }

/// The chip and a queue to it; shared by every run in the program.
pub struct Gpu { pub device: wgpu::Device, pub queue: wgpu::Queue, pub name: String }
impl Gpu {
    pub fn open() -> Result<Arc<Self>, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let a = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions { power_preference: wgpu::PowerPreference::HighPerformance, ..Default::default() })).map_err(|e| format!("no graphics chip: {e}"))?;
        let limits = a.limits();
        if limits.max_storage_buffers_per_shader_stage < 10 { return Err("this graphics chip allows too few buffers".into()) }
        let (device, queue) = pollster::block_on(a.request_device(&wgpu::DeviceDescriptor { required_limits: limits, ..Default::default() })).map_err(|e| e.to_string())?;
        Ok(Arc::new(Self { device, queue, name: a.get_info().name }))
    }
}

pub struct Live {
    gpu: Arc<Gpu>,
    pub grid: Grid,
    /// Ring boundaries as a share of the wall radius, nr + 1 of them.
    pub s: Vec<f64>,
    pub case: Case,
    pub shift: f64,
    /// 2 pi times each exit cell's area per radian [m^2].
    exit_area: Vec<f64>,
    pipes: Vec<wgpu::ComputePipeline>,
    groups: Vec<wgpu::BindGroup>,
    par: Par,
    par_buf: Vec<wgpu::Buffer>,
    w: wgpu::Buffer,
    u: wgpu::Buffer,
    fz: wgpu::Buffer,
    /// Propellant fed into each ring when the face is at its design pressure [kg/s].
    feed: Vec<f64>,
    /// Its enthalpy, on the solver's own zero [J/kg].
    feed_h: Vec<f64>,
    clock: wgpu::Buffer,
    back: wgpu::Buffer,
    /// Steps sent at once, tuned so that one batch keeps the chip busy for about `slice`.
    pub batch: u32,
    pub slice: Duration,
    pub steps: u64,
}

/// The state read back from the chip.
#[derive(Clone, Debug, Default)]
pub struct Snapshot {
    pub nz: usize,
    pub nr: usize,
    pub time: f64,
    pub dt: f64,
    pub steps: u64,
    /// [density, axial speed, radial speed, pressure] [energy density, fuel share, air share, working viscosity] [T, sound speed, viscosity, enthalpy]
    pub cells: Vec<[f32; 12]>,
    /// What crosses each exit face per radian: [mass, axial momentum, radial momentum, energy] [fuel, air, viscosity, pressure].
    pub exit: Vec<[f32; 8]>,
}

/// Outer cell `w` times as thin as an even one, by an exponential stretch.
fn stretch(nr: usize, w: f64) -> Vec<f64> {
    if w >= 0.999 { return (0..=nr).map(|j| j as f64 / nr as f64).collect() }
    let (mut lo, mut hi) = (1e-6, 50.);
    for _ in 0..80 { let b: f64 = 0.5 * (lo + hi); if b / b.exp_m1() > w { lo = b } else { hi = b } }
    (0..=nr).map(|j| 1. - (lo * (1. - j as f64 / nr as f64)).exp_m1() / lo.exp_m1()).collect()
}
fn between(pts: &[(f64, f64)], z: f64) -> f64 {
    let k = pts.partition_point(|q| q.0 <= z);
    if k == 0 { return pts[0].1 }
    if k == pts.len() { return pts[k - 1].1 }
    let (a, b) = (pts[k - 1], pts[k]);
    a.1 + (z - a.0) / (b.0 - a.0) * (b.1 - a.1)
}

impl Live {
    /// `running` gives (rho, u, T) of the running engine at an axial position, for `Start::Running`.
    pub fn new(gpu: Arc<Gpu>, case: Case, gas: &GasTable, running: &dyn Fn(f64) -> (f64, f64, f64)) -> Self {
        let grid = Grid::new(&case.contour, case.nr, case.aspect);
        let (nz, nr) = (grid.nz, grid.nr);
        let s = stretch(nr, case.wall_cell);
        // Geometry in double precision, stored as finished areas and volumes per radian.
        let mut geo = vec![[0f32; 4]; (nz + 1) * (nr + 1)];
        for i in 0..=nz {
            for j in 0..=nr {
                let mut q = [0f64; 4];
                let (ra, k) = (grid.rw[i], i.min(nz - 1));
                let (r0, r1, dz) = (grid.rw[k], grid.rw[k + 1], grid.z[k + 1] - grid.z[k]);
                if case.planar {
                    if j < nr {
                        q[0] = (s[j + 1] - s[j]) * dz * 0.5 * (r0 + r1);
                        q[1] = (s[j + 1] - s[j]) * ra;
                    }
                    q[2] = -s[j] * (r1 - r0);
                    q[3] = dz;
                    geo[i * (nr + 1) + j] = q.map(|v| v as f32);
                    continue;
                }
                if j < nr {
                    let ds2 = s[j + 1] * s[j + 1] - s[j] * s[j];
                    q[0] = ds2 * dz * (r0 * r0 + r0 * r1 + r1 * r1) / 6.;
                    q[1] = 0.5 * ds2 * ra * ra;
                }
                q[2] = -0.5 * s[j] * s[j] * (r1 * r1 - r0 * r0);
                q[3] = 0.5 * s[j] * (r0 + r1) * dz;
                geo[i * (nr + 1) + j] = q.map(|v| v as f32);
            }
        }
        let mut aux: Vec<[f32; 4]> = gas.air.clone();
        for i in 0..nz {
            let dz = grid.z[i + 1] - grid.z[i];
            let dr = grid.rw[i + 1] - grid.rw[i];
            let l = dz.hypot(dr);
            let zc = 0.5 * (grid.z[i] + grid.z[i + 1]);
            let tw = if case.wall_t.is_empty() { 700. } else { between(&case.wall_t, zc) };
            aux.push([tw as f32, (dz / l) as f32, (dr / l) as f32, (0.5 * (grid.rw[i] + grid.rw[i + 1]) * dz / l) as f32]);
        }
        aux.extend(gas.z.iter().map(|z| [*z as f32, 0., 0., 0.]));
        // Where the propellant enters: by ring across, by burning along.
        let mut edges = vec![(0., 0)];
        let mut acc = 0.;
        for (k, r) in case.rings.iter().enumerate() { acc += r.share; edges.push((acc, k)); }
        let total = acc;
        let mut src = vec![[0f32; 4]; nz * nr];
        let f = |z: f64| between(&case.release, z).clamp(0., 1.);
        for i in 0..nz {
            let df = f(grid.z[i + 1]) - f(grid.z[i]);
            for j in 0..nr {
                let (a, b) = if case.planar { (s[j] * total, s[j + 1] * total) } else { (s[j] * s[j] * total, s[j + 1] * s[j + 1] * total) };
                let (mut m, mut mz, mut mh) = (0., 0., 0.);
                for (k, r) in case.rings.iter().enumerate() {
                    let part = (b.min(edges[k + 1].0) - a.max(edges[k].0)).max(0.) / total;
                    m += part; mz += part * r.z; mh += part * r.h;
                }
                let m = m.max(1e-30);
                src[i * nr + j] = [(case.mdot * df * (b - a) / total / if case.planar { 2. } else { 2. * PI }) as f32, (mz / m) as f32, (mh / m + gas.shift) as f32, (1. - 0.5 * (s[j] + s[j + 1])) as f32];
            }
        }
        let par = Par {
            nz: nz as u32, nr: nr as u32, nt: NT as u32, nd: gas.nd as u32, nf: gas.z.len() as u32, stage: 0,
            flags: case.friction as u32 | (case.turbulence as u32) << 1 | (case.local_time as u32) << 2, pad: 0,
            t0: gas::T0 as f32, dt_t: gas.dt as f32, d0: gas.d0 as f32, dd: gas.dd as f32, cfl: case.cfl as f32,
            p_air: case.p_air as f32, t_air: case.t_air as f32, dp_inj: case.dp_inj as f32, p_feed: (case.p_design + case.dp_inj) as f32,
            ramp: case.ramp as f32, r_gas_air: gas.r_air as f32, e_shift: gas.shift as f32,
        };
        // Starting state.
        let look = |z: f64, rho: f64, t: f64| -> f64 {
            let k = gas.z.partition_point(|v| *v <= z).clamp(1, gas.z.len() - 1) - 1;
            let wz = ((z - gas.z[k]) / (gas.z[k + 1] - gas.z[k])).clamp(0., 1.);
            let x = ((rho.log2() - gas.d0) / gas.dd).clamp(0., gas.nd as f64 - 1.001);
            let y = ((t - gas::T0) / gas.dt).clamp(0., NT as f64 - 1.001);
            let (d, n) = (x as usize, y as usize);
            let at = |k: usize, d: usize| { let q = (k * gas.nd + d) * NT + n; gas.node[q][1] as f64 + y.fract() * (gas.node[q + 1][1] - gas.node[q][1]) as f64 };
            (1. - wz) * (at(k, d) + x.fract() * (at(k, d + 1) - at(k, d))) + wz * (at(k + 1, d) + x.fract() * (at(k + 1, d + 1) - at(k + 1, d)))
        };
        let air_e = { let y = (case.t_air - gas::T0) / gas.dt; let n = y as usize; gas.air[n][1] as f64 + y.fract() * (gas.air[n + 1][1] - gas.air[n][1]) as f64 };
        let mut u0 = vec![[0f32; 4]; 2 * nz * nr];
        let mut w0 = vec![[0f32; 4]; 3 * nz * nr];
        for i in 0..nz {
            let zc = 0.5 * (grid.z[i] + grid.z[i + 1]);
            let slope = (grid.rw[i + 1] - grid.rw[i]) / (grid.z[i + 1] - grid.z[i]);
            for j in 0..nr {
                let c = i * nr + j;
                let sc = 0.5 * (s[j] + s[j + 1]);
                let (rho, u, t, e, z, phi) = match case.start {
                    Start::Ignition => { let rho = case.p_air.max(20.) / (gas.r_air * case.t_air); (rho, 0., case.t_air, air_e, gas.z[0], 1.) }
                    Start::Running if case.air_from.is_some_and(|a| zc > a) => { let rho = case.p_air.max(20.) / (gas.r_air * case.t_air); (rho, 0., case.t_air, air_e, gas.z[0], 1.) }
                    Start::Running => { let (rho, u, t) = running(zc); let z = src[c][1] as f64; (rho, u, t, look(z, rho, t), z, 0.) }
                };
                let v = u * slope * sc;
                u0[2 * c] = [rho, rho * u, rho * v, rho * (e + 0.5 * (u * u + v * v))].map(|v| v as f32);
                u0[2 * c + 1] = [rho * z, rho * phi, rho * 3e-5, 0.].map(|v| v as f32);
                w0[3 * c + 2] = [t as f32, 0., 0., 0.];
            }
        }
        let d = &gpu.device;
        let st = wgpu::BufferUsages::STORAGE;
        let init = |label, data: &[u8], usage| d.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: data, usage });
        let blank = |label, size: usize, usage| d.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size as u64, usage, mapped_at_creation: false });
        let u = init("U", bytemuck::cast_slice(&u0), st | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST);
        let w = init("W", bytemuck::cast_slice(&w0), st | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST);
        let clock = blank("clock", 4 * 68, st | wgpu::BufferUsages::COPY_SRC);
        let old = blank("Uold", 32 * nz * nr, st);
        let fz = blank("Fz", 32 * (nz + 1) * nr, st | wgpu::BufferUsages::COPY_SRC);
        let fr = blank("Fr", 32 * nz * (nr + 1), st);
        let geo = init("geo", bytemuck::cast_slice(&geo), st);
        let eos = init("eos", bytemuck::cast_slice(&gas.node), st);
        let aux = init("aux", bytemuck::cast_slice(&aux), st);
        let turn = if case.planar { 2. } else { 2. * PI };
        let feed = (0..nr).map(|j| (0..nz).map(|i| src[i * nr + j][0] as f64).sum::<f64>() * turn).collect();
        let feed_h = (0..nr).map(|j| src[j][2] as f64).collect();
        let src = init("src", bytemuck::cast_slice(&src), st);
        let back = blank("back", 48 * nz * nr + 16 + 32 * nr, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
        // Safe without the compiler's own range checks: every index is built from the grid's sizes, and `entry` functions return outside them.
        let module = unsafe { d.create_shader_module_trusted(wgpu::ShaderModuleDescriptor { label: Some("flow"), source: wgpu::ShaderSource::Wgsl(include_str!("solver.wgsl").into()) }, wgpu::ShaderRuntimeChecks::unchecked()) };
        let entry = |b: u32, ty| wgpu::BindGroupLayoutEntry { binding: b, visibility: wgpu::ShaderStages::COMPUTE, ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None }, count: None };
        let entries: Vec<_> = (0..=10).map(|b| entry(b, match b { 0 => wgpu::BufferBindingType::Uniform, 6..=9 => wgpu::BufferBindingType::Storage { read_only: true }, _ => wgpu::BufferBindingType::Storage { read_only: false } })).collect();
        let layout = d.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: None, entries: &entries });
        let pl = d.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: None, bind_group_layouts: &[Some(&layout)], immediate_size: 0 });
        let pipes = ["primitives", "fluxes", "advance"].map(|e| d.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(e), layout: Some(&pl), module: &module, entry_point: Some(e), compilation_options: Default::default(), cache: None })).into();
        let (mut par_buf, mut groups) = (vec![], vec![]);
        for stage in 0..3 {
            let pb = init("par", bytemuck::bytes_of(&Par { stage, ..par }), wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST);
            let all = [&pb, &old, &u, &w, &fz, &fr, &geo, &eos, &aux, &src, &clock];
            groups.push(d.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &layout, entries: &all.iter().enumerate().map(|(k, b)| wgpu::BindGroupEntry { binding: k as u32, resource: b.as_entire_binding() }).collect::<Vec<_>>() }));
            par_buf.push(pb);
        }
        let exit_area = (0..nr).map(|j| if case.planar { 2. * grid.rw[nz] * (s[j + 1] - s[j]) } else { PI * grid.rw[nz].powi(2) * (s[j + 1] * s[j + 1] - s[j] * s[j]) }).collect();
        Self { gpu, grid, s, case, shift: gas.shift, exit_area, pipes, groups, par, par_buf, w, u, fz, feed, feed_h, clock, back, batch: 2, slice: Duration::from_millis(30), steps: 0 }
    }
    pub fn cells(&self) -> usize { self.grid.nz * self.grid.nr }

    /// Change the surroundings or the throttle while it runs.
    pub fn set(&mut self, p_air: f64, p_feed: f64) {
        (self.par.p_air, self.par.p_feed) = (p_air as f32, p_feed as f32);
        self.case.p_air = p_air;
        for (stage, b) in self.par_buf.iter().enumerate() {
            self.gpu.queue.write_buffer(b, 0, bytemuck::bytes_of(&Par { stage: stage as u32, ..self.par }));
        }
    }

    /// Send one batch of steps and wait for it; returns how many steps and how long. The batch adapts to `slice`.
    pub fn advance(&mut self) -> (u32, Duration) { self.advance_to(u64::MAX) }
    /// The same, but never past step `last`: what is read there does not depend on how fast the chip happens to be.
    pub fn advance_to(&mut self, last: u64) -> (u32, Duration) {
        let t = Instant::now();
        let n = self.batch.min(last.saturating_sub(self.steps).min(u32::MAX as u64) as u32);
        if n == 0 { return (0, Duration::ZERO) }
        let (nz, nr) = (self.par.nz, self.par.nr);
        let lines = (nz * nr).div_ceil(64);
        let mut enc = self.gpu.device.create_command_encoder(&Default::default());
        {
            let mut p = enc.begin_compute_pass(&Default::default());
            let mut go = |pipe: usize, stage: usize, x: u32, y: u32| {
                p.set_pipeline(&self.pipes[pipe]);
                p.set_bind_group(0, &self.groups[stage], &[]);
                p.dispatch_workgroups(x, y, 1);
            };
            for _ in 0..n {
                for stage in 0..3 {
                    go(0, stage, lines, 1);
                    go(1, stage, (nz + 1).div_ceil(8), (nr + 1).div_ceil(8));
                    go(2, stage, nz.div_ceil(8), nr.div_ceil(8));
                }
            }
            go(0, 1, lines, 1);
        }
        self.gpu.queue.submit([enc.finish()]);
        let _ = self.gpu.device.poll(wgpu::PollType::wait_indefinitely());
        let took = t.elapsed();
        self.steps += n as u64;
        let want = n as f64 * self.slice.as_secs_f64() / took.as_secs_f64().max(1e-5);
        // A batch cut short says little about the next one unless it was already too slow.
        if n == self.batch || want < self.batch as f64 { self.batch = (want.min(2. * n as f64) as u32).clamp(1, 2000); }
        (n, took)
    }

    /// Copy the state off the chip.
    pub fn read(&self) -> Snapshot {
        let size = 48 * self.cells() as u64;
        let mut enc = self.gpu.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.w, 0, &self.back, 0, size);
        enc.copy_buffer_to_buffer(&self.clock, 0, &self.back, size, 16);
        let row = 32 * self.grid.nr as u64;
        enc.copy_buffer_to_buffer(&self.fz, row * self.grid.nz as u64, &self.back, size + 16, row);
        self.gpu.queue.submit([enc.finish()]);
        self.back.slice(..).map_async(wgpu::MapMode::Read, |_| {});
        let _ = self.gpu.device.poll(wgpu::PollType::wait_indefinitely());
        let (cells, clock, exit);
        {
            let v = self.back.slice(..).get_mapped_range();
            cells = bytemuck::cast_slice::<u8, [f32; 12]>(&v[..size as usize]).to_vec();
            let c: &[f32] = bytemuck::cast_slice(&v[size as usize..size as usize + 16]);
            exit = bytemuck::cast_slice::<u8, [f32; 8]>(&v[size as usize + 16..]).to_vec();
            clock = [c[0], c[1]];
        }
        self.back.unmap();
        Snapshot { nz: self.grid.nz, nr: self.grid.nr, time: clock[1] as f64, dt: clock[0] as f64, steps: self.steps, cells, exit }
    }
    pub fn healthy(&self, s: &Snapshot) -> bool {
        s.cells.iter().all(|c| c[0].is_finite() && c[3].is_finite() && c[0] > 0.)
    }
    /// Vacuum thrust [N] and mass flow [kg/s] through the exit plane, and the chamber pressure at the injector face [Pa].
    pub fn sums(&self, s: &Snapshot) -> (f64, f64, f64) {
        let nr = s.nr;
        // The solver's own flux through the exit, so that what is counted is what left.
        let turn = if self.case.planar { 2. } else { 2. * PI };
        let (mut f, mut m) = (0., 0.);
        for (e, a) in s.exit.iter().zip(&self.exit_area) {
            m += e[0] as f64 * turn;
            f += e[1] as f64 * turn + e[7] as f64 * a;
        }
        let pc = (0..nr).map(|j| s.cells[j][3] as f64 * (self.s[j + 1].powi(2) - self.s[j].powi(2))).sum();
        (f, m, pc)
    }
    /// Heat into the wall [W]: what the propellant brought in less what the gas carries out, per kilogram so that a small
    /// imbalance of mass does not count as heat. Only meaningful for a flow at rest with no outside air in it.
    pub fn lost(&self, s: &Snapshot) -> f64 {
        let turn = if self.case.planar { 2. } else { 2. * PI };
        let (m, e) = s.exit.iter().fold((0., 0.), |(m, e), x| (m + x[0] as f64 * turn, e + x[3] as f64 * turn));
        let (mi, hi) = self.feed.iter().zip(&self.feed_h).fold((0., 0.), |(m, h), (a, b)| (m + a, h + a * b));
        m * (hi / mi - e / m)
    }
    /// Propellant entering now [kg/s]: each ring answers to the pressure at the face.
    pub fn fed(&self, s: &Snapshot) -> f64 {
        self.feed.iter().zip(&s.cells).map(|(m, c)| m * ((self.par.p_feed - c[3]).max(0.) as f64 / self.case.dp_inj).sqrt()).sum()
    }
    /// Start from the flow another grid arrived at for the same engine.
    pub fn carry(&mut self, old: &Live, q: &Snapshot) {
        let mid = |v: &[f64]| -> Vec<f64> { v.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect() };
        let (oz, os, nz, ns) = (mid(&old.grid.z), mid(&old.s), mid(&self.grid.z), mid(&self.s));
        let place = |v: &[f64], x: f64| { let i = v.partition_point(|a| *a <= x).clamp(1, v.len() - 1) - 1; (i, (((x - v[i]) / (v[i + 1] - v[i])).clamp(0., 1.)) as f32) };
        let across: Vec<_> = ns.iter().map(|s| place(&os, *s)).collect();
        let (mut u, mut w) = (Vec::with_capacity(2 * nz.len() * ns.len()), Vec::with_capacity(3 * nz.len() * ns.len()));
        for z in &nz {
            let (i, a) = place(&oz, *z);
            for (j, b) in &across {
                let at = |i: usize, j: usize, k: usize| q.cells[i * q.nr + j][k];
                let c: [f32; 12] = std::array::from_fn(|k| (1. - a) * ((1. - b) * at(i, *j, k) + b * at(i, j + 1, k)) + a * ((1. - b) * at(i + 1, *j, k) + b * at(i + 1, j + 1, k)));
                u.push([c[0], c[0] * c[1], c[0] * c[2], c[4] + 0.5 * c[0] * (c[1] * c[1] + c[2] * c[2])]);
                u.push([c[0] * c[5], c[0] * c[6], c[0] * c[7], 0.]);
                w.extend([[0f32; 4], [0.; 4], [c[8], 0., 0., 0.]]);
            }
        }
        self.gpu.queue.write_buffer(&self.u, 0, bytemuck::cast_slice(&u));
        self.gpu.queue.write_buffer(&self.w, 0, bytemuck::cast_slice(&w));
    }
    /// Overwrite the state on the chip with a snapshot's (same grid).
    pub fn load(&mut self, u: &[[f32; 4]]) {
        self.gpu.queue.write_buffer(&self.u, 0, bytemuck::cast_slice(u));
    }
    /// Pressure at the wall by plane: (z, p).
    pub fn wall_pressure(&self, s: &Snapshot) -> Vec<(f64, f64)> {
        (0..s.nz).map(|i| {
            let (a, b) = (s.cells[i * s.nr + s.nr - 1][3] as f64, s.cells[i * s.nr + s.nr - 2][3] as f64);
            (0.5 * (self.grid.z[i] + self.grid.z[i + 1]), a + 0.3 * (a - b))
        }).collect()
    }
}
