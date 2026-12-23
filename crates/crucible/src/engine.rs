//! One gas engine from its shape and supplies to thrust, losses and the field inside.
//!
//! Order of work: the frictionless flow with the gas in equilibrium; the boundary layer on that flow; the flow again
//! inside the displaced wall and, for a regeneratively cooled engine, with the wall's heat returned to the propellant;
//! then the energy the chemistry fails to release in time.
use crate::{
    boundary::{march, Edge, LayerTable, Options, Station, Wall},
    contour::{Chamber, Contour},
    cooling::{self, Cooling, Hot, Site, Walls},
    equilibrium::{Mixture, State},
    flow::{self, Flow, HotGas, W5},
    kinetics::{impulse, Chemistry},
    ledger::{Element, Ledger, Loss},
    mesh::{Mesh, Side},
    region::Region,
    spike::{self, Built, Spike},
    table::{Isentrope, Table},
    thermo::Supply,
    G0,
};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Cells across the engine, and their length-to-width ratio.
    pub nr: usize,
    pub aspect: f64,
    pub tolerance: f64,
    pub friction: bool,
    pub layer: Options,
    pub kinetics: bool,
    pub rate_scale: f64,
    pub parallel: bool,
    /// Set from outside to give up early; the outcome then counts as not settled.
    pub stop: Option<&'static std::sync::atomic::AtomicBool>,
    /// Outside pressures to solve a plug nozzle at, besides vacuum [Pa]. Zeros are skipped.
    pub outside: [f64; 4],
    /// Scale of the pressure behind a cut-off plug: see `base_pressure`.
    pub wake: f64,
}
impl Default for Settings {
    fn default() -> Self {
        Self { nr: 16, aspect: 2., tolerance: 1e-5, friction: true, layer: Options::default(), kinetics: true, rate_scale: 1., parallel: false, stop: None, outside: [101_325., 0., 0., 0.], wake: CLOSED_WAKE[0] }
    }
}

#[derive(Clone, Debug)]
pub struct Engine {
    pub supply: Supply,
    /// Stagnation pressure at the start of the converging section [Pa].
    pub p0: f64,
    pub contour: Contour,
    /// Gas-side wall temperature as (z, K) points along the axis, held constant beyond the ends; empty is an insulated wall.
    pub wall_t: Vec<(f64, f64)>,
    /// Heat into the wall goes back into the propellant (regenerative cooling).
    pub regenerative: bool,
    /// How the wall is cooled, when that is to be computed: replaces `wall_t` and `regenerative`.
    pub cooling: Option<Cooling>,
    /// The propellants' shares of the total flow, by name, for the coolant.
    pub flows: Vec<(String, f64)>,
    /// A plug nozzle in place of the bell. `contour` then only gives the areas and the chamber the injector sees.
    pub plug: Option<Plug>,
}
#[derive(Clone, Debug)]
pub enum Plug {
    Ideal(Spike),
    /// Walls as measured: the duct's matching inner and outer points from inlet to lip, the throat's place among them, and the plug
    /// beyond the lip.
    Walls { inner: Vec<[f64; 2]>, outer: Vec<[f64; 2]>, throat: usize, beyond: Vec<[f64; 2]> },
}
impl Engine {
    /// Whether acceleration is taken to calm the wall layer (`boundary::CALMING`): in a bell or cone whose propellants are all known to go in
    /// as gases. Burning sprays keep the layer stirred, and there is no measurement on an aerospike.
    pub fn calms(&self) -> bool { let gases = &crate::thermo::library().gas; self.plug.is_none() && !self.flows.is_empty() && self.flows.iter().all(|f| gases.iter().any(|g| g.name == f.0)) }
    pub fn chamber(supply: Supply, p0: f64, c: &Chamber, wall_t: Option<f64>, regenerative: bool) -> Self {
        Self { supply, p0, contour: c.contour(), wall_t: wall_t.map(|t| (0., t)).into_iter().collect(), regenerative, cooling: None, flows: vec![], plug: None }
    }
}

fn interpolate(pts: &[(f64, f64)], z: f64) -> f64 {
    let k = pts.partition_point(|q| q.0 <= z);
    if k == 0 { return pts[0].1 }
    if k == pts.len() { return pts[k - 1].1 }
    let (a, b) = (pts[k - 1], pts[k]);
    a.1 + (z - a.0) / (b.0 - a.0) * (b.1 - a.1)
}

/// The cell-by-cell picture of the inside, for the viewer and for export.
#[derive(Clone, Debug, Default)]
pub struct Field {
    pub nz: usize,
    pub nr: usize,
    pub z: Vec<f64>,
    pub rw: Vec<f64>,
    /// Corners of the cells, (nz + 1) * (nr + 1) points as (z, r): the full shape, for engines that `z` and `rw` cannot describe.
    pub nodes: Vec<[f64; 2]>,
    /// Whether the inner and the outer edge are metal, cell by cell from the injector on. The rest is axis or open.
    pub solid: [Vec<bool>; 2],
    /// density, axial speed, radial speed, pressure, temperature, Mach number per cell (index i * nr + j).
    pub cells: Vec<[f64; 6]>,
}

#[derive(Clone, Debug)]
pub struct Outcome {
    pub thrust_vac: f64,
    pub mdot: f64,
    pub isp_vac: f64,
    /// p0 A_t / mdot [m/s].
    pub cstar: f64,
    pub ledger: Ledger,
    pub ideal_isp: f64,
    pub chamber: State,
    pub inviscid_isp: f64,
    pub kinetic_factor: f64,
    /// Thrust from what crosses the exit plane over the thrust from the forces on the walls, less one: two sums that agree as long as the wall
    /// layer is thin beside the flow. Zero without friction, and for plug nozzles, whose jets end nowhere in particular.
    pub two_sums: f64,
    pub layer: Vec<Station>,
    pub heat: f64,
    pub field: Field,
    pub steps: usize,
    /// Time spent on this engine alone [s]: gas tables, which engines share, are left out.
    pub seconds: f64,
    pub converged: bool,
    /// Wall pressure along the axis (z, p).
    pub wall_p: Vec<(f64, f64)>,
    pub throat_area: f64,
    pub exit_area: f64,
    /// The cooled wall, station by station, when cooling was computed.
    pub walls: Option<Walls>,
    /// Why the cooling could not be computed, if it could not.
    pub wall_trouble: Option<String>,
    /// Speed of the gas just outside the wall layer, station by station of `layer` [m/s].
    pub edge_speed: Vec<f64>,
    /// Every wall: `wall_p` and `layer` repeat the one that makes the thrust.
    pub lines: Vec<WallLine>,
    /// Wall pressures and base of a plug nozzle at each of those pressures.
    pub air: Vec<(f64, Vec<WallLine>, Option<Base>)>,
    /// Net thrust of a plug nozzle at the outside pressures it was solved for [Pa, N], vacuum first. Empty for a bell, whose inner
    /// flow does not feel the outside until it separates.
    pub outside: Vec<(f64, f64)>,
    /// The flat end of a cut-off plug.
    pub base: Option<Base>,
    /// The inside of a plug nozzle at each of those pressures but vacuum, which is `field`.
    pub skies: Vec<(f64, Field)>,
}
/// One wall from upstream to downstream.
#[derive(Clone, Debug)]
pub struct WallLine {
    pub side: Side,
    pub at: Vec<[f64; 2]>,
    pub p: Vec<f64>,
    pub layer: Vec<Station>,
    pub heat: f64,
    /// Momentum the layer lacks, per length of circumference [N/m].
    pub lacking: Vec<f64>,
}
#[derive(Clone, Copy, Debug)]
pub struct Base { pub area: f64, pub pressure: f64, pub force: f64, /** What the pressure would be if the wake were closed. */ pub closed: f64, /** Pressure and Mach number of the flow where the plug ends. */ pub end: [f64; 2] }
impl Outcome {
    /// Whether the outside pressure was solved for, and not only subtracted: plug nozzles.
    pub fn feels_air(&self) -> bool { !self.outside.is_empty() }
    /// Highest heat flux on any wall [W/m^2].
    pub fn peak_heat(&self) -> f64 { self.lines.iter().flat_map(|l| &l.layer).map(|l| l.q).fold(0., f64::max) }
    /// Mach number beside a wall, cell by cell.
    pub fn mach_along(&self, side: Side) -> impl Iterator<Item = f64> + '_ {
        let (nr, j) = (self.field.nr, if side == Side::Body { 0 } else { self.field.nr - 1 });
        (0..self.field.nz).map(move |i| self.field.cells[i * nr + j][5])
    }
    /// The inside at the solved outside pressure nearest to this one.
    pub fn picture(&self, ambient: f64) -> &Field {
        self.skies.iter().map(|q| (q.0, &q.1)).chain([(0., &self.field)]).min_by(|a, b| (a.0 - ambient).abs().total_cmp(&(b.0 - ambient).abs())).unwrap().1
    }
    /// Net thrust in surroundings at this pressure. For a plug nozzle it is interpolated between the solved pressures.
    pub fn thrust_at(&self, ambient: f64) -> f64 {
        if self.outside.len() < 2 { return self.thrust_vac - ambient * self.exit_area }
        let v = &self.outside;
        let k = v.partition_point(|x| x.0 < ambient).clamp(1, v.len() - 1);
        v[k - 1].1 + (ambient - v[k - 1].0) / (v[k].0 - v[k - 1].0) * (v[k].1 - v[k - 1].1)
    }
}

/// The gas's lowest-energy composition at absolute zero, and the enthalpies the ledger splits against.
pub struct Dead {
    pub h: f64,
}
/// Enthalpy at 0 K of a composition [J/kg].
pub fn h_zero(gas: &Mixture, n: &[f64]) -> f64 {
    gas.species.iter().zip(n).map(|(s, n)| n * (s.hf - s.dh0)).sum()
}
impl Dead {
    pub fn of(gas: &Mixture, chamber: &State) -> Self {
        let g = Mixture { frozen: None, ..gas.clone() };
        Dead { h: h_zero(&g, &g.at_pt(1e5, 200., chamber).n) }
    }
}

struct Gas {
    mix: Mixture,
    chamber: State,
    isen: Isentrope,
    table: std::sync::Arc<Table>,
}
/// `deep`: the gas may expand far past the exit's own state, as it does around a plug nozzle's lip in thin air.
fn prepare(supply: &Supply, p0: f64, h0: f64, eps: f64, deep: bool) -> (Gas, crate::rocket1d::Ideal) {
    let mix = Mixture::new(supply);
    let one = crate::rocket1d::ideal(&mix, p0, h0, eps, false);
    let (ch, ex) = (one.chamber.clone(), &one.exit);
    let isen = Isentrope::build(&mix, &ch, (ex.p / ch.p * 0.05).min(1e-3));
    let r_lo = ex.rho * if deep { 0.005 } else { 0.02 };
    let t_lo = (ex.t * if deep { 0.12 } else { 0.35 }).max(5.);
    let cold = mix.at_pt(ex.p * 0.1, t_lo, ex);
    let table = Table::shared(&mix, r_lo, ch.rho * 1.4, t_lo, ch.e + 0.15 * (ch.e - cold.e), ex);
    (Gas { mix, chamber: ch, isen, table }, one)
}

type Gasflow<'a> = Flow<'a, 5, HotGas<'a>>;

/// The flow along one wall. Where a wall turns into the converging part the frictionless flow nearly stalls; a real layer bridges
/// that pocket, so upstream of the throat the pressure is not allowed to rise along the wall. A plug's last bit, where its radius
/// all but vanishes, is left out.
pub fn edges(f: &Gasflow, isen: &Isentrope, side: Side, throat: f64) -> Vec<Edge> {
    let m = &f.mesh;
    let mut x = 0.;
    let mut last: Option<[f64; 2]> = None;
    let mut floor = isen.p0 * 0.99999;
    let widest = m.faces.iter().filter(|q| q.side == side).map(|q| q.mid[1]).fold(0., f64::max);
    m.faces.iter().filter(|q| q.side == side && q.mid[1] > 0.02 * widest).map(|q| {
        let a = last.unwrap_or(m.nodes[m.cells[q.l as usize][if side == Side::Body { 0 } else { 3 }] as usize]);
        x += ((q.mid[0] - a[0]).powi(2) + (q.mid[1] - a[1]).powi(2)).sqrt();
        last = Some(q.mid);
        let w = |k: u32| { let w = &f.w[k as usize]; f.medium.table.p_a(w[0], w[3]).0 };
        let (a, b) = (w(q.l), w(q.ll));
        let mut p = (a + 0.5 * (a - b)).clamp(0.5 * a, isen.p0 * 0.99999);
        let i = q.l as usize / m.nj;
        if 0.5 * (m.t[i] + m.t[i + 1]) <= throat {
            p = p.min(floor);
            floor = p;
        }
        Edge { x, r: q.mid[1], p, u: isen.at(p).1.max(1.), h0: isen.h0 }
    }).collect()
}

fn wall_states(wall_t: &[(f64, f64)], at: &[[f64; 2]], ed: &[Edge], lt: &LayerTable) -> Vec<Wall> {
    ed.iter().zip(at).map(|(q, x)| if wall_t.is_empty() { Wall::Adiabatic } else { Wall::Enthalpy(lt.h_at_t(q.p, interpolate(wall_t, x[0]))) }).collect()
}

/// The wall the cooling leads to on this flow, and the heat it returns to the propellants [J per kg of engine flow].
fn cooled(c: &Cooling, e: &Engine, gas: &Gas, at: &[[f64; 2]], ed: &[Edge], lt: &LayerTable, mdot: f64, opt: Options, band: bool) -> Result<(Walls, f64), String> {
    let q = cooling::flux_table(lt, ed, &[300., 700., 1200., 2000.], opt);
    let of = |n: &str| gas.mix.species.iter().position(|s| s.name == n);
    let (h2o, co2) = (of("H2O"), of("CO2"));
    // Eighty stations describe the wall well enough; the finest grids have many more.
    let step = (ed.len() / 80).max(1);
    let mut st = gas.chamber.clone();
    let sites = (0..ed.len()).filter(|i| i % step == 0 || *i + 1 == ed.len()).map(|i| {
        st = gas.mix.at_p(ed[i].p, gas.isen.s0, false, &st);
        let x = |k: Option<usize>| k.map_or(0., |k| st.n[k] / st.n_tot);
        Site { z: at[i][0], r: ed[i].r, q: q[i].clone(), gas: cooling::Gas { t: st.t, p: ed[i].p, u: ed[i].u, rho: st.rho, cp: st.cp, h2o: x(h2o), co2: x(co2) } }
    }).collect();
    let hot = Hot { sites, mdot, p0: e.p0, flows: e.flows.iter().map(|(n, y)| (n.clone(), y * mdot)).collect(), soot: e.flows.iter().any(|f| f.0.starts_with("RP-1") || f.0.starts_with("Jet")) };
    let w = if band { cooling::assess(c, &hot)? } else { cooling::solve(c, &hot)? };
    let back = w.circuits.iter().filter(|k| k.propellant).map(|k| k.dh * k.mdot).sum::<f64>() / mdot;
    Ok((w, back))
}

/// Centers of the wall faces that `edges` covers.
fn places(f: &Gasflow, side: Side) -> Vec<[f64; 2]> {
    let widest = f.mesh.faces.iter().filter(|q| q.side == side).map(|q| q.mid[1]).fold(0., f64::max);
    f.mesh.faces.iter().filter(|q| q.side == side && q.mid[1] > 0.02 * widest).map(|q| q.mid).collect()
}
fn heat_of(l: &[Station], ed: &[Edge]) -> f64 { (1..l.len()).map(|k| 0.5 * (l[k].q + l[k - 1].q) * 2. * PI * 0.5 * (ed[k].r + ed[k - 1].r) * (ed[k].x - ed[k - 1].x)).sum() }

/// Where the flow goes, and what is needed to move a free edge.
struct Place { region: Region, plug: Option<Built>, ambient: f64 }

/// The settled flow: coarse grids first, each finer one starting from the last. Returns steps taken and whether it settled.
fn settle<'a>(place: &mut Place, sizes: &[usize], hot: &'a HotGas<'a>, gas: &'a Gas, start: Option<Gasflow<'a>>, s: &Settings) -> (Gasflow<'a>, usize, bool) {
    let (mut steps, mut ok) = (0, true);
    let mut prev = start;
    let lo = gas.table.e0 + 2. * gas.table.de;
    let outside: W5 = if place.ambient > 0. {
        let st = gas.mix.at_pt(place.ambient, 500., &gas.chamber);
        [st.rho, 0., 0., st.e.max(lo), 1.]
    } else { [gas.table.least() * 1.2, 0., 0., lo, 1.] };
    let force = |f: &Gasflow| f.through(Side::Inlet)[1] + f.through(Side::Shell)[1] + f.through(Side::Body)[1];
    for (k, nr) in sizes.iter().enumerate() {
        let mesh = place.region.mesh(*nr, s.aspect);
        let w = guess(&mesh, place, gas);
        let mut f = Flow::new(mesh, hot, flow::surroundings(hot, &gas.isen, outside), w);
        if let Some(p) = &prev { f.restart_from(p) }
        let last = k + 1 == sizes.len();
        let tol = if last { s.tolerance } else { 10. * s.tolerance };
        let watch = |f: &Gasflow| vec![force(f), f.through(Side::Inlet)[0]];
        if let Some(b) = place.plug.as_ref().filter(|b| !b.open && b.lip + 1 < b.region.outer.len()) {
            let mut before = f64::MAX;
            for q in 0..60 {
                steps += f.settle(1e-3, if q == 0 && prev.is_none() { 60 } else { 10 }, s.parallel, s.stop, &watch).steps;
                f.keep_going();
                flow::follow_jet(&mut f, &mut place.region, &b.region, b.lip, place.ambient, 0.7);
                let now = force(&f);
                // The thrust is what matters: stop moving the edge once that has stopped answering.
                if q > 4 && (now / before - 1.).abs() < tol { break }
                before = now;
            }
        }
        let r = f.settle(tol, 1500, s.parallel, s.stop, &watch);
        steps += r.steps;
        ok = r.converged;
        prev = Some(f);
    }
    (prev.unwrap(), steps, ok)
}
/// A first guess: one-dimensional flow along the duct, the ideal turning about the lip beyond it.
fn guess(m: &Mesh, place: &Place, gas: &Gas) -> Vec<W5> {
    if let Some(b) = &place.plug { return spike::first_guess(m, b, &gas.isen, &gas.table, place.ambient) }
    let (r, isen) = (&place.region, &gas.isen);
    let last = (r.inner.len() - 1) as f64;
    (0..m.cells.len()).map(|k| {
        let i = k / m.nj;
        let q = 0.5 * (m.t[i] + m.t[i + 1]) * last;
        let p = isen.p_at_area((r.area(q as usize) / r.area(r.throat)).max(1.0001), q > r.throat as f64);
        let (rho, u, _, _) = isen.at(p);
        let n = m.cells[k].map(|n| m.nodes[n as usize]);
        let (dz, dr) = (n[1][0] + n[2][0] - n[0][0] - n[3][0], n[1][1] + n[2][1] - n[0][1] - n[3][1]);
        let l = (dz * dz + dr * dr).sqrt();
        [rho, u * dz / l, u * dr / l, isen.h0 - 0.5 * u * u - p / rho, 0.]
    }).collect()
}

/// Pressure on the flat end of a cut-off plug. Two regimes: in thin air the wake behind the base closes on itself and its pressure
/// follows the wall pressure where the plug ends; in thick air the wake is open and the base feels the outside.
/// Both numbers are measured averages (docs/validation/plug/README.md): cold air, 13 plugs from two laboratories for the closed wake,
/// ends at Mach 1.4 to 3.3 with no trend, scatter 15%; two laboratories for the open one, 0.99 to 1.15.
pub fn base_pressure(p_end: f64, ambient: f64, scale: f64) -> f64 { (scale * p_end).max(OPEN_WAKE * ambient) }
/// Closed-wake base pressure over the wall pressure where the plug ends: central value and range.
pub const CLOSED_WAKE: [f64; 3] = [0.49, 0.36, 0.64];
/// Open-wake base pressure over the outside pressure.
pub const OPEN_WAKE: f64 = 1.05;

pub fn run(e: &Engine, s: &Settings) -> Outcome {
    let s = &Settings { layer: Options { calm: Some(s.layer.calm.unwrap_or(e.calms())), ..s.layer }, ..*s };
    let c = &e.contour;
    let (rt, eps) = (c.throat().1, c.expansion());
    let at = PI * rt * rt;
    let (gas, one) = prepare(&e.supply, e.p0, e.supply.h0, eps, e.plug.is_some());
    let (clock, tables) = (std::time::Instant::now(), std::cell::Cell::new(0.));
    let apart = |t: std::time::Instant| tables.set(tables.get() + t.elapsed().as_secs_f64());
    let hot = HotGas { table: &gas.table };
    let mut sizes = vec![s.nr];
    while *sizes.last().unwrap() >= 12 { sizes.push(sizes.last().unwrap().div_ceil(2)) }
    sizes.reverse();
    let place = |isen: &Isentrope, ambient: f64| -> Place {
        match &e.plug {
            None => Place { region: Region::bell(c), plug: None, ambient: 0. },
            Some(p) => {
                let b = match p {
                    Plug::Ideal(k) => k.build(isen, at, eps, c.contraction(), 2., ambient),
                    Plug::Walls { inner, outer, throat, beyond } => spike::given(inner, outer, *throat, beyond, isen, ambient),
                };
                Place { region: b.region.clone(), plug: Some(b), ambient }
            }
        }
    };
    let mut here = place(&gas.isen, 0.);
    let main = if e.plug.is_some() { Side::Body } else { Side::Shell };
    let walls_of: &[Side] = if e.plug.is_some() { &[Side::Body, Side::Shell] } else { &[Side::Shell] };
    let throat_t = here.region.throat as f64 / (here.region.inner.len() - 1) as f64;
    let (gas2, hot2);
    let (mut flow, mut steps, mut ok) = settle(&mut here, &sizes, &hot, &gas, None, s);
    let stream = |f: &Gasflow| -> (f64, f64) { let out = [Side::Exit, Side::Free, Side::Jet].map(|k| f.through(k)); (out.iter().map(|x| x[1]).sum(), out.iter().map(|x| x[0]).sum()) };
    let first = stream(&flow);
    let inviscid_isp = first.0 / first.1 / G0;

    // The ledger of the frictionless flow, which closes on its own; friction and chemistry are booked on it afterwards.
    let mut ledger = {
        let dead = Dead::of(&gas.mix, &gas.chamber);
        let elements: Vec<Element> = flow.mesh.faces.iter().enumerate().filter(|(_, q)| matches!(q.side, Side::Exit | Side::Free | Side::Jet)).filter_map(|(k, q)| {
            let fl = flow.face_flux(k);
            if fl[0] <= 0. { return None }
            let a = 2. * PI * q.s;
            let w = &flow.w[q.l as usize];
            let st = gas.mix.at_rho_e(w[0], w[3], &one.exit);
            let (uz, ut) = (w[1], w[2]);
            // The conserved fluxes give mass, force and energy, so the ledger closes to the flow's own balance.
            let (dm, h_tot) = (a * fl[0], fl[3] / fl[0]);
            let bound = h_zero(&gas.mix, &st.n) - dead.h;
            Some(Element { dm, uz, ut, force: a * fl[1] - dm * uz, bound, thermal: h_tot - 0.5 * (uz * uz + ut * ut) - dead.h - bound, unmixed: 0. })
        }).collect();
        let m: f64 = elements.iter().map(|x| x.dm).sum();
        Ledger::new(&elements, m * (e.supply.h0 - dead.h))
    };

    let mut used = &gas;
    let (mut wall_t, mut walls, mut wall_trouble) = (e.wall_t.clone(), None, None);
    let (mut thrust, mut mdot) = first;
    let mut lines: Vec<WallLine> = vec![];
    let (mut outside, mut air, mut skies) = (vec![], vec![], vec![]);
    let mut base = None;
    let broken = std::cell::Cell::new(false);
    let mut two_sums = 0.;
    // Share of the walls' heat that comes back with the propellant.
    let mut returned = 0.;
    let picture = |f: &Gasflow| -> Field {
        let (m, table) = (&f.mesh, f.medium.table);
        let cells = f.w.iter().map(|w| {
            let (p, a) = table.p_a(w[0], w[3]);
            [w[0], w[1], w[2], p, table.t_s(w[0], w[3]).0, (w[1] * w[1] + w[2] * w[2]).sqrt() / a]
        }).collect();
        let rail = |i: usize| m.nodes[i * (m.nj + 1) + m.nj];
        let mut solid = [vec![false; m.ni], vec![false; m.ni]];
        for q in &m.faces { if let Side::Body | Side::Shell = q.side { solid[(q.side == Side::Shell) as usize][q.l as usize / m.nj] = true } }
        Field { nz: m.ni, nr: m.nj, z: (0..=m.ni).map(|i| rail(i)[0]).collect(), rw: (0..=m.ni).map(|i| rail(i)[1]).collect(), nodes: m.nodes.clone(), solid, cells }
    };
    // Wall layers on a settled flow, and the cooled wall they lead to.
    let layers = |f: &Gasflow, g: &Gas, lt: &LayerTable, wall_t: &[(f64, f64)]| -> Vec<WallLine> {
        walls_of.iter().map(|side| {
            let (ed, at) = (edges(f, &g.isen, *side, throat_t), places(f, *side));
            let layer = march(lt, &ed, &wall_states(wall_t, &at, &ed, lt), s.layer);
            // A layer that could not be computed must never pass as a thin one. Nowhere does a gas rub harder than it presses.
            if layer.iter().zip(&ed).any(|(l, q)| !(l.disp.is_finite() && l.tau.abs() < q.p && l.q.is_finite())) { broken.set(true) }
            WallLine { side: *side, heat: heat_of(&layer, &ed), lacking: ed.iter().zip(&layer).map(|(q, l)| g.isen.at(q.p).0 * q.u * q.u * l.theta).collect(), p: ed.iter().map(|q| q.p).collect(), at, layer }
        }).collect()
    };
    // Thrust from the forces on the real walls: the pressure of the flow inside the wall layers, less the drag along them.
    let pushed = |f: &Gasflow, real: &Region, lines: &[WallLine], ambient: f64| -> (f64, Option<Base>) {
        let m = real.mesh_like(&f.mesh);
        let mut sum = f.through(Side::Inlet)[1];
        for (k, q) in f.mesh.faces.iter().enumerate() {
            let real = &m.faces[k];
            match q.side {
                Side::Body | Side::Shell => { let x = f.face_flux(k); sum += (x[1] * q.n[0] + x[2] * q.n[1]) * real.n[0] * real.s * 2. * PI }
                Side::Inlet => { let w = &f.w[q.l as usize]; sum += f.medium.table.p_a(w[0], w[3]).0 * real.n[0] * (real.s - q.s) * 2. * PI }
                _ => {}
            }
        }
        let mut t = -sum;
        for l in lines {
            // Share of the wall's direction that lies along the axis, between points k and k + 1.
            let along: Vec<f64> = l.at.windows(2).map(|q| (q[1][0] - q[0][0]) / ((q[1][0] - q[0][0]).powi(2) + (q[1][1] - q[0][1]).powi(2)).sqrt()).collect();
            for k in 1..l.at.len() {
                let (a, b) = (l.at[k - 1], l.at[k]);
                t -= 0.5 * (l.layer[k].tau + l.layer[k - 1].tau) * (b[0] - a[0]) * PI * (a[1] + b[1]);
                // Where the wall bends, the slowed gas presses on it less than the free flow would.
                if k < along.len() { t -= 2. * PI * b[1] * l.lacking[k] * (along[k] - along[k - 1]) }
            }
        }
        let rb = real.base_radius();
        let b = (rb > 0.02 * real.closing_area().sqrt()).then(|| {
            let end = &f.w[(f.mesh.ni - 1) * f.mesh.nj];
            let (p, a) = f.medium.table.p_a(end[0], end[3]);
            let mach = (end[1] * end[1] + end[2] * end[2]).sqrt() / a;
            let pressure = base_pressure(p, ambient, s.wake);
            Base { area: PI * rb * rb, pressure, force: pressure * PI * rb * rb, closed: s.wake * p, end: [p, mach] }
        });
        t += b.map_or(0., |b| b.force) - ambient * real.closing_area();
        (t, b)
    };
    if s.friction {
        let p_lo = one.exit.p * 0.05;
        let t = std::time::Instant::now();
        let lt = LayerTable::shared(&gas.mix, &gas.chamber, p_lo);
        apart(t);
        let mut back = None;
        if let Some(c) = &e.cooling {
            if e.plug.is_some() { wall_trouble = Some("the cooling model does not cover plug nozzles yet".into()) } else {
                match cooled(c, e, &gas, &places(&flow, main), &edges(&flow, &gas.isen, main, throat_t), &lt, first.1, s.layer, false) {
                    Ok((w, b)) => { wall_t = w.sites.iter().map(|q| (q.z, q.t_hot)).collect(); back = Some(b); }
                    Err(x) => wall_trouble = Some(x),
                }
            }
        }
        lines = layers(&flow, &gas, &lt, &wall_t);
        let heat: f64 = lines.iter().map(|l| l.heat).sum();
        // Second pass: displaced walls, and regenerative heat back in the chamber.
        let h1 = e.supply.h0 + back.unwrap_or(if e.regenerative { heat / first.1 } else { 0. });
        if heat != 0. { returned = ((h1 - e.supply.h0) * first.1 / heat).clamp(0., 1.) }
        let t = std::time::Instant::now();
        gas2 = prepare(&e.supply, e.p0, h1, eps, e.plug.is_some()).0;
        apart(t);
        hot2 = HotGas { table: &gas2.table };
        used = &gas2;
        let thickness = |side: Side, t: f64, lines: &[WallLine], m: &Mesh| -> f64 {
            let Some(l) = lines.iter().find(|l| l.side == side) else { return 0. };
            let mids: Vec<f64> = m.t.windows(2).take(l.layer.len()).map(|q| 0.5 * (q[0] + q[1])).collect();
            let k = mids.partition_point(|v| *v <= t).clamp(1, mids.len() - 1);
            let f = ((t - mids[k - 1]) / (mids[k] - mids[k - 1])).clamp(0., 1.);
            // For the plug, the area blocked per radian: near its tip that stays finite while the thickness does not.
            let shift = |k: usize| l.layer[k].disp * if side == Side::Body { l.at[k][1] } else { 1. };
            shift(k - 1) + f * (shift(k) - shift(k - 1))
        };
        let shrink = |r: &Region, lines: &[WallLine], m: &Mesh| r.displaced(&|t| thickness(Side::Body, t, lines, m), &|t| thickness(Side::Shell, t, lines, m));
        // The metal walls are the same whatever the gas does: always built from the first gas.
        let t = std::time::Instant::now();
        let lt2 = LayerTable::shared(&gas2.mix, &gas2.chamber, p_lo);
        apart(t);
        let mesh = flow.mesh.clone();
        let thin = shrink(&here.region, &lines, &mesh);
        let mut inner = Place { region: thin, plug: here.plug.take(), ambient: 0. };
        let r = settle(&mut inner, &[s.nr], &hot2, &gas2, Some(flow), s);
        flow = r.0;
        steps += r.1;
        ok &= r.2;
        if let (Some(c), None) = (&e.cooling, &wall_trouble) {
            match cooled(c, e, &gas2, &places(&flow, main), &edges(&flow, &gas2.isen, main, throat_t), &lt2, stream(&flow).1, s.layer, true) {
                Ok((w, _)) => { wall_t = w.sites.iter().map(|q| (q.z, q.t_hot)).collect(); walls = Some(w); }
                Err(x) => wall_trouble = Some(x),
            }
        }
        lines = layers(&flow, &gas2, &lt2, &wall_t);
        let real = place(&gas.isen, 0.).region;
        (thrust, base) = pushed(&flow, &real, &lines, 0.);
        mdot = -flow.through(Side::Inlet)[0];
        if let (None, Some(l)) = (&e.plug, lines.first()) {
            // The flow inside the layer carries this through the exit; the layer adds its pressure and lacks its momentum.
            let n = l.at.len() - 1;
            let along = { let (a, b) = (l.at[n - 1], l.at[n]); (b[0] - a[0]) / (b[0] - a[0]).hypot(b[1] - a[1]) };
            let leaves = stream(&flow).0 + 2. * PI * l.at[n][1] * (l.p[n] * l.layer[n].disp - l.lacking[n] * along);
            two_sums = leaves / thrust - 1.;
        }
        if e.plug.is_some() {
            outside.push((0., thrust));
            for p in s.outside.iter().filter(|p| **p > 0.) {
                let mut there = place(&gas.isen, *p);
                there.region = shrink(&there.region, &lines, &mesh);
                let (f, n, fine) = settle(&mut there, &sizes, &hot2, &gas2, None, s);
                steps += n;
                ok &= fine;
                let l = layers(&f, &gas2, &lt2, &wall_t);
                let (t, b) = pushed(&f, &place(&gas.isen, *p).region, &l, *p);
                outside.push((*p, t));
                air.push((*p, l, b));
                skies.push((*p, picture(&f)));
            }
        }
    } else if e.plug.is_some() {
        let real = place(&gas.isen, 0.).region;
        (thrust, base) = pushed(&flow, &real, &[], 0.);
        mdot = -flow.through(Side::Inlet)[0];
        outside.push((0., thrust));
        for p in s.outside.iter().filter(|p| **p > 0.) {
            let mut there = place(&gas.isen, *p);
            let (f, n, fine) = settle(&mut there, &sizes, &hot, &gas, None, s);
            steps += n;
            ok &= fine;
            let (t, b) = pushed(&f, &place(&gas.isen, *p).region, &[], *p);
            outside.push((*p, t));
            air.push((*p, vec![], b));
            skies.push((*p, picture(&f)));
        }
    }
    if s.friction || e.plug.is_some() {
        ledger.book(thrust, mdot, Loss::Friction);
        let heat: f64 = lines.iter().map(|l| l.heat).sum();
        ledger.through_walls(heat * (1. - returned));
        ledger.recirculated = heat * returned;
    }

    // Finite-rate chemistry along five streamlines, each carrying a fifth of the flow.
    let mut kinetic_factor = 1.;
    if s.kinetics {
        let mut chem = Chemistry::new(&used.mix);
        chem.rate_scale = s.rate_scale;
        let m = &flow.mesh;
        let region = &here.region;
        let area = |i: usize| region.area((0.5 * (m.t[i] + m.t[i + 1]) * (region.inner.len() - 1) as f64) as usize);
        let i0 = (0..m.ni).rev().find(|i| m.t[i + 1] < throat_t && area(*i) > 1.6 * region.area(region.throat)).unwrap_or(0);
        let mut paths: [Vec<(f64, f64)>; 5] = Default::default();
        let mut last = [[0.; 3]; 5];
        let mut lost = [false; 5];
        for i in i0..m.ni {
            // Mass crossing the station, counted outward from the inner edge.
            let mut sum = vec![0.];
            for j in 0..m.nj {
                let k = i * m.nj + j;
                let (w, n) = (&flow.w[k], m.cells[k].map(|n| m.nodes[n as usize]));
                let d = [0.5 * (n[3][0] + n[2][0] - n[0][0] - n[1][0]), 0.5 * (n[3][1] + n[2][1] - n[0][1] - n[1][1])];
                sum.push(sum[j] + w[0] * (w[1] * d[1] - w[2] * d[0]) * m.centers[k][1]);
            }
            for q in 0..5 {
                let want = (0.1 + 0.2 * q as f64) * mdot / (2. * PI);
                if lost[q] || sum[m.nj] < want { lost[q] = true; continue }
                let j = sum.partition_point(|x| *x < want).clamp(1, m.nj) - 1;
                let y = j as f64 + (want - sum[j]) / (sum[j + 1] - sum[j]) - 0.5;
                let j0 = (y.max(0.) as usize).min(m.nj - 2);
                let f = (y - j0 as f64).clamp(0., 1.);
                let at = |j: usize| { let k = i * m.nj + j; let w = &flow.w[k]; [m.centers[k][0], m.centers[k][1], used.table.p_a(w[0], w[3]).0] };
                let (a, b) = (at(j0), at(j0 + 1));
                let x: [f64; 3] = std::array::from_fn(|n| a[n] + f * (b[n] - a[n]));
                let path = &mut paths[q];
                if path.is_empty() { path.push((0., x[2])) } else {
                    let ds = ((x[0] - last[q][0]).powi(2) + (x[1] - last[q][1]).powi(2)).sqrt();
                    let (x0, p0) = *path.last().unwrap();
                    for n in 1..=6 { let f = n as f64 / 6.; path.push((x0 + f * ds, p0 * (x[2] / p0).powf(f))) }
                }
                last[q] = x;
            }
        }
        let (mut num, mut den) = (0., 0.);
        for path in paths.iter().filter(|p| p.len() > 1) {
            let p_in = path[0].1.min(used.isen.p0 * 0.999);
            let start = used.mix.at_p(p_in, used.isen.s0, false, &used.chamber);
            let u0 = (2. * (used.isen.h0 - start.h)).max(1.).sqrt();
            let end = chem.follow(&used.mix, &start, u0, path).pop().unwrap();
            let p_end = path.last().unwrap().1;
            let (rho, u, _, _) = used.isen.at(p_end);
            num += impulse(p_end, &end);
            den += u + p_end / (rho * u);
        }
        if den > 0. { kinetic_factor = num / den }
        ledger.book(thrust * kinetic_factor, mdot, Loss::Bound);
        // The gas's own thrust shrinks; what the surroundings push does not.
        for x in &mut outside { x.1 = (x.1 + x.0 * here.region.closing_area()) * kinetic_factor - x.0 * here.region.closing_area() }
        thrust *= kinetic_factor;
    }

    let primary = |l: &[WallLine]| l.iter().find(|l| l.side == main).cloned();
    if lines.is_empty() {
        lines = walls_of.iter().map(|side| WallLine { side: *side, at: places(&flow, *side), p: edges(&flow, &used.isen, *side, throat_t).iter().map(|q| q.p).collect(), layer: vec![], heat: 0., lacking: vec![] }).collect();
    }
    let line = primary(&lines).unwrap();
    Outcome {
        thrust_vac: thrust,
        mdot,
        isp_vac: thrust / mdot / G0,
        two_sums,
        cstar: e.p0 * at / mdot,
        ledger,
        ideal_isp: one.isp_vac,
        chamber: used.chamber.clone(),
        inviscid_isp,
        kinetic_factor,
        heat: lines.iter().map(|l| l.heat).sum(),
        field: picture(&flow),
        steps,
        seconds: clock.elapsed().as_secs_f64() - tables.get(),
        converged: ok && !broken.get() && thrust.is_finite(),
        wall_p: line.at.iter().zip(&line.p).map(|(x, p)| (x[0], *p)).collect(),
        edge_speed: line.p.iter().map(|p| used.isen.at(*p).1).collect(),
        layer: line.layer,
        lines,
        throat_area: at,
        exit_area: here.region.closing_area(),
        walls,
        wall_trouble,
        outside,
        air,
        base,
        skies,
    }
}
