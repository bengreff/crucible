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
    euler::{Flow, Grid},
    kinetics::{impulse, Chemistry},
    ledger::{Element, Ledger},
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
}
impl Default for Settings {
    fn default() -> Self {
        Self { nr: 16, aspect: 2., tolerance: 1e-5, friction: true, layer: Options::default(), kinetics: true, rate_scale: 1., parallel: false, stop: None }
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
}
impl Engine {
    pub fn chamber(supply: Supply, p0: f64, c: &Chamber, wall_t: Option<f64>, regenerative: bool) -> Self {
        Self { supply, p0, contour: c.contour(), wall_t: wall_t.map(|t| (0., t)).into_iter().collect(), regenerative, cooling: None, flows: vec![] }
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
    pub layer: Vec<Station>,
    pub heat: f64,
    pub field: Field,
    pub steps: usize,
    pub converged: bool,
    /// Wall pressure along the axis (z, p).
    pub wall_p: Vec<(f64, f64)>,
    pub throat_area: f64,
    pub exit_area: f64,
    /// The cooled wall, station by station, when cooling was computed.
    pub walls: Option<Walls>,
    /// Why the cooling could not be computed, if it could not.
    pub wall_trouble: Option<String>,
}
impl Outcome {
    pub fn thrust_at(&self, ambient: f64) -> f64 {
        self.thrust_vac - ambient * self.exit_area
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
    table: Table,
}
fn prepare(supply: &Supply, p0: f64, h0: f64, eps: f64) -> (Gas, crate::rocket1d::Ideal) {
    let mix = Mixture::new(supply);
    let one = crate::rocket1d::ideal(&mix, p0, h0, eps, false);
    let (ch, ex) = (one.chamber.clone(), &one.exit);
    let isen = Isentrope::build(&mix, &ch, (ex.p / ch.p * 0.05).min(1e-3));
    let r_lo = ex.rho * 0.02;
    let cold = mix.at_pt(ex.p * 0.1, (ex.t * 0.35).max(120.), ex);
    let table = Table::build(&mix, r_lo, ch.rho * 1.4, cold.e, ch.e + 0.15 * (ch.e - cold.e));
    (Gas { mix, chamber: ch, isen, table }, one)
}

/// The flow along the wall. Where the wall turns into the converging cone the frictionless flow nearly stalls; a real layer
/// bridges that pocket, so upstream of the throat the pressure is not allowed to rise along the wall.
pub fn edges(f: &Flow, isen: &Isentrope) -> Vec<Edge> {
    let g = &f.grid;
    let nr = g.nr;
    let mut x = 0.;
    let mut last = (g.z[0], g.rw[0]);
    let throat = (0..=g.nz).min_by(|a, b| g.rw[*a].total_cmp(&g.rw[*b])).unwrap();
    let mut floor = isen.p0 * 0.99999;
    (0..g.nz)
        .map(|i| {
            let (z, r) = (0.5 * (g.z[i] + g.z[i + 1]), 0.5 * (g.rw[i] + g.rw[i + 1]));
            x += ((z - last.0).powi(2) + (r - last.1).powi(2)).sqrt();
            last = (z, r);
            let (a, b) = (f.pressure(i, nr - 1), f.pressure(i, nr - 2));
            let mut p = (a + 0.5 * (a - b)).clamp(0.5 * a, isen.p0 * 0.99999);
            if i <= throat {
                p = p.min(floor);
                floor = p;
            }
            Edge { x, r, p, u: isen.at(p).1.max(1.), h0: isen.h0 }
        })
        .collect()
}

fn wall_states(wall_t: &[(f64, f64)], g: &Grid, ed: &[Edge], lt: &LayerTable) -> Vec<Wall> {
    ed.iter()
        .enumerate()
        .map(|(i, q)| if wall_t.is_empty() { Wall::Adiabatic } else { Wall::Enthalpy(lt.h_at_t(q.p, interpolate(wall_t, 0.5 * (g.z[i] + g.z[i + 1])))) })
        .collect()
}

/// The wall the cooling leads to on this flow, and the heat it returns to the propellants [J per kg of engine flow].
fn cooled(c: &Cooling, e: &Engine, gas: &Gas, g: &Grid, ed: &[Edge], lt: &LayerTable, mdot: f64, opt: Options, band: bool) -> Result<(Walls, f64), String> {
    let q = cooling::flux_table(lt, ed, &[300., 700., 1200., 2000.], opt);
    let of = |n: &str| gas.mix.species.iter().position(|s| s.name == n);
    let (h2o, co2) = (of("H2O"), of("CO2"));
    // Eighty stations describe the wall well enough; the finest grids have many more.
    let step = (ed.len() / 80).max(1);
    let mut st = gas.chamber.clone();
    let sites = (0..ed.len()).filter(|i| i % step == 0 || *i + 1 == ed.len()).map(|i| {
        st = gas.mix.at_p(ed[i].p, gas.isen.s0, false, &st);
        let x = |k: Option<usize>| k.map_or(0., |k| st.n[k] / st.n_tot);
        Site { z: 0.5 * (g.z[i] + g.z[i + 1]), r: ed[i].r, q: q[i].clone(), gas: cooling::Gas { t: st.t, p: ed[i].p, u: ed[i].u, rho: st.rho, cp: st.cp, h2o: x(h2o), co2: x(co2) } }
    }).collect();
    let hot = Hot { sites, mdot, p0: e.p0, flows: e.flows.iter().map(|(n, y)| (n.clone(), y * mdot)).collect(), soot: e.flows.iter().any(|f| f.0.starts_with("RP-1") || f.0.starts_with("Jet")) };
    let w = if band { cooling::assess(c, &hot)? } else { cooling::solve(c, &hot)? };
    let back = w.circuits.iter().filter(|k| k.propellant).map(|k| k.dh * k.mdot).sum::<f64>() / mdot;
    Ok((w, back))
}

pub fn run(e: &Engine, s: &Settings) -> Outcome {
    let c = &e.contour;
    let (rt, eps) = (c.throat().1, c.expansion());
    let at = PI * rt * rt;
    let (gas, one) = prepare(&e.supply, e.p0, e.supply.h0, eps);
    // Coarse grids first: they wash out the start-up cheaply, and each finer grid starts from the last.
    let mut sizes = vec![s.nr];
    while *sizes.last().unwrap() >= 12 {
        sizes.push(sizes.last().unwrap().div_ceil(2));
    }
    let mut steps = 0;
    let mut prev: Option<Flow> = None;
    let mut ok = true;
    for (k, nr) in sizes.iter().rev().enumerate() {
        let mut f = Flow::new(Grid::new(c, *nr, s.aspect), &gas.table, &gas.isen);
        if let Some(p) = &prev {
            f.restart_from(p);
        }
        let last = k + 1 == sizes.len();
        let r = f.solve(if last { s.tolerance } else { 10. * s.tolerance }, 40000, s.parallel, s.stop);
        if last {
            (steps, ok) = (r.0, r.2);
        }
        prev = Some(f);
    }
    let mut flow = prev.unwrap();
    let first = flow.totals();
    let inviscid_isp = first.thrust / first.mdot / G0;

    // The ledger of the frictionless flow, which closes on its own; friction and chemistry are booked on it afterwards.
    let mut ledger = {
        let g = &flow.grid;
        let dead = Dead::of(&gas.mix, &gas.chamber);
        let i = g.nz - 1;
        let elements: Vec<Element> = (0..s.nr)
            .map(|j| {
                let fl = flow.exit_flux(j);
                let a = PI * (g.r(g.nz, j + 1).powi(2) - g.r(g.nz, j).powi(2));
                let w = &flow.w[i * s.nr + j];
                let st = gas.mix.at_rho_e(w[0], w[3], &one.exit);
                let (uz, ut) = (w[1], w[2]);
                // The conserved fluxes give mass, force and energy, so the ledger closes to the flow's own balance.
                let (dm, h_tot) = (a * fl[0], fl[3] / fl[0]);
                let bound = h_zero(&gas.mix, &st.n) - dead.h;
                Element { dm, uz, ut, force: a * fl[1] - dm * uz, bound, thermal: h_tot - 0.5 * (uz * uz + ut * ut) - dead.h - bound, unmixed: 0. }
            })
            .collect();
        let m: f64 = elements.iter().map(|x| x.dm).sum();
        Ledger::new(&elements, m * (e.supply.h0 - dead.h), 0.)
    };

    let gas2;
    let mut layer: Vec<Station> = vec![];
    let (mut heat, mut used) = (0., &gas);
    let (mut wall_t, mut walls, mut wall_trouble) = (e.wall_t.clone(), None, None);
    let (mut thrust, mut mdot) = (first.thrust, first.mdot);
    if s.friction {
        let q_total = |l: &[Station], ed: &[Edge]| -> f64 { (1..l.len()).map(|k| 0.5 * (l[k].q + l[k - 1].q) * 2. * PI * 0.5 * (ed[k].r + ed[k - 1].r) * (ed[k].x - ed[k - 1].x)).sum() };
        let p_lo = one.exit.p * 0.1;
        let lt = LayerTable::build(&gas.mix, &gas.chamber, p_lo);
        let ed = edges(&flow, &gas.isen);
        let mut back = None;
        if let Some(c) = &e.cooling {
            match cooled(c, e, &gas, &flow.grid, &ed, &lt, first.mdot, s.layer, false) {
                Ok((w, b)) => { wall_t = w.sites.iter().map(|q| (q.z, q.t_hot)).collect(); back = Some(b); }
                Err(x) => wall_trouble = Some(x),
            }
        }
        layer = march(&lt, &ed, &wall_states(&wall_t, &flow.grid, &ed, &lt), s.layer);
        heat = q_total(&layer, &ed);
        // Second pass: displaced wall, and regenerative heat back in the chamber.
        let h1 = e.supply.h0 + back.unwrap_or(if e.regenerative { heat / first.mdot } else { 0. });
        gas2 = prepare(&e.supply, e.p0, h1, eps).0;
        used = &gas2;
        let zs: Vec<f64> = (0..flow.grid.nz).map(|i| flow.grid.center(i, 0).0).collect();
        let disp: Vec<f64> = layer.iter().map(|l| l.disp).collect();
        let at_z = |z: f64| {
            let k = zs.partition_point(|v| *v <= z).clamp(1, zs.len() - 1);
            let f = ((z - zs[k - 1]) / (zs[k] - zs[k - 1])).clamp(0., 1.);
            disp[k - 1] + f * (disp[k] - disp[k - 1])
        };
        let inner = c.displaced(&at_z);
        let old = flow;
        flow = Flow::new(Grid::new(&inner, s.nr, s.aspect), &gas2.table, &gas2.isen);
        flow.restart_from(&old);
        let r = flow.solve(s.tolerance, 40000, s.parallel, s.stop);
        steps += r.0;
        ok &= r.2;
        let lt = LayerTable::build(&gas2.mix, &gas2.chamber, p_lo);
        let ed = edges(&flow, &gas2.isen);
        if let (Some(c), None) = (&e.cooling, &wall_trouble) {
            match cooled(c, e, &gas2, &flow.grid, &ed, &lt, flow.totals().mdot, s.layer, true) {
                Ok((w, _)) => { wall_t = w.sites.iter().map(|q| (q.z, q.t_hot)).collect(); walls = Some(w); }
                Err(x) => wall_trouble = Some(x),
            }
        }
        layer = march(&lt, &ed, &wall_states(&wall_t, &flow.grid, &ed, &lt), s.layer);
        heat = q_total(&layer, &ed);
        let t = flow.totals();
        let (l, q) = (layer.last().unwrap(), ed.last().unwrap());
        let re = c.exit().1;
        let g = &flow.grid;
        let slope = (g.rw[g.nz] - g.rw[g.nz - 1]) / (g.z[g.nz] - g.z[g.nz - 1]);
        let rho = gas2.isen.at(q.p).0;
        // Momentum the layer lacks at the exit, and the exit pressure on the displaced ring.
        let drag = rho * q.u * q.u * l.theta * 2. * PI * re / (1. + slope * slope).sqrt();
        let ring = q.p * PI * (re * re - g.rw[g.nz].powi(2));
        thrust = t.thrust + ring - drag;
        mdot = t.mdot;
    }

    if s.friction {
        ledger.book(thrust, mdot, |l| &mut l.friction);
    }

    // Finite-rate chemistry on five streamlines.
    let mut kinetic_factor = 1.;
    if s.kinetics {
        let mut chem = Chemistry::new(&used.mix);
        chem.rate_scale = s.rate_scale;
        let g = &flow.grid;
        let it = (0..=g.nz).min_by(|a, b| g.rw[*a].total_cmp(&g.rw[*b])).unwrap();
        let i0 = (0..it).rev().find(|i| (g.rw[*i] / g.rw[it]).powi(2) > 1.6).unwrap_or(0);
        let (mut num, mut den) = (0., 0.);
        for q in 0..5 {
            let j = ((0.1 + 0.2 * q as f64).sqrt() * s.nr as f64) as usize;
            let j = j.min(s.nr - 1);
            let mut path: Vec<(f64, f64)> = vec![];
            let mut last = (0., 0., 0.);
            for i in i0..g.nz {
                let (z, r) = g.center(i, j);
                let p = flow.pressure(i, j);
                if path.is_empty() {
                    path.push((0., p));
                } else {
                    let ds = ((z - last.0 as f64).powi(2) + (r - last.1 as f64).powi(2)).sqrt();
                    let (x0, p0) = *path.last().unwrap();
                    for m in 1..=6 {
                        let f = m as f64 / 6.;
                        path.push((x0 + f * ds, p0 * (p / p0).powf(f)));
                    }
                }
                last = (z, r, p);
            }
            let p_in = path[0].1.min(used.isen.p0 * 0.999);
            let start = used.mix.at_p(p_in, used.isen.s0, false, &used.chamber);
            let u0 = (2. * (used.isen.h0 - start.h)).max(1.).sqrt();
            let end = chem.follow(&used.mix, &start, u0, &path).pop().unwrap();
            let p_end = path.last().unwrap().1;
            let (rho, u, _, _) = used.isen.at(p_end);
            num += impulse(p_end, &end);
            den += u + p_end / (rho * u);
        }
        kinetic_factor = num / den;
        ledger.book(thrust * kinetic_factor, mdot, |l| &mut l.bound);
        thrust *= kinetic_factor;
    }

    let (g, nr) = (&flow.grid, s.nr);
    let cells = (0..g.nz * nr)
        .map(|k| {
            let w = &flow.w[k];
            let (p, a) = used.table.p_a(w[0], w[3]);
            [w[0], w[1], w[2], p, used.table.t_s(w[0], w[3]).0, (w[1] * w[1] + w[2] * w[2]).sqrt() / a]
        })
        .collect();
    Outcome {
        thrust_vac: thrust,
        mdot,
        isp_vac: thrust / mdot / G0,
        cstar: e.p0 * at / mdot,
        ledger,
        ideal_isp: one.isp_vac,
        chamber: used.chamber.clone(),
        inviscid_isp,
        kinetic_factor,
        layer,
        heat,
        field: Field { nz: g.nz, nr, z: g.z.clone(), rw: g.rw.clone(), cells },
        steps,
        converged: ok,
        wall_p: (0..g.nz).map(|i| (0.5 * (g.z[i] + g.z[i + 1]), flow.pressure(i, nr - 1))).collect(),
        throat_area: at,
        exit_area: PI * c.exit().1.powi(2),
        walls,
        wall_trouble,
    }
}
