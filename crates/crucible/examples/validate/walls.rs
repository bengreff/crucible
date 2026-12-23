//! Measured heat into walls of known temperature, each a flow to solve once and march any wall layer along: two families of cooled air
//! nozzles, a hydrogen and liquid oxygen chamber, and the two hydrogen engines of area ratio 1025. Used by `validate` and `wall_models`.
use crate::{csv, lerp, num};
use crucible::{boundary::*, contour::*, engine::*, equilibrium::Mixture, spec::*, thermo::*};
use std::collections::BTreeMap;
type Row = BTreeMap<String, String>;
fn y_o2() -> f64 { 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013) }
fn air_enthalpy(t: f64) -> f64 { y_o2() * gas_enthalpy("O2", t) + (1. - y_o2()) * gas_enthalpy("N2", t) }
fn air(t: f64) -> Supply { let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. }; let mut a = supply(&[s("O2", y_o2()), s("N2", 1. - y_o2())]); a.h0 = air_enthalpy(t); a }
/// Heat into the wall [W/m2] at places along the axis.
#[derive(Clone)]
pub struct Test { pub group: String, pub name: String, pub e: Engine, pub meas: Vec<(f64, f64)>, pub at: Vec<String> }

pub fn jpl() -> Vec<Test> {
    let (rt, length) = (0.9015 * 0.0254, 5.925 * 0.0254);
    let c = Chamber { rt, contraction: 7.75, expansion: 2.68, cylinder: 0.4572 / rt, converge_deg: 30., r_corner: 1.305, r_up: 2., r_down: 2., nozzle: Nozzle::Cone { half_deg: 15. } }.contour();
    let mut rows = csv("heat_flux_jpl/sweep.csv");
    rows.extend(csv("heat_flux_jpl/measured.csv").into_iter().map(|mut r| { for (k, v) in [("test", "298"), ("p0_psia", "125.8"), ("T0_R", "2007")] { r.insert(k.into(), v.into()); } r }));
    let mut tests: Vec<String> = rows.iter().map(|r| r["test"].clone()).collect(); tests.dedup();
    tests.into_iter().map(|t| {
        let v: Vec<&Row> = rows.iter().filter(|r| r["test"] == t).collect();
        let (p, t0) = (num(v[0], "p0_psia"), num(v[0], "T0_R") / 1.8);
        let z = |r: &Row| (num(r, "z_over_L") - 0.603) * length;
        let e = Engine { supply: air(t0), p0: p * 6894.757, contour: c.clone(), wall_t: v.iter().map(|r| (z(r), num(r, "tw_R") / 1.8)).collect(), regenerative: false, cooling: None, flows: vec![], plug: None };
        Test { group: format!("JPL {}", if p > 90. { "above 90 psia" } else { "75 psia and below" }), name: format!("JPL {t} {p} psia {t0:.0} K"), e, meas: v.iter().map(|r| (z(r), num(r, "q_btu") * 1055.056 / 0.0254f64.powi(2))).collect(), at: v.iter().map(|r| format!("z/L {}", r["z_over_L"])).collect() }
    }).collect()
}
pub fn lewis() -> Vec<Test> {
    [("30deg", [(206.8, 539.3), (109.6, 539.6), (75.8, 537.9), (51.9, 540.4), (30.9, 539.0), (20.1, 538.3)]), ("60deg", [(206.8, 539.2), (110.6, 539.2), (75.8, 539.2), (52.0, 539.2), (30.6, 539.2), (20.3, 539.2)])].into_iter().flat_map(|(shape, v)| v.into_iter().zip(["206.8", "110.3", "75.8", "51.7", "31.0", "20.7"]).map(move |((p, t), col)| {
        let (wall, temps, heat) = (csv(&format!("calming/contour_{shape}.csv")), csv(&format!("calming/wall_temperature_{shape}.csv")), csv(&format!("calming/heat_{shape}.csv")));
        let x0 = num(&wall[0], "x_m");
        let mut z: Vec<f64> = (0..200).map(|i| x0 - 0.431 + 0.431 * i as f64 / 200.).collect();
        let mut r = vec![num(&wall[0], "r_m"); 200];
        for q in &wall { z.push(num(q, "x_m")); r.push(num(q, "r_m")) }
        let mut wall_t = vec![(x0 - 1., t), (x0 - 1e-4, t)];
        wall_t.extend(temps.iter().map(|q| (num(q, "x_cm") * 0.01, num(q, &format!("Tw_K_P0_{col}")))));
        // Coefficients on enthalpy, g/(cm2 s); turned into a flux below, once the speed along the wall is known.
        let meas = heat.iter().map(|h| (num(h, "x_cm") * 0.01, num(h, col) * 10.)).collect();
        Test { group: format!("Lewis {}", if p > 100. { "1.1, 2.1 MPa" } else { "0.2-0.8 MPa" }), name: format!("Lewis {shape} {p}"), e: Engine { supply: air(t), p0: p * 1e4, contour: Contour { z, r }, wall_t, regenerative: false, cooling: None, flows: vec![], plug: None }, meas, at: heat.iter().map(|h| format!("station {}", h["station"])).collect() }
    })).collect()
}
/// Heat capacity of carbon steel over its value at 300 K, 434 J/(kg K), which the reports used throughout (Incropera and DeWitt, table A.1, AISI 1010).
fn steel(t: f64) -> f64 { lerp(&[(250., 0.94), (300., 1.), (400., 1.122), (600., 1.288), (800., 1.578)], t) }
/// Guessed wall temperatures of the liquid oxygen engine, by distance from the throat [m]: its report gives none.
const SKIRT: [(f64, f64); 5] = [(-1., 700.), (0., 800.), (0.05, 500.), (0.3, 400.), (0.6, 340.)];
pub fn rockets(dir: &str) -> Vec<Test> {
    let base: Spec = serde_json::from_value(serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/{dir}/engine.json", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap()).unwrap();
    let (fires, heat) = (csv(&format!("{dir}/firings.csv")), csv(&format!("{dir}/heat_flux.csv")));
    fires.iter().filter(|f| heat.iter().any(|h| h["reading"] == f["reading"])).map(|f| {
        let mut s = base.clone();
        (s.pressure_mpa, s.shape.throat_radius_mm) = (num(f, "pressure_mpa"), num(f, "throat_radius_mm"));
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = num(f, "mixture_ratio") }
        let c = s.chamber().contour(); let rt = c.throat().1;
        let mut e = s.engine();
        let v: Vec<&Row> = heat.iter().filter(|h| h["reading"] == f["reading"]).collect();
        let z = |a: f64| c.z[(0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= a).unwrap()];
        let eta = num(f, "cstar_m_s") / crucible::rocket1d::ideal(&Mixture::new(&e.supply), e.p0, e.supply.h0, 1025., false).cstar;
        let mut meas = vec![];
        if v[0].contains_key("wall_k") {
            e.wall_t = vec![(-1., 500.), (0., 600.)];
            for h in &v { let (a, t) = (num(h, "area_ratio"), num(h, "wall_k")); e.wall_t.push((z(a), t)); meas.push((z(a), num(h, "heat_flux_kw_m2") * 1e3 * steel(t - 0.3 * (t - 300.)) / eta / eta)) }
        } else { e.wall_t = SKIRT.to_vec(); for h in &v { let a = num(h, "area_ratio"); meas.push((z(a), num(h, "heat_flux_kw_m2") * 1e3 * steel(lerp(&[(50., 470.), (100., 390.), (200., 350.), (500., 325.), (1000., 312.)], a)) / eta / eta)) } }
        Test { group: dir.into(), name: format!("{dir} {} O/F {}", f["reading"], f["mixture_ratio"]), e, meas, at: v.iter().map(|h| format!("area ratio {}", h["area_ratio"])).collect() }
    }).collect()
}
/// NASA TM-100917: the gas-fed nozzle again at 2.4 to 6.9 MPa. Its fluxes are already corrected for burning; the wall temperatures are guessed.
pub fn sweep() -> Vec<Test> {
    let base: Spec = serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/hydrogen_gas/engine.json", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap();
    let rows = csv("hydrogen_gas/pressure_sweep.csv");
    let mut ps: Vec<f64> = rows.iter().map(|r| num(r, "p_psia")).collect(); ps.sort_by(f64::total_cmp); ps.dedup();
    ps.into_iter().map(|p| {
        let mut s = base.clone();
        s.pressure_mpa = p * 0.006894757;
        if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = 3.8 }
        let c = s.chamber().contour(); let rt = c.throat().1;
        let mut e = s.engine();
        let z = |a: f64| c.z[(0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= a).unwrap()];
        // As measured at 2.45 MPa, rising with the heat that went in.
        let hot = |a: f64| 300. + (lerp(&[(20., 180.), (50., 50.), (100., 30.), (300., 10.), (800., 5.)], a)) * (p / 355.).powf(0.8);
        e.wall_t = vec![(-1., 500.), (0., 600.)];
        for a in [20., 50., 100., 300., 800.] { e.wall_t.push((z(a), hot(a))) }
        let meas = rows.iter().filter(|r| num(r, "p_psia") == p).map(|r| { let a = num(r, "area_ratio"); (z(a), num(r, "q_btu_in2_s") * 1055.056 / 0.0254f64.powi(2) * steel(300. + 0.7 * (hot(a) - 300.))) }).collect();
        Test { group: format!("TM-100917 {}", if p < 400. { "2.4 MPa" } else if p < 800. { "4.5 to 5.2 MPa" } else { "6.8 to 6.9 MPa" }), name: format!("TM-100917 {p} psia"), e, meas, at: rows.iter().filter(|r| num(r, "p_psia") == p).map(|r| format!("area ratio {}", r["area_ratio"])).collect() }
    }).collect()
}
/// NASA TN D-6638: hydrogen and liquid oxygen, 109 mm throat. Its coefficient C in St* Pr*^0.7 = C Re_d*^-0.2, one average per injector and
/// station (stations 8 to 19, where it saw nothing left of its films), becomes a heat flux once the flow is known.
pub fn chamber() -> Vec<Test> {
    let w = csv("film/contour_d6638.csv");
    let contour = Contour { z: w.iter().map(|r| num(r, "x_m")).collect(), r: w.iter().map(|r| num(r, "r_m")).collect() };
    let at: Vec<(i32, f64)> = csv("film/stations_d6638.csv").iter().map(|r| (num(r, "station") as i32, num(r, "x_cm") * 0.01)).collect();
    let c = csv("film/downstream.csv");
    [(1, 211.0, 5.33), (1, 211.0, 4.01), (1, 210.3, 3.11), (1, 286.1, 5.44), (1, 105.5, 5.50), (2, 433.0, 3.75), (2, 433.7, 3.43), (2, 426.1, 5.23), (2, 584.0, 5.28), (3, 364., 5.), (3, 488.8, 5.8), (3, 486.8, 4.86), (3, 428.2, 3.08), (3, 570.9, 4.88)].into_iter().map(|(inj, p, of): (i32, f64, f64)| {
        let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
        let rows: Vec<&Row> = c.iter().filter(|r| num(r, "station") >= 8. && num(r, &format!("inj{inj}")).is_finite()).collect();
        let meas = rows.iter().map(|r| (at.iter().find(|a| a.0 == num(r, "station") as i32).unwrap().1, num(r, &format!("inj{inj}")))).collect();
        Test { group: format!("D-6638 {}", if inj == 1 { "1 to 3 MPa" } else { "3.6 to 6 MPa" }), name: format!("D-6638 {:.1} MPa O/F {of}", p / 100.), e: Engine { supply: supply(&[s("O2(L)", of / (1. + of)), s("H2", 1. / (1. + of))]), p0: p * 1e4, contour: contour.clone(), wall_t: vec![(-1., 600.), (1., 600.)], regenerative: false, cooling: None, flows: vec![("O2(L)".into(), of / (1. + of)), ("H2".into(), 1. / (1. + of))], plug: None }, meas, at: rows.iter().map(|r| format!("injector {inj}, station {}", r["station"])).collect() }
    }).collect()
}
/// A test with its flow solved.
pub struct Solved { pub t: Test, pub lt: LayerTable, pub ed: Vec<Edge>, pub z: Vec<f64>, pub wall: Vec<Wall>, pub k: f64, pub re: f64, pub o: Outcome }
impl Solved {
    pub fn new(mut t: Test, nr: usize) -> Self {
        let o = run(&t.e, &Settings { nr, kinetics: false, ..Default::default() });
        if !o.converged { println!("{} did not settle at {nr} cells", t.name) }
        let l = &o.lines[0];
        let lt = LayerTable::build(&Mixture::new(&t.e.supply), &o.chamber, l.p.iter().copied().fold(f64::MAX, f64::min) * 0.5);
        let ed: Vec<Edge> = (0..l.at.len()).map(|k| Edge { x: l.layer[k].x, r: l.at[k][1], p: l.p[k], u: o.edge_speed[k], h0: o.chamber.h }).collect();
        let w = l.at.iter().zip(&ed).map(|(q, e)| Wall::Enthalpy(lt.h_at_t(e.p, lerp(&t.e.wall_t, q[0])))).collect();
        let z: Vec<f64> = l.at.iter().map(|q| q[0]).collect();
        if t.name.starts_with("Lewis") {
            let half: Vec<(f64, f64)> = z.iter().zip(&ed).map(|(z, e)| (*z, 0.5 * e.u * e.u)).collect();
            let h0 = o.chamber.h;
            let hw = |z: f64| air_enthalpy(lerp(&t.e.wall_t, z));
            let m = t.meas.iter().map(|(z, h)| (*z, h * (h0 - lerp(&half, *z) * (1. - 0.71f64.cbrt()) - hw(*z)))).collect();
            t.meas = m;
        }
        if t.name.starts_with("D-6638") {
            let gas = Mixture::new(&t.e.supply);
            t.meas = t.meas.iter().map(|(x, c)| {
                let on = |f: &dyn Fn(usize) -> f64| lerp(&z.iter().enumerate().map(|(k, z)| (*z, f(k))).collect::<Vec<_>>(), *x);
                let (p, u, d) = (on(&|k| ed[k].p), on(&|k| ed[k].u), 2. * on(&|k| ed[k].r));
                let hs = o.chamber.h - 0.5 * u * u;
                let edge = gas.at_p(p, hs, true, &o.chamber);
                let r = crucible::transport::viscosity_prandtl(&gas, &edge).1.cbrt();
                let star = gas.at_p(p, hs + 0.5 * (gas.at_pt(p, 600., &edge).h - hs) + 0.22 * r * (o.chamber.h - hs), true, &edge);
                let (mu, pr) = crucible::transport::viscosity_prandtl(&gas, &star);
                (*x, c * (star.rho * u * d / mu).powf(-0.2) * pr.powf(-0.7) * star.rho * u * star.cp * (edge.t + r * (o.chamber.t - edge.t) - 600.))
            }).collect();
        }
        let nu = |e: &Edge| { let p = lt.props(e.p, e.h0 - 0.5 * e.u * e.u); p[1] / p[0] };
        let k = (1..ed.len() - 1).map(|i| nu(&ed[i]) / ed[i].u.powi(2) * (ed[i + 1].u - ed[i - 1].u) / (ed[i + 1].x - ed[i - 1].x)).fold(0., f64::max);
        let th = ed.iter().min_by(|a, b| a.r.total_cmp(&b.r)).unwrap();
        Solved { k, re: 2. * th.r * th.u / nu(th), lt, ed, z, wall: w, t, o }
    }
    /// Left open, only what is fed with gas is calmed, as in `engine::run`. The air nozzles name no propellant.
    fn gas(&self) -> bool { self.t.e.flows.is_empty() || self.t.e.gas_fed() }
    pub fn used(&self, o: Options) -> Options { Options { calm: Some(o.calm.unwrap_or(self.gas())), ..o } }
    /// Ours over measured, station by station, with the ends of the program's own band.
    pub fn banded(&self) -> Vec<[f64; 3]> {
        let d = Options::default();
        let ends = if !self.gas() { vec![Options { calm: Some(true), ..d }] } else { vec![Options { calming: calming(0.), ..d }, Options { calming: calming(1.5), ..d }] };
        let (mid, lo, hi) = (ratio(self, d), ratio(self, Options { eddy_scale: 0.8, ..d }), ratio(self, Options { eddy_scale: 1.2, ..d }));
        let calm: Vec<Vec<f64>> = ends.into_iter().map(|o| ratio(self, o)).collect();
        (0..mid.len()).map(|k| { let c = |up: f64| calm.iter().map(|v| up * (v[k] - mid[k])).fold(0., f64::max); [mid[k], lo[k] - c(-1.), hi[k] + c(1.)] }).collect()
    }
}
/// Ours over measured at a run's stations.
pub fn ratio(s: &Solved, o: Options) -> Vec<f64> {
    let l = march(&s.lt, &s.ed, &s.wall, s.used(o));
    let q: Vec<(f64, f64)> = s.z.iter().zip(&l).map(|(z, l)| (*z, l.q)).collect();
    s.t.meas.iter().map(|(z, m)| lerp(&q, *z) / m).collect()
}
/// The exit rakes of the hydrogen and liquid oxygen engine: firing, distance from the wall [in], impact pressure measured and ours [kPa].
/// Behind the shock ahead of a tube in a fast stream the pressure is close to 0.94 rho u^2 (ratio of specific heats 1.2 to 1.3).
pub fn rakes(reading: &str, nr: usize) -> Vec<(f64, f64, f64)> {
    let rows: Vec<Row> = csv("hydrogen_lox/rakes.csv").into_iter().filter(|r| r["reading"] == reading).collect();
    let mut s: Spec = serde_json::from_value(crate::json("hydrogen_lox/engine.json")).unwrap();
    (s.pressure_mpa, s.shape.throat_radius_mm) = (num(&rows[0], "pressure_mpa"), if num(&rows[0], "area_ratio") > 1000. { 12.7 } else { 12.62 });
    s.shape.expansion = num(&rows[0], "area_ratio").min(1025.);
    if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = num(&rows[0], "mixture_ratio") }
    let mut e = s.engine();
    e.wall_t = SKIRT.to_vec();
    let s = Solved::new(Test { group: String::new(), name: reading.into(), e, meas: vec![], at: vec![] }, nr);
    let mut layer = vec![];
    let l = march_seen(&s.lt, &s.ed, &s.wall, s.used(Options::default()), Some(&mut layer));
    let (f, q) = (&s.o.field, s.ed.last().unwrap());
    let i = f.nz - 1;
    let r = |j: usize| f.nodes[i * (f.nr + 1) + j][1];
    let wall = r(f.nr) + l.last().unwrap().disp;
    let core: Vec<(f64, f64)> = (0..f.nr).rev().map(|j| { let c = f.cells[i * f.nr + j]; (wall - 0.5 * (r(j) + r(j + 1)), c[3] + 0.94 * c[0] * (c[1] * c[1] + c[2] * c[2])) }).collect();
    let edge = q.p + 0.94 * s.lt.props(q.p, q.h0 - 0.5 * q.u * q.u)[0] * q.u * q.u;
    // The stream outside is not even: the layer's own shape times the stream's.
    let shape: Vec<(f64, f64)> = layer.iter().map(|x| (x[0], (q.p + 0.94 * s.lt.props(q.p, x[2] - 0.5 * x[1] * x[1])[0] * x[1] * x[1]) / edge)).collect();
    rows.iter().map(|r| { let y = num(r, "from_wall_in"); (y, num(r, "impact_kpa"), lerp(&shape, y * 0.0254) * lerp(&core, y * 0.0254) / 1e3) }).collect()
}
