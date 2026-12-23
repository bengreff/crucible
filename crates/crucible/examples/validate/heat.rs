//! Heat into walls whose temperature was measured or set: nothing of burning or cooling in it.
use crate::{csv, each, lerp, num, walls::{self, Solved, Test}, Ask, Case, Point};
use crucible::{boundary::*, contour::*, cooling::*, engine::*, thermo::*};
use rayon::prelude::*;

pub fn cases() -> Vec<Case> {
    vec![
        Case { folder: "heat_flux_jpl", title: "Heat along a cooled nozzle, JPL", source: "JPL TR 32-415 (1965): air at 830 to 1,115 K and 0.2 to 1.7 MPa through a water-cooled cone, 20 runs.", learned: &[("", "the calming rule's four numbers; the 20% band on friction and heat")], solve: jpl },
        Case { folder: "calming", title: "Heat along two quiet nozzles, NASA Lewis", source: "NASA TN D-6594 (1972): air at 539 K, six pressures, 30 and 60 degree entries; and NASA CR-110653 (1970), an accelerated flat wall.", learned: &[("heat transfer on a flat", "no"), ("", "the calming rule's four numbers")], solve: |a| { let mut v = quiet(a); v.extend(plate()); v } },
        Case { folder: "film", title: "Hydrogen film in a rocket chamber", source: "NASA TN D-6638 (1972): hydrogen and liquid oxygen, 1.1 to 5.8 MPa, 2 to 7.5% of the hydrogen along the wall.", learned: &[("heat past", "that a burning spray is not calmed")], solve: |a| [film(a), past(a)].concat() },
    ]
}
fn y_o2() -> f64 { 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013) }
fn air_enthalpy(t: f64) -> f64 { y_o2() * gas_enthalpy("O2", t) + (1. - y_o2()) * gas_enthalpy("N2", t) }
fn stream(n: &str, y: f64) -> Stream { Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. } }
fn air(t: f64) -> Supply { let mut s = supply(&[stream("O2", y_o2()), stream("N2", 1. - y_o2())]); s.h0 = air_enthalpy(t); s }
fn walled(supply: Supply, p0: f64, contour: Contour, wall_t: Vec<(f64, f64)>) -> Engine { Engine { supply, p0, contour, wall_t, regenerative: false, cooling: None, flows: vec![], plug: None } }
/// Measured heat against ours with the program's band, under a name for each group of runs.
pub fn against(tests: Vec<Test>, ask: &Ask, name: impl Fn(&Test) -> String + Sync + Send) -> Vec<Point> {
    each(&tests, |t| {
        let s = Solved::new(t.clone(), ask.nr.max(20));
        s.banded().iter().zip(&s.t.meas).zip(&t.at).map(|((r, m), at)| {
            let q = m.1 / 1e3;
            let p = Point::new(&name(t), format!("{}, {at}", t.name), "kW/m2", q, q * r[0]);
            if ask.band { p.within(q * r[1], q * r[2]) } else { p }
        }).collect()
    })
}
fn jpl(ask: &Ask) -> Vec<Point> { against(walls::jpl(), ask, |t| format!("wall heat flux, {}", if t.group.contains("above") { "0.7 to 1.7 MPa" } else { "0.2 to 0.5 MPa" })) }
fn quiet(ask: &Ask) -> Vec<Point> {
    let runs: Vec<(&str, &str, f64, f64)> = [("30deg", [(206.8, 539.3), (109.6, 539.6), (75.8, 537.9), (51.9, 540.4), (30.9, 539.0), (20.1, 538.3)]), ("60deg", [(206.8, 539.2), (110.6, 539.2), (75.8, 539.2), (52.0, 539.2), (30.6, 539.2), (20.3, 539.2)])]
        .into_iter().flat_map(|(n, v)| v.into_iter().zip(["206.8", "110.3", "75.8", "51.7", "31.0", "20.7"]).map(move |((p, t), col)| (n, col, p, t))).collect();
    each(&runs, |(shape, col, p, t)| {
        let (wall, temps, heat) = (csv(&format!("calming/contour_{shape}.csv")), csv(&format!("calming/wall_temperature_{shape}.csv")), csv(&format!("calming/heat_{shape}.csv")));
        let x0 = num(&wall[0], "x_m");
        let mut z: Vec<f64> = (0..200).map(|i| x0 - 0.431 + 0.431 * i as f64 / 200.).collect();
        let mut r = vec![num(&wall[0], "r_m"); 200];
        for q in &wall { z.push(num(q, "x_m")); r.push(num(q, "r_m")) }
        let mut wall_t = vec![(x0 - 1., *t), (x0 - 1e-4, *t)];
        wall_t.extend(temps.iter().map(|q| (num(q, "x_cm") * 0.01, num(q, &format!("Tw_K_P0_{col}")))));
        let e = walled(air(*t), p * 1e4, Contour { z, r }, wall_t);
        let one = |layer: Options| {
            let layer = Options { calm: Some(true), ..layer };
            let o = run(&e, &Settings { nr: ask.nr.max(20), kinetics: false, layer, ..Default::default() });
            let line = |f: &dyn Fn(usize) -> f64| o.wall_p.iter().enumerate().map(|(k, w)| (w.0, f(k))).collect::<Vec<_>>();
            let (q, half) = (line(&|k| o.layer[k].q), line(&|k| 0.5 * o.edge_speed[k].powi(2)));
            // h = q / (i_ad - i_w) with a recovery factor of 0.71^(1/3), in g/(cm2 s) as reported.
            heat.iter().zip(&temps).map(|(h, w)| { let x = num(h, "x_cm") * 0.01; lerp(&q, x) / (air_enthalpy(*t) - lerp(&half, x) * (1. - 0.71f64.cbrt()) - air_enthalpy(num(w, &format!("Tw_K_P0_{col}")))) / 10. }).collect::<Vec<f64>>()
        };
        // The band is the program's own: friction and heat 20% either way, and a layer never calmed or calmed 1.5 times as hard.
        let v: Vec<Vec<f64>> = [Options::default(), Options { eddy_scale: 1.2, ..Default::default() }, Options { eddy_scale: 0.8, ..Default::default() }, Options { calming: calming(0.), ..Default::default() }, Options { calming: calming(1.5), ..Default::default() }][..if ask.band { 5 } else { 1 }].par_iter().map(|o| one(*o)).collect();
        let what = if *p > 100. { "heat transfer, 1.1 and 2.1 MPa" } else { "heat transfer, 0.2 to 0.8 MPa" };
        heat.iter().enumerate().map(|(k, h)| {
            let p = Point::new(what, format!("{shape} {p} N/cm2, station {}", h["station"]), "g/cm2/s", num(h, col), v[0][k]);
            if ask.band { let (a, b) = (v[3][k] - v[0][k], v[4][k] - v[0][k]); p.within(v[2][k] + a.min(b).min(0.), v[1][k] + a.max(b).max(0.)) } else { p }
        }).collect()
    })
}
struct Room;
impl LayerGas for Room { fn props(&self, p: f64, h: f64) -> [f64; 3] { let t = h / 1006.; [p / (287.05 * t), 1.458e-6 * t.powf(1.5) / (t + 110.4), 0.71] } }
/// Stanford's flat wall: air sped up hard for half a meter, then left alone.
fn plate() -> Vec<Point> {
    let plates: Vec<(f64, f64, f64, f64)> = csv("calming/plate_kearney_070869_inputs.csv").iter().filter(|r| r["station_type"] == "plate").map(|r| (num(r, "plate"), num(r, "x_m"), num(r, "U_m_s"), num(r, "T_wall_K"))).collect();
    // The layer's outside speed must have a slope: the smoothest curve within the readings' last digit.
    let speed = Smooth::through(&plates.iter().map(|p| [p.1, p.2]).collect::<Vec<_>>(), 0.02);
    let tw: Vec<(f64, f64)> = plates.iter().map(|p| (p.1, p.3)).collect();
    let u = |x: f64| speed.at(x.clamp(plates[0].1, plates[plates.len() - 1].1)).0;
    let (t0, p0) = (295.6, 101_250.);
    let go = |start: f64| {
        let m = 700;
        let e: Vec<Edge> = (0..m).map(|i| 0.002 + (2.33 - start - 0.002) * (i as f64 / (m - 1) as f64).powf(1.4)).map(|x| { let v = u(x + start); Edge { x, r: 1., p: p0, u: v, h0: 1006. * t0 + 0.5 * v * v } }).collect();
        let w: Vec<Wall> = e.iter().map(|q| Wall::Enthalpy(1006. * if q.x + start < 0. { t0 } else { lerp(&tw, q.x + start) })).collect();
        let s = march(&Room, &e, &w, Options::default());
        (e, s)
    };
    let along = |e: &[Edge], start: f64, f: &dyn Fn(usize) -> f64| -> Vec<(f64, f64)> { e.iter().enumerate().map(|(k, q)| (q.x + start, f(k))).collect() };
    // Where the layer began is not known: placed so that it is as thick as measured (1.641 mm of momentum) where the test starts.
    let (mut lo, mut hi) = (-2., 0.3);
    for _ in 0..14 { let m = 0.5 * (lo + hi); let (e, s) = go(m); if lerp(&along(&e, m, &|k| s[k].theta), 0.3508) > 1.641e-3 { lo = m } else { hi = m } }
    let start = 0.5 * (lo + hi);
    let (e, s) = go(start);
    let rho = p0 / (287.05 * t0);
    let st = along(&e, start, &|k| -s[k].q / (rho * e[k].u * 1006. * (lerp(&tw, e[k].x + start) - t0)));
    csv("calming/plate_stanton.csv").iter().filter(|r| num(r, "plate") >= 5.).map(|r| {
        // Averaged over each heated plate, as measured.
        let x = num(r, "x_in") * 0.0254;
        Point::new("heat transfer on a flat accelerated wall", format!("plate {}", r["plate"]), "", num(r, "stanton"), (0..9).map(|i| lerp(&st, x + (i as f64 / 8. - 0.5) * 0.0965)).sum::<f64>() / 9.)
    }).collect()
}
/// Heat flux with a hydrogen film over heat flux without, at each station, averaged over an injector's runs as the source does.
fn film(ask: &Ask) -> Vec<Point> {
    let contour = { let w = csv("film/contour_d6638.csv"); Contour { z: w.iter().map(|r| num(r, "x_m")).collect(), r: w.iter().map(|r| num(r, "r_m")).collect() } };
    let stations = csv("film/stations_d6638.csv");
    let runs: Vec<(u32, f64, f64)> = vec![(1, 211.0, 5.33), (1, 211.0, 4.01), (1, 210.3, 3.11), (1, 286.1, 5.44), (1, 105.5, 5.50), (2, 433.0, 3.75), (2, 433.7, 3.43), (2, 426.1, 5.23), (2, 584.0, 5.28)];
    let films = |i: u32| if i == 1 { [2.0, 3.75] } else { [3.75, 7.5] };
    let out: Vec<(u32, f64, usize, f64)> = each(&runs, |(inj, p, of)| {
        let one = |film: f64| -> Vec<f64> {
            let fixed = Cooling::Fixed { temperature_k: 600. };
            let cooling = if film > 0. { Cooling::Film(Film { coolant: "H2".into(), fraction: film / 100., inlet_temperature_k: Some(290.), slot: Place::Injector, velocity_ratio: 1., wall: Box::new(fixed) }) } else { fixed };
            let mut e = walled(supply(&[stream("O2(L)", of / (1. + of)), stream("H2", 1. / (1. + of))]), p * 1e4, contour.clone(), vec![(-1., 600.), (1., 600.)]);
            (e.cooling, e.flows) = (Some(cooling), vec![("O2(L)".into(), of / (1. + of)), ("H2".into(), 1. / (1. + of))]);
            let o = run(&e, &Settings { nr: ask.nr, kinetics: false, ..Default::default() });
            assert!(o.converged && o.wall_trouble.is_none(), "{:?}", o.wall_trouble);
            let q: Vec<(f64, f64)> = o.walls.unwrap().sites.iter().map(|s| (s.z, s.q)).collect();
            stations.iter().map(|r| lerp(&q, num(r, "x_cm") * 0.01)).collect()
        };
        let bare = one(0.);
        films(*inj).iter().flat_map(|f| one(*f).iter().zip(&bare).enumerate().map(|(k, (a, b))| (*inj, *f, k, a / b)).collect::<Vec<_>>()).collect()
    });
    csv("film/measured.csv").iter().enumerate().flat_map(|(k, r)| {
        let out = &out;
        [1, 2].into_iter().flat_map(move |i| films(i).into_iter().filter_map(move |f| {
            let m = num(r, &format!("inj{i}_{}", if f == 2. { "2.0".into() } else { f.to_string() })) / num(r, &format!("inj{i}_0"));
            let v: Vec<f64> = out.iter().filter(|o| (o.0, o.1, o.2) == (i, f, k)).map(|o| o.3).collect();
            m.is_finite().then(|| Point::new("heat with the film over heat without", format!("injector {i}, {f}% film, station {}", r["station"]), "points", m, v.iter().sum::<f64>() / v.len() as f64))
        }))
    }).collect()
}
/// The report's own average of its coefficient for each injector and place past the films, against ours averaged over the same firings.
fn past(ask: &Ask) -> Vec<Point> {
    let all: Vec<(String, f64, [f64; 3])> = each(&walls::chamber(), |t| { let c = t.meas.clone(); Solved::new(t.clone(), ask.nr.max(20)).banded().into_iter().zip(c).zip(&t.at).map(|((r, m), at)| (at.clone(), m.1, r)).collect() });
    let mut places: Vec<&String> = vec![];
    for a in &all { if !places.contains(&&a.0) { places.push(&a.0) } }
    places.into_iter().map(|at| {
        let v: Vec<_> = all.iter().filter(|a| a.0 == *at).collect();
        let mean = |k: usize| v[0].1 * v.iter().map(|a| a.2[k]).sum::<f64>() / v.len() as f64;
        let p = Point::new("heat past the films (coefficient)", at.clone(), "", v[0].1, mean(0));
        if ask.band { p.within(mean(1), mean(2)) } else { p }
    }).collect()
}
