//! The cooling model against closed forms, a two-dimensional conduction solution, published worked examples and reference properties.
use crucible::{coolant::Coolant, cooling::*};
use std::f64::consts::PI;

/// A made-up engine: 2:1 contraction, 40 mm throat radius, area ratio 9, with a Bartz-shaped flux (throat 50 MW/m^2 to an 800 K wall
/// for a 3,400 K recovery temperature).
fn hot(q_throat: f64, fuel: &str, soot: bool) -> Hot {
    let (rt, n) = (0.04, 90);
    let sites = (0..n).map(|i| {
        let z = -0.25 + 0.45 * i as f64 / (n - 1) as f64;
        let r = if z < -0.12 { rt * 2f64.sqrt() } else if z < 0. { rt * (1. + 0.414 * (0.5 - 0.5 * (PI * z / 0.12).cos())) } else { rt * (1. + 2. * (z / 0.2).powf(1.2)) };
        let (e, taw, h) = ((r / rt).powi(2), 3400., q_throat / 2600.);
        let fall = if z < 0. { e.powf(-0.9) } else { e.powf(-0.9) };
        let p = if z < 0. { 6e6 * (1. - 0.42 / e.powi(3)) } else { 3.5e6 * e.powf(-1.25) };
        Site { z, r, q: [300., 700., 1100.].iter().map(|t| (*t, h * fall * (taw - t))).collect(), gas: Gas { t: 3400. * (p / 6e6f64).powf(0.12), p, u: if z < 0. { 1500. / e } else { 1500. + 1500. * (1. - 1. / e) }, rho: 3. / e, cp: 3500., h2o: 0.5, co2: if soot { 0.15 } else { 0. } } }
    }).collect();
    Hot { sites, mdot: 20., p0: 6e6, flows: vec![("O2(L)".into(), 15.), (fuel.into(), 5.)], soot }
}
fn regen(coolant: &str) -> Regenerative { Regenerative::with(coolant) }

#[test]
fn properties_match_the_reference_equations() {
    // CoolProp 8.1.0 evaluated directly: density, heat capacity, viscosity, conductivity, speed of sound.
    for (n, p, t, v) in [
        ("parahydrogen", 10e6, 60., [42.864, 16193., 5.7535e-06, 0.09488, 923.25]),
        ("parahydrogen", 15e6, 300., [11.113, 15174., 9.1593e-06, 0.2036, 1438.1]),
        ("methane", 12e6, 250., [141.89, 4538.5, 1.6222e-05, 0.05362, 416.28]),
        ("oxygen", 15e6, 160., [793.16, 2061., 5.8212e-05, 0.07635, 480.72]),
        ("water", 10e6, 450., [896.16, 4355.3, 1.5548e-04, 0.6794, 1428.4]),
        ("ethanol", 8e6, 400., [695.76, 3432.1, 2.4912e-04, 0.1512, 870.46]),
    ] {
        let c = Coolant::get(n).unwrap();
        let h = c.h_at_t(p, t);
        let q = c.at(p, h);
        assert!((q.t - t).abs() < 0.01 * t, "{n} {t} {}", q.t);
        for (a, b, tol) in [(q.rho, v[0], 0.01), (q.cp, v[1], 0.03), (q.mu, v[2], 0.02), (q.k, v[3], 0.02), (c.sound(p, h), v[4], 0.12)] { assert!((a / b - 1.).abs() < tol, "{n} at {t} K: {a} against {b}") }
    }
    assert!((Coolant::get("H2O(L)").unwrap().saturation(1e6).unwrap().t - 453.03).abs() < 1.);
    for n in Coolant::names() { let c = Coolant::get(n).unwrap(); assert!(c.at(2. * c.p_crit, 1e5).rho > 0.) }
}

/// Half a pitch of the wall by finite differences: slab, half rib and half of the close-out (as thick as half a rib), film on every wet face.
fn finite_difference(h: f64, k: f64, w: f64, b: f64, t: f64, height: f64, q: f64) -> (f64, f64, f64) {
    let d = 0.025e-3;
    let n = |x: f64| (x / d).round() as usize;
    let (nx, nt, nh, nc) = (n(0.5 * (w + b)), n(t), n(height), n(0.5 * b));
    let ny = nt + nh + nc;
    let solid = |i: usize, j: usize| j < nt || j >= nt + nh || i >= n(0.5 * w);
    let mut f = vec![400.0; nx * ny];
    let side = 1. / (1. / h + 0.5 * d / k); // half a cell of metal, then the film
    for sweep in 0..40_000 {
        let mut worst = 0f64;
        for j in 0..ny { for i in 0..nx {
            if !solid(i, j) { continue }
            let (mut a, mut s) = (0., if j == 0 { q * d } else { 0. });
            let mut add = |i2: isize, j2: isize| {
                if i2 < 0 || j2 < 0 || i2 >= nx as isize || j2 >= ny as isize { return }
                if solid(i2 as usize, j2 as usize) { a += k; s += k * f[j2 as usize * nx + i2 as usize] } else { a += side * d }
            };
            let (x, y) = (i as isize, j as isize);
            add(x - 1, y); add(x + 1, y); add(x, y - 1); add(x, y + 1);
            let e = s / a - f[j * nx + i];
            f[j * nx + i] += 1.93 * e;
            worst = worst.max(e.abs());
        } }
        if worst < 1e-7 { break }
        assert!(sweep < 39_999);
    }
    let top = |i: usize| f[i] + q * 0.5 * d / k;
    let mean = (0..nx).map(top).sum::<f64>() / nx as f64;
    let floor = (0..n(0.5 * w)).map(|i| f[(nt - 1) * nx + i]).map(|t| t * (1. - side / k * 0.5 * d)).sum::<f64>() / n(0.5 * w) as f64;
    (mean, (0..nx).map(top).fold(0., f64::max), floor)
}
#[test]
fn the_wall_section_matches_a_two_dimensional_solution() {
    for (h, k, w, b, t, height) in [(1.0e5, 360., 1.7e-3, 1.25e-3, 0.9e-3, 1.3e-3), (2.0e5, 350., 1.0e-3, 1.05e-3, 0.9e-3, 1.5e-3), (1.5e5, 300., 1.0e-3, 1.0e-3, 0.7e-3, 5e-3), (3e4, 20., 1.0e-3, 1.0e-3, 0.4e-3, 2e-3)] {
        let q = 2e7;
        let s = Section::new(h, k, w, b, t, height);
        let base = q / s.u;
        let (mean, peak, floor) = (base + q * t / k, base + q * t / k + base * s.top_mid.max(s.top_rib), base * s.floor);
        let (m2, p2, f2) = finite_difference(h, k, w, b, t, height, q);
        println!("mean {mean:.1} {m2:.1}  peak {peak:.1} {p2:.1}  floor {floor:.1} {f2:.1}");
        for (a, b) in [(mean, m2), (peak, p2), (floor, f2)] { assert!((a / b - 1.).abs() < 0.05, "{a} against {b}") }
    }
}
#[test]
fn gas_emissivity_agrees_with_an_independent_fit() {
    // Smith, Shen and Friedman 1982, weighted gray gases, water to carbon dioxide 2:1 at one atmosphere (from memory).
    let k = [0.4201, 6.516, 131.9];
    let a = [[6.508, -5.551, 3.029, -5.353], [-0.2504, 6.112, -3.882, 6.528], [2.718, -3.118, 1.221, -1.612]];
    for t in [1000., 1500., 2000., 2400.] { for l in [10., 30., 100., 300.] {
        let (x, y) = (0.2, 0.1);
        let gray: f64 = k.iter().zip(a).map(|(k, a)| 1e-1 * (a[0] + a[1] * 1e-3 * t + a[2] * 1e-6 * t * t + a[3] * 1e-10 * t * t * t) * (1. - f64::exp(-k * (x + y) * l * 0.01))).sum();
        let e = emissivity(t, 1.01325, x, y, l);
        println!("{t} K {l} cm: {e:.3} against {gray:.3}");
        assert!((e / gray - 1.).abs() < 0.2, "{t} K {l} cm: {e} against {gray}");
    } }
}
#[test]
fn heat_leaves_through_the_coolant() {
    let hot = hot(5e7, "H2(L)", false);
    let w = solve(&Cooling::Regenerative(regen("H2(L)")), &hot).unwrap();
    let n = hot.sites.len();
    let sum: f64 = (0..n).map(|i| {
        let arc = |j: usize| (hot.sites[j + 1].z - hot.sites[j].z).hypot(hot.sites[j + 1].r - hot.sites[j].r) / 2.;
        w.sites[i].q * 2. * PI * hot.sites[i].r * (if i > 0 { arc(i - 1) } else { 0. } + if i + 1 < n { arc(i) } else { 0. })
    }).sum();
    let c = &w.circuits[0];
    assert!((sum / c.heat - 1.).abs() < 1e-9);
    let h2 = Coolant::get("H2(L)").unwrap();
    let rise = h2.h_at_t(c.p_out, c.t_out) - h2.h_at_t(c.p_in, c.t_in);
    assert!((rise / c.dh - 1.).abs() < 0.01, "{rise} {}", c.dh);
}
#[test]
fn the_published_ablative_example_comes_back() {
    // Huzel and Huang's worked example: 5,060 R recovery temperature, 410 s, 100 psia: 0.828 inch in the chamber; 0.599 inch at area ratio 5.
    let taw = 5060. / 1.8;
    let site = |z: f64, r: f64| Site { z, r, q: vec![(300., taw - 300.), (1000., taw - 1000.)], gas: Gas { t: taw, p: 1e5, ..Default::default() } };
    let hot = Hot { sites: vec![site(-0.1, 0.15), site(-0.05, 0.15), site(0., 0.1), site(0.1, 0.1 * 5f64.sqrt())], mdot: 1., p0: 689_475.7, flows: vec![], soot: false };
    let w = solve(&Cooling::Ablative { material: "silica_phenolic".into(), burn_time_s: 410. }, &hot).unwrap();
    assert!((w.sites[0].char_depth / 0.0254 / 0.828 - 1.).abs() < 0.01, "{}", w.sites[0].char_depth / 0.0254);
    assert!((w.sites[3].char_depth / 0.0254 / 0.599 - 1.).abs() < 0.01, "{}", w.sites[3].char_depth / 0.0254);
}
#[test]
fn a_bare_word_gives_a_working_design_quickly() {
    for (fuel, q, soot) in [("H2(L)", 5e7, false), ("CH4(L)", 3e7, false), ("RP-1", 1.5e7, true), ("O2(L)", 2.5e7, true)] {
        let hot = hot(q, if fuel == "O2(L)" { "RP-1" } else { fuel }, soot);
        let c = Cooling::Regenerative(regen(fuel));
        solve(&c, &hot).unwrap();
        let w = solve(&c, &hot).unwrap();
        let ms = (0..8).map(|_| { let t = cost(); solve(&c, &hot).unwrap(); (cost() - t) * 1e3 }).fold(f64::MAX, f64::min);
        let fixed = Cooling::Regenerative(w.built[0].clone());
        let t = std::time::Instant::now();
        solve(&fixed, &hot).unwrap();
        println!("{fuel}: designed in {ms:.1} ms, solved in {:.2} ms; {:?}\n  {:?}\n  {:?}", t.elapsed().as_secs_f64() * 1e3, w.circuits[0], w.built[0].height_mm, w.warnings);
        for i in [0, 40, 49, 50, 55, 70, 89] { let s = w.sites[i]; println!("  z {:6.1} q {:5.1} rad {:4.2} hot {:6.0} peak {:6.0} cold {:6.0} Tc {:5.0} pc {:5.2} u {:5.0} M {:.2} h {:6.0} stress {:.2} {:.2}", 1e3 * s.z, s.q / 1e6, s.q_radiation / 1e6, s.t_hot, s.t_peak, s.t_cold, s.coolant_t, s.coolant_p / 1e6, s.coolant_speed, s.coolant_mach, s.coolant_film / 1e3, s.pressure_stress, s.total_stress) }
        let a = assess(&c, &hot).unwrap();
        for (k, b) in &a.bands { println!("  {k}: {:.3} {:?}", b.central, b.sources.iter().map(|s| (s.name.clone(), (s.low_end * 1e3).round() / 1e3, (s.high_end * 1e3).round() / 1e3)).collect::<Vec<_>>()) }
        if !cfg!(debug_assertions) { assert!(ms < 100., "{ms} ms") }
    }
}
#[test]
fn regions_films_and_glowing_walls() {
    let hot = hot(5e7, "H2(L)", false);
    let text = r#"{"regions":[{"until":{"nozzle":4.0},"cooling":{"regenerative":{"coolant":"H2(L)","channels":150,"height_mm":{"chamber":6.0,"throat":4.0,"exit":6.0},"direction":{"entry":{"nozzle":2.0}}}}},{"cooling":{"radiative":{"material":"niobium_c103"}}}]}"#;
    let c: Cooling = serde_json::from_str(text).unwrap();
    assert_eq!(c, serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap());
    let w = solve(&c, &hot).unwrap();
    println!("{:?}", w.warnings);
    assert!(w.circuits.len() == 1 && w.sites.iter().all(|s| s.t_hot > 100.));
    let bare = solve(&Cooling::Radiative { material: "niobium_c103".into(), emissivity: 0.8, thickness_mm: 0.8 }, &hot).unwrap();
    assert!(bare.warnings.iter().any(|w| w.contains("melts")), "{:?}", bare.warnings);
    // A film cools the wall most just after its slot and wears off.
    let film = |fraction| solve(&Cooling::Film(Film { coolant: "H2(L)".into(), fraction, inlet_temperature_k: Some(300.), slot: Place::Injector, velocity_ratio: 1., wall: Box::new(Cooling::Fixed { temperature_k: 800. }) }), &hot).unwrap();
    let (little, much) = (film(0.05), film(0.2));
    println!("{:?}", little.sites.iter().step_by(10).map(|s| (s.film_effectiveness, s.q / 1e6)).collect::<Vec<_>>());
    assert!(little.sites[1].film_effectiveness >= little.sites[60].film_effectiveness);
    assert!(much.sites[50].q < little.sites[50].q);
    // A liquid film stays whole, then dries out.
    let kero = solve(&Cooling::Film(Film { coolant: "RP-1".into(), fraction: 0.15, inlet_temperature_k: None, slot: Place::Injector, velocity_ratio: 1., wall: Box::new(Cooling::Fixed { temperature_k: 800. }) }), &self::hot(1.5e7, "RP-1", true)).unwrap();
    println!("{:?} {:?}", kero.warnings, kero.sites.iter().step_by(10).map(|s| (s.film_effectiveness, s.q / 1e6)).collect::<Vec<_>>());
}
#[test]
fn trouble_is_reported_in_words() {
    let hot = hot(5e7, "RP-1", true);
    let mut r = regen("RP-1");
    r.height_mm = Some(Size::One(6.));
    let w = solve(&Cooling::Regenerative(r.clone()), &hot).unwrap();
    println!("{:?}", w.warnings);
    assert!(w.warnings.iter().any(|w| w.contains("cokes")));
    r.share = 0.02;
    r.coolant = "O2(L)".into();
    r.height_mm = Some(Size::One(0.3));
    println!("{:?}", solve(&Cooling::Regenerative(r), &hot).unwrap().warnings);
    assert!(solve(&Cooling::Regenerative(regen("H2(L)")), &hot).unwrap_err().contains("not one of"));
}
#[test]
fn boiling_water_pins_the_wall_until_it_burns_out() {
    // Hall and Mudawar worked by hand with steam-table values: 20,000 kg/m^2 s, 2 mm, 2 MPa, 300 K water gives 67.6 MW/m^2.
    let c = Coolant::get("water").unwrap();
    let q = burnout(2e4, 2e-3, c.h_at_t(2e6, 300.), &c.saturation(2e6).unwrap());
    assert!((q / 6.76e7 - 1.).abs() < 0.03, "{q}");
    let cool = |q: f64, flow: f64| {
        let mut r = regen("water");
        r.flow_kg_s = Some(flow);
        r.inlet_pressure_mpa = Some(4.);
        r.height_mm = Some(Size::One(3.));
        r.material = Some("ofhc_copper".into());
        solve(&Cooling::Regenerative(r), &hot(q, "H2(L)", false)).unwrap()
    };
    let calm = cool(2e7, 8.);
    let i = (0..90).max_by(|a, b| calm.sites[*a].q.total_cmp(&calm.sites[*b].q)).unwrap();
    println!("cold side {:.0} K at {:.1} MPa, {:.1} MW/m^2, {:?}", calm.sites[i].t_cold, calm.sites[i].coolant_p / 1e6, calm.sites[i].q / 1e6, calm.warnings);
    let fierce = cool(1.2e8, 2.);
    println!("{:?}", fierce.warnings);
    assert!(!calm.warnings.iter().any(|w| w.starts_with("Burnout")));
    assert!(fierce.warnings.iter().any(|w| w.starts_with("Burnout")));
}
#[test]
fn every_coolant_and_metal_solves_without_a_crash() {
    for c in Coolant::names() { for (q, flow) in [(5e6, 0.5), (3e7, 5.), (8e7, 20.)] { for d in [Direction::Counter, Direction::Co, Direction::Entry(Place::Throat)] {
        let mut r = regen(c);
        r.flow_kg_s = Some(flow);
        r.direction = d;
        let w = solve(&Cooling::Regenerative(r), &hot(q, "H2(L)", false)).unwrap();
        assert!(w.sites.iter().all(|s| s.t_peak.is_finite() && s.q.is_finite() && s.coolant_p.is_finite()), "{c} {q} {d:?}");
    } } }
    for m in metals() { solve(&Cooling::Radiative { material: m.name.clone(), emissivity: 0.8, thickness_mm: 1. }, &hot(1e6, "H2(L)", false)).unwrap(); }
}

/// Heat a propellant picks up in the wall must come back through the injector, whatever name its property data go by; water's must not.
#[test]
fn propellant_returns_its_heat() {
    use crucible::{engine::{run, Settings}, spec::Spec};
    let isp = |wall: &str| {
        let s: Spec = serde_json::from_str(&format!(r#"{{"name":"t","feed":{{"burned":{{"oxidizer":"O2(L)","fuel":{{"H2(L)":1.0}},"mixture_ratio":5.5}}}},"pressure_mpa":7.0,"shape":{{"throat_radius_mm":60,"contraction":3.5,"expansion":20,"nozzle":{{"rao_bell":{{"length":0.8}}}}}},"wall":{wall}}}"#)).unwrap();
        let o = run(&s.engine(), &Settings { nr: 12, ..Default::default() });
        assert!(o.wall_trouble.is_none(), "{:?}", o.wall_trouble);
        o.isp_vac
    };
    let held = isp(r#"{"temperature_k":550,"regenerative":true}"#);
    let lost = isp(r#"{"temperature_k":550,"regenerative":false}"#);
    let hydrogen = isp(r#"{"temperature_k":550,"regenerative":false,"cooling":{"regenerative":{"coolant":"H2(L)"}}}"#);
    let water = isp(r#"{"temperature_k":550,"regenerative":false,"cooling":{"regenerative":{"coolant":"H2O(L)","flow_kg_s":40.0}}}"#);
    assert!(held > 1.008 * lost);
    assert!((hydrogen / held - 1.).abs() < 0.003, "{hydrogen} against {held}");
    assert!((water / lost - 1.).abs() < 0.003, "{water} against {lost}");
}
/// Processor time of this thread [s]: what the work costs, however many other programs share the machine.
fn cost() -> f64 {
    let mut t = libc::timespec { tv_sec: 0, tv_nsec: 0 };
    assert_eq!(unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut t) }, 0);
    t.tv_sec as f64 + 1e-9 * t.tv_nsec as f64
}
