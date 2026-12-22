//! The boundary-layer solver against exact laminar solutions and accepted turbulent flat-plate correlations.
use crucible::boundary::*;

/// Constant properties.
struct Water;
impl LayerGas for Water {
    fn props(&self, _: f64, _: f64) -> [f64; 3] {
        [1.0, 1e-5, 0.72]
    }
}
/// Air-like perfect gas, mu ~ T^0.76, cp 1004.5.
struct Air;
impl LayerGas for Air {
    fn props(&self, p: f64, h: f64) -> [f64; 3] {
        let t = (h / 1004.5).max(20.);
        [p / (287. * t), 1.716e-5 * (t / 273.).powf(0.76), 0.72]
    }
}
fn plate(u: impl Fn(f64) -> f64, p: f64, h: f64, x0: f64, x1: f64, n: usize) -> Vec<Edge> {
    (0..n).map(|k| { let x = x0 * (x1 / x0).powf(k as f64 / (n - 1) as f64); Edge { x, r: 1., p, u: u(x), h0: h + 0.5 * u(x) * u(x) } }).collect()
}

#[test]
fn laminar_plate_is_blasius() {
    let e = plate(|_| 10., 1e5, 3e5, 0.01, 1., 80);
    let s = *march(&Water, &e, &vec![Wall::Enthalpy(3.1e5); 80], Options { turbulent: false, ..Default::default() }).last().unwrap();
    let re = 10. * 1. / 1e-5f64;
    let cf = s.tau / 50. * re.sqrt();
    println!("cf sqrt(Re) {cf:.5} (0.66411)  displacement {:.5} (1.72079)  momentum {:.5} (0.66411)", s.disp * re.sqrt(), s.theta * re.sqrt());
    assert!((cf / 0.66411 - 1.).abs() < 2e-3 && (s.disp * re.sqrt() / 1.72079 - 1.).abs() < 2e-3 && (s.theta * re.sqrt() / 0.66411 - 1.).abs() < 2e-3);
    // Pohlhausen: Nu = 0.332 Pr^(1/3) Re^(1/2); here Stanton number.
    let st = -s.q / (10. * (3.1e5 - (3e5 + 50. * 0.72f64.sqrt())));
    println!("Stanton {:.5e} against Pohlhausen {:.5e}", st, 0.332 * 0.72f64.powf(-2. / 3.) / re.sqrt());
    assert!((st / (0.332 * 0.72f64.powf(-2. / 3.) / re.sqrt()) - 1.).abs() < 1e-2);
}

#[test]
fn laminar_acceleration_is_falkner_skan() {
    // u = C x: plane stagnation flow, beta 1, f''(0) = 1.232588.
    let e = plate(|x| 100. * x, 1e5, 3e5, 0.01, 1., 80);
    let s = *march(&Water, &e, &vec![Wall::Enthalpy(3e5); 80], Options { turbulent: false, ..Default::default() }).last().unwrap();
    let f2 = s.tau / (1e-5 * 100. * (100. / 1e-5f64).sqrt());
    println!("f''(0) {f2:.5} (1.23259)");
    assert!((f2 / 1.232588 - 1.).abs() < 3e-3);
}

#[test]
/// Two references: Nagib, Chauhan and Monkewitz (2007), a fit to modern oil-film measurements, and the older Karman-Schoenherr line.
fn turbulent_plate_matches_measurements() { plate_against_measurements(Turbulence::Local, 0.05) }
#[test]
fn carried_turbulence_on_a_plate() { plate_against_measurements(Turbulence::Carried, 0.07) }
#[test]
fn lagged_damping_on_a_plate() { plate_against_measurements(Turbulence::Lagged, 0.07) }
fn plate_against_measurements(model: Turbulence, limit: f64) {
    let e = plate(|_| 30., 1e5, 3e5, 0.003, 12., 260);
    let r = march(&Water, &e, &vec![Wall::Enthalpy(3e5); 260], Options { model, ..Default::default() });
    let mut worst: f64 = 0.;
    for target in [5e3, 1e4, 2e4, 3e4] {
        let s = r.iter().min_by(|a, b| (a.re_theta - target).abs().total_cmp(&(b.re_theta - target).abs())).unwrap();
        let l = s.re_theta.log10();
        let ks = 1. / (17.08 * l * l + 25.11 * l + 6.012);
        let ng = 2. / (s.re_theta.ln() / 0.384 + 4.127).powi(2);
        let cf = s.tau / 450.;
        println!("Re_theta {:.0}: cf {cf:.5}  Nagib {ng:.5} ({:+.1}%)  Karman-Schoenherr {ks:.5} ({:+.1}%)  y+ {:.2}", s.re_theta, 100. * (cf / ng - 1.), 100. * (cf / ks - 1.), s.y_plus);
        worst = worst.max((cf / ng - 1.).abs());
    }
    assert!(worst < limit);
}

/// Adiabatic plate at Mach 2 to 5 against van Driest II, the accepted compressible correlation (itself good to about 10%).
#[test]
fn compressible_plate_matches_van_driest() { against_van_driest(Turbulence::Local, 0.1) }
#[test]
fn carried_turbulence_at_high_speed() { against_van_driest(Turbulence::Carried, 0.12) }
#[test]
fn lagged_damping_at_high_speed() { against_van_driest(Turbulence::Lagged, 0.12) }
fn against_van_driest(model: Turbulence, limit: f64) {
    let mut worst: f64 = 0.;
    for mach in [2.0f64, 3.0, 5.0] {
        let t = 220.;
        let u = mach * (1.4 * 287. * t as f64).sqrt();
        let e = plate(|_| u, 2e4, 1004.5 * t, 0.003, 6., 260);
        let r = march(&Air, &e, &vec![Wall::Adiabatic; 260], Options { model, ..Default::default() });
        let s = r.iter().min_by(|a, b| (a.re_theta - 1e4).abs().total_cmp(&(b.re_theta - 1e4).abs())).unwrap();
        let rho = 2e4 / (287. * t);
        let cf = s.tau / (0.5 * rho * u * u);
        // Van Driest II with recovery factor 0.89, adiabatic wall.
        let a2 = 0.89 * 0.2 * mach * mach;
        let tw = 1. + a2;
        let fc = a2 / (a2 / (a2 * tw).sqrt()).asin().powi(2); // B = 0 form
        let ft = (1. / tw).powf(0.76);
        let l = (s.re_theta * ft).log10();
        let vd = 1. / (17.08 * l * l + 25.11 * l + 6.012) / fc;
        println!("Mach {mach}: Re_theta {:.0}  cf {cf:.6} against van Driest II {vd:.6} ({:+.1}%)", s.re_theta, 100. * (cf / vd - 1.));
        worst = worst.max((cf / vd - 1.).abs());
    }
    assert!(worst < limit);
    if false {
    }
}

/// Whatever heat reaches the wall must be missing from the layer, also when the wall temperature steps and the flow accelerates.
#[test]
fn layer_conserves_energy() {
    for (name, accel) in [("constant speed", 0.), ("accelerating", 3.)] {
        let n = 400;
        let e: Vec<Edge> = (0..n).map(|k| { let x = 0.01 + 0.99 * k as f64 / (n - 1) as f64; let u = 60. * (1. + accel * (x - 0.4).max(0.) / 0.6); Edge { x, r: 1. - 0.3 * x, p: 1e5, u, h0: 1.1e6 } }).collect();
        let w: Vec<Wall> = e.iter().map(|q| Wall::Enthalpy(1004.5 * if q.x < 0.5 { 750. } else { 900. })).collect();
        let r = march(&Air, &e, &w, Options::default());
        let mut heat = r[0].deficit * e[0].r;
        let mut before = 0.;
        for k in 1..n {
            heat += 0.5 * (r[k].q * e[k].r + r[k - 1].q * e[k - 1].r) * (e[k].x - e[k - 1].x);
            if e[k].x < 0.49 { before = r[k].q; }
        }
        let lost = r[n - 1].deficit * e[n - 1].r;
        println!("{name}: into the wall {heat:.4e}, missing from the layer {lost:.4e} ({:+.2}%); q before the step {before:.3e}, at the end {:.3e}", 100. * (heat / lost - 1.), r[n - 1].q);
        assert!((heat / lost - 1.).abs() < 0.02);
    }
}
