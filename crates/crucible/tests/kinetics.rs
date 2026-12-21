//! Finite-rate nozzle chemistry against Cantera + SciPy on the same reactions (data/reference/kinetics.csv),
//! and against its two limits: infinitely fast (equilibrium) and infinitely slow (frozen).
use crucible::{equilibrium::Mixture, kinetics::*, thermo::*};
use std::time::Instant;

fn path(p0: f64, l: f64, n: usize) -> Vec<(f64, f64)> {
    (0..=n).map(|k| { let x = 3. * l * k as f64 / n as f64; (x, p0 / (1. + (x / l).powi(2)).powi(2)) }).collect()
}

#[test]
fn matches_cantera() {
    for l in include_str!("../../../data/reference/kinetics.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let v: Vec<f64> = f[2..].iter().map(|s| s.parse().unwrap()).collect();
        let fuel = if f[1] == "H2" { "H2" } else { "CH4" };
        let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
        let gas = Mixture::new(&supply(&[s("O2", v[0]), s(fuel, 1.)]));
        let hot = gas.at(v[1], v[2] / (8.314 * v[1] * 60.), None);
        let st = gas.at_pt(v[2], v[1], &hot);
        let chem = Chemistry::new(&gas);
        let t = Instant::now();
        let coarse = chem.follow(&gas, &st, 1000., &path(v[2], v[3], 400));
        let ms = t.elapsed().as_secs_f64() * 1e3;
        let fine = chem.follow(&gas, &st, 1000., &path(v[2], v[3], 1600));
        let (a, b) = (coarse.last().unwrap(), fine.last().unwrap());
        println!("{}/{} p {:.0e} L {}: u {:.2} (400 steps, {ms:.0} ms) {:.2} (1600)  Cantera {:.2}, equilibrium {:.2};  T {:.1} against {:.1}", f[0], f[1], v[2], v[3], a.1, b.1, v[4], v[6], b.0, v[5]);
        // The energy the chemistry fails to release, as a speed: compare that, not just the speed.
        let (lost, lost_ref) = (v[6] - b.1, v[6] - v[4]);
        assert!((b.1 / v[4] - 1.).abs() < 1e-3, "speed");
        assert!((lost - lost_ref).abs() < 0.03 * lost_ref + 2.0, "loss {lost} against {lost_ref}");
        assert!((a.1 / b.1 - 1.).abs() < 5e-4, "step size");
    }
}

#[test]
fn limits_are_equilibrium_and_frozen() {
    let gas = Mixture::new(&biprop("O2(L)", "H2(L)", 5.));
    let st = gas.at_pt(1e6, 3000., &gas.at(3000., 0.5, None));
    let mut chem = Chemistry::new(&gas);
    let p = path(1e6, 0.02, 800);
    let end = p.last().unwrap().1;
    let speed = |x: &crucible::equilibrium::State| (1e6 + 2. * (st.h - x.h)).sqrt();
    chem.rate_scale = 1e6;
    let fast = chem.follow(&gas, &st, 1000., &p).last().unwrap().1;
    let eq = speed(&gas.at_p(end, st.s, false, &st));
    chem.rate_scale = 1e-9;
    let slow = chem.follow(&gas, &st, 1000., &p).last().unwrap().1;
    let fz = speed(&gas.freeze(&st).at_p(end, st.s, false, &st));
    println!("fast {fast:.3} equilibrium {eq:.3};  slow {slow:.3} frozen {fz:.3}");
    assert!((fast / eq - 1.).abs() < 2e-4 && (slow / fz - 1.).abs() < 2e-4);
}

/// Pure hydrogen, the nuclear thermal case: the result must lie between frozen and equilibrium at every temperature.
#[test]
fn pure_hydrogen_is_bounded() {
    let g = Mixture::new(&supply(&[Stream { name: "H2".into(), mass_fraction: 1., extra_enthalpy: 0. }]));
    let chem = Chemistry::new(&g);
    for t in [3000., 2278., 1087.] {
        let st = g.at_pt(3e6, t, &g.at(t, 3e6 / (8.314 * t * 500.), None));
        let p = path(3e6, 0.1, 400);
        let end = p.last().unwrap().1;
        let v = |x: &crucible::equilibrium::State| (1e6 + 2. * (st.h - x.h)).sqrt();
        let (eq, fz) = (v(&g.at_p(end, st.s, false, &st)), v(&g.freeze(&st).at_p(end, st.s, false, &st)));
        let u = chem.follow(&g, &st, 1000., &p).last().unwrap().1;
        println!("T {t}: frozen {fz:.2} <= {u:.2} <= equilibrium {eq:.2}");
        assert!(u >= fz - 0.02 && u <= eq + 0.02);
    }
}
