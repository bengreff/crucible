//! Coil fields against closed forms and against Maxwell's equations.
use crucible::coils::*;
use std::f64::consts::PI;

#[test]
fn elliptic_integrals() {
    // Abramowitz and Stegun, table 17.1, m = 0.5; and the limit m = 0.
    let (k, e) = elliptic(0.5);
    assert!((k - 1.854_074_677_301_372).abs() < 1e-14 && (e - 1.350_643_881_047_675_5).abs() < 1e-14, "{k} {e}");
    let (k, e) = elliptic(0.);
    assert!((k - PI / 2.).abs() < 1e-15 && (e - PI / 2.).abs() < 1e-15);
}

/// On the axis of a thin solenoid: B = mu0 n I / 2 (cos a1 - cos a2).
#[test]
fn solenoid_axis() {
    let c = Coil { radius: 0.5, z: 0.2, width: 0., length: 1.5, amp_turns: 2e6 };
    let s = CoilSet::new(&[c]);
    for z in [-3., -0.55, 0.2, 0.7, 0.95, 2.] {
        let (a, b) = (z - (c.z - 0.75), z - (c.z + 0.75));
        let exact = MU0 * c.amp_turns / c.length / 2. * (a / (a * a + 0.25f64).sqrt() - b / (b * b + 0.25f64).sqrt());
        let got = s.field(0., z)[1];
        assert!((got / exact - 1.).abs() < 1e-4, "z {z}: {got} against {exact}");
    }
}

/// Off the axis: no divergence, no curl in the gap, and psi's gradient is the field.
#[test]
fn maxwell() {
    let s = CoilSet::new(&[Coil { radius: 0.5, z: 0., width: 0.1, length: 0.3, amp_turns: 3e6 }, Coil { radius: 0.8, z: 1.2, width: 0.05, length: 0.1, amp_turns: -1e6 }]);
    let h = 1e-4;
    for (r, z) in [(1e-3, 0.3), (0.1, 0.05), (0.3, -0.2), (0.35, 0.9), (0.9, 0.4), (3., 2.), (2e-2, 40.)] {
        let f = |r: f64, z: f64| s.field(r, z);
        let b = f(r, z);
        let size = b[0].hypot(b[1]);
        let hr = h * r.max(0.01);
        let div = (f(r + hr, z)[0] * (r + hr) - f(r - hr, z)[0] * (r - hr)) / (2. * hr * r) + (f(r, z + h)[1] - f(r, z - h)[1]) / (2. * h);
        let curl = (f(r, z + h)[0] - f(r, z - h)[0]) / (2. * h) - (f(r + hr, z)[1] - f(r - hr, z)[1]) / (2. * hr);
        let bz = (f(r + hr, z)[2] - f(r - hr, z)[2]) / (2. * hr * r);
        let br = -(f(r, z + h)[2] - f(r, z - h)[2]) / (2. * h * r);
        println!("({r}, {z}): div {:.1e} curl {:.1e} per metre; psi gives {:.1e} {:.1e}", div / size, curl / size, (bz - b[1]) / size, (br - b[0]) / size);
        assert!((div / size).abs() < 1e-4 && (curl / size).abs() < 1e-4);
        assert!(((bz - b[1]) / size).abs() < 1e-4 && ((br - b[0]) / size).abs() < 1e-4);
    }
}
