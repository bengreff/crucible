//! Particle tracking against exact motion, conserved quantities, and the old C++ engine.
use crucible::{coils::*, particles::*};

struct Uniform(f64);
impl Magnetic for Uniform { fn at(&self, _: f64, _: f64) -> [f64; 2] { [0., self.0] } }

/// A circle in a uniform field: radius p / (qB), turning clockwise for a positive charge.
#[test]
fn circle() {
    let (p, b) = (300., 2.);
    let r = p / (RIGIDITY * b);
    let f = Uniform(b);
    let quarter = std::f64::consts::FRAC_PI_2 * r;
    let w = Rules { field: &f, end: &|_, _| None, stride: 1., turn: 0.02, path_limit: quarter - 1e-9, decay: false };
    let e = follow(Particle { x: [0.; 3], p: [p, 0., 0.], mass: PION, charge: 1. }, &w, &mut Rng::new(1, 1));
    // The last step may overshoot the quarter turn by up to one step.
    let a = e.path / r;
    let exact = [r * a.sin(), -r * (1. - a.cos())];
    println!("{:?} against {exact:?}", e.last.x);
    assert!((e.last.x[0] - exact[0]).abs() < 1e-4 * r && (e.last.x[1] - exact[1]).abs() < 1e-4 * r);
}

/// In the field of real coils: total momentum exact, and canonical angular momentum r p_phi + q psi kept.
#[test]
fn invariants_in_a_coil() {
    let s = CoilSet::new(&[Coil { radius: 1., z: 0., width: 0.1, length: 0.5, amp_turns: 1.2e7 }]);
    let psi = |x: [f64; 3]| RIGIDITY * s.field(x[0].hypot(x[1]), x[2])[2];
    let l = |a: &Particle| a.x[0] * a.p[1] - a.x[1] * a.p[0] + a.charge * psi(a.x);
    let map = FieldMap::new(s.clone(), 0.9, (-2., 6.), 0.02);
    for (name, f) in [("exact", &s as &dyn Magnetic), ("tabulated", &map)] {
        let w = Rules { field: f, end: &|r, z| (z > 5. || z < -5. || r > 5.).then_some(Fate::Escaped), stride: 0.05, turn: 0.05, path_limit: 200., decay: false };
        for k in 0..20 {
            let mut g = Rng::new(3, k);
            let d = g.direction();
            let a = Particle { x: [0.1, 0., 0.5], p: d.map(|v| v * 350.), mass: PION, charge: 1. };
            let e = follow(a, &w, &mut g);
            let p: f64 = e.last.p.iter().map(|v| v * v).sum::<f64>().sqrt();
            assert!((p / 350. - 1.).abs() < 1e-10);
            let drift = (l(&e.last) - l(&a)).abs() / 350.;
            assert!(drift < 2e-3, "{name} particle {k}: canonical angular momentum moved by {drift:.1e} m of 350 MeV/c");
        }
    }
}

/// The old C++ engine's beamed-core case (checker/docs/evidence/ANTIMATTER_COMPARISON.md, section 7): an independent code, same physics.
struct Linear { b0: f64, l: f64, r: f64 }
impl Magnetic for Linear {
    fn at(&self, r: f64, z: f64) -> [f64; 2] {
        if z < 0. || z > self.l || r > self.r { [0.; 2] } else { [0.5 * r * self.b0 / self.l, self.b0 * (1. - z / self.l)] }
    }
}
#[test]
fn agrees_with_the_old_engine() {
    let f = Linear { b0: 12.5, l: 3.8, r: 1.5 };
    let p = PION * 0.81 / (1f64 - 0.81 * 0.81).sqrt();
    let source = |_: usize, g: &mut Rng| Particle { x: [0., 0., 0.75 * 3.8], p: g.direction().map(|v| v * p), mass: PION, charge: 1. };
    let end = |r: f64, z: f64| (z < 0. || z > 3.8 || r > 1.5).then_some(Fate::Escaped);
    let n = 100_000;
    for (decay, open, old) in [(true, true, 0.7700), (false, true, 0.8083), (true, false, 0.8133)] {
        let w = Rules { field: &f, end: &end, stride: 0.02, turn: 0.05, path_limit: 3000., decay };
        let all = follow_all(n, 11, &source, &w);
        let v: Vec<f64> = all.iter().map(|(_, e)| if !open && e.last.x[2] < 0. { 0. } else { e.last.p[2] / p }).collect();
        let mean = v.iter().sum::<f64>() / n as f64;
        let err = (v.iter().map(|x| (x - mean).powi(2)).sum::<f64>()).sqrt() / n as f64;
        println!("decay {decay} back open {open}: {mean:.4} +- {err:.4}, old engine {old} +- 0.0021");
        assert!((mean - old).abs() < 4. * (err * err + 0.0021f64.powi(2)).sqrt());
    }
}
