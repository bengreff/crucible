//! The ledger's own arithmetic, on exhausts whose answers are known.
use crucible::{ledger::*, particles::Rng};

/// Whatever the exhaust, the lines add up to what was released, and the geometric losses are never gains.
#[test]
fn lines_add_up() {
    let mut r = Rng::new(3, 0);
    for k in 0..1000 {
        let fast = k % 2 == 1;
        let top = if fast { 10. * C } else { 5e3 };
        let e: Vec<Element> = (0..1 + (40. * r.unit()) as usize).map(|_| Element { dm: r.unit(), uz: top * (1.4 * r.unit() - 0.4), ut: 0.4 * top * r.unit(), force: 100. * top * r.unit() * if fast { 0. } else { 0.01 }, bound: 1e5 * r.unit(), thermal: 1e6 * r.unit(), unmixed: 1e4 * r.unit() }).collect();
        let mut l = if fast { Ledger::fast(&e, 0., 0.) } else { Ledger::new(&e, 0.) };
        l.lost[Loss::WallHeat] = 1e5 * r.unit();
        l.close();
        // Released: all that is spent, and up to a tenth more that the books cannot place.
        let released = -l.residual * (1. + 0.1 * r.unit());
        l.available = released;
        l.close();
        let g = |u: f64| (1. + (u / C).powi(2)).sqrt();
        let moving: f64 = e.iter().map(|e| { let u2 = e.uz * e.uz + e.ut * e.ut; e.dm * if fast { u2 / (g(u2.sqrt()) + 1.) } else { u2 / 2. } }).sum();
        let scale = moving + released + l.losses() + l.jet;
        // Motion is all in the jet, off the axis, or uneven; the pressure's part of the jet is not motion.
        assert!((l.jet - l.pressure_credit + l.lost[Loss::Transverse] + l.lost[Loss::Uneven] - moving).abs() < 1e-12 * scale);
        assert!(l.lost[Loss::Uneven] > -1e-12 * scale && l.lost[Loss::Transverse] >= 0.);
        assert!((l.lines().iter().map(|x| x.watts).sum::<f64>() - released).abs() < 1e-8 * scale);
        assert!((l.kept().iter().product::<f64>() * released - l.jet - l.residual).abs() < 1e-9 * scale);
    }
}

/// A cold stream of even speed from a point, through a cap of 15 degrees.
#[test]
fn a_cone_has_its_closed_form() {
    let (a, u) = (15f64.to_radians(), 3000.);
    let of = |n: usize| {
        let e: Vec<Element> = (0..n).map(|k| { let (p, q) = (a * k as f64 / n as f64, a * (k + 1) as f64 / n as f64); let m = 0.5 * (p + q); Element { dm: (p.cos() - q.cos()) / (1. - a.cos()), uz: u * m.cos(), ut: u * m.sin(), ..Default::default() } }).collect();
        Ledger::new(&e, u * u / 2.)
    };
    let (lambda, square) = (0.5 * (1. + a.cos()), (1. - a.cos().powi(3)) / (3. * (1. - a.cos())));
    let off = |l: &Ledger| [l.eta() - lambda * lambda, l.lost[Loss::Transverse] / l.available - (1. - square), l.lost[Loss::Uneven] / l.available - (square - lambda * lambda)];
    let (coarse, fine) = (off(&of(100)), off(&of(200)));
    println!("{coarse:?} {fine:?}");
    for k in 0..3 { assert!(fine[k].abs() < 1e-5 && fine[k].abs() < coarse[k].abs() / 3.5, "{k}"); }
}

/// One stream of perfect gas let down from 3,000 K to Mach 3.
#[test]
fn an_ideal_nozzle_has_its_closed_form() {
    let (g, r, t0, m) = (1.4, 287.05, 3000., 3f64);
    let (cp, cold) = (g * r / (g - 1.), 1. / (1. + 0.5 * (g - 1.) * m * m));
    let u = m * (g * r * t0 * cold).sqrt();
    let l = Ledger::new(&[Element { dm: 1., uz: u, force: r * t0 * cold / u, thermal: cp * t0 * cold, ..Default::default() }], cp * t0);
    let eta = (1. - cold) * (1. + 1. / (g * m * m)).powi(2);
    assert!((l.eta() - eta).abs() < 1e-12 && (l.lost[Loss::Thermal] / l.available - cold).abs() < 1e-12);
    assert!((l.pressure_credit / l.available - (eta - 1. + cold)).abs() < 1e-12 && (l.residual / l.available).abs() < 1e-12);
}

/// Booking a loss keeps the books closed; heat through the walls comes out of what friction had left in the exhaust.
#[test]
fn booking_keeps_the_books_closed() {
    let mut l = Ledger::new(&[Element { dm: 2., uz: 3000., thermal: 2e6, ..Default::default() }], 13e6);
    l.book(5800., 2.02, Loss::Friction);
    let (jet, friction) = (l.jet, l.lost[Loss::Friction]);
    assert!((jet - 5800f64.powi(2) / 2. / 2.02).abs() < 1e-6 && l.residual.abs() < 1e-6 * l.available);
    l.through_walls(0.4 * friction);
    assert!((l.lost[Loss::Friction] - 0.6 * friction).abs() < 1e-6 && l.jet == jet && l.residual.abs() < 1e-6 * l.available);
    // More heat than the jet lost: the rest was drawn from the exhaust's own heat.
    let warm = l.lost[Loss::Thermal];
    l.through_walls(friction);
    assert!(l.lost[Loss::Friction] == 0. && (warm - l.lost[Loss::Thermal] - 0.4 * friction).abs() < 1e-6 && l.residual.abs() < 1e-6 * l.available);
}
