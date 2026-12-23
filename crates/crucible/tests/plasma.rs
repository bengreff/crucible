//! The magnetized plasma against cases with known answers.
use crucible::{coils::MU0, flow::*, mesh::*, plasma::*};

fn strip(n: usize, nj: usize, length: f64, height: f64, planar: bool, inner: Side, outer: Side) -> Mesh {
    let a: Vec<[f64; 2]> = (0..=n).map(|i| [length * i as f64 / n as f64, 0.]).collect();
    let b: Vec<[f64; 2]> = a.iter().map(|q| [q[0], height]).collect();
    Mesh::between(&a, &b, &(0..=nj).map(|j| j as f64 / nj as f64).collect::<Vec<_>>(), (0..=n).map(|i| i as f64 / n as f64).collect(), planar, &|w, _| if w == 0 { inner } else { outer })
}
/// Walls reflect; open ends copy the cell.
fn closed<'a>(p: &'a Plasma) -> Boundary<'a, 9> { Box::new(move |f, w, _| match f.side { Side::Body | Side::Shell | Side::Axis => p.physical_wall(w, f), _ => p.physical_at(w, f) }) }

/// Exact density of a shock tube in a gas with ratio of specific heats `g`, at x/t (Toro's solver, bisection on the middle pressure).
fn exact(l: [f64; 3], r: [f64; 3], g: f64, s: f64) -> f64 {
    let a = |q: [f64; 3]| (g * q[2] / q[0]).sqrt();
    let f = |p: f64, q: [f64; 3]| if p > q[2] { (p - q[2]) * (2. / ((g + 1.) * q[0]) / (p + (g - 1.) / (g + 1.) * q[2])).sqrt() } else { 2. * a(q) / (g - 1.) * ((p / q[2]).powf((g - 1.) / (2. * g)) - 1.) };
    let (mut lo, mut hi) = (1e-9, 100. * l[2].max(r[2]));
    for _ in 0..200 { let m = 0.5 * (lo + hi); if f(m, l) + f(m, r) + r[1] - l[1] > 0. { hi = m } else { lo = m } }
    let p = lo;
    let u = 0.5 * (l[1] + r[1]) + 0.5 * (f(p, r) - f(p, l));
    let side = |q: [f64; 3], sg: f64| {
        let k = (g - 1.) / (g + 1.);
        if p > q[2] {
            let w = q[1] + sg * a(q) * ((g + 1.) / (2. * g) * p / q[2] + (g - 1.) / (2. * g)).sqrt();
            if sg * (s - w) > 0. { q[0] } else { q[0] * (p / q[2] + k) / (k * p / q[2] + 1.) }
        } else {
            let mid = q[0] * (p / q[2]).powf(1. / g);
            let am = (g * p / mid).sqrt();
            if sg * (s - (q[1] + sg * a(q))) > 0. { q[0] } else if sg * (s - (u + sg * am)) < 0. { mid } else { q[0] * (2. / (g + 1.) - sg * (g - 1.) / ((g + 1.) * a(q)) * (q[1] - s)).powf(2. / (g - 1.)) }
        }
    };
    if s < u { side(l, -1.) } else { side(r, 1.) }
}

/// A field across the tube, in proportion to the density, makes a gas with a ratio of specific heats of 2 behave exactly like the
/// same gas at a higher pressure: gas pressure plus field pressure.
#[test]
fn shock_tube_across_the_field() {
    let mut last = f64::MAX;
    for n in [200, 400] {
        let m = strip(n, 4, 1., 4. / n as f64, true, Side::Body, Side::Shell);
        let p = Plasma::new(&m, 2., 3., &|_, _| [0., 0.]);
        // Density 1 and 0.125, total pressures 1 and 0.1, half of the left one carried by the field.
        let field = |rho: f64| rho * (2. * MU0 * 0.5f64).sqrt();
        let w: Vec<W9> = m.centers.iter().map(|c| {
            let (rho, pt) = if c[0] < 0.5 { (1., 1.) } else { (0.125, 0.1) };
            let b = field(rho);
            [rho, 0., 0., (pt - b * b / (2. * MU0)) / rho, 0., 0., 0., b, 0.]
        }).collect();
        let mut f = Flow::new(m, &p, closed(&p), w);
        let mut t = 0.;
        while t < 0.18 { let dt = f.longest_step(0.6).min(0.18 - t); f.advance(dt, false); t += dt }
        let err: f64 = f.w.iter().zip(&f.mesh.centers).map(|(w, c)| (w[0] - exact([1., 0., 1.], [0.125, 0., 0.1], 2., (c[0] - 0.5) / 0.18)).abs()).sum::<f64>() / f.w.len() as f64;
        let frozen = f.w.iter().map(|w| (w[7] / w[0] / field(1.) - 1.).abs()).fold(0., f64::max);
        println!("{n} cells: mean density error {err:.4}, field per density off by at most {frozen:.1e}");
        assert!(err < 0.6 * last && err < 0.01);
        last = err;
    }
}

/// Splitting off the coils' field must not change the answer: Brio and Wu's tube with its field along the tube given both ways.
#[test]
fn splitting_the_field_changes_nothing() {
    let run = |split: bool| -> Vec<f64> {
        let k = MU0.sqrt();
        let m = strip(200, 4, 1., 0.02, true, Side::Body, Side::Shell);
        let p = Plasma::new(&m, 2., 3., &|_, _| if split { [0.75 * k, 0.] } else { [0., 0.] });
        let w: Vec<W9> = m.centers.iter().map(|c| {
            let (rho, pr, b) = if c[0] < 0.5 { (1., 1., 1.) } else { (0.125, 0.1, -1.) };
            [rho, 0., 0., pr / rho, 0., if split { 0. } else { 0.75 * k }, 0., b * k, 0.]
        }).collect();
        let mut f = Flow::new(m, &p, closed(&p), w);
        for _ in 0..200 { f.advance(5e-4, false) }
        (0..200).map(|i| f.w[i * 4 + 1][0]).collect()
    };
    let (a, b) = (run(true), run(false));
    let worst = a.iter().zip(&b).map(|(x, y)| (x - y).abs()).fold(0., f64::max);
    // The plateau between the slow compound wave and the contact, against published solutions (0.68 to 0.70).
    println!("largest difference {worst:.1e}; density at x = 0.53: {:.3}", a[106]);
    assert!(worst < 1e-10);
    assert!((0.66..0.73).contains(&a[106]), "{}", a[106]);
}

/// A column of plasma in a strong straight field: the field it pushes aside makes up for its pressure exactly.
#[test]
fn column_held_by_the_field() {
    let m = strip(12, 40, 0.3, 0.1, false, Side::Axis, Side::Shell);
    let b0 = 0.1;
    let p = Plasma::new(&m, 5. / 3., 3e5, &|_, _| [b0, 0.]);
    let beta = 0.02;
    let peak = beta * b0 * b0 / (2. * MU0);
    let press = |r: f64| peak * (0.05 + 0.95 * (-(r / 0.04).powi(2) * 2.).exp());
    let field = |pr: f64| (b0 * b0 - 2. * MU0 * pr).sqrt() - b0;
    let w: Vec<W9> = m.centers.iter().map(|c| { let pr = press(c[1]); let rho = 1e-6; [rho, 0., 0., pr / (2. / 3.) / rho, 0., field(pr), 0., 0., 0.] }).collect();
    let mut f = Flow::new(m, &p, closed(&p), w);
    let dt = f.longest_step(0.5);
    // Ten times the time sound needs to cross the column.
    let sound = (5. / 3. * peak / 1e-6f64).sqrt();
    let steps = (10. * 0.04 / sound / dt) as usize;
    for _ in 0..steps { f.advance(dt, false) }
    let moved = f.w.iter().zip(&f.mesh.centers).map(|(w, c)| (p.pressure(w) - press(c[1])).abs() / peak).fold(0., f64::max);
    let speed = f.w.iter().map(|w| w[2].abs()).fold(0., f64::max) / sound;
    println!("{steps} steps: pressure moved by at most {:.2}% of the peak, largest speed {speed:.1e} of sound", 100. * moved);
    assert!(moved < 0.02 && speed < 0.01);
}

/// Plasma streaming out along a widening bundle of field lines, much weaker than the field: it follows the lines and speeds up as a
/// gas does in a nozzle whose area grows as the field weakens.
#[test]
fn magnetic_nozzle_follows_the_area_rule() {
    use crucible::coils::{Coil, CoilSet};
    let coils = CoilSet::new(&[Coil { radius: 0.1, z: 0., width: 0.01, length: 0.01, amp_turns: 2e5 }]);
    let at = |z: f64, r: f64| { let [br, bz, _] = coils.field(r, z); [bz, br] };
    // Walls along the field line through r = 1 cm at the coil.
    let flux = coils.field(0.01, 0.)[2];
    let n = 60;
    let z: Vec<f64> = (0..=n).map(|i| 0.15 * (i as f64 / n as f64).powf(1.2)).collect();
    let line: Vec<[f64; 2]> = z.iter().map(|z| { let (mut lo, mut hi) = (1e-4, 0.099); for _ in 0..60 { let m = 0.5 * (lo + hi); if coils.field(m, *z)[2] < flux { lo = m } else { hi = m } } [*z, lo] }).collect();
    let axis: Vec<[f64; 2]> = z.iter().map(|z| [*z, 0.]).collect();
    let nj = 10;
    let m = Mesh::between(&axis, &line, &(0..=nj).map(|j| j as f64 / nj as f64).collect::<Vec<_>>(), (0..=n).map(|i| i as f64 / n as f64).collect(), false, &|w, _| if w == 0 { Side::Axis } else { Side::Shell });
    let g = 5. / 3.;
    let b = at(0., 0.)[0];
    // Sound speed 1e4 m/s, pressure one ten-thousandth of the field's.
    let (pr, a) = (1e-4 * b * b / (2. * MU0), 1e4);
    let rho = g * pr / (a * a);
    let start: W9 = [rho, 1.05 * a, 0., pr / (g - 1.) / rho, 0., 0., 0., 0., 0.];
    let alfven = b / (MU0 * rho).sqrt();
    let p = Plasma::new(&m, g, 1.5 * alfven, &at);
    let edge: Boundary<9> = Box::new(|f, w, _| match f.side { Side::Inlet => p.flux(w, &start, f.n, f.number as usize), Side::Shell | Side::Body | Side::Axis => p.physical_wall(w, f), _ => p.open(w, f) });
    let w: Vec<W9> = p.at_cell.iter().map(|b| { let k = 1.05 * a / (b[0] * b[0] + b[1] * b[1]).sqrt(); let mut o = start; (o[1], o[2]) = (k * b[0], k * b[1]); o }).collect();
    let mut f = Flow::new(m, &p, edge, w);
    // A field this strong has waves a hundred times faster than sound, so the step has to span more of them.
    (f.sweeps, f.cfl) = (20, 1000.);
    let s = f.settle(1e-6, 600, false, None, &|f| vec![f.through(Side::Exit)[1]]);
    let i = f.mesh.ni - 1;
    let mach = |w: &W9| ((w[1] * w[1] + w[2] * w[2]) / (g * p.pressure(w) / w[0])).sqrt();
    let mean = (0..nj).map(|j| mach(&f.w[i * nj + j]) * f.mesh.vol[i * nj + j]).sum::<f64>() / (0..nj).map(|j| f.mesh.vol[i * nj + j]).sum::<f64>();
    // One-dimensional: area over sonic area at both ends.
    let area = |m: f64| (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m;
    let ratio = area(1.05) * at(0., 0.)[0] / at(f.mesh.centers[i * nj][0], 0.)[0];
    let (mut lo, mut hi) = (1.0001, 50.);
    for _ in 0..80 { let m = 0.5 * (lo + hi); if area(m) < ratio { lo = m } else { hi = m } }
    // How far the flow strays from the field lines.
    let stray = f.w.iter().zip(&p.at_cell).map(|(w, b)| ((w[1] * b[1] - w[2] * b[0]) / ((w[1] * w[1] + w[2] * w[2]).sqrt() * (b[0] * b[0] + b[1] * b[1]).sqrt())).abs()).fold(0., f64::max);
    println!("{s:?}: exit Mach number {mean:.3}, area rule {lo:.3} at area ratio {ratio:.2}; strays from the field by at most {:.2} degrees", stray.asin().to_degrees());
    assert!(s.converged && (mean / lo - 1.).abs() < 0.03 && stray < 0.02);
}

/// The wave algebra: left times right eigenvectors is one, and each is a wave of the equations themselves.
#[test]
fn seven_waves() {
    let g = 5. / 3.;
    for (bn, bt, bq, p) in [(0.3, 0.1, -0.2, 2e4), (-0.05, 0.4, 0.1, 1e3), (1., 0., 0., 50.), (0., 0.2, 0.3, 5e4), (0.01, 1e-3, 0., 3e5)] {
        let s = [2e-6, 3e4, -1e4, 2e4, bt, bq, p];
        let (v, r, l) = waves(&s, bn, g);
        for i in 0..7 {
            for j in 0..7 {
                let x: f64 = (0..7).map(|q| l[i][q] * r[j][q]).sum();
                assert!((x - if i == j { 1. } else { 0. }).abs() < 1e-9, "{bn} {bt}: {i} {j} {x}");
            }
            // The linearized equations in the plain variables, applied to the wave.
            let (d, vn, k) = (&r[i], s[1], 1. / MU0);
            let a = [
                vn * d[0] + s[0] * d[1],
                vn * d[1] + (d[6] + (bt * d[4] + bq * d[5]) * k) / s[0],
                vn * d[2] - bn * d[4] * k / s[0],
                vn * d[3] - bn * d[5] * k / s[0],
                vn * d[4] + bt * d[1] - bn * d[2],
                vn * d[5] + bq * d[1] - bn * d[3],
                vn * d[6] + g * p * d[1],
            ];
            for q in 0..7 {
                let size = (0..7).map(|j| (v[j].abs() * r[i][q].abs()).max(0.)).fold(1e-30, f64::max);
                let size = size.max(if q > 0 && q < 4 { (d[6].abs() + (bt * d[4]).abs() * k + (bq * d[5]).abs() * k) / s[0] } else { 0. });
                assert!((a[q] - v[i] * d[q]).abs() < 1e-7 * size.max((bn.abs() + bt.abs()) * 1e-3), "bn {bn} bt {bt}: wave {i}, entry {q}: {} against {}", a[q], v[i] * d[q]);
            }
        }
    }
}

/// Free plasma in a coil's field: what the exhaust gains is what the coil feels, and the difference shrinks with the cells.
#[test]
fn thrust_is_the_push_on_the_coils() {
    use crucible::{coils::*, magnetic::*};
    let coil = Coil { radius: 0.1, z: 0., width: 0.01, length: 0.01, amp_turns: 2e5 };
    let b = CoilSet::new(&[coil]).field(0., 0.)[1];
    let pressure = 0.1 * b * b / (2. * MU0);
    let off: Vec<f64> = [16, 32].iter().map(|n| {
        let o = MagneticNozzle { coils: vec![coil], from: 0., to: 0.15, radius: 0.02, density: 5. / 3. * pressure / 1e10, pressure, mach: 1.05, gamma: 5. / 3., halo: HALO, tolerance: 1e-6 }.run(*n);
        let gained = o.leaves - o.enters;
        println!("{n} cells: exhaust gains {gained:.2} N, coils {:.2}, own field {:.2}; efficiency {:.3}, settled {}", o.on_coils, o.own_field, o.efficiency, o.converged);
        assert!(o.converged);
        (o.on_coils + o.own_field - gained) / o.leaves
    }).collect();
    assert!(off[1].abs() < 0.02 && off[1].abs() < 0.6 * off[0].abs(), "{off:?}");
}

/// A slender plasma that presses hard on its field: across the column, plasma pressure and field pressure together equal the outside field's.
/// With flow per field line, entropy and total energy unchanged along the axis, that fixes speed, density and field at every place exactly, but
/// for terms in the square of the column's slenderness. Here the plasma pushes a good part of the coils' field aside, which the area rule leaves out.
#[test]
fn slender_plasma_balances_the_field() {
    use crucible::{coils::*, magnetic::*};
    let coil = Coil { radius: 0.1, z: 0., width: 0.01, length: 0.01, amp_turns: 2e5 };
    let set = CoilSet::new(&[coil]);
    let outside = |z: f64| set.field(0., z)[1];
    let g = 5. / 3.;
    let mut off_by = vec![];
    for (beta, radius) in [(0.2, 0.016), (0.2, 0.008), (0.2, 0.004), (0.5, 0.004)] {
        let pressure = beta * outside(0.).powi(2) / (2. * MU0);
        let o = MagneticNozzle { coils: vec![coil], from: 0., to: 0.15, radius, density: g * pressure / 1e10, pressure, mach: 1.05, gamma: g, halo: HALO, tolerance: 1e-6 }.run(16);
        assert!(o.converged);
        let at = |i: usize| { let k = i * o.mesh.nj; let w = &o.w[k]; (o.mesh.centers[k][0], w[0], w[1], (g - 1.) * w[0] * w[3], w[5] + o.at_cell[k][0]) };
        let (_, r0, u0, p0, b0) = at(0);
        let (flow, heat, total) = (r0 * u0 / b0, p0 / r0.powf(g), g / (g - 1.) * p0 / r0 + 0.5 * u0 * u0);
        let (mut worst, mut push, mut end) = (0f64, 0f64, 0.);
        for i in 1..o.mesh.ni {
            let (z, _, u, _, b) = at(i);
            // Density from pressure balance, on the side where the flow is faster than sound.
            let off = |rho: f64| { let p = heat * rho.powf(g); let u = (2. * (total - g / (g - 1.) * p / rho)).max(0.).sqrt(); let b = rho * u / flow; p + b * b / (2. * MU0) - outside(z).powi(2) / (2. * MU0) };
            let (mut lo, mut hi) = (1e-6 * r0, r0);
            for _ in 0..80 { let m = 0.5 * (lo + hi); if off(m) < 0. { lo = m } else { hi = m } }
            let want = 0.5 * (lo + hi);
            let speed = (2. * (total - g / (g - 1.) * heat * want.powf(g - 1.))).sqrt();
            worst = worst.max((u / speed - 1.).abs());
            push = push.max(1. - b / outside(z));
            end = u / speed - 1.;
        }
        println!("radius {radius} m, beta {beta}: speed off by at most {:.2}%, {:.2}% at the end; field pushed down by up to {:.1}%", 100. * worst, 100. * end, 100. * push);
        off_by.push(worst);
        assert!(push > 0.1 && (radius > 0.004 || end.abs() < 6e-3));
    }
    // Largest where the flow has barely passed the speed of sound and answers tenfold to everything. It falls with the square of the width, down to
    // what the thin filling around the plasma presses.
    assert!(off_by[1] < off_by[0] / 3. && off_by[2] < 0.012 && off_by[3] < 0.012, "{off_by:?}");
}
