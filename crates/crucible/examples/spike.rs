//! A plug nozzle: thrust against ambient pressure, with the field written out for plotting.
//! spike ENGINE.json EPS LENGTH CELLS P_AMBIENT[,..] [OUT.csv]
use crucible::{engine::*, equilibrium::Mixture, flow::*, mesh::*, spec::Spec, spike::*, table::*, G0};
use std::{io::Write, time::Instant};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let s: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let (eps, length, n): (f64, f64, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap());
    let e = s.engine();
    let mix = Mixture::new(&e.supply);
    let one = crucible::rocket1d::ideal(&mix, e.p0, e.supply.h0, eps, false);
    let (ch, ex) = (&one.chamber, &one.exit);
    let isen = Isentrope::build(&mix, ch, (ex.p / ch.p * 0.05).min(1e-3));
    let cold = mix.at_pt(ex.p * 0.1, (ex.t * 0.35).max(120.), ex);
    let table = Table::build(&mix, ex.rho * 0.02, ch.rho * 1.4, cold.e, ch.e + 0.15 * (ch.e - cold.e));
    let gas = HotGas { table: &table };
    let _ = Settings::default();
    let at = std::f64::consts::PI * (s.shape.throat_radius_mm * 1e-3).powi(2);
    for pa in a[5].split(',') {
        let pa: f64 = pa.parse().unwrap();
        let b = Spike { length, tilt_deg: None, profile: Profile::Ideal }.build(&isen, at, eps, 3., 2., pa);
        let mut r = b.region.clone();
        println!("ideal Isp {:.2} s at area ratio {eps}; turning {:.1} deg; lip {:.4} m, spike {:.4} m, throat area {:.6} of {:.6}, closing area {:.5}, base {:.4} m, open {}", one.isp_vac, b.nu_e.to_degrees(), r.outer[b.lip][1], r.inner.last().unwrap()[0], r.area(r.throat), at, r.closing_area(), r.base_radius(), b.open);
        let out = if pa > 0. { let st = mix.at_pt(pa, 500., ex); [st.rho, 0., 0., st.e, 1.] } else { [ex.rho * 0.03, 0., 0., cold.e, 1.] };
        let mut prev: Option<Flow<5, HotGas>> = None;
        let mut size = vec![n];
        while *size.last().unwrap() > 12 { size.push(size.last().unwrap() / 2) }
        for n in size.into_iter().rev() {
            let t0 = Instant::now();
            let mesh = r.mesh(n, 1.5);
            let w = first_guess(&mesh, &b, &isen, &table, pa, out);
            let mut f = Flow::new(mesh, &gas, surroundings(&gas, &isen, out), w);
            if let Some(p) = &prev { f.restart_from(p) }
            let watch = |f: &Flow<5, HotGas>| vec![f.through(Side::Body)[1] + f.through(Side::Shell)[1] + f.through(Side::Inlet)[1]];
            let mut moves = 0;
            if !b.open {
                for k in 0..60 {
                    f.settle(1e-3, if k == 0 { 60 } else { 12 }, false, None, &watch);
                    f.keep_going();
                    let d = follow_jet(&mut f, &mut r, b.lip, pa, 0.7);
                    moves = k + 1;
                    if std::env::var_os("CRUCIBLE_TRACE").is_some() { println!("   move {k}: {d:.2e}, thrust {:.2}", -watch(&f)[0]) }
                    if d < 2e-4 { break }
                }
            }
            let z = f.settle(1e-5, 1000, false, None, &watch);
            let (i, ex_, fr, je) = (f.through(Side::Inlet), f.through(Side::Exit), f.through(Side::Free), f.through(Side::Jet));
            let force = -watch(&f)[0];
            println!("p_a {pa}: {n} x {}: vacuum-type thrust {:.1} N ({:.1} from exits), flow {:.5} (through the edge {:.1e}), Isp {:.3} s, {moves} moves, {:?} {:.2} s", f.mesh.ni, force, ex_[1] + fr[1] + je[1], -i[0], je[0] / i[0], (force - pa * r.closing_area()) / -i[0] / G0, z, t0.elapsed().as_secs_f64());
            prev = Some(f);
        }
        if let Some(o) = a.get(6) {
            let f = prev.unwrap();
            let mut o = std::io::BufWriter::new(std::fs::File::create(o).unwrap());
            writeln!(o, "{} {}", f.mesh.ni, f.mesh.nj).unwrap();
            for p in &f.mesh.nodes { writeln!(o, "{} {}", p[0], p[1]).unwrap() }
            for w in &f.w { let (p, a) = table.p_a(w[0], w[3]); writeln!(o, "{} {} {} {} {} {}", w[0], w[1], w[2], p, (w[1] * w[1] + w[2] * w[2]).sqrt() / a, w[4]).unwrap() }
        }
    }
}
