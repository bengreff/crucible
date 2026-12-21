//! The lookup table against the equilibrium solver it was built from, along the expansion and away from it.
use crucible::{equilibrium::Mixture, rocket1d::ideal, table::*, thermo::*};
#[test]
fn table_matches_solver() {
    for (o, f, of, pc) in [("O2(L)", "H2(L)", 6., 5e6), ("O2(L)", "RP-1", 2.4, 1e7), ("N2O4(L)", "CH6N2(L)", 1.9, 1e6)] {
        let sup = biprop(o, f, of);
        let gas = Mixture::new(&sup);
        let one = ideal(&gas, pc, sup.h0, 50., false);
        let (ch, ex) = (&one.chamber, &one.exit);
        let cold = gas.at(250., ex.rho * 0.1, Some(&ex.pi));
        let tab = Table::build(&gas, ex.rho * 0.02, ch.rho * 1.3, cold.e, ch.e + 0.15 * (ch.e - cold.e));
        let mut worst = [0f64; 3];
        for i in 0..200 {
            let x = i as f64 / 199.;
            let st = gas.at_p(ch.p * (ex.p / ch.p).powf(x), ch.s, false, if i < 100 { ch } else { ex });
            // On the isentrope, and up to 3% off it in density and energy.
            for (dr, de) in [(0., 0.), (0.03, 0.01), (-0.03, -0.01)] {
                let s = gas.at_rho_e(st.rho * (1. + dr), st.e + de * (ch.e - ex.e), &st);
                let (p, a) = tab.p_a(s.rho, s.e);
                let (t, _) = tab.t_s(s.rho, s.e);
                for (w, v) in worst.iter_mut().zip([p / s.p, a / s.a, t / s.t]) {
                    *w = w.max((v - 1.).abs());
                }
            }
        }
        println!("{o}/{f}: worst error p {:.1e}  a {:.1e}  T {:.1e}", worst[0], worst[1], worst[2]);
        assert!(worst.iter().all(|w| *w < 2e-4));
    }
}
