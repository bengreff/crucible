//! The C1 chamber (checker/docs/evidence/CHAMBER_C1.md) in the new core, for speed and against the prototype.
use crucible::{contour::*, equilibrium::Mixture, euler::*, rocket1d, table::*, thermo::*, G0};
use std::time::Instant;
fn main() {
    let of = 5.;
    let gas_at = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
    let mut sup = supply(&[gas_at("O2", of), gas_at("H2", 1.)]);
    sup.h0 = of / (1. + of) * gas_enthalpy("O2", 300.) + gas_enthalpy("H2", 300.) / (1. + of);
    let gas = Mixture::new(&sup);
    let t0 = Instant::now();
    let p0 = 3.1e6;
    let one = rocket1d::ideal(&gas, p0, sup.h0, 10., false);
    let ch = &one.chamber;
    let isen = Isentrope::build(&gas, ch, 1e-5);
    let cold = gas.at(250., one.exit.rho * 0.1, Some(&gas.at(1500., one.exit.rho * 0.1, None).pi));
    let table = Table::build(&gas, one.exit.rho * 0.02, ch.rho * 1.3, cold.e, ch.e + 0.15 * (ch.e - cold.e));
    println!("table and isentrope {:.2} s; ideal Isp {:.3}, with 15 deg cone {:.3}", t0.elapsed().as_secs_f64(), one.isp_vac, {
        let l = (1. + (15f64).to_radians().cos()) / 2.;
        (l * one.u_exit + one.exit.p / (one.exit.rho * one.u_exit)) / G0
    });
    let mut c = Chamber { rt: 0.01, contraction: 6.25, expansion: 10., cylinder: 0., converge_deg: 30., r_corner: 2., r_up: 2., r_down: 2., nozzle: Nozzle::Cone { half_deg: 15. } };
    // C1's inlet is as far upstream as its exit is downstream.
    let bare = c.contour();
    c.cylinder = (bare.exit().0 + bare.inlet().0) / c.rt;
    let contour = c.contour();
    for (nr, asp) in [(8, 2.), (12, 2.), (16, 2.), (24, 2.), (32, 2.)] {
        let g = Grid::new(&contour, nr, asp);
        let nz = g.nz;
        let t = Instant::now();
        let mut f = Flow::new(g, &table, &isen);
        let (n, ch, ok) = f.solve(1e-6, 20000, nr > 12, None);
        let s = t.elapsed().as_secs_f64();
        let o = f.totals();
        println!("{nz:4}x{nr:<3} steps {n:6} {s:7.2} s  {:.2e} updates/s  Isp {:.3}  mdot {:.6} (in {:.6})  change {ch:.1e} {ok}", (n * nz * nr) as f64 / s, o.thrust / o.mdot / G0, o.mdot, o.mdot_in);
    }
}
