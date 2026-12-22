//! Blind prediction of JPL TR 32-415 test 298 (Back, Massier, Gier 1965): heat flux along a cooled nozzle.
//! Inputs: docs/validation/BACK_MASSIER_GIER_INPUTS.md. Written before the measured heat flux was read.
use rayon::prelude::*;
use crucible::{boundary::Options, contour::*, engine::*, thermo::*};
fn main() {
    let rt = 0.9015 * 0.0254;
    let c = Chamber { rt, contraction: 7.75, expansion: 2.68, cylinder: 0.4572 / rt, converge_deg: 30., r_corner: 1.305, r_up: 2., r_down: 2., nozzle: Nozzle::Cone { half_deg: 15. } };
    let contour = c.contour();
    let z_t = 0.603 * 5.925 * 0.0254; // throat's distance from the nozzle inlet
    let taps = [(0.107, 7.001), (0.222, 4.691), (0.3396, 2.939), (0.395, 2.255), (0.455, 1.631), (0.506, 1.235), (0.554, 1.054), (0.6018, 1.0012), (0.642, 1.028), (0.691, 1.176), (0.741, 1.372), (0.802, 1.642), (0.852, 1.866), (0.900, 2.112), (0.949, 2.379), (0.985, 2.574)];
    let worst = taps.iter().map(|(z, a)| { let r = contour.radius(z * 5.925 * 0.0254 - z_t); (r / (rt * (*a as f64).sqrt()) - 1.).abs() }).fold(0., f64::max);
    println!("# inlet at {:.2} mm (report 0), worst radius error against the pressure taps {:.2}%", (contour.z.iter().zip(&contour.r).find(|(_, r)| **r < rt * 7.75f64.sqrt() * 0.9999).unwrap().0 + z_t) * 1e3, 100. * worst);
    // Table B-3 gives the wall temperature in degrees Rankine (h = q / (T_t - T_w) confirms it). The first run, committed as
    // prediction_2026-12-21.csv, used the October extraction, which had read the column as degrees Fahrenheit.
    let tw: [(f64, f64); 20] = [(0.133, 472.2), (0.204, 472.8), (0.276, 484.4), (0.336, 529.4), (0.385, 537.8), (0.429, 573.3), (0.469, 620.0), (0.512, 642.2), (0.573, 647.8), (0.603, 621.1), (0.634, 617.2), (0.664, 601.1), (0.693, 570.6), (0.717, 570.6), (0.75, 547.8), (0.782, 545.0), (0.825, 517.8), (0.864, 527.5), (0.905, 481.7), (0.938, 449.4)];
    // Air by moles 0.79 N2, 0.21 O2, at 1115.0 K.
    let y_o2 = 0.21 * 31.999 / (0.21 * 31.999 + 0.79 * 28.013);
    let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
    let mut air = supply(&[s("O2", y_o2), s("N2", 1. - y_o2)]);
    air.h0 = y_o2 * gas_enthalpy("O2", 1115.) + (1. - y_o2) * gas_enthalpy("N2", 1115.);
    let e = Engine { supply: air, p0: 867_360., contour, wall_t: tw.iter().map(|(z, t)| (z * 5.925 * 0.0254 - z_t, *t)).collect(), regenerative: false, cooling: None, flows: vec![], plug: None };
    let arg = |k: usize, d: f64| std::env::args().nth(k).and_then(|x| x.parse().ok()).unwrap_or(d);
    let base = Settings { nr: arg(1, 20.) as usize, aspect: arg(2, 2.), kinetics: false, ..Default::default() };
    let variants = [("central", base), ("eddy +20%", Settings { layer: Options { eddy_scale: 1.2, ..Default::default() }, ..base }), ("eddy -20%", Settings { layer: Options { eddy_scale: 0.8, ..Default::default() }, ..base }), ("no acceleration term", Settings { layer: Options { acceleration: false, ..Default::default() }, ..base }), ("half grid", Settings { nr: 10, ..base }), ("carried turbulence", Settings { layer: Options { model: crucible::boundary::Turbulence::Carried, ..Default::default() }, ..base }), ("fading", Settings { layer: Options { model: crucible::boundary::Turbulence::Fading, ..Default::default() }, ..base }), ("lagged damping", Settings { layer: Options { model: crucible::boundary::Turbulence::Lagged, ..Default::default() }, ..base })];
    // The report gives the layer's momentum thickness before the nozzle (1.321 mm) as an input. This variant adds an uncooled
    // run upstream of the cooled section, long enough to reach it.
    let mut longer = e.clone();
    longer.contour = Chamber { cylinder: 0.85 / rt, ..c }.contour();
    longer.wall_t.splice(0..0, [(-0.4572 - z_t - 0.03, 1100.), (-0.4572 - z_t, 472.2)]);
    let mut jobs: Vec<(&str, &Engine, Settings)> = variants.iter().map(|(n, s)| (*n, &e, *s)).collect();
    jobs.push(("thicker inlet layer", &longer, base));
    jobs.push(("thicker inlet carried", &longer, variants[5].1));
    jobs.push(("thicker inlet fading", &longer, variants[6].1));
    jobs.push(("thicker inlet lagged", &longer, variants[7].1));
    let out: Vec<_> = jobs.par_iter().map(|(n, e, s)| (n, run(e, s))).collect();
    let o = &out[0].1;
    println!("# mass flow {:.4} kg/s (input 1.6488)  chamber gas {:.1} K  converged {}", o.mdot, o.chamber.t, o.converged);
    for o in [o, &out[8].1] {
    let k = o.wall_p.iter().position(|w| w.0 + z_t > -1.25 * 0.0254).unwrap();
    println!("# layer 1.25 in before the inlet: momentum {:.3} mm (measured input 1.321), displacement {:.3} mm (0.914)", o.layer[k].theta * 1e3, o.layer[k].disp * 1e3);
    }
    println!("z_over_L,{}", out.iter().map(|v| format!("q_{}_W_m2", v.0.replace(' ', "_").replace('%', "pct"))).collect::<Vec<_>>().join(","));
    for z in [0.133, 0.204, 0.276, 0.336, 0.385, 0.429, 0.469, 0.512, 0.541, 0.573, 0.603, 0.634, 0.664, 0.693, 0.717, 0.750, 0.782, 0.825, 0.864, 0.905, 0.938] {
        let q: Vec<String> = out.iter().map(|(_, o)| { let pts: Vec<(f64, f64)> = o.wall_p.iter().zip(&o.layer).map(|(w, l)| (w.0 + z_t, l.q)).collect(); let x = z * 5.925 * 0.0254; let k = pts.partition_point(|p| p.0 <= x).clamp(1, pts.len() - 1); let (a, b) = (pts[k - 1], pts[k]); format!("{:.4e}", a.1 + (x - a.0) / (b.0 - a.0) * (b.1 - a.1)) }).collect();
        println!("{z},{}", q.join(","));
    }
}
