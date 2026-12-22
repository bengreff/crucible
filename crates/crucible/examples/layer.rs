//! layer ENGINE.json WALL_K[,WALL_K]: the wall layer fully turbulent, calmed by the throat, and laminar: Isp and heat flux at area ratios.
use crucible::{boundary::{Options, Turbulence}, engine::*, spec::Spec};
use rayon::prelude::*;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut spec: Spec = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    for w in a[2].split(',') {
        spec.wall.temperature_k = w.parse().unwrap();
        let d = Options::default();
        let c = spec.chamber().contour(); let rt = c.throat().1;
        let rows: Vec<String> = [("turbulent", d), ("calmed", Options { calmed: Some(1.), ..d }), ("calmed, Re/1.5", Options { calmed: Some(1. / 1.5), ..d }), ("fading", Options { model: Turbulence::Fading, ..d }), ("carried", Options { model: Turbulence::Carried, ..d }), ("laminar", Options { turbulent: false, ..d })].into_par_iter().map(|(n, layer)| {
            let o = run(&spec.engine(), &Settings { nr: 16, layer, ..Default::default() });
            let at = |eps: f64| { let i = (0..o.wall_p.len()).find(|i| o.wall_p[*i].0 > 0. && (c.radius(o.wall_p[*i].0) / rt).powi(2) >= eps); i.map_or("-".into(), |i| format!("{:.0} (Re_th {:.0})", o.layer[i].q / 1e3, o.layer[i].re_theta)) };
            format!("  {n:15} Isp {:.1} (frictionless {:.1}, kinetics x{:.4}); heat kW/m2 at 1.001: {}, 5: {}, 50: {}, 200: {}, 500: {}", o.isp_vac, o.inviscid_isp, o.kinetic_factor, at(1.001), at(5.), at(50.), at(200.), at(500.))
        }).collect();
        println!("{} wall {w} K\n{}", spec.name, rows.join("\n"));
    }
}
