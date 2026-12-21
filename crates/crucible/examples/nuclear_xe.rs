//! Nuclear thermal: reactor-heated hydrogen through the same gas core. Blind prediction of the XE' engine's nozzle flow at six steady holds
//! (11 June 1969, test EP-5C). Inputs: docs/validation/nuclear_thermal/INPUTS.md. The band rule is the engine batch's.
use crucible::{boundary::Options, contour::*, engine::*, equilibrium::Mixture, ledger::*, thermo::*};
use rayon::prelude::*;
use serde_json::json;
use std::f64::consts::PI;

/// Hydrogen in equilibrium at a measured chamber temperature and pressure.
fn hydrogen(t: f64, p: f64) -> Supply {
    let mut s = supply(&[Stream { name: "H2".into(), mass_fraction: 1., extra_enthalpy: 0. }]);
    let g = Mixture::new(&s);
    let guess = g.at(t, p / (8.314 * t * 500.), None);
    s.h0 = g.at_pt(p, t, &guess).h;
    s
}
fn main() {
    let holds = [(2387.6, 191.6, 15.9, 2.22), (3127.6, 260.8, 20.08, 2.22), (3643.8, 336.8, 22.24, 2.22), (3800.2, 419.6, 22.73, 2.25), (4100.0, 552.5, 24.0, 3.22), (1956.5, 150.9, 14.03, 2.22)];
    let rt = (59.173 * 0.0254f64.powi(2) / PI).sqrt();
    let shape = |up: f64| Chamber { rt, contraction: 12., expansion: 10., cylinder: 1., converge_deg: 45., r_corner: 1., r_up: up, r_down: 0.5, nozzle: Nozzle::Cone { half_deg: 17.5 } };
    let out: Vec<_> = holds.par_iter().map(|(tr, psi, du, dp)| {
        let (t, p) = (tr / 1.8, psi * 6894.757);
        let go = |t: f64, p: f64, up: f64, wall: f64, s: Settings| { let o = run(&Engine::chamber(hydrogen(t, p), p, &shape(up), Some(wall), false), &s); assert!(o.converged); [o.mdot, o.isp_vac, o.ledger.eta()] };
        let s = Settings { nr: 16, ..Default::default() };
        let jobs: Vec<(&str, &str, [Option<[f64; 3]>; 2])> = vec![
            ("friction and heat", "model", [0.8, 1.2].map(|e| Some(go(t, p, 1., 700., Settings { layer: Options { eddy_scale: e, ..Default::default() }, ..s })))),
            ("recombination rates", "model", [1. / 3., 3.].map(|r| Some(go(t, p, 1., 700., Settings { rate_scale: r, ..s })))),
            ("wall temperature", "input", [400., 1000.].map(|w| Some(go(t, p, 1., w, s)))),
            ("throat curvature", "input", [0.75, 1.5].map(|u| Some(go(t, p, u, 700., s)))),
            ("chamber temperature", "input", [-1., 1.].map(|k| Some(go(t + k * du / 1.8, p, 1., 700., s)))),
            ("chamber pressure", "input", [-1., 1.].map(|k| Some(go(t, p + k * dp * 6894.757, 1., 700., s)))),
        ];
        let (c, h) = (go(t, p, 1., 700., s), go(t, p, 1., 700., Settings { nr: 8, ..s }));
        let mut b: Vec<Band> = (0..3).map(|q| Band { central: 2. * c[q] - h[q], sources: vec![Source { name: "grid".into(), class: "grid".into(), low_end: -0.5 * (c[q] - h[q]).abs(), high_end: 0.5 * (c[q] - h[q]).abs() }] }).collect();
        for (n, k, e) in jobs { for q in 0..3 { let d = |i: usize| e[i].map_or(0., |v: [f64; 3]| v[q] - c[q]); b[q].sources.push(Source { name: n.into(), class: k.into(), low_end: d(0), high_end: d(1) }); } }
        // The throat is another engine's of the same design family: 2% on the area, guessed, moves the flow one for one.
        b[0].sources.push(Source { name: "borrowed throat area".into(), class: "input".into(), low_end: -0.02 * c[0], high_end: 0.02 * c[0] });
        eprintln!("{t:6.0} K {:5.2} MPa: nozzle flow {:.3} kg/s ({:.2} lb/s) [{:.3}, {:.3}]   vacuum Isp {:.1} s [{:.1}, {:.1}]  efficiency {:.3}", p / 1e6, b[0].central, b[0].central / 0.45359237, b[0].lo(), b[0].hi(), b[1].central, b[1].lo(), b[1].hi(), b[2].central);
        json!({"chamber_t_k": t, "chamber_p_pa": p, "nozzle_flow_kg_s": {"central": b[0].central, "lo": b[0].lo(), "hi": b[0].hi(), "sources": b[0].sources}, "isp_vac_s": {"central": b[1].central, "lo": b[1].lo(), "hi": b[1].hi(), "sources": b[1].sources}, "eta": b[2].central})
    }).collect();
    println!("{}", serde_json::to_string_pretty(&json!({"case": "XE-Prime EP-5C, 11 June 1969, six holds", "holds": out})).unwrap());
}
