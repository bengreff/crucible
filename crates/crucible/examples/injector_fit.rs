//! Fit the injector model's few free numbers to NASA firings at several chamber lengths, and print every case.
//! Usage: cargo run --release --example injector_fit -- [fit | count]
use crucible::{contour::*, injector::*};
#[path = "validate/firings.rs"]
mod firings;
use firings::*;
use rayon::prelude::*;

fn main() {
    let all = firings();
    let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
    if std::env::args().nth(1).as_deref() == Some("fit") {
        const N: usize = 10;
        // Fitted in logarithms; three are held at what their sources say.
        let start = [0.4, 0.5, 4.0, 0.5, 4.0, 0.35, 0.03, 15., 27., 0.4];
        let low = [0.2, 0.2, 1.0, 0.5, 4.0, 0.1, 0.01, 5.0, 27., 0.1];
        let high = [4.0, 4.0, 10., 0.5, 4.0, 0.6, 0.3, 40., 27., 4.];
        let set = |x: &[f64; N]| Tuning { coax: x[0], impinging: x[1], storables: x[2], fading: x[3], reach: x[4], like: 1. - x[5], triplet: 1. - x[6], unlike: 0.8, atomize: x[7], inside: x[8], triplets: x[9] };
        // Each error counts relative to 2 points plus 0.3 of the measured shortfall, so that chambers of realistic length, which burn
        // nearly everything, matter as much as stubs. Each report weighs as the square root of its number of firings.
        let cost = |x: &[f64; N]| {
            let t = set(x);
            let e: Vec<(&str, f64)> = all.par_iter().filter(|c| !c.held()).map(|c| (c.source.as_str(), (c.predict(&t).0 - c.measured) / (2. + 0.3 * (100. - c.measured).max(0.)))).collect();
            let (mut top, mut low) = (0., 0.);
            for s in ["19670026337", "19980231063", "19800004908", "19720024297", "19750010243"] {
                let v: Vec<f64> = e.iter().filter(|e| e.0 == s).map(|e| e.1).collect();
                let w = (v.len() as f64).sqrt();
                top += w * rms(&v).powi(2);
                low += w;
            }
            (top / low).sqrt()
        };
        let mut x = start;
        let mut step = [1.5f64; N];
        let mut best = cost(&x);
        for round in 0..9 {
            for k in 0..N {
                for up in [true, false] {
                    let mut y = x;
                    y[k] = (if up { y[k] * step[k] } else { y[k] / step[k] }).clamp(low[k], high[k]);
                    if y[k] == x[k] { continue }
                    let c = cost(&y);
                    if c < best { (best, x) = (c, y); break } else if !up { step[k] = step[k].sqrt(); }
                }
            }
            println!("{round} {best:.3} {:?}", set(&x));
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("count") {
        // How much the number of elements matters: LOX and RP-1 at 7 MPa, 100 kg/s, a chamber of L* 1.1 m, holes sized from the flow.
        let (rt, pc) = (0.0897, 7e6);
        let c = crucible::design::with_l_star(Chamber { rt, contraction: 1.7, expansion: 16., cylinder: 0., converge_deg: 30., r_corner: 1., r_up: 1., r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } }, 1.1).contour();
        for element in [Element::LikeDoublet, Element::UnlikeDoublet, Element::Triplet] {
            for n in [100, 200, 400, 800, 1600] {
                let mut i = Injector::new(element, GasSide::None);
                i.elements = Some(n);
                let b = burn(&i, &Propellants::new("O2(L)", &[("RP-1", 1.)], 2.3), pc, 100., &c, 16.);
                println!("{element:?} {n:5} holes {:.2} {:.2} mm  drops {:.0} {:.0} um  burned {:.3}  c* {:.3} [{:.3}, {:.3}]", b.sprays[0].hole_mm, b.sprays[1].hole_mm, b.sprays[0].median_um, b.sprays[1].median_um, 1. - b.unburned_liquid, b.efficiency[0], b.efficiency[1], b.efficiency[2]);
            }
        }
        return;
    }
    let time = std::time::Instant::now();
    let c = &all[0];
    burn(&c.inj, &c.prop, c.pc, c.mdot, &c.contour, 4.);
    println!("one engine, gas table and band included: {:.0} ms", time.elapsed().as_secs_f64() * 1e3);
    let mut groups: std::collections::BTreeMap<String, Vec<f64>> = Default::default();
    for c in &all {
        let (p, b) = c.predict(&TUNED);
        println!("{:36} {:6.1} measured {:6.1}  {:+5.1} | burned {:.3} mix {:.3} left {:?} d {:?} um v {:?} p0 {:.3} {:.3}", c.name, p, c.measured, p - c.measured, b.vaporization_efficiency, b.mixing_efficiency, b.sprays.iter().map(|s| (s.left_at_throat * 1e3).round() / 1e3).collect::<Vec<_>>(), b.sprays.iter().map(|s| s.median_um.round()).collect::<Vec<_>>(), b.sprays.iter().map(|s| s.speed.round()).collect::<Vec<_>>(), b.p0_ratio, b.p0_throat_ratio);
        groups.entry(format!("{} {}{}", c.source, c.name.split(" L").next().unwrap(), if c.held() { " (held out)" } else { "" })).or_default().push(p - c.measured);
    }
    let line = |k: &str, e: &[f64]| println!("{k:60} n {:2} mean {:+5.1} rms {:4.1}", e.len(), e.iter().sum::<f64>() / e.len() as f64, rms(e));
    for (k, e) in &groups { line(k, e); }
    // By how complete the burning was, contraction-2 runs apart.
    for (name, lo, hi, out) in [("measured 90% and up, fitted", 90., 200., false), ("measured 90% and up, held out", 90., 200., true), ("measured 75 to 90%, fitted", 75., 90., false), ("measured below 75%, fitted", 0., 75., false)] {
        let e: Vec<f64> = all.iter().filter(|c| c.measured >= lo && c.measured < hi && c.held() == out && !c.name.contains("CR2")).map(|c| c.predict(&TUNED).0 - c.measured).collect();
        line(name, &e);
    }
    // How often the band holds the measurement, where burning is as complete as in an engine.
    for (name, out) in [("fitted", false), ("held out", true)] {
        let v: Vec<bool> = all.iter().filter(|c| c.measured >= 90. && c.held() == out && !c.name.contains("CR2")).map(|c| {
            let b = burn_with(&c.inj, &c.prop, &c.gas, c.pc, c.mdot, &c.contour, &TUNED, true);
            let scale = c.predict(&TUNED).0 / b.efficiency[0];
            // The measurements themselves are good to about 1%.
            c.measured > b.efficiency[1] * scale - 1. && c.measured < b.efficiency[2] * scale + 1.
        }).collect();
        println!("in band, {name}: {} of {}", v.iter().filter(|x| **x).count(), v.len());
    }
}
