//! Fit the injector model's few free numbers to NASA firings at several chamber lengths, and print every case.
//! Usage: cargo run --release --example injector_fit -- [fit | count]
use crucible::{contour::*, injector::*};
use rayon::prelude::*;

pub struct Case { name: String, source: String, inj: Injector, prop: Propellants, gas: Gas, pc: f64, mdot: f64, contour: Contour, measured: f64, basis: String }
pub fn cases() -> Vec<Case> {
    let t = std::fs::read_to_string("data/calibration/injector_firings.csv").unwrap();
    t.lines().skip(1).map(|l| {
        // Fields hold no commas except in one propellant name, which is not used here.
        let f: Vec<&str> = l.split(',').collect();
        let n = |k: usize| f[k].parse::<f64>().ok();
        let element: Element = serde_json::from_str(&format!("\"{}\"", f[2])).unwrap();
        let gas: GasSide = serde_json::from_str(&format!("\"{}\"", f[3])).unwrap();
        let (o, u) = (n(8).unwrap(), n(9).unwrap());
        let fuel: &[(&str, f64)] = if f[5] == "A-50" { &[("N2H4(L)", 0.5), ("C2H8N2(L),UDMH", 0.5)] } else { &[(f[5], 1.)] };
        let mut prop = Propellants::new(f[4], fuel, o / u);
        if !f[6].is_empty() { prop.liquid_fuel = Liquid::named(f[6]); }
        if f[5] == "CH4" { prop.liquid_fuel = Liquid::named("CH4(L)"); }
        if f[5] == "H2" { prop.liquid_fuel = Liquid::named("H2(L)"); }
        let (rc, rt) = (n(12).unwrap() * 0.0127, n(13).unwrap() * 0.0127);
        let mut ch = Chamber { rt, contraction: (rc / rt).powi(2), expansion: 4., cylinder: 0., converge_deg: 30., r_corner: 0.5, r_up: 1., r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
        let len = n(10).unwrap() * 0.0254 / rt;
        if let Some(a) = f[11].strip_prefix("cylinder ") { ch.converge_deg = a.parse().unwrap(); }
        ch.cylinder = if f[11].starts_with("cylinder") { len } else { (len + ch.contour().inlet().0 / rt).max(0.1) };
        let mut inj = Injector::new(element, gas);
        inj.elements = Some(n(14).unwrap() as usize);
        // Only this report gives its pressure drop instead of its holes: 30 psi at 105.
        if f[0] == "19770012219" { (inj.drop_oxidizer, inj.drop_fuel) = (0.286, 0.286); }
        (inj.hole_oxidizer_mm, inj.hole_fuel_mm, inj.oxidizer_k, inj.fuel_k) = (n(15), n(16), n(17), n(18));
        // Clark, Hersch and Priem fed the second propellant as gas or through many fine holes and, like them, we count it as well mixed.
        if f[0] == "19980231063" { inj.mixing = Some(0.95); }
        let pc = n(7).unwrap() * 6894.76;
        Case { name: f[1].into(), source: f[0].into(), inj, gas: Gas::build(&prop, pc, 4.), prop, pc, mdot: o + u, contour: ch.contour(), measured: n(19).unwrap(), basis: f[20].into() }
    }).collect()
}
impl Case {
    /// The efficiency the experimenters would have reported.
    pub fn predict(&self, t: &Tuning) -> (f64, Burning) {
        let b = burn_with(&self.inj, &self.prop, &self.gas, self.pc, self.mdot, &self.contour, t, false);
        let p = if self.basis.starts_with("static") {
            let z = self.contour.inlet().0 + 0.0254;
            b.pressure.iter().min_by(|a, c| (a.0 - z).abs().total_cmp(&(c.0 - z).abs())).unwrap().1 / self.pc
        } else { b.p0_ratio };
        (100. * b.efficiency[0] * p / b.p0_throat_ratio, b)
    }
}
fn main() {
    let all = cases();
    let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
    // Fit on firings where length or pressure was varied; the rest is held out. So are the runs at contraction 2: their pressure tap
    // reads up to 12% high by an amount that depends on where the propellant burned (Hersch and Rice), which would drive the fit.
    let held = |c: &Case| c.source == "19770012219" || c.name.contains("CR2") || c.name.contains("JP-10") || c.name.contains("LNG");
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
            let e: Vec<(&str, f64)> = all.par_iter().filter(|c| !held(c)).map(|c| (c.source.as_str(), (c.predict(&t).0 - c.measured) / (2. + 0.3 * (100. - c.measured).max(0.)))).collect();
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
        groups.entry(format!("{} {}{}", c.source, c.name.split(" L").next().unwrap(), if held(c) { " (held out)" } else { "" })).or_default().push(p - c.measured);
    }
    let line = |k: &str, e: &[f64]| println!("{k:60} n {:2} mean {:+5.1} rms {:4.1}", e.len(), e.iter().sum::<f64>() / e.len() as f64, rms(e));
    for (k, e) in &groups { line(k, e); }
    // By how complete the burning was, contraction-2 runs apart.
    for (name, lo, hi, out) in [("measured 90% and up, fitted", 90., 200., false), ("measured 90% and up, held out", 90., 200., true), ("measured 75 to 90%, fitted", 75., 90., false), ("measured below 75%, fitted", 0., 75., false)] {
        let e: Vec<f64> = all.iter().filter(|c| c.measured >= lo && c.measured < hi && held(c) == out && !c.name.contains("CR2")).map(|c| c.predict(&TUNED).0 - c.measured).collect();
        line(name, &e);
    }
    // How often the band holds the measurement, where burning is as complete as in an engine.
    for (name, out) in [("fitted", false), ("held out", true)] {
        let v: Vec<bool> = all.iter().filter(|c| c.measured >= 90. && held(c) == out && !c.name.contains("CR2")).map(|c| {
            let b = burn_with(&c.inj, &c.prop, &c.gas, c.pc, c.mdot, &c.contour, &TUNED, true);
            let scale = c.predict(&TUNED).0 / b.efficiency[0];
            // The measurements themselves are good to about 1%.
            c.measured > b.efficiency[1] * scale - 1. && c.measured < b.efficiency[2] * scale + 1.
        }).collect();
        println!("in band, {name}: {} of {}", v.iter().filter(|x| **x).count(), v.len());
    }
}
