//! The equilibrium solver and ideal rocket against NASA CEA (data/reference/cea_ideal.csv), and against themselves.
use crucible::{equilibrium::Mixture, rocket1d::ideal, thermo::*};

fn supply_for(ox: &str, fuel: &str, of: f64) -> Supply {
    // RocketCEA's cards carry slightly different enthalpies from NASA's own table; use the cards' values [cal/mol] here.
    let s = |n: &str, y: f64| {
        let card = match n { "O2(L)" => -3102., "H2(L)" => -2154., "CH4(L)" => -21390., "N2O4(L)" => -4676., "CH6N2(L)" => 12900.,
            "C2H8N2(L),UDMH" => 48900. / 4.184, // no formula on this card, so CEA uses its own table
            "N2H4(L)" => 12100., "RP-1/alt" => -5430., _ => panic!() };
        let r = library().reactants.iter().find(|x| x.name == n).unwrap();
        Stream { name: n.into(), mass_fraction: y, extra_enthalpy: (card * 4.184 - r.hf) / (r.mw * 1e-3) }
    };
    let o = match ox { "LOX" => "O2(L)", "N2O4" => "N2O4(L)", _ => panic!() };
    let mut v = vec![s(o, of)];
    match fuel {
        "LH2" => v.push(s("H2(L)", 1.)),
        "CH4" => v.push(s("CH4(L)", 1.)),
        "RP1" => v.push(s("RP-1/alt", 1.)),
        "MMH" => v.push(s("CH6N2(L)", 1.)),
        "UDMH" => v.push(s("C2H8N2(L),UDMH", 1.)),
        "A50" => { v.push(s("C2H8N2(L),UDMH", 0.5)); v.push(s("N2H4(L)", 0.5)); }
        _ => panic!(),
    }
    supply(&v)
}

#[test]
fn matches_nasa_cea() {
    let csv = include_str!("../../../data/reference/cea_ideal.csv");
    let mut worst = [0f64; 5];
    let mut at = vec![String::new(); 5];
    let mut by_fuel = std::collections::BTreeMap::<String, [f64; 5]>::new();
    for l in csv.lines().skip(1) {
        let f: Vec<&str> = l.split(',').collect();
        let x: Vec<f64> = f[2..].iter().map(|s| s.parse().unwrap()).collect();
        let sup = supply_for(f[0], f[1], x[0]);
        let gas = Mixture::new(&sup);
        let eq = ideal(&gas, x[1], sup.h0, x[2], false);
        let fz = ideal(&gas, x[1], sup.h0, x[2], true);
        let ours = [eq.chamber.t / x[3], eq.cstar / x[4], eq.isp_vac / x[5], fz.isp_vac / x[6], 1e3 / eq.chamber.n_tot / x[8]];
        for (k, o) in ours.iter().enumerate() {
            let b = &mut by_fuel.entry(f[1].into()).or_default()[k];
            if (o - 1.).abs() > b.abs() { *b = o - 1. }
            if (o - 1.).abs() > worst[k].abs() { worst[k] = o - 1.; at[k] = l.into(); }
        }
    }
    for (n, w) in &by_fuel { println!("  {n:10} worst c* {:+.4}%  Isp {:+.4}%  T {:+.4}%", 100. * w[1], 100. * w[2], 100. * w[0]); }
    for (k, n) in ["chamber T", "c*", "Isp vac equilibrium", "Isp vac frozen from throat", "molar mass"].iter().enumerate() {
        println!("{n:28} worst {:+.4}%  at {}", 100. * worst[k], at[k]);
    }
    assert!(worst.iter().all(|w| w.abs() < 5e-5));
}

/// The analytic derivatives (heat capacity, sound speed) against finite differences of the solver itself.
#[test]
fn derivatives_are_exact() {
    for (o, f, of) in [("LOX", "LH2", 6.), ("LOX", "RP1", 2.4), ("N2O4", "MMH", 2.)] {
        let sup = supply_for(o, f, of);
        let gas = Mixture::new(&sup);
        for (t, rho) in [(3400., 5.), (2500., 0.3), (1500., 0.02), (700., 0.001)] {
            let s = gas.at(t, rho, None);
            let d = 1e-4;
            let (hi, lo) = (gas.at(t * (1. + d), rho, Some(&s.pi)), gas.at(t * (1. - d), rho, Some(&s.pi)));
            let cv = (hi.e - lo.e) / (2. * d * t);
            let (ph, pl) = (gas.at_p(s.p * (1. + d), s.s, false, &s), gas.at_p(s.p * (1. - d), s.s, false, &s));
            let a = ((ph.p - pl.p) / (ph.rho - pl.rho)).sqrt();
            println!("{o}/{f} T {t} rho {rho}: cv {:.3e}  a {:.3e}", cv / s.cv - 1., a / s.a - 1.);
            assert!((cv / s.cv - 1.).abs() < 1e-5 && (a / s.a - 1.).abs() < 1e-5);
        }
    }
}

/// Fuel-rich exhaust in a nozzle of area ratio 1000 falls to 125 K. The gas model must get there, and smoothly past the end of its data.
#[test]
fn exhaust_far_below_the_data() {
    use crucible::{equilibrium::Mixture, thermo::{supply, Stream}};
    let s = |n: &str, y: f64| Stream { name: n.into(), mass_fraction: y, extra_enthalpy: 0. };
    let m = Mixture::new(&supply(&[s("O2", 2.85 / 3.85), s("H2", 1. / 3.85)]));
    let cold = m.at(125., 2.2e-5, None);
    assert!(cold.p > 0. && cold.a > 0. && cold.cv > 0.);
    let (a, b) = (m.at(199.999, 1e-4, None), m.at(200.001, 1e-4, None));
    assert!((a.h - b.h).abs() < 50. && (a.s / b.s - 1.).abs() < 1e-5 && (a.cp / b.cp - 1.).abs() < 1e-3, "{} {} | {} {}", a.h, b.h, a.cp, b.cp);
}

/// The propellants beyond the main table, each with NASA's own enthalpy: ammonia, the lighter and heavier hydrocarbons, alcohols, acid.
#[test]
fn more_propellants_match_nasa_cea() {
    let mut worst = 0f64;
    for l in include_str!("../../../data/reference/cea_more.csv").lines().skip(1) {
        let f: Vec<&str> = l.split(';').collect();
        let x: Vec<f64> = f[2..].iter().map(|s| s.parse().unwrap()).collect();
        let sup = biprop(f[0], f[1], x[0]);
        let gas = Mixture::new(&sup);
        let (eq, fz) = (ideal(&gas, 1e6 * x[1], sup.h0, x[2], false), ideal(&gas, 1e6 * x[1], sup.h0, x[2], true));
        let off = [eq.chamber.t / x[3] - 1., eq.cstar / x[4] - 1., eq.isp_vac / x[5] - 1., fz.isp_vac / x[6] - 1.];
        println!("{:10} {:18} T {:+.4}%  c* {:+.4}%  Isp {:+.4}%  frozen {:+.4}%", f[0], f[1], 100. * off[0], 100. * off[1], 100. * off[2], 100. * off[3]);
        worst = off.iter().fold(worst, |w, o| w.max(o.abs()));
    }
    assert!(worst < 2e-4, "{worst}");
}
