//! Not blind: the opened engine set with this injector model in place of the fixed burning efficiencies of batch b3_rust.
//! Nothing in the model was fitted to these engines. Usage: cargo run --release --example injector_engines
use crucible::{contour::*, design::*, injector::*};
use serde_json::Value;

fn main() {
    let all: Value = serde_json::from_str(&std::fs::read_to_string("docs/validation/engine_db/engines.json").unwrap()).unwrap();
    let list = all["engines"].as_array().or(all.as_array()).unwrap().clone();
    let score = std::fs::read_to_string("docs/validation/engine_db/sealed/score_2026-12-21.txt").unwrap();
    // The first Isp block of the file is batch b3_rust.
    let block: Vec<&str> = score.lines().skip_while(|l| !l.contains("b3_rust")).skip_while(|l| !l.contains("isp_vacuum_s")).skip(1).take(24).collect();
    let (mut before, mut after) = (vec![], vec![]);
    println!("{:38} {:14} {:>5} {:>7} {:>7} {:>22}  {:>6} {:>6}", "engine", "element", "count", "fixed", "model", "band", "before", "after");
    for line in block {
        let f: Vec<&str> = line.split_whitespace().collect();
        let old: f64 = f.iter().rev().find(|w| w.ends_with('%')).unwrap().trim_end_matches('%').parse().unwrap();
        let e = list.iter().find(|e| e["id"] == f[0]).unwrap();
        let get = |a: &str, b: &str| e[a][b]["value"].clone();
        let (pc, of, eps) = (get("operating_point", "chamber_pressure_mpa").as_f64().unwrap() * 1e6, get("operating_point", "mixture_ratio").as_f64().unwrap(), get("geometry", "expansion_ratio").as_f64().unwrap());
        let family = e["family"].as_str().unwrap();
        let cycle = get("cycle", "type").as_str().unwrap_or("").to_string();
        let ox = if get("propellants", "oxidizer").as_str().unwrap().starts_with("O2") { "O2(L)" } else { "N2O4(L)" };
        let fuel: Vec<(&str, f64)> = match get("propellants", "fuel").as_str().unwrap() {
            "H2" => vec![("H2(L)", 1.)],
            "CH4" | "LNG" => vec![("CH4(L)", 1.)],
            "RP-1" | "kerosene" => vec![("RP-1", 1.)],
            "Aerozine-50" => vec![("C2H8N2(L),UDMH", 0.5), ("N2H4(L)", 0.5)],
            "UH25" => vec![("C2H8N2(L),UDMH", 0.75), ("N2H4(L)", 0.25)],
            "MMH" => vec![("CH6N2(L)", 1.)],
            _ => vec![("C2H8N2(L),UDMH", 1.)],
        };
        let hydrogen = fuel[0].0 == "H2(L)";
        let gas = if hydrogen { GasSide::Fuel } else if cycle.contains("ox_rich") || cycle.contains("oxidizer_rich") { GasSide::Oxidizer } else { GasSide::None };
        let printed = e["injector"]["type"]["value"].as_str().unwrap_or("");
        let element = match printed {
            "coaxial_shear" => Element::ShearCoax,
            "coaxial_swirl" => Element::SwirlCoax,
            "like_doublet" => Element::LikeDoublet,
            "unlike_doublet" => Element::UnlikeDoublet,
            "triplet" => Element::Triplet,
            "pintle" => Element::Pintle,
            // Not printed: coaxial for a gas, like doublets otherwise.
            _ => if gas != GasSide::None { Element::ShearCoax } else { Element::LikeDoublet },
        };
        let mut inj = Injector::new(element, gas);
        inj.elements = e["injector"]["element_count"]["value"].as_f64().map(|n| n as usize);
        let dt = get("geometry", "throat_diameter_m").as_f64().unwrap_or(if cycle == "pressure_fed" { 0.097 } else { 0.288 });
        let cr = get("geometry", "contraction_ratio").as_f64().unwrap_or_else(|| contraction(dt));
        let l_star = match family { "lox_kerosene" => 1.14, "lox_methane" => 1.02, _ => 0.76 };
        let c = with_l_star(Chamber { rt: dt / 2., contraction: cr, expansion: eps, cylinder: 0., converge_deg: 30., r_corner: 1., r_up: 1., r_down: 0.382, nozzle: rao_bell(eps, 0.8) }, l_star).contour();
        let mdot = pc * std::f64::consts::FRAC_PI_4 * dt * dt / if hydrogen { 2330. } else { 1760. };
        let b = burn(&inj, &Propellants::new(ox, &fuel, of), pc, mdot, &c, eps);
        let fixed = if hydrogen { 0.980 } else if family == "storable" { 0.941 } else { 0.967 };
        let new = ((1. + old / 100.) * b.isp_efficiency[0] / fixed - 1.) * 100.;
        println!("{:38} {:14} {:5} {fixed:7.3} {:7.3} {:>22}  {old:+6.2} {new:+6.2}", f[0], format!("{element:?}{}", if printed.is_empty() { " ?" } else { "" }), b.elements, b.isp_efficiency[0], format!("[{:.3}, {:.3}]", b.isp_efficiency[1], b.isp_efficiency[2]));
        before.push(old);
        after.push(new);
    }
    for (n, v) in [("before", &before), ("after", &after)] {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        println!("{n}: mean {m:+.2}%  RMS {:.2}%", (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt());
    }
}
