//! Batch b3_rust: the blind prediction of 27 engines. Rules: docs/validation/engine_db/predictions/b3_rust/RULES.md.
//! Usage: cargo run --release --example blind_b3 -- docs/validation/engine_db/engines.json > predictions.json
use crucible::{boundary::Options, contour::*, design::*, engine::*, equilibrium::Mixture, ledger::*, thermo::Supply, G0};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::f64::consts::PI;

const PA: f64 = 101_325.;
const Q: [&str; 11] = ["isp_vac_chamber", "isp_sl_chamber", "cstar", "isp_vac_engine", "isp_sl_engine", "thrust_vac_engine", "thrust_sl_engine", "mdot_engine", "thrust_vac_chamber", "thrust_sl_chamber", "mdot_chamber"];

/// Everything a member can change without a new flow solution.
#[derive(Clone, Copy)]
struct Book { burn: f64, turbine: f64, tx: f64, film: f64, s: f64, area: f64 }

fn numbers(o: &Outcome, b: &Book, p_c: f64) -> [f64; 11] {
    let burn = b.burn * (1. - b.film);
    let mdot = o.mdot / burn;
    // Sea level: full nozzle, or cut where the wall pressure falls to s times ambient.
    let f = &o.field;
    let stream = |i: usize| (0..f.nr).map(|j| { let c = &f.cells[i * f.nr + j]; let r = 0.5 * (f.rw[i] + f.rw[i + 1]) / f.nr as f64; (c[0] * c[1] * c[1] + c[3]) * PI * r * r * (2 * j + 1) as f64 }).sum::<f64>();
    let throat = (0..f.nz).min_by(|a, b| f.rw[*a].total_cmp(&f.rw[*b])).unwrap();
    let cut = (throat + 2..f.nz).find(|i| o.wall_p[*i].1 < b.s * PA);
    let f_sl = match cut {
        Some(i) => stream(i) * o.thrust_vac / stream(f.nz - 1) - PA * PI * (0.5 * (f.rw[i] + f.rw[i + 1])).powi(2),
        None => o.thrust_at(PA),
    };
    let (iv, is) = (o.thrust_vac / mdot / G0, f_sl / mdot / G0);
    let m_eng = mdot / (1. - b.turbine);
    let extra = b.turbine * m_eng * G0 * b.tx * iv;
    let (fv, fs) = (o.thrust_vac + extra, f_sl + extra);
    let a = b.area;
    [iv, is, p_c * o.throat_area / mdot, fv / m_eng / G0, fs / m_eng / G0, a * fv, a * fs, a * m_eng, a * o.thrust_vac, a * f_sl, a * mdot]
}

fn get<'a>(e: &'a Value, path: &str) -> Option<&'a Value> {
    let v = path.split('.').try_fold(e, |x, k| x.get(k))?.get("value")?;
    (!v.is_null()).then_some(v)
}
fn num(e: &Value, p: &str) -> Option<f64> { get(e, p)?.as_f64() }
fn txt(e: &Value, p: &str) -> String { get(e, p).and_then(|v| v.as_str()).unwrap_or("").to_string() }

struct Member { name: String, class: &'static str, lo: Option<Job>, hi: Option<Job>, book: Option<(Book, Book)> }
#[derive(Clone)]
struct Job { supply: Supply, p0: f64, chamber: Chamber, wall: f64, regen: bool, set: Settings, book: Book }
fn solve(j: &Job) -> Outcome { run(&Engine::chamber(j.supply.clone(), j.p0, &j.chamber, Some(j.wall), j.regen), &j.set) }

fn predict(e: &Value) -> Option<Value> {
    let id = e["id"].as_str()?;
    let (p_c, ratio, eps) = (num(e, "operating_point.chamber_pressure_mpa")? * 1e6, num(e, "operating_point.mixture_ratio")?, num(e, "geometry.expansion_ratio")?);
    let family = e["family"].as_str().unwrap_or("");
    let cycle = txt(e, "cycle.type");
    let (oxid, fuel_name) = (txt(e, "propellants.oxidizer"), txt(e, "propellants.fuel"));
    let ox = if oxid.starts_with("O2") { "O2(L)" } else { "N2O4(L)" };
    let fuel: Vec<(&str, f64)> = match fuel_name.as_str() {
        "H2" => vec![("H2(L)", 1.)],
        "CH4" | "LNG" => vec![("CH4(L)", 1.)],
        "RP-1" | "kerosene" => vec![("RP-1", 1.)],
        "Aerozine-50" => vec![("C2H8N2(L),UDMH", 0.5), ("N2H4(L)", 0.5)],
        "UH25" => vec![("C2H8N2(L),UDMH", 0.75), ("N2H4(L)", 0.25)],
        "MMH" => vec![("CH6N2(L)", 1.)],
        "UDMH" => vec![("C2H8N2(L),UDMH", 1.)],
        f => panic!("{id}: fuel {f}"),
    };
    let pumped = cycle != "pressure_fed";
    let staged = cycle.starts_with("staged");
    let open = cycle == "gas_generator" || cycle == "expander_bleed";
    // Rule 1: the throat.
    let printed = ["j2_sa208_504", "le8", "lm10mira_tca_ue2", "r4d_apollo_rcs", "rs25_block2a_npl", "f1"];
    let envelope = ["j2x_100pct_pl", "lr91_aj_5", "aj10_190_oms", "viking_4b", "rd_253"];
    let has_throat = num(e, "geometry.throat_diameter_m");
    let (d_t, d_lo, d_hi) = match has_throat {
        Some(d) if printed.contains(&id) => (d, 1., 1.),
        Some(d) if envelope.contains(&id) => (0.925 * d, 0.85 / 0.925, 1. / 0.925),
        Some(d) => (0.985 * d, 0.97 / 0.985, 1. / 0.985),
        None if pumped => (0.288, 0.090 / 0.288, 0.889 / 0.288),
        None => (0.097, 0.022 / 0.097, 0.217 / 0.097),
    };
    let cr = num(e, "geometry.contraction_ratio").unwrap_or_else(|| contraction(d_t));
    let l_star = match family { "lox_kerosene" => 1.14, "lox_methane" => 1.02, _ => 0.76 };
    let shape = |rt: f64, up: f64, len: f64| with_l_star(Chamber { rt, contraction: cr, expansion: eps, cylinder: 0., converge_deg: 30., r_corner: 1., r_up: up, r_down: 0.382, nozzle: rao_bell(eps, len) }, l_star);
    // Rule 7: the wall.
    let (wall, w_lo, w_hi, regen) = match txt(e, "geometry.chamber_cooling").as_str() { "regenerative" => (700., 400., 1000., true), "ablative" => (1900., 1500., 2300., false), _ => (700., 400., 1900., true) };
    // Rule 8 (b1 rule 4): mixture ratio of the chamber.
    let t_gg = if open { [900., 800., 1050.] } else { [900.; 3] };
    let r_gg = if !open || cycle == "expander_bleed" { [0.; 3] } else { t_gg.map(|t| generator_ratio(ox, &fuel, p_c, t)) };
    let chamber_ratio = |f: f64, r: f64| (ratio / (1. + ratio) - f * r / (1. + r)) / (1. / (1. + ratio) - f / (1. + r));
    let basis = txt(e, "operating_point.mixture_ratio_basis");
    let basis_printed = e["operating_point"]["mixture_ratio_basis"]["provenance"] == "printed";
    let on_chamber = basis == "thrust_chamber" && basis_printed;
    let f0 = if open { 0.025 } else { 0. };
    let of0 = if on_chamber { ratio } else { chamber_ratio(f0, r_gg[0]) };
    let tx = match txt(e, "cycle.turbine_exhaust").as_str() { "dumped_overboard" => [0.35, 0.2, 0.5], "into_nozzle_extension" => [0.6, 0.4, 0.8], _ => [0.5, 0.2, 0.8] };
    // Rule 6: the pressure station.
    let sup = propellants(ox, &fuel, of0);
    let g = { let c = Mixture::new(&sup).chamber(p_c, sup.h0); c.rho * c.a * c.a / c.p };
    let station = txt(e, "operating_point.pressure_station");
    let face = station == "injector_face";
    let p0 = if face { p_c * rayleigh(cr, g) } else { p_c };
    // Rule 10: burning. Rule 11: film.
    let gas_liquid = family == "lox_lh2" || staged || (family == "lox_methane" && cycle.starts_with("expander"));
    let (class, burn) = if gas_liquid { ("gas-liquid", [0.980, 0.978, 0.990]) } else if family == "storable" { ("liquid storable", [0.941, 0.877, 0.973]) } else { ("liquid LOX/hydrocarbon", [0.967, 0.939, 0.992]) };
    // `flight` as the second argument: the classes recalibrated on this very batch, for other engines (docs/validation/burning_classes/RULES.md).
    let (class, burn) = if std::env::args().nth(2).as_deref() != Some("flight") { (class, burn) } else if family == "storable" { ("storable", [0.964, 0.941, 0.984]) } else if family == "lox_lh2" { ("hydrogen", [0.981, 0.973, 0.989]) } else if gas_liquid { ("staged hydrocarbon", [0.956, 0.934, 0.978]) } else { ("liquid hydrocarbon", [0.923, 0.908, 0.951]) };
    let film_fuel = num(e, "geometry.film_cooling_fraction").unwrap_or(if txt(e, "geometry.chamber_cooling") == "film" { 0.10 } else { 0. });
    let film_loss = 0.5 * film_fuel / (1. + of0);
    let book = Book { burn: burn[0], turbine: f0, tx: tx[0], film: 0.5 * film_loss, s: 0.35, area: 1. };
    let set = Settings { nr: 16, aspect: 2., ..Default::default() };
    let len = num(e, "geometry.bell_length_fraction").unwrap_or(0.8);
    let base = Job { supply: sup, p0, chamber: shape(0.5 * d_t, 1.5, len), wall, regen, set, book };

    let with = |f: &dyn Fn(&mut Job)| { let mut j = base.clone(); f(&mut j); Some(j) };
    let books = |f: &dyn Fn(&mut Book, usize)| { let (mut a, mut b) = (book, book); f(&mut a, 0); f(&mut b, 1); Some((a, b)) };
    let mut m: Vec<Member> = vec![];
    let mut runs = |name: &str, class, lo, hi| m.push(Member { name: name.into(), class, lo, hi, book: None });
    runs("friction and heat", "model", with(&|j| j.set.layer = Options { eddy_scale: 0.8, ..Default::default() }), with(&|j| j.set.layer = Options { eddy_scale: 1.2, ..Default::default() }));
    runs("recombination rates", "model", with(&|j| j.set.rate_scale = 1. / 3.), with(&|j| j.set.rate_scale = 3.));
    runs("wall temperature", "input", with(&|j| j.wall = w_lo), with(&|j| j.wall = w_hi));
    runs("nozzle length", "input", with(&|j| j.chamber = shape(0.5 * d_t, 1.5, 0.6)), with(&|j| j.chamber = shape(0.5 * d_t, 1.5, 0.9)));
    runs("throat curvature", "input", with(&|j| j.chamber = shape(0.5 * d_t, 1.0, len)), with(&|j| j.chamber = shape(0.5 * d_t, 2.0, len)));
    if has_throat.is_none() {
        runs("engine size", "input", with(&|j| j.chamber = shape(0.5 * d_t * d_lo, 1.5, len)), with(&|j| j.chamber = shape(0.5 * d_t * d_hi, 1.5, len)));
    }
    if !face && station != "nozzle_stagnation" {
        runs("where pressure was measured", "input", with(&|j| j.p0 = p_c * rayleigh(cr, g)), None);
    }
    if open && !on_chamber {
        runs("turbine flow", "input", with(&|j| { j.book.turbine = 0.01; j.supply = propellants(ox, &fuel, chamber_ratio(0.01, r_gg[0])) }), with(&|j| { j.book.turbine = 0.04; j.supply = propellants(ox, &fuel, chamber_ratio(0.04, r_gg[0])) }));
        runs("turbine temperature", "input", with(&|j| j.supply = propellants(ox, &fuel, chamber_ratio(f0, r_gg[1]))), with(&|j| j.supply = propellants(ox, &fuel, chamber_ratio(f0, r_gg[2]))));
        if !(basis_printed && basis == "engine") {
            runs("whose mixture ratio", "input", with(&|j| j.supply = propellants(ox, &fuel, ratio)), None);
        }
    }
    if fuel_name == "RP-1" || fuel_name == "kerosene" {
        runs("kerosene composition", "input", with(&|j| j.supply = propellants(ox, &[("RP-1/alt", 1.)], of0)), if fuel_name == "kerosene" { with(&|j| j.supply = propellants(ox, &[("Jet-A(L)", 1.)], of0)) } else { None });
    }
    let other_p = match id { "j2_sa208_504" => [4.826e6, 0.], "h1b" => [4.364e6, 0.], "hm7b_rated" => [3.5e6, 0.], "rs27a" => [0.95 * p_c, 1.05 * p_c], _ => [0., 0.] };
    let at = |p: f64| if p > 0. { with(&|j| j.p0 = p * p0 / p_c) } else { None };
    if other_p[0] > 0. { runs("conflicting printed pressure", "input", at(other_p[0]), at(other_p[1])); }
    let mut arith = |name: &str, class, b| m.push(Member { name: name.into(), class, lo: None, hi: None, book: b });
    arith("incomplete burning", "model", books(&|b, k| b.burn = burn[1 + k]));
    if open && on_chamber { arith("turbine flow", "input", books(&|b, k| b.turbine = [0.01, 0.04][k])); }
    if open { arith("turbine exhaust thrust", "model", books(&|b, k| b.tx = tx[1 + k])); }
    if film_loss > 0. { arith("film cooling", "model", books(&|b, k| b.film = [film_loss, 0.][k])); }
    arith("separation pressure", "model", books(&|b, k| b.s = [0.25, 0.45][k]));
    if has_throat.is_some() && d_lo != 1. { arith("throat size", "input", books(&|b, k| b.area = [d_lo, d_hi][k].powi(2))); }

    // Run them all.
    let mut coarse = base.clone();
    coarse.set.nr = 8;
    let mut jobs: Vec<&Job> = vec![&base, &coarse];
    for x in &m { jobs.extend(x.lo.iter().chain(x.hi.iter())); }
    let outs: Vec<Outcome> = jobs.par_iter().map(|j| solve(j)).collect();
    let bad = outs.iter().filter(|o| !o.converged || !o.isp_vac.is_finite()).count();
    let mut it = outs.iter();
    let (c, half) = (it.next().unwrap(), it.next().unwrap());
    let (n16, n8) = (numbers(c, &book, p_c), numbers(half, &book, p_c));
    let mut bands: Vec<Band> = (0..11).map(|q| Band { central: n16[q] + (n16[q] - n8[q]), sources: vec![Source { name: "grid".into(), class: "grid".into(), low_end: -0.5 * (n16[q] - n8[q]).abs(), high_end: 0.5 * (n16[q] - n8[q]).abs() }] }).collect();
    for x in &m {
        // A member given at a different pressure keeps the spec's p_c in c* unless the pressure itself is what changes.
        let p_of = |j: &Job| if x.name == "conflicting printed pressure" { j.p0 * p_c / p0 } else { p_c };
        let ends: [Option<[f64; 11]>; 2] = match &x.book {
            Some((a, b)) => [Some(numbers(c, a, p_c)), Some(numbers(c, b, p_c))],
            None => [x.lo.as_ref().map(|j| numbers(it.next().unwrap(), &j.book, p_of(j))), x.hi.as_ref().map(|j| numbers(it.next().unwrap(), &j.book, p_of(j)))],
        };
        for q in 0..11 {
            let d = |k: usize| ends[k].map_or(0., |v| v[q] - n16[q]);
            bands[q].sources.push(Source { name: x.name.clone(), class: x.class.into(), low_end: d(0), high_end: d(1) });
        }
    }
    let secondary = ["lm_descent_engine", "aj10_190_oms", "viking_4b", "rs27a", "lr87_aj_5", "lr91_aj_5", "hm7b_rated", "aestus_eps", "rd_253"];
    let sep = o_separated(c, book.s);
    let quantities: serde_json::Map<String, Value> = (0..11).filter(|q| *q < 5 || has_throat.is_some()).map(|q| (Q[q].into(), json!({ "central": bands[q].central, "lo": bands[q].lo(), "hi": bands[q].hi(), "rss": bands[q].rss(), "sources": bands[q].sources }))).collect();
    let b = &bands[3];
    eprintln!("{id:38} {:6.1} s  [{:6.1}, {:6.1}]  +-{:.1}%  runs {} unconverged {bad}{}", b.central, b.lo(), b.hi(), 50. * (b.hi() - b.lo()) / b.central, outs.len(), if sep { "  separated at sea level" } else { "" });
    Some(json!({ "id": id, "group": if secondary.contains(&id) { "S" } else { "P" }, "class": class, "chamber_mixture_ratio": of0, "throat_diameter_m": d_t, "contraction": cr, "bell_length": len, "p0_pa": p0, "separated_at_sea_level": sep, "unconverged_runs": bad, "ledger": c.ledger, "kinetic_factor": c.kinetic_factor, "ideal_isp": c.ideal_isp, "quantities": quantities }))
}
fn o_separated(o: &Outcome, s: f64) -> bool { o.wall_p.last().unwrap().1 < s * PA }

fn main() {
    let path = std::env::args().nth(1).expect("engines.json");
    let d: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let list = d.get("engines").unwrap_or(&d).as_array().unwrap().clone();
    let only: Vec<String> = std::env::args().skip(2).collect();
    let out: Vec<Value> = list.par_iter().filter(|e| only.is_empty() || only.iter().any(|o| e["id"] == o.as_str())).filter_map(predict).collect();
    println!("{}", serde_json::to_string_pretty(&json!({ "batch": "b3_rust", "specs": path, "engines": out })).unwrap());
}
