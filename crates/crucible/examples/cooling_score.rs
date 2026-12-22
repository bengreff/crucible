//! Compares the committed cooling predictions with the measurements: `cargo run --release --example cooling_score`.
//! Writes docs/validation/cooling/score.json.
use serde_json::{json, Value};

fn read(p: &str) -> Value { serde_json::from_str(&std::fs::read_to_string(format!("{}/../../docs/validation/cooling/{p}", env!("CARGO_MANIFEST_DIR"))).unwrap()).unwrap() }
fn f(v: &Value) -> f64 { v.as_f64().unwrap() }
/// Prints every comparison and returns the summary: count, how many inside the band, mean and RMS of (predicted - measured).
fn tally(name: &str, unit: &str, rows: &[(String, f64, f64, f64)]) -> Value {
    println!("\n{name} [{unit}]");
    for (w, p, b, m) in rows { println!("  {w:38} predicted {p:8.2} +-{b:6.2}  measured {m:8.2}  {}", if (p - m).abs() <= *b { "" } else { "OUTSIDE" }) }
    let n = rows.len() as f64;
    let (mean, rms, inside) = (rows.iter().map(|r| r.1 - r.3).sum::<f64>() / n, (rows.iter().map(|r| (r.1 - r.3).powi(2)).sum::<f64>() / n).sqrt(), rows.iter().filter(|r| (r.1 - r.3).abs() <= r.2).count());
    println!("  {inside} of {n} inside the band; mean error {mean:+.2}, RMS {rms:.2}");
    json!({"what": name, "unit": unit, "points": n, "inside_band": inside, "mean_error": (mean * 1e3).round() / 1e3, "rms_error": (rms * 1e3).round() / 1e3})
}
fn main() {
    let mut out = vec![];
    let (p, o) = (read("plug_nozzle/prediction.json"), read("plug_nozzle/outcome.json"));
    // Committed values at the three predicted flows of a configuration, taken along straight lines to the flow that was measured.
    let at = |c: &str, flow: f64, key: &str| -> (f64, f64) {
        let mut v: Vec<(f64, f64, f64)> = p["predictions"].as_array().unwrap().iter().filter(|q| q["configuration"] == c).map(|q| (f(&q["flow_kg_s"]), f(&q["throat"][key][0]), f(&q["throat"][key][1]))).collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        if v.len() == 1 { return (v[0].1, v[0].2) }
        let i = v.partition_point(|q| q.0 < flow - 1e-9).clamp(1, v.len() - 1);
        let s = (flow - v[i - 1].0) / (v[i].0 - v[i - 1].0);
        (v[i - 1].1 + s * (v[i].1 - v[i - 1].1), v[i - 1].2 + s.clamp(0., 1.) * (v[i].2 - v[i - 1].2))
    };
    let (mut rib, mut back) = (vec![], vec![]);
    for r in o["thermocouples"]["rows"].as_array().unwrap() {
        let (c, flow) = (r[0].as_str().unwrap(), f(&r[1]));
        let t: Vec<f64> = r[3].as_array().unwrap().iter().map(f).collect();
        let mean = t.iter().sum::<f64>() / t.len() as f64;
        if let Some(d) = r[2].as_f64() {
            // Straight through the solid wall, then the rib's own exponential fall toward the coolant.
            let (hot, a, b, tc) = (at(c, flow, "hot_wall_mean_k"), at(c, flow, "rib_at_0.89mm_k"), at(c, flow, "rib_at_1.78mm_k"), at(c, flow, "coolant_k").0);
            let s = if d < 0.89 { d / 0.89 } else { (d - 0.89) / 0.89 };
            let q = if d < 0.89 { (hot.0 + s * (a.0 - hot.0), hot.1 + s * (a.1 - hot.1)) } else { (tc + (a.0 - tc) * ((b.0 - tc) / (a.0 - tc)).powf(s), a.1 + s * (b.1 - a.1)) };
            rib.push((format!("configuration {c}, {flow} kg/s, {d} mm deep"), q.0, q.1, mean));
        } else { let q = at(c, flow, "backside_k"); back.push((format!("configuration {c}, {flow} kg/s, outside"), q.0, q.1, mean)) }
    }
    out.push(tally("Plug nozzle: temperatures inside the wall at the throat", "K", &rib));
    out.push(tally("Plug nozzle: outside of the wall, configurations 1 and 2", "K", &back.iter().filter(|r| !r.0.contains("configuration 3")).cloned().collect::<Vec<_>>()));
    out.push(tally("Plug nozzle: outside of the wall, configuration 3 (tall narrow channels)", "K", &back.iter().filter(|r| r.0.contains("configuration 3")).cloned().collect::<Vec<_>>()));
    let dp: Vec<_> = o["pressure_drop"]["rows"].as_array().unwrap().iter().map(|r| { let q = at(r[0].as_str().unwrap(), f(&r[1]), "pressure_drop_mpa"); (format!("configuration {}, {} kg/s", r[0].as_str().unwrap(), r[1]), q.0, q.1, f(&r[2])) }).collect();
    out.push(tally("Plug nozzle: pressure drop (measured with manifolds, inlet pressure unknown)", "MPa", &dp));

    let (p, o) = (read("tube_chamber/prediction.json"), read("tube_chamber/outcome.json"));
    let run = |r: &Value| p["predictions"].as_array().unwrap().iter().find(|q| f(&q["run"]) == f(r)).unwrap().clone();
    let station = |r: &Value, z: &Value, key: &str| { let q = run(r); let s = q["stations"].as_array().unwrap().iter().find(|s| (f(&s["z_mm"]) - f(z)).abs() < 0.1).unwrap().clone(); (f(&s[key][0]), f(&s[key][1])) };
    let rows = |k: &str| o[k]["rows"].as_array().unwrap().clone();
    out.push(tally("Tube chamber: hot-side wall temperature", "K", &rows("wall_k").iter().map(|r| { let q = station(&r[0], &r[1], "wall_k"); (format!("run {}, {} mm", r[0], r[1]), q.0, q.1, 0.5 * (f(&r[2]) + f(&r[3]))) }).collect::<Vec<_>>()));
    out.push(tally("Tube chamber: coolant static pressure", "MPa", &rows("coolant_mpa").iter().map(|r| { let q = station(&r[0], &r[1], "coolant_mpa"); (format!("run {}, {} mm", r[0], r[1]), q.0, q.1, f(&r[2])) }).collect::<Vec<_>>()));
    out.push(tally("Tube chamber: coolant temperature rise", "K", &rows("outlet_k").iter().map(|r| { let q = run(&r[0]); (format!("run {}", r[0]), f(&q["coolant_rise_k"][0]), f(&q["coolant_rise_k"][1]), f(&r[2]) - f(&r[1])) }).collect::<Vec<_>>()));
    std::fs::write(format!("{}/../../docs/validation/cooling/score.json", env!("CARGO_MANIFEST_DIR")), serde_json::to_string_pretty(&out).unwrap() + "\n").unwrap();
}
