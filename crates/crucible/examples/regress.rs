//! Every saved run in the given folders, of any family and of either file format, solved again by today's code at the same grids: central
//! values then and now. regress FOLDER.. [every=N]
use crucible::case::*;
use rayon::prelude::*;
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let every: usize = args.iter().find_map(|a| a.strip_prefix("every=")).map_or(1, |x| x.parse().unwrap());
    let mut files: Vec<_> = args.iter().filter(|a| !a.contains('=')).flat_map(|d| std::fs::read_dir(d).unwrap().map(|f| f.unwrap().path())).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
    files.sort();
    let rows: Vec<Option<Vec<(&str, f64)>>> = files.par_iter().step_by(every).with_max_len(1).map(|f| {
        let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(f).unwrap()).ok()?;
        let case: Case = serde_json::from_value(v.get("engine").or(v.get("spec"))?.clone()).ok()?;
        let assume: Assumptions = v.get("assume").and_then(|a| serde_json::from_value(a.clone()).ok()).unwrap_or_default();
        let nr = v.get("cells_across")?.as_u64()? as usize;
        let at = |nr| std::panic::catch_unwind(|| case.solve(&assume, &Solve { nr, ..Default::default() })).ok().filter(|a| a.converged);
        let (Some(a), Some(b)) = (at(nr), at(nr / 2)) else { println!("{:40} FAILED", case.name()); return None };
        // The value a grid without end would give, as an assessment takes it.
        let d: Vec<(&str, f64)> = QUANTITIES.iter().filter_map(|q| Some((q.name, 2. * a.numbers.get(q.key)? - b.numbers.get(q.key)?, v["bands"][q.key]["central"].as_f64()?))).map(|(n, now, was)| (n, 100. * (now / was - 1.))).collect();
        println!("{:40} {}", case.name().chars().take(40).collect::<String>(), d.iter().map(|(n, d)| format!("{n} {d:+.3}%")).collect::<Vec<_>>().join(", "));
        Some(d)
    }).collect();
    let ok: Vec<(&str, f64)> = rows.iter().flatten().flatten().copied().filter(|x| x.1.is_finite()).collect();
    for q in QUANTITIES {
        let d: Vec<f64> = ok.iter().filter(|x| x.0 == q.name).map(|x| x.1).collect();
        if d.is_empty() { continue }
        println!("{}: {} runs, mean change {:+.4}%, RMS {:.4}%, largest {:+.4}%", q.name, d.len(), d.iter().sum::<f64>() / d.len() as f64, (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt(), d.iter().copied().max_by(|a, b| a.abs().total_cmp(&b.abs())).unwrap());
    }
    println!("{} of {} solved", rows.iter().flatten().count(), rows.len());
}
