//! Every saved run in the given folders, solved again by today's code at the same grids: central values then and now.
//! regress FOLDER.. [every=N]
use crucible::{assess::numbers, engine::*, spec::Spec};
use rayon::prelude::*;
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let every: usize = args.iter().find_map(|a| a.strip_prefix("every=")).map_or(1, |x| x.parse().unwrap());
    let mut files: Vec<_> = args.iter().filter(|a| !a.contains('=')).flat_map(|d| std::fs::read_dir(d).unwrap().map(|f| f.unwrap().path())).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
    files.sort();
    let rows: Vec<Option<[f64; 4]>> = files.par_iter().step_by(every).with_max_len(1).map(|f| {
        let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(f).unwrap()).ok()?;
        let spec: Spec = serde_json::from_value(v.get("spec")?.clone()).ok()?;
        let nr = v.get("cells_across")?.as_u64()? as usize;
        let was = |q: &str| v["bands"][q]["central"].as_f64().unwrap_or(f64::NAN);
        let burn = spec.burning_range()[0];
        let at = |nr| std::panic::catch_unwind(|| run(&spec.engine(), &Settings { nr, ..Default::default() }));
        let (Ok(a), Ok(b)) = (at(nr), at(nr / 2)) else { println!("{}: FAILED", spec.name); return None };
        let (x, y) = (numbers(&a, burn), numbers(&b, burn));
        let now = |q: usize| 2. * x[q] - y[q];
        let d = [100. * (now(0) / was("isp_vac") - 1.), 100. * (now(2) / was("thrust_vac") - 1.), 100. * (now(5) / was("cstar") - 1.), 100. * (a.layer.iter().map(|l| l.q).fold(0., f64::max) / v["peak_heat_flux"].as_f64()? - 1.)];
        println!("{:40} Isp {:7.2} was {:7.2} ({:+.2}%), thrust {:+.2}%, c* {:+.2}%, peak heat {:+.1}%, grid step {:+.2} s, settled {}", spec.name.chars().take(40).collect::<String>(), now(0), was("isp_vac"), d[0], d[1], d[2], d[3], x[0] - y[0], a.converged && b.converged);
        Some(d)
    }).collect();
    let ok: Vec<[f64; 4]> = rows.iter().flatten().copied().collect();
    for (q, name) in ["vacuum Isp", "thrust", "c*", "peak heat"].iter().enumerate() {
        let d: Vec<f64> = ok.iter().map(|x| x[q]).filter(|x| x.is_finite()).collect();
        println!("{name}: {} runs, mean change {:+.3}%, RMS {:.3}%, largest {:+.2}%", d.len(), d.iter().sum::<f64>() / d.len() as f64, (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt(), d.iter().copied().max_by(|a, b| a.abs().total_cmp(&b.abs())).unwrap_or(0.));
    }
    println!("{} of {} solved", ok.len(), rows.len());
}
