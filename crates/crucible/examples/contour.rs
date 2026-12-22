//! contour ENGINE.json [...]: the metal wall as JSON, {file name: [[z in m, area over throat area], ...]}.
use crucible::spec::Spec;
fn main() {
    let all: std::collections::BTreeMap<String, Vec<[f64; 2]>> = std::env::args().skip(1).map(|f| {
        let s: Spec = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        let c = s.chamber().contour();
        let (z0, z1, rt) = (c.inlet().0, c.exit().0, c.throat().1);
        (std::path::Path::new(&f).file_stem().unwrap().to_string_lossy().into(), (0..=2000).map(|k| z0 + (z1 - z0) * k as f64 / 2000.).map(|z| [z, (c.radius(z) / rt).powi(2)]).collect())
    }).collect();
    println!("{}", serde_json::to_string(&all).unwrap());
}
