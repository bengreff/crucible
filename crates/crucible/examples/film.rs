//! film ENGINE.json...: share of the ideal Isp left after burning (central, low, high) and what the cooling film takes up.
use crucible::spec::Spec;
fn main() {
    for f in std::env::args().skip(1) {
        let s: Spec = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        let b = s.burn().unwrap();
        let [c, lo, hi] = s.burning_range();
        let film: Vec<String> = b.tubes.iter().filter(|t| t.film).map(|t| format!("{:.4},{:.4}", t.mass, t.ratio)).collect();
        println!("{},{c:.5},{lo:.5},{hi:.5},{}", s.name, film.join(","));
    }
}
