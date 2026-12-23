//! Hydrogen that enters between the outermost oxygen jets and the wall, treated as a cooling film with the program's own film law:
//! what it does to the skirt's heat in the two area ratio 1025 engines.
use crucible::{boundary::*, cooling::*, engine::*, spec::*};
use rayon::prelude::*;
fn main() {
    let read = |f: &str| std::fs::read_to_string(format!("docs/validation/{f}")).unwrap();
    for (dir, runs) in [("hydrogen_lox", [(569, 12.326, 3.89), (570, 12.645, 5.97), (577, 14.225, 4.47)]), ("hydrogen_gas", [(112, 2.482, 3.84), (115, 2.450, 5.49), (124, 2.492, 2.78)])] {
        let base: Spec = serde_json::from_str(&read(&format!("{dir}/engine.json"))).unwrap();
        let heat: Vec<Vec<f64>> = read(&format!("{dir}/heat_flux.csv")).lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(|x| x.parse().unwrap()).collect()).collect();
        for (id, p, of) in runs {
            let mut s = base.clone(); s.pressure_mpa = p;
            if let Feed::Burned { mixture_ratio, .. } = &mut s.feed { *mixture_ratio = of }
            let c = s.chamber().contour(); let rt = c.throat().1;
            let z = |a: f64| c.z[(0..c.z.len()).find(|k| c.z[*k] > 0. && (c.r[*k] / rt).powi(2) >= a).unwrap()];
            let m: Vec<(f64, f64)> = heat.iter().filter(|h| h[0] == id as f64).map(|h| (h[1], *h.last().unwrap())).collect();
            println!("{dir} {id}, O/F {of}: area ratios {:?}", m.iter().map(|m| m.0).collect::<Vec<_>>());
            let ox = if dir == "hydrogen_lox" { "O2(L)" } else { "O2" };
            let rows: Vec<String> = [("turbulent", Options::default()), ("laminar", Options { turbulent: false, ..Default::default() })].into_par_iter().flat_map(|(n, layer)| [0., 0.17, 0.23, 0.29].into_par_iter().map(move |f| (n, layer, f))).map(|(n, layer, f)| {
                let mut e = s.engine();
                let fixed = Cooling::Fixed { temperature_k: 450. };
                e.flows = vec![(ox.into(), of / (1. + of)), ("H2".into(), 1. / (1. + of))];
                e.cooling = Some(if f > 0. { Cooling::Film(Film { coolant: "H2".into(), fraction: f, inlet_temperature_k: Some(297.), slot: Place::Injector, velocity_ratio: 1., wall: Box::new(fixed) }) } else { fixed });
                let o = run(&e, &Settings { nr: 20, kinetics: false, layer, ..Default::default() });
                let q: Vec<(f64, f64)> = o.walls.as_ref().map(|w| w.sites.iter().map(|s| (s.z, s.q)).collect()).unwrap_or_default();
                let eff: Vec<(f64, f64)> = o.walls.as_ref().map(|w| w.sites.iter().map(|s| (s.z, s.film_effectiveness)).collect()).unwrap_or_default();
                let at = |t: &[(f64, f64)], y: f64| { let k = t.partition_point(|q| q.0 <= y).clamp(1, t.len() - 1); t[k - 1].1 + ((y - t[k - 1].0) / (t[k].0 - t[k - 1].0)).clamp(0., 1.) * (t[k].1 - t[k - 1].1) };
                if q.is_empty() { return format!("  {n} film {f}: {:?}", o.wall_trouble) }
                format!("  {n:9} rim {:2.0}% of H2: ours over measured {}   effectiveness {:.2} to {:.2}", 100. * f, m.iter().map(|(a, h)| format!("{:5.2}", at(&q, z(*a)) / 1e3 / h)).collect::<String>(), at(&eff, z(m[0].0)), at(&eff, z(m.last().unwrap().0)))
            }).collect();
            println!("{}", rows.join("\n"));
        }
    }
}
