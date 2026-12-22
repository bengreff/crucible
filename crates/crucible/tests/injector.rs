use crucible::{contour::*, design, injector::*};

fn chamber(rt: f64, contraction: f64, length: f64) -> Contour {
    Chamber { rt, contraction, expansion: 4., cylinder: length / rt, converge_deg: 30., r_corner: 0.5, r_up: 1., r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } }.contour()
}
fn kerosene() -> Propellants { Propellants::new("O2(L)", &[("RP-1", 1.)], 2.5) }
fn methane() -> Propellants { Propellants::new("O2(L)", &[("CH4", 1.)], 3.4) }
/// Flow through a 5 cm throat at 6 MPa, near enough.
const FLOW: f64 = 6e6 * 0.00196 / 1780.;

#[test]
fn longer_chambers_burn_more() {
    let e: Vec<Burning> = [0.05, 0.15, 0.4].iter().map(|l| burn(&Injector::new(Element::LikeDoublet, GasSide::None), &kerosene(), 6e6, FLOW, &chamber(0.025, 3., *l), 20.)).collect();
    assert!(e[0].unburned_liquid > e[1].unburned_liquid && e[1].unburned_liquid > e[2].unburned_liquid);
    assert!(e[0].efficiency[0] < e[1].efficiency[0] && e[1].efficiency[0] < e[2].efficiency[0]);
}
#[test]
fn tiny_drops_well_mixed_burn_completely() {
    let mut i = Injector::new(Element::LikeDoublet, GasSide::None);
    i.mixing = Some(0.995);
    let t = Tuning { impinging: 0.02, ..TUNED };
    let p = kerosene();
    let b = burn_with(&i, &p, &Gas::build(&p, 6e6, 20.), 6e6, FLOW, &chamber(0.025, 3., 0.3), &t, true);
    assert!(b.unburned_liquid < 1e-3, "{}", b.unburned_liquid);
    assert!(b.efficiency[0] > 0.995 && b.efficiency[0] <= 1.);
    // Burned early and completely, the pressure loss is Rayleigh's for heat added in a straight duct.
    let gamma = 1.15;
    assert!((b.p0_throat_ratio - design::rayleigh(3., gamma)).abs() < 0.01, "{} {}", b.p0_throat_ratio, design::rayleigh(3., gamma));
}
#[test]
fn release_and_tubes_conserve_mass() {
    let mut i = Injector::new(Element::ShearCoax, GasSide::Fuel);
    i.film = 0.1;
    let p = methane();
    let b = burn(&i, &p, 6e6, FLOW, &chamber(0.025, 3., 0.25), 20.);
    assert!(b.release.windows(2).all(|w| w[1].1 >= w[0].1 - 1e-9 && w[1].0 > w[0].0));
    assert!((b.release.last().unwrap().1 + b.unburned_liquid - 1.).abs() < 1e-9);
    let (m, o) = b.tubes.iter().fold((0., 0.), |a, t| (a.0 + t.mass, a.1 + t.mass * t.ratio / (1. + t.ratio)));
    assert!((m - 1.).abs() < 1e-3 && (o - 3.4 / 4.4).abs() < 2e-3, "{m} {o}");
    let film = b.tubes.last().unwrap();
    assert!(film.film && film.ratio < 3.4 && (film.radius - 1.).abs() < 1e-3);
}
#[test]
fn film_costs_performance() {
    let e = |film: f64| { let mut i = Injector::new(Element::Triplet, GasSide::None); i.film = film; burn(&i, &kerosene(), 6e6, FLOW, &chamber(0.025, 3., 0.3), 20.).isp_efficiency[0] };
    assert!(e(0.) > e(0.1) && e(0.1) > e(0.25));
}
/// Every element with several propellants, from kind and flow alone, at thruster and at booster size.
#[test]
fn defaults_work_everywhere() {
    let liquids = [("O2(L)", "RP-1", 2.5), ("O2(L)", "CH4(L)", 3.4), ("O2(L)", "H2(L)", 6.), ("N2O4(L)", "CH6N2(L)", 1.9), ("O2(L)", "C2H5OH(L)", 1.5), ("H2O2(L)", "RP-1", 7.)];
    for element in [Element::ShearCoax, Element::SwirlCoax, Element::LikeDoublet, Element::UnlikeDoublet, Element::Triplet, Element::Pintle] {
        for (rt, pc) in [(0.008, 0.7e6), (0.12, 10e6)] {
            for (ox, fuel, of) in liquids {
                let p = Propellants::new(ox, &[(fuel, 1.)], of);
                let mdot = pc * 3.14 * rt * rt / 1750.;
                let b = burn(&Injector::new(element, GasSide::None), &p, pc, mdot, &chamber(rt, design::contraction(2. * rt), 0.25), 30.);
                let e = b.efficiency;
                assert!(e.iter().all(|v| v.is_finite()) && e[1] <= e[0] && e[0] <= e[2] && e[2] <= 1. && e[0] > 0.4, "{element:?} {ox} {fuel} {pc} {e:?}");
                assert!(b.sprays.iter().all(|s| s.median_um > 1. && s.median_um < 3000.), "{element:?} {fuel} {:?}", b.sprays);
            }
        }
    }
}
#[test]
fn reads_and_writes_json_with_defaults() {
    let i: Injector = serde_json::from_str(r#"{"element":"shear_coax","gas":"fuel"}"#).unwrap();
    assert_eq!(i, Injector::new(Element::ShearCoax, GasSide::Fuel));
    assert_eq!(serde_json::from_str::<Injector>(&serde_json::to_string(&i).unwrap()).unwrap(), i);
    assert!(serde_json::from_str::<Injector>(r#"{"element":"pintle","typo":1}"#).is_err());
}
/// Full-size firings (NTRS 19800004908, 19750010243): triplets 99 to 100%, parallel like doublets 93 to 96%.
#[test]
fn full_size_injectors_match_firings() {
    let c = chamber(0.03302, (5.39f64 / 2.60).powi(2), 0.30);
    let at = |element, ho, hf| { let mut i = Injector::new(element, GasSide::None); (i.elements, i.hole_oxidizer_mm, i.hole_fuel_mm, i.oxidizer_k) = (Some(37), Some(ho), Some(hf), Some(95.)); burn(&i, &Propellants::new("O2(L)", &[("RP-1", 1.)], 2.7), 4.137e6, 7.95, &c, 4.).efficiency[0] };
    let (triplet, doublet) = (at(Element::Triplet, 1.55, 1.40), at(Element::LikeDoublet, 1.57, 1.02));
    assert!((triplet - 0.995).abs() < 0.015, "{triplet}");
    assert!((doublet - 0.935).abs() < 0.03, "{doublet}");
}
#[test]
fn fast_enough() {
    // The best of several tries: a busy machine slows some of them, never speeds one up.
    let one = || { let t = std::time::Instant::now(); burn(&Injector::new(Element::LikeDoublet, GasSide::None), &kerosene(), 6e6, FLOW, &chamber(0.025, 3., 0.3), 20.); t.elapsed().as_secs_f64() };
    let best = (0..8).map(|_| one()).fold(f64::MAX, f64::min);
    assert!(best < if cfg!(debug_assertions) { 3. } else { 0.1 }, "{best} s");
}
