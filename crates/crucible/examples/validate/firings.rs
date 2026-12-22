//! Research firings with a described injector (data/calibration/injector_firings.csv), and the c* efficiency the experimenters would have reported.
use crucible::{contour::*, injector::*};

pub struct Firing { pub name: String, pub source: String, pub inj: Injector, pub prop: Propellants, pub gas: Gas, pub pc: f64, pub mdot: f64, pub contour: Contour, pub measured: f64, pub basis: String }
pub fn firings() -> Vec<Firing> {
    let t = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../data/calibration/injector_firings.csv")).unwrap();
    t.lines().skip(1).map(|l| {
        // Fields hold no commas except in one propellant name, which is not used here.
        let f: Vec<&str> = l.split(',').collect();
        let n = |k: usize| f[k].parse::<f64>().ok();
        let element: Element = serde_json::from_str(&format!("\"{}\"", f[2])).unwrap();
        let gas: GasSide = serde_json::from_str(&format!("\"{}\"", f[3])).unwrap();
        let (o, u) = (n(8).unwrap(), n(9).unwrap());
        let fuel: &[(&str, f64)] = if f[5] == "A-50" { &[("N2H4(L)", 0.5), ("C2H8N2(L),UDMH", 0.5)] } else { &[(f[5], 1.)] };
        let mut prop = Propellants::new(f[4], fuel, o / u);
        if !f[6].is_empty() { prop.liquid_fuel = Liquid::named(f[6]); }
        if f[5] == "CH4" { prop.liquid_fuel = Liquid::named("CH4(L)"); }
        if f[5] == "H2" { prop.liquid_fuel = Liquid::named("H2(L)"); }
        let (rc, rt) = (n(12).unwrap() * 0.0127, n(13).unwrap() * 0.0127);
        let mut ch = Chamber { rt, contraction: (rc / rt).powi(2), expansion: 4., cylinder: 0., converge_deg: 30., r_corner: 0.5, r_up: 1., r_down: 0.4, nozzle: Nozzle::Cone { half_deg: 15. } };
        let len = n(10).unwrap() * 0.0254 / rt;
        if let Some(a) = f[11].strip_prefix("cylinder ") { ch.converge_deg = a.parse().unwrap(); }
        ch.cylinder = if f[11].starts_with("cylinder") { len } else { (len + ch.contour().inlet().0 / rt).max(0.1) };
        let mut inj = Injector::new(element, gas);
        inj.elements = Some(n(14).unwrap() as usize);
        // Only this report gives its pressure drop instead of its holes: 30 psi at 105.
        if f[0] == "19770012219" { (inj.drop_oxidizer, inj.drop_fuel) = (0.286, 0.286); }
        (inj.hole_oxidizer_mm, inj.hole_fuel_mm, inj.oxidizer_k, inj.fuel_k) = (n(15), n(16), n(17), n(18));
        // Clark, Hersch and Priem fed the second propellant as gas or through many fine holes and, like them, we count it as well mixed.
        if f[0] == "19980231063" { inj.mixing = Some(0.95); }
        let pc = n(7).unwrap() * 6894.76;
        Firing { name: f[1].into(), source: f[0].into(), inj, gas: Gas::build(&prop, pc, 4.), prop, pc, mdot: o + u, contour: ch.contour(), measured: n(19).unwrap(), basis: f[20].into() }
    }).collect()
}
impl Firing {
    /// The efficiency the experimenters would have reported.
    pub fn predict(&self, t: &Tuning) -> (f64, Burning) {
        let b = burn_with(&self.inj, &self.prop, &self.gas, self.pc, self.mdot, &self.contour, t, false);
        let p = if self.basis.starts_with("static") {
            let z = self.contour.inlet().0 + 0.0254;
            b.pressure.iter().min_by(|a, c| (a.0 - z).abs().total_cmp(&(c.0 - z).abs())).unwrap().1 / self.pc
        } else { b.p0_ratio };
        (100. * b.efficiency[0] * p / b.p0_throat_ratio, b)
    }
    /// Left out when the numbers were fitted: another report, other fuels, and contraction 2, where the pressure tap reads up to 12% high by
    /// an amount that depends on where the propellant burned (Hersch and Rice), which would drive the fit.
    pub fn held(&self) -> bool { self.source == "19770012219" || self.name.contains("CR2") || self.name.contains("JP-10") || self.name.contains("LNG") }
}
