//! The burned gas for the graphics chip: gas constant, energy, sound speed and viscosity against temperature, density and fuel
//! share, from the same equilibrium solver as everything else, plus outside air.
use crucible::{equilibrium::*, thermo::*, transport::viscosity_prandtl, RU};
use rayon::prelude::*;

pub const NT: usize = 768;
pub const T0: f64 = 100.;
/// Below this the composition is held: nothing reacts in cold gas.
const T_FROZEN: f64 = 700.;
const PER_OCTAVE: usize = 8;

pub struct GasTable {
    pub dt: f64,
    pub d0: f64,
    pub dd: f64,
    pub nd: usize,
    pub z: Vec<f64>,
    /// [R, e, a^2, mu], index ((z * nd) + d) * NT + t. Energies are measured from `shift`.
    pub node: Vec<[f32; 4]>,
    pub air: Vec<[f32; 4]>,
    /// Added to every energy so that the numbers stay small in single precision [J/kg].
    pub shift: f64,
    pub r_air: f64,
}
impl GasTable {
    /// `line` gives the propellants at a fuel share; `z` lists the fuel shares tabulated (two or more, rising).
    pub fn build(line: &(dyn Fn(f64) -> Supply + Sync), z: Vec<f64>, rho: (f64, f64), t_max: f64) -> Self {
        let dt = (t_max - T0) / (NT - 1) as f64;
        let (d0, d1) = (rho.0.log2().floor(), rho.1.log2().ceil());
        let nd = (d1 - d0) as usize * PER_OCTAVE + 1;
        let shift = -z.iter().map(|z| line(*z).h0).sum::<f64>() / z.len() as f64;
        let gases: Vec<Mixture> = z.iter().map(|z| Mixture::new(&line(*z))).collect();
        let node = (0..z.len() * nd)
            .into_par_iter()
            .flat_map_iter(|k| {
                let (g, rho) = (&gases[k / nd], 2f64.powf(d0 + (k % nd) as f64 / PER_OCTAVE as f64));
                row(g, rho, dt, shift)
            })
            .collect();
        let air = supply(&[Stream { name: "N2".into(), mass_fraction: 0.767, extra_enthalpy: 0. }, Stream { name: "O2".into(), mass_fraction: 0.233, extra_enthalpy: 0. }]);
        let g = Mixture::new(&air);
        // Air is given the propellants' energy level at 300 K, so that mixing with it neither heats nor cools by bookkeeping.
        let cold = g.at(1500., 1., None);
        let cold = g.freeze(&cold).at(300., 1.2, None);
        let r_air = cold.p / (1.2 * 300.);
        Self { dt, d0, dd: 1. / PER_OCTAVE as f64, nd, z, node, air: row(&g, 1., dt, 0.), shift, r_air }
    }
    pub fn bytes(&self) -> usize {
        self.node.len() * 16
    }
}
fn row(g: &Mixture, rho: f64, dt: f64, shift: f64) -> Vec<[f32; 4]> {
    let mut out = vec![[0f32; 4]; NT];
    let mut st = g.at(T0 + (NT - 1) as f64 * dt, rho, None);
    let mut held: Option<Mixture> = None;
    for k in (0..NT).rev() {
        let t = T0 + k as f64 * dt;
        if t < T_FROZEN && held.is_none() {
            held = Some(g.freeze(&st));
        }
        st = match &held {
            Some(f) => f.at(t, rho, None),
            None => g.at(t, rho, Some(&st.pi)),
        };
        let mu = viscosity_prandtl(g, &st).0;
        out[k] = [(st.p / (rho * t)) as f32, (st.e + shift) as f32, (st.a * st.a) as f32, mu as f32];
    }
    let _ = RU;
    out
}
