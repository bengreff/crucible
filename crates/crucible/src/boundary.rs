//! The boundary layer: friction, heat loss and displacement along the wall.
//!
//! The compressible axisymmetric boundary-layer equations in Levy-Lees form, marched downstream implicitly, with the
//! Cebeci-Smith turbulence model (1974) including its pressure-gradient term, which lets strong acceleration calm the layer.
//! The gas inside the layer is in local equilibrium; heat and species mix alike (Lewis number 1).
use crate::{
    equilibrium::{Mixture, State},
    transport::viscosity_prandtl,
};

/// What the layer needs to know about the gas: density, viscosity and Prandtl number at (pressure, static enthalpy).
pub trait LayerGas: Sync {
    fn props(&self, p: f64, h: f64) -> [f64; 3];
}

/// The equilibrium gas tabulated in ln p and h.
pub struct LayerTable {
    l0: f64,
    dl: f64,
    h0: f64,
    dh: f64,
    nl: usize,
    nh: usize,
    d: Vec<[f64; 4]>,
}
impl LayerTable {
    pub fn build(gas: &Mixture, chamber: &State, p_lo: f64) -> Self {
        let l0 = p_lo.ln();
        let cold = gas.at_pt(chamber.p, 220., chamber);
        Self::over(gas, chamber, l0, ((chamber.p * 1.05).ln() - l0) / 47., 48, cold.h, (1.05 * (chamber.h - cold.h)) / 239., 240)
    }
    /// The same from the shelf, on a lattice that engines with the same propellants share.
    pub fn shared(gas: &Mixture, chamber: &State, p_lo: f64) -> std::sync::Arc<Self> {
        use crate::table::*;
        static SHELF: Shelf<(Who, [u64; 3], usize), LayerTable> = Shelf::new(12);
        const DL: f64 = 0.18;
        let first = (p_lo.ln() / DL).floor();
        let nl = (((chamber.p * 1.05).ln() / DL).ceil() - first) as usize + 1;
        let p = chamber.p.log2().ceil().exp2();
        let cold = gas.at_pt(p, 220., chamber);
        let dh = rung_up(1.05 * (chamber.h - cold.h), 8.) / 255.;
        SHELF.get((who(gas), [first, p, dh].map(f64::to_bits), nl), || Self::over(gas, chamber, first * DL, DL, nl, cold.h, dh, 256))
    }
    #[allow(clippy::too_many_arguments)]
    fn over(gas: &Mixture, chamber: &State, l0: f64, dl: f64, nl: usize, h0: f64, dh: f64, nh: usize) -> Self {
        let d = crate::table::rows(nl, |i| {
            // Each row starts from the same place whichever engine asked: a hot gas at this pressure.
            let mut st = gas.at_pt((l0 + i as f64 * dl).exp(), 3000., chamber);
            let p = (l0 + i as f64 * dl).exp();
            let mut row = vec![[0.; 4]; nh];
            for j in (0..nh).rev() {
                st = gas.at_p(p, h0 + j as f64 * dh, true, &st);
                let (mu, pr) = viscosity_prandtl(gas, &st);
                row[j] = [p / st.rho, mu, pr, st.t]; // p/rho is nearly linear in h
            }
            row
        });
        Self { l0, dl, h0, dh, nl, nh, d }
    }
    fn mix(&self, p: f64, h: f64) -> [f64; 4] {
        let (x, y) = ((p.ln() - self.l0) / self.dl, (h - self.h0) / self.dh);
        let (i, j) = ((x.max(0.) as usize).min(self.nl - 2), (y.max(0.) as usize).min(self.nh - 2));
        let (fx, fy) = (x - i as f64, y - j as f64);
        let k = i * self.nh + j;
        let mut o = [0.; 4];
        for (q, v) in o.iter_mut().enumerate() {
            *v = (1. - fx) * ((1. - fy) * self.d[k][q] + fy * self.d[k + 1][q]) + fx * ((1. - fy) * self.d[k + self.nh][q] + fy * self.d[k + self.nh + 1][q]);
        }
        o
    }
    pub fn temperature(&self, p: f64, h: f64) -> f64 {
        self.mix(p, h)[3]
    }
    /// Static enthalpy at a wall temperature.
    pub fn h_at_t(&self, p: f64, t: f64) -> f64 {
        let (mut lo, mut hi) = (self.h0, self.h0 + self.dh * (self.nh - 1) as f64);
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            if self.mix(p, m)[3] < t { lo = m } else { hi = m }
        }
        0.5 * (lo + hi)
    }
}
impl LayerGas for LayerTable {
    fn props(&self, p: f64, h: f64) -> [f64; 3] {
        let m = self.mix(p, h);
        [p / m[0], m[1], m[2]]
    }
}

/// The flow just outside the layer, along the wall.
#[derive(Clone, Copy, Debug)]
pub struct Edge {
    /// Distance along the wall [m].
    pub x: f64,
    /// Wall radius [m] (set to a constant for a flat plate).
    pub r: f64,
    pub p: f64,
    pub u: f64,
    /// Total enthalpy [J/kg].
    pub h0: f64,
}
#[derive(Clone, Copy, Debug)]
pub enum Wall {
    /// Static enthalpy of the gas at the wall.
    Enthalpy(f64),
    Adiabatic,
}
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub turbulent: bool,
    /// Multiplies the eddy viscosity: 1 is the standard model; the uncertainty band varies it.
    pub eddy_scale: f64,
    /// False switches off the acceleration term in the wall damping (no relaminarization).
    pub acceleration: bool,
    /// Lets acceleration through the throat calm the whole layer, as `surviving` says, with the throat Reynolds number multiplied by
    /// this. Off by default: it took the JPL nozzle's heat flux from 12.4% RMS off to 16.1% (docs/validation/heat_flux_jpl), while
    /// two small hydrogen nozzles got better, so it only widens the error band.
    pub calmed: Option<f64>,
    /// How turbulence is worked out.
    pub model: Turbulence,
    /// The four numbers of `Turbulence::Fading`.
    pub fade: [f64; 4],
    /// For `Turbulence::Budget`: how rough the incoming gas is, as the usual size of its eddies' speed over its own speed where the layer starts.
    pub incoming: f64,
}
/// Acceleration parameter K = nu / u^2 du/dx where the turbulence starts to fade and where nothing would be left of it, and the lengths
/// over which it fades and comes back, in layer thicknesses. Fitted to two cooled nozzles at six pressures each (NASA TN D-6594) by
/// `examples/fade_fit.rs`; the two values of K came out where studies of calmed layers put them (2 to 3.5 millionths).
pub const FADE: [f64; 4] = [2.2e-6, 4.0e-6, 9.2, 150.];
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Turbulence {
    /// Cebeci and Smith (1974): from the local flow alone.
    #[default]
    Local,
    /// Jones and Launder's two transport equations (1972) with Launder and Sharma's constants (1974): turbulence is carried by the flow,
    /// fades under strong acceleration and takes time to recover.
    Carried,
    /// The mixing length of STAN5 (Crawford and Kays, NASA CR-2742, 1976): the damping near the wall remembers the pressure gradient
    /// upstream.
    Lagged,
    /// The local model times a share of surviving turbulence that the flow carries along the wall: see `FADE`.
    Fading,
    /// One budget of turbulence energy for the whole layer, which sets how long its eddies are: see `Budget`.
    Budget,
}
impl Default for Options {
    fn default() -> Self {
        Self { turbulent: true, eddy_scale: 1., acceleration: true, calmed: None, model: Turbulence::Local, fade: FADE, incoming: 0.05 }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Station {
    pub x: f64,
    /// Displacement, momentum and 99.5% velocity thickness [m].
    pub disp: f64,
    pub theta: f64,
    pub delta: f64,
    /// Wall shear [Pa] and heat flux into the wall [W/m^2].
    pub tau: f64,
    pub q: f64,
    /// Wall-law height of the first grid point: should stay near or below 1.
    pub y_plus: f64,
    pub re_theta: f64,
    /// Share of the turbulence that published limits say survives this nozzle's throat, whether or not the layer was computed so.
    pub survives: f64,
    /// Share of a pressure rise that had to be left out because the layer could not follow it: above 0, expect the flow to leave the wall.
    pub eased: f64,
    /// Total enthalpy the layer has given up, per length of circumference [W/m]: the integral of rho u (H0 - H) dy.
    pub deficit: f64,
}

fn tridiagonal(a: &[f64], b: &mut [f64], c: &[f64], d: &mut [f64]) {
    let n = b.len();
    for i in 1..n {
        let m = a[i] / b[i - 1];
        b[i] -= m * c[i - 1];
        d[i] -= m * d[i - 1];
    }
    d[n - 1] /= b[n - 1];
    for i in (0..n - 1).rev() {
        d[i] = (d[i] - c[i] * d[i + 1]) / b[i];
    }
}

/// Share of a normal distribution below h standard deviations (Abramowitz and Stegun 26.2.17, within 1e-7).
fn normal(h: f64) -> f64 {
    let t = 1. / (1. + 0.2316419 * h.abs());
    let tail = (-0.5 * h * h).exp() * 0.3989423 * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    if h > 0. { 1. - tail } else { tail }
}

/// Throat-diameter Reynolds numbers below which a nozzle's wall layer is laminar and above which it stays fully turbulent
/// (range quoted by T. A. Smith, NASA TM-100917, 1988, from earlier studies of cooled nozzles; it depends on the convergence angle).
pub const LAMINAR_BELOW: f64 = 2e5;
pub const TURBULENT_ABOVE: f64 = 17e5;
/// Share of the turbulence that survives the acceleration through a throat: a straight line in the logarithm between the two limits.
pub fn surviving(re_throat: f64) -> f64 {
    ((re_throat / LAMINAR_BELOW).ln() / (TURBULENT_ABOVE / LAMINAR_BELOW).ln()).clamp(0., 1.)
}

/// Eddy viscosity over molecular viscosity from the carried turbulence (Launder and Sharma 1974).
fn eddy(k: f64, e: f64, nu: f64) -> f64 {
    if k <= 0. || e <= 0. { return 0. }
    let rt = k * k / (nu * e);
    0.09 * (-3.4 / (1. + rt / 50.).powi(2)).exp() * rt
}

/// The turbulence of a whole layer from one energy budget, integrated across it: what the shear makes, less what viscosity destroys, less what
/// the speeding-up of the flow takes, plus what comes in with the outside gas. It yields the length of the outer eddies, so a layer can stay
/// laminar, turn turbulent, be calmed by acceleration and recover, with no switch anywhere.
/// McDonald and Fish (1973), as printed with Shamroth's effect of wall temperature in NASA CR-2370 (Kreskovsky, Shamroth, McDonald 1974),
/// appendix A; equation numbers below are that report's. Its constants come from flat plates; the report tests it on accelerated layers.
struct Budget<'a> {
    y: &'a [f64],
    rho: Vec<f64>,
    u: Vec<f64>,
    nu: Vec<f64>,
    shear: Vec<f64>,
    /// Change of speed along the wall at a fixed distance from it [1/s].
    ahead: Vec<f64>,
    /// Damping next to the wall.
    damp: Vec<f64>,
    delta: f64,
    /// a1 where the layer's own Reynolds number of turbulence is 1.
    a0: f64,
}
impl Budget<'_> {
    const KAPPA: f64 = 0.43;
    /// Twice a0 against wall over outside temperature: figure 41.
    const COLD_WALL: [(f64, f64); 8] = [(0.4, 0.0103), (0.6, 0.016), (1.0, 0.023), (1.65, 0.030), (2.0, 0.0343), (2.4, 0.0405), (3.0, 0.0447), (4.0, 0.048)];
    fn a0(wall_over_outside: f64) -> f64 {
        let t = Self::COLD_WALL;
        let k = t.partition_point(|q| q.0 <= wall_over_outside).clamp(1, t.len() - 1);
        let f = ((wall_over_outside / t[k - 1].0).ln() / (t[k].0 / t[k - 1].0).ln()).clamp(0., 1.);
        0.5 * (t[k - 1].1 + f * (t[k].1 - t[k - 1].1))
    }
    /// Momentum Reynolds number of the flat plate with this Reynolds number of turbulence (A-36, A-37, and the cubic between them).
    fn plate(r: f64) -> f64 {
        if r <= 1. { return 100. * r.max(1e-12).powf(0.22) }
        if r >= 40. { return 68.1 * r + 614.3 }
        let (h, t) = (39., (r - 1.) / 39.);
        let (p0, p1, m0, m1) = (100., 68.1 * 40. + 614.3, 22. * h, 68.1 * h);
        (2. * t * t * t - 3. * t * t + 1.) * p0 + (t * t * t - 2. * t * t + t) * m0 + (3. * t * t - 2. * t * t * t) * p1 + (t * t * t - t * t) * m1
    }
    fn length(&self, k: usize, outer: f64) -> f64 { let l = outer * self.delta; l * (Self::KAPPA * self.y[k] / l).tanh() }
    /// Turbulence energy carried along [W per m of circumference], and what is gained on the way [W/m2], if the outer eddies are this long
    /// (in layer thicknesses).
    fn at(&self, outer: f64) -> [f64; 2] {
        let (mut flux, mut made, mut lost, mut taken, mut mix) = (0., 0., 0., 0., 0.);
        let (mut calm, mut calm_to) = (0., None);
        let mut last = [0.; 5];
        let mut nu_last = self.nu[0];
        for k in 1..self.y.len() {
            if self.y[k - 1] >= self.delta { break }
            let dy = self.y[k].min(self.delta) - self.y[k - 1];
            let bare = self.length(k, outer);
            let l = self.damp[k] * bare;
            let stress = (l * self.shear[k]).powi(2);
            let make = self.rho[k] * stress * self.shear[k];
            let now = [self.rho[k] * self.u[k] * stress, make, make * bare / self.length(k, 0.1), self.rho[k] * stress * self.ahead[k], l * l * self.shear[k]];
            for (sum, (a, b)) in [&mut flux, &mut made, &mut lost, &mut taken, &mut mix].into_iter().zip(now.iter().zip(&last)) { *sum += 0.5 * dy * (a + b) }
            if calm_to.is_none() { calm += 0.5 * dy * (self.nu[k] + nu_last); if now[4] > 24. * self.nu[k] { calm_to = Some(self.y[k]) } }
            (last, nu_last) = (now, self.nu[k]);
        }
        let r = mix / self.delta / (calm / calm_to.unwrap_or(self.delta));
        let re = Self::plate(r);
        let a1 = self.a0 * re / 100. / (1. + 6.666 * self.a0 * (re / 100. - 1.)); // (A-35)
        let longer = 1. + (9.7 - 1.63 * re.ln()).exp(); // (A-26)
        [flux / (2. * a1), made - lost / longer - 0.3 / a1 * taken] // (A-18)
    }
}

/// March the layer from the first edge station to the last. `wall[k]` is the wall condition at `edge[k]`.
pub fn march(gas: &dyn LayerGas, edge: &[Edge], wall: &[Wall], opt: Options) -> Vec<Station> { march_seen(gas, edge, wall, opt, &mut |_, _| ()) }
/// The same, showing each station's profile as it is done: distance from the wall [m], speed [m/s], total enthalpy [J/kg].
pub fn march_seen(gas: &dyn LayerGas, edge: &[Edge], wall: &[Wall], opt: Options, seen: &mut dyn FnMut(usize, &[[f64; 3]])) -> Vec<Station> {
    let (d0, ratio, n) = (2e-4, 1.04, 290. as usize);
    let mut eta = vec![0.; n];
    for j in 1..n {
        eta[j] = eta[j - 1] + d0 * f64::powi(ratio, j as i32 - 1);
    }
    let m = edge.len();
    let fluid: Vec<[f64; 3]> = edge.iter().map(|e| gas.props(e.p, e.h0 - 0.5 * e.u * e.u)).collect();
    let rate = |k: usize| fluid[k][0] * fluid[k][1] * edge[k].u * edge[k].r * edge[k].r;
    let mut xi = vec![0.; m];
    xi[0] = rate(0) * edge[0].x;
    for k in 1..m {
        xi[k] = xi[k - 1] + 0.5 * (rate(k) + rate(k - 1)) * (edge[k].x - edge[k - 1].x);
    }
    // In a nozzle, acceleration calms the layer from the start of the convergence on.
    let throat = (0..m).min_by(|a, b| edge[*a].r.total_cmp(&edge[*b].r)).unwrap();
    let re_throat = fluid[throat][0] * edge[throat].u * 2. * edge[throat].r / fluid[throat][1];
    let nozzle = edge[0].r > 1.1 * edge[throat].r && edge[m - 1].r > 1.0001 * edge[throat].r;
    let kept = opt.calmed.filter(|_| nozzle).map_or(1., |k| surviving(re_throat * k));
    let survives = if nozzle { surviving(re_throat) } else { 1. };
    let from = (0..m).find(|k| edge[*k].r < 0.98 * edge[0].r).unwrap_or(m);
    // Start from a laminar-looking profile; the first station is solved as a similar flow.
    let mut f_: Vec<f64> = eta.iter().map(|e| (1.5 * (e / 5.).min(1.) - 0.5 * (e / 5.).min(1.).powi(3)).min(1.)).collect();
    let h_w0 = match wall[0] { Wall::Enthalpy(h) => h, Wall::Adiabatic => edge[0].h0 };
    let mut h_: Vec<f64> = f_.iter().map(|f| h_w0 + (edge[0].h0 - h_w0) * f).collect();
    let stream = |v: &[f64]| {
        let mut s = vec![0.; n];
        for j in 1..n {
            s[j] = s[j - 1] + 0.5 * (v[j] + v[j - 1]) * (eta[j] - eta[j - 1]);
        }
        s
    };
    let mut s_ = stream(&f_);
    type Profile = (Vec<f64>, Vec<f64>, Vec<f64>);
    let mut old: [Option<Profile>; 2] = [None, None];
    // Kinetic energy of the turbulence [J/kg] and its (reduced) dissipation [W/kg], once the layer is thick enough to carry them.
    let mut carried: Option<(Vec<f64>, Vec<f64>)> = None;
    // The pressure gradient the near-wall damping feels, in wall units, and what it becomes at this station.
    let mut felt: Option<f64> = None;
    let mut feels = 0.;
    // Share of the turbulence that is still alive.
    let mut share = 1.;
    // For the energy budget: turbulence energy and mass the layer carries, per radian [W, kg/s]; the profile it had; its mixing and its eddies.
    let mut stock: Option<([f64; 2], Vec<(f64, f64)>)> = None;
    let (mut mixing, mut eddies) = (vec![0.; n], 1e-3);
    let rough = 1.5 * (opt.incoming * edge[0].u).powi(2); // energy of the outside gas's eddies [J/kg], the same all along
    let mut out = Vec::with_capacity(m);
    for k in 0..m {
        let e = edge[k];
        let [re, me, _] = fluid[k];
        let beta = {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(m - 1));
            2. * (edge[b].u / edge[a].u).ln() / (xi[b] / xi[a]).ln() // exact for any power law
        };
        let due_dx = {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(m - 1));
            (edge[b].u - edge[a].u) / (edge[b].x - edge[a].x)
        };
        // Backward-difference weights in xi (second order from the third station on).
        let (w0, w1, w2) = match (&old[0], &old[1]) {
            (None, _) => (0., 0., 0.),
            (Some(_), None) => {
                let d = xi[k] - xi[k - 1];
                (1. / d, -1. / d, 0.)
            }
            _ => {
                let (d1, d2) = (xi[k] - xi[k - 1], xi[k] - xi[k - 2]);
                (1. / d1 + 1. / d2, -d2 / (d1 * (d2 - d1)), d1 / (d2 * (d2 - d1)))
            }
        };
        let hist = |q: usize, j: usize| {
            let g = |o: &Option<Profile>| o.as_ref().map_or(0., |p| [&p.0, &p.1, &p.2][q][j]);
            w1 * g(&old[0]) + w2 * g(&old[1])
        };
        let to_y = (2. * xi[k]).sqrt() / (e.r * e.u); // dy = to_y d(eta) / rho
        let mut st = Station { x: e.x, ..Default::default() };
        let before = (f_.clone(), h_.clone(), s_.clone());
        let upstream = carried.clone();
        // A pressure rise too steep for the layer has no solution here: the real one would lift off the wall for a stretch. The rise is
        // then eased until the layer survives it, and the station is marked. A start too violent to iterate from is eased the same way.
        if opt.model == Turbulence::Fading && k > 0 {
            let [k1, k2, down, up] = opt.fade;
            let push = me / re / (e.u * e.u) * due_dx;
            let target = ((k2 - push) / (k2 - k1)).clamp(0., 1.);
            let thick: f64 = out.last().map_or(1., |l: &Station| l.delta);
            share = target + (share - target) * (-(e.x - edge[k - 1].x) / (thick * if target < share { down } else { up })).exp();
        }
        let mut start_carrying = false;
        let mut profile_for_start: Option<(Vec<f64>, Vec<f64>, Vec<f64>)> = None;
        let mut new_stock = None;
        let mixing_before = mixing.clone();
        for ease in [1., 0.6, 0.3, 0.] {
        let (beta, due_dx) = (ease * beta, ease * due_dx);
        st.eased = if beta < 0. { 1. - ease } else { 0. };
        let mut last_shear = 0.;
        let budget = opt.turbulent && opt.model == Turbulence::Budget;
        let most = if upstream.is_some() || budget { 500 } else { 200 };
        for it in 0..most {
            let pr: Vec<[f64; 3]> = (0..n).map(|j| gas.props(e.p, h_[j] - 0.5 * (e.u * f_[j]).powi(2))).collect();
            let mut y = vec![0.; n];
            for j in 1..n {
                y[j] = y[j - 1] + 0.5 * (1. / pr[j][0] + 1. / pr[j - 1][0]) * (eta[j] - eta[j - 1]) * to_y;
            }
            let c: Vec<f64> = (0..n).map(|j| pr[j][0] * pr[j][1] / (re * me)).collect();
            let shear = (f_[1] - f_[0]) / (eta[1] - eta[0]);
            let tau = pr[0][1] * e.u * shear * pr[0][0] / to_y;
            // Integral thicknesses.
            let (mut disp, mut theta, mut kin) = (0., 0., 0.);
            let mut delta = y[n - 1];
            for j in 1..n {
                let dy = y[j] - y[j - 1];
                let g = |i: usize| { let m = pr[i][0] / re * f_[i]; [1. - m, m * (1. - f_[i]), 1. - f_[i]] };
                let (a, b) = (g(j), g(j - 1));
                disp += 0.5 * dy * (a[0] + b[0]);
                theta += 0.5 * dy * (a[1] + b[1]);
                kin += 0.5 * dy * (a[2] + b[2]);
            }
            if let Some(j) = (0..n).find(|j| f_[*j] >= 0.995) {
                delta = y[j];
            }
            let nu_w = pr[0][1] / pr[0][0];
            let ut = (tau.abs() / pr[0][0]).sqrt();
            // Eddy viscosity over molecular viscosity.
            let mut ev = vec![0.; n];
            let mut prt = vec![0.9; n];
            let slope = |j: usize| { let (a, b) = (j.max(1) - 1, (j + 1).min(n - 1)); e.u * (f_[b] - f_[a]) / (y[b] - y[a]) };
            if let (Some(_), Some((tk, te))) = (&upstream, &carried) {
                for j in 1..n { ev[j] = opt.eddy_scale * eddy(tk[j], te[j], pr[j][1] / pr[j][0]) }
            } else if opt.turbulent && opt.model == Turbulence::Lagged {
                let nu0 = pr[0][1] / pr[0][0];
                let here = -nu0 * re * e.u * due_dx / (pr[0][0] * ut.powi(3).max(1e-30));
                feels = match felt {
                    Some(p) => { let c = if here > p { 1200. } else { 4000. }; here + (p - here) * (-(e.x - edge[k - 1].x) * ut / nu0 / c).exp() }
                    None => here,
                };
                let a = 25. / (7.1 * if feels <= 0. { 4.25 } else { 2.9 } * feels + 1.);
                let a = if a <= 0. { 1000. } else { a };
                let outer = 0.085 * delta * (2.942 * (re * e.u * theta / me).max(1.).powf(-0.125)).max(1.);
                for j in 1..n {
                    let l = (0.41 * y[j] * (1. - (-y[j] * ut / nu0 * (nu0 * pr[j][0] / pr[j][1]) / a).exp())).min(outer);
                    ev[j] = opt.eddy_scale * l * l * slope(j).abs() / (pr[j][1] / pr[j][0]);
                    let pe = ev[j] * pr[j][2];
                    let (al, cp) = ((1f64 / 0.86).sqrt(), 0.2 * pe);
                    prt[j] = if pe > 1e-6 { 1. / (0.5 * al * al + al * cp - cp * cp * (1. - (-al / cp).exp())) } else { 1.72 };
                }
            } else if budget {
                let m = (1..n).find(|j| f_[*j] >= 0.995).unwrap_or(n - 1);
                let d = y[m - 1] + ((0.995 - f_[m - 1]) / (f_[m] - f_[m - 1])).clamp(0., 1.) * (y[m] - y[m - 1]);
                let nu: Vec<f64> = pr.iter().map(|p| p[1] / p[0]).collect();
                let sl: Vec<f64> = (0..n).map(|j| slope(j).abs()).collect();
                let b = Budget {
                    y: &y, rho: pr.iter().map(|p| p[0]).collect(), u: f_.iter().map(|f| f * e.u).collect(),
                    ahead: (0..n).map(|j| match &stock {
                        Some((_, p)) => { let i = p.partition_point(|q| q.0 <= y[j]).clamp(1, n - 1); let (a, b) = (p[i - 1], p[i]); (f_[j] * e.u - a.1 - ((y[j] - a.0) / (b.0 - a.0)).min(1.) * (b.1 - a.1)) / (e.x - edge[k - 1].x) }
                        None => f_[j] * due_dx,
                    }).collect(),
                    // Turbulence comes and goes next to the wall: steady above about 23 wall units of the local stress (A-25).
                    damp: (0..n).map(|j| { let h = (y[j] * (nu[j] * (1. + mixing[j]) * sl[j]).sqrt() / nu[j] - 23.) / 8.; normal(h).sqrt() }).collect(),
                    delta: d, a0: Budget::a0(re / pr[0][0]), nu, shear: sl,
                };
                let carries = |j: usize, y0: f64| (2. * xi[k]).sqrt() * (s_[j - 1] + (s_[j] - s_[j - 1]) * (y0 - y[j - 1]) / (y[j] - y[j - 1]));
                let mass = carries(m, d);
                let excess = |outer: f64| { let [f, g] = b.at(outer); match &stock {
                    Some((q, _)) => e.r * f - q[0] - (e.x - edge[k - 1].x) * e.r * g - rough * (mass - q[1]).max(0.), // gas that leaves takes none of it along: this model holds none at its edge
                    None => e.r * f - rough * mass,
                } };
                let (mut lo, mut hi) = ((eddies / 1.3f64).max(1e-6), (eddies * 1.3f64).min(0.5));
                while lo > 1e-6 && excess(lo) > 0. { hi = lo; lo = (lo / 2.).max(1e-6) }
                while hi < 0.5 && excess(hi) < 0. { lo = hi; hi = (hi * 2.).min(0.5) }
                while hi / lo > 1.0001 { let m = (lo * hi).sqrt(); if excess(m) > 0. { hi = m } else { lo = m } }
                eddies = (lo * hi).sqrt();
                for j in 1..n { let l = b.damp[j] * b.length(j, eddies); ev[j] = mixing[j] + 0.5 * (l * l * b.shear[j] / b.nu[j] - mixing[j]) }
                mixing.copy_from_slice(&ev);
                for x in &mut ev { *x *= opt.eddy_scale }
                new_stock = Some(([e.r * b.at(eddies)[0], mass], y.iter().zip(&b.u).map(|(y, u)| (*y, *u)).collect()));
            } else if opt.turbulent {
                let pplus = me / re * e.u / ut.powi(3).max(1e-30) * due_dx;
                let n2 = if opt.acceleration { 1. - 11.8 * pr[0][1] / me * (re / pr[0][0]).powi(2) * pplus } else { 1. };
                let nn = n2.max(0.).sqrt();
                // Cebeci and Smith's low-Reynolds-number correction to the outer layer (thin layers mix more).
                let z1 = ((re * e.u * theta / me).abs() / 425. - 1.).max(0.);
                let wake = 0.55 * (1. - (-0.243 * z1.sqrt() - 0.298 * z1).exp());
                let alpha = 0.0168 * 1.55 / (1. + wake);
                let mut inner = true;
                for j in 1..n {
                    let nu = pr[j][1] / pr[j][0];
                    let a = if j + 1 < n { j + 1 } else { j };
                    let dudy = e.u * (f_[a] - f_[j - 1]) / (y[a] - y[j - 1]);
                    let damp = 1. - (-nn * y[j] * (pr[j][0] * tau.abs()).sqrt() / (26. * pr[j][1])).exp();
                    let i = (0.4 * y[j] * damp).powi(2) * dudy.abs();
                    let o = alpha * e.u * kin / (1. + 5.5 * (y[j] / delta).min(20.).powi(6));
                    inner &= i < o;
                    ev[j] = opt.eddy_scale * share * if k >= from { kept } else { 1. } * if inner { i } else { o } / nu;
                }
            }
            st.survives = if opt.model == Turbulence::Fading { share } else { survives };
            st.disp = disp;
            st.theta = theta;
            st.delta = delta;
            st.tau = tau;
            st.y_plus = y[1] * ut / nu_w;
            st.re_theta = re * e.u * theta / me;
            // Hand over to the carried model where the layer has become fully turbulent.
            if opt.turbulent && opt.model == Turbulence::Carried && upstream.is_none() && carried.is_none() && it == 0 && k > 1 && st.re_theta > 400. { start_carrying = true }
            // Momentum: tridiagonal in u/u_e with the stream function and coefficients lagged.
            let two = 2. * xi[k];
            let conv: Vec<f64> = (0..n).map(|j| s_[j] + two * (w0 * s_[j] + hist(2, j))).collect();
            let solve = |diff: &[f64], src: &dyn Fn(usize) -> f64, lin: &dyn Fn(usize) -> f64, w: Result<f64, ()>, top: f64| {
                let (mut a, mut b, mut cc, mut d) = (vec![0.; n], vec![1.; n], vec![0.; n], vec![0.; n]);
                match w {
                    Ok(v) => d[0] = v,
                    Err(()) => cc[0] = -1.,
                }
                d[n - 1] = top;
                for j in 1..n - 1 {
                    let (h1, h2) = (eta[j] - eta[j - 1], eta[j + 1] - eta[j]);
                    let (lo, hi) = (0.5 * (diff[j] + diff[j - 1]) / h1, 0.5 * (diff[j] + diff[j + 1]) / h2);
                    let q = 2. / (h1 + h2);
                    // First derivative on the stretched grid, second order; one-sided where convection dominates the cell.
                    let (mut ca, mut cb, mut cc_) = (-h2 / (h1 * (h1 + h2)), (h2 - h1) / (h1 * h2), h1 / (h2 * (h1 + h2)));
                    if conv[j].abs() * h2.max(h1) > 1.9 * diff[j] {
                        if conv[j] > 0. { (ca, cb, cc_) = (0., -1. / h2, 1. / h2) } else { (ca, cb, cc_) = (-1. / h1, 1. / h1, 0.) }
                    }
                    a[j] = q * lo + conv[j] * ca;
                    cc[j] = q * hi + conv[j] * cc_;
                    b[j] = -q * (lo + hi) + conv[j] * cb - lin(j);
                    d[j] = -src(j);
                }
                tridiagonal(&a, &mut b, &cc, &mut d);
                d
            };
            let vis: Vec<f64> = (0..n).map(|j| c[j] * (1. + ev[j])).collect();
            // The turbulence equations, each linear in its own unknown with everything else from the last round.
            if let (Some((k0, e0)), Some((tk, te))) = (&upstream, &carried) {
                let back = 1. / (xi[k] - xi[k - 1]);
                let unit = two / (re * me * e.u * e.u * e.r * e.r); // turns a source per mass into this equation's units
                let nu: Vec<f64> = (0..n).map(|j| pr[j][1] / pr[j][0]).collect();
                let mut bend = vec![0.; n];
                for j in 1..n - 1 { bend[j] = 2. * e.u * ((f_[j + 1] - f_[j]) / (y[j + 1] - y[j]) - (f_[j] - f_[j - 1]) / (y[j] - y[j - 1])) / (y[j + 1] - y[j - 1]) }
                let root: Vec<f64> = tk.iter().map(|x| x.max(0.).sqrt()).collect();
                let (mut make, mut fade, mut near, mut rt) = (vec![0.; n], vec![0.; n], vec![0.; n], vec![0.; n]);
                for j in 1..n - 1 {
                    make[j] = ev[j] * nu[j] * slope(j).powi(2);
                    let kk = tk[j].max(1e-12);
                    fade[j] = te[j] / kk;
                    near[j] = 2. * nu[j] * ((root[j + 1] - root[j - 1]) / (y[j + 1] - y[j - 1])).powi(2) / kk;
                    rt[j] = tk[j] * tk[j] / (nu[j] * te[j].max(1e-30));
                }
                let dk: Vec<f64> = (0..n).map(|j| c[j] * (1. + ev[j])).collect();
                let de: Vec<f64> = (0..n).map(|j| c[j] * (1. + ev[j] / 1.3)).collect();
                // The free stream's own turbulence dies out along the edge; a trace is kept so that the equations stay solvable.
                let (kt, et) = (1e-7 * e.u * e.u, 1e-7 * e.u * e.u * 0.09 * e.u / delta.max(1e-9));
                // Where density varies, turbulence diffuses rho k and rho^(3/2) eps (Catris and Aupoix 2000): the part beyond plain diffusion.
                let lr: Vec<f64> = pr.iter().map(|p| p[0].ln()).collect();
                let across = |v: &dyn Fn(usize) -> f64, a: usize, b: usize| (v(b) - v(a)) / (eta[b] - eta[a]);
                let extra = |d: &[f64], v: &[f64], power: f64, j: usize| {
                    let flux = |a: usize, b: usize| 0.5 * (d[a] + d[b]) * power * 0.5 * (v[a] + v[b]) * across(&|i| lr[i], a, b);
                    let whole = |a: usize, b: usize| 0.5 * (d[a] + d[b]) * across(&|i| v[i], a, b) + flux(a, b);
                    let div = 2. * (flux(j, j + 1) - flux(j - 1, j)) / (eta[j + 1] - eta[j - 1]);
                    div + if power > 1. { across(&|i| lr[i], j - 1, j + 1) * 0.5 * (whole(j, j + 1) + whole(j - 1, j)) } else { 0. }
                };
                let xk: Vec<f64> = (0..n).map(|j| if j == 0 || j == n - 1 { 0. } else { extra(&dk, tk, 1., j) }).collect();
                let xe: Vec<f64> = (0..n).map(|j| if j == 0 || j == n - 1 { 0. } else { extra(&de, te, 1.5, j) }).collect();
                // A gain goes in as it is; a loss in proportion to what is there, so that neither quantity can turn negative.
                let gain = |x: f64| x.max(0.);
                let loss = |x: f64, v: f64| (-x).max(0.) / v.max(1e-30);
                let nk = solve(&dk, &|j| gain(xk[j]) + unit * make[j] + two * f_[j] * back * k0[j], &|j| loss(xk[j], tk[j]) + unit * (fade[j] + near[j]) + two * f_[j] * back, Ok(0.), kt);
                let ne = solve(&de, &|j| gain(xe[j]) + unit * (1.44 * fade[j] * make[j] + 2. * nu[j] * nu[j] * ev[j] * bend[j] * bend[j]) + two * f_[j] * back * e0[j], &|j| loss(xe[j], te[j]) + unit * 1.92 * (1. - 0.3 * (-rt[j] * rt[j]).exp()) * fade[j] + two * f_[j] * back, Ok(0.), et);
                let mix = 0.3;
                carried = Some((tk.iter().zip(&nk).map(|(a, b)| a + mix * (b.max(0.) - a)).collect(), te.iter().zip(&ne).map(|(a, b)| a + mix * (b.max(0.) - a)).collect()));
            }
            let nf = solve(&vis, &|j| beta * re / pr[j][0] - two * f_[j] * hist(0, j), &|j| beta * f_[j] + two * f_[j] * w0, Ok(0.), 1.);
            // Energy, with the frictional work as a source.
            let con: Vec<f64> = (0..n).map(|j| c[j] * (1. / pr[j][2] + ev[j] / prt[j])).collect();
            let wk: Vec<f64> = (0..n).map(|j| c[j] * (1. - 1. / pr[j][2] + ev[j] * (1. - 1. / prt[j])) * e.u * e.u).collect();
            let work: Vec<f64> = (0..n)
                .map(|j| {
                    if j == 0 || j == n - 1 {
                        return 0.;
                    }
                    let (h1, h2) = (eta[j] - eta[j - 1], eta[j + 1] - eta[j]);
                    let half = |a: usize, b: usize, h: f64| 0.5 * (wk[a] + wk[b]) * 0.5 * (nf[a] * nf[a] - nf[b] * nf[b]) / h;
                    (half(j + 1, j, h2) - half(j, j - 1, h1)) * 2. / (h1 + h2)
                })
                .collect();
            let bc = match wall[k] { Wall::Enthalpy(h) => Ok(h), Wall::Adiabatic => Err(()) };
            let nh = solve(&con, &|j| work[j] - two * nf[j] * hist(1, j), &|j| two * nf[j] * w0, bc, e.h0);
            st.q = pr[0][1] / pr[0][2] * (nh[1] - nh[0]) / (eta[1] - eta[0]) * pr[0][0] / to_y;
            let new_shear = (nf[1] - nf[0]) / (eta[1] - eta[0]);
            let relax = if it < 3 && upstream.is_none() && !budget { 1. } else { 0.7 };
            for j in 0..n {
                f_[j] += relax * (nf[j] - f_[j]);
                h_[j] += relax * (nh[j] - h_[j]);
            }
            s_ = stream(&f_);
            let done = (new_shear / last_shear - 1.).abs() < if upstream.is_some() || budget { 1e-6 } else { 1e-7 };
            if start_carrying && it + 1 == most || start_carrying && done { profile_for_start = Some((y.clone(), ev.clone(), pr.iter().map(|p| p[1] / p[0]).collect())) }
            last_shear = new_shear;
            if (done && it > 4) || !new_shear.is_finite() {
                break;
            }
        }
        let sound = last_shear.is_finite() && f_.iter().chain(&h_).all(|f| f.is_finite());
        if ease == 0. || sound && (beta >= 0. || last_shear > 0. && f_.iter().all(|f| (-0.05..1.2).contains(f))) { break }
        (f_, h_, s_) = before.clone();
        carried = upstream.clone();
        mixing.copy_from_slice(&mixing_before);
        }
        // Start the carried model from the local one: production and dissipation in balance, shear stress 0.3 of the kinetic energy.
        if let Some((y, ev, nu)) = profile_for_start {
            let slope = |j: usize| { let (a, b) = (j.max(1) - 1, (j + 1).min(n - 1)); (e.u * (f_[b] - f_[a]) / (y[b] - y[a])).abs() };
            let floor = 1e-7 * e.u * e.u;
            let tk: Vec<f64> = (0..n).map(|j| if j == 0 { 0. } else { (ev[j] * nu[j] * slope(j) / 0.3).max(floor * (y[j] / st.delta).min(1.)) }).collect();
            let te: Vec<f64> = (0..n).map(|j| if j == 0 { 0. } else { (ev[j] * nu[j] * slope(j).powi(2)).max(0.09 * tk[j] * tk[j] / (5. * nu[j])) }).collect();
            carried = Some((tk, te));
        }
        st.deficit = (1..n).map(|j| 0.5 * (f_[j] * (e.h0 - h_[j]) + f_[j - 1] * (e.h0 - h_[j - 1])) * (eta[j] - eta[j - 1])).sum::<f64>() * to_y * e.u;
        let mut y = 0.;
        let profile: Vec<[f64; 3]> = (0..n).map(|j| {
            let rho = |j: usize| gas.props(e.p, h_[j] - 0.5 * (e.u * f_[j]).powi(2))[0];
            if j > 0 { y += 0.5 * (1. / rho(j) + 1. / rho(j - 1)) * (eta[j] - eta[j - 1]) * to_y }
            [y, e.u * f_[j], h_[j]]
        }).collect();
        seen(k, &profile);
        felt = Some(feels);
        if new_stock.is_some() { stock = new_stock; st.survives = eddies }
        out.push(st);
        old[1] = old[0].take();
        old[0] = Some((f_.clone(), h_.clone(), s_.clone()));
    }
    out
}
