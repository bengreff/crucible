//! Chemical equilibrium of an ideal-gas mixture at given temperature and density.
//!
//! Method: element potentials. At fixed (T, rho) every species' amount follows from one unknown per element,
//! ln n_j = sum_i a_ij pi_i - g_j/(RT) - ln(rho R T / p0), so the whole problem is to find 2 to 4 numbers pi_i that conserve the elements.
//! That problem is convex, so a damped Newton iteration always converges. The same matrix gives exact derivatives,
//! and from them the exact equilibrium sound speed.
use crate::{
    thermo::{library, Species, Supply},
    RU,
};

const P0: f64 = 1e5;
pub const MAX_EL: usize = 5;

/// The candidate product species for a given set of elements.
#[derive(Clone)]
pub struct Mixture {
    pub species: Vec<Species>,
    /// Atoms of element i in species j.
    pub a: Vec<[f64; MAX_EL]>,
    pub b: [f64; MAX_EL],
    pub ne: usize,
    /// If set, the composition is held at these mole numbers [mol/kg] (frozen flow).
    pub frozen: Option<Vec<f64>>,
}

/// A thermodynamic state per kilogram. Derivatives are along equilibrium (or at frozen composition when frozen).
#[derive(Clone, Debug, Default)]
pub struct State {
    pub t: f64,
    pub rho: f64,
    pub p: f64,
    pub e: f64,
    pub h: f64,
    pub s: f64,
    pub cv: f64,
    pub cp: f64,
    /// Sound speed [m/s].
    pub a: f64,
    /// dp/dT at constant density, dp/drho at constant temperature.
    pub p_t: f64,
    pub p_rho: f64,
    /// Total mole number [mol/kg]; molar mass is 1/n_tot.
    pub n_tot: f64,
    pub n: Vec<f64>,
    pub pi: [f64; MAX_EL],
}

/// Solve the symmetric positive-definite system by Cholesky, with a ridge that only matters when it is singular
/// (exactly stoichiometric cold gas, where one combination of potentials is physically undetermined).
fn solve_spd(mut m: [[f64; MAX_EL]; MAX_EL], mut r: [f64; MAX_EL], n: usize) -> [f64; MAX_EL] {
    for i in 0..n {
        m[i][i] *= 1. + 1e-13;
        m[i][i] += 1e-300;
    }
    for i in 0..n {
        for j in 0..=i {
            let mut s = m[i][j];
            for k in 0..j {
                s -= m[i][k] * m[j][k];
            }
            if i == j {
                m[i][i] = s.max(1e-14 * m[i][i]).sqrt();
            } else {
                m[i][j] = s / m[j][j];
            }
        }
    }
    for i in 0..n {
        for k in 0..i {
            r[i] -= m[i][k] * r[k];
        }
        r[i] /= m[i][i];
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            r[i] -= m[k][i] * r[k];
        }
        r[i] /= m[i][i];
    }
    r
}

impl Mixture {
    pub fn new(supply: &Supply) -> Self {
        let el = &supply.elements;
        assert!(el.len() <= MAX_EL);
        let species: Vec<Species> = library().gas.iter().filter(|s| s.elements.keys().all(|e| el.contains(e))).cloned().collect();
        let a = species
            .iter()
            .map(|s| {
                let mut v = [0.; MAX_EL];
                for (i, e) in el.iter().enumerate() {
                    v[i] = s.elements.get(e).copied().unwrap_or(0.);
                }
                v
            })
            .collect();
        let mut b = [0.; MAX_EL];
        b[..el.len()].copy_from_slice(&supply.b);
        Self { species, a, b, ne: el.len(), frozen: None }
    }

    /// The same gas with its composition held at that of `state`.
    pub fn freeze(&self, state: &State) -> Self {
        Self { frozen: Some(state.n.clone()), ..self.clone() }
    }

    /// Equilibrium at (T, rho), starting from `guess` if given.
    pub fn at(&self, t: f64, rho: f64, guess: Option<&[f64; MAX_EL]>) -> State {
        if t < crate::thermo::T_FLOOR && self.frozen.is_none() {
            // Far too cold to react: the composition stays what it was at the end of the property data.
            let s = self.at(crate::thermo::T_FLOOR, rho, guess);
            return State { pi: s.pi, ..self.freeze(&s).at(t, rho, None) }
        }
        let ns = self.species.len();
        let props: Vec<[f64; 3]> = self.species.iter().map(|s| s.props(t)).collect();
        let shift = (rho * RU * t / P0).ln();
        let c: Vec<f64> = props.iter().map(|q| q[2] - q[1] - shift).collect(); // -g/RT - ln(rho R T/p0)
        let ne = self.ne;
        let mut n = vec![0.; ns];
        let mut ln = vec![0.; ns];
        let mut pi = [0.; MAX_EL];
        let mut hess = [[0.; MAX_EL]; MAX_EL];
        if let Some(f) = &self.frozen {
            n.clone_from(f);
        } else {
            // Without a guess, start low enough that no species is overabundant.
            match guess {
                Some(g) => pi = *g,
                None => {
                    let mut worst = f64::NEG_INFINITY;
                    for j in 0..ns {
                        let atoms: f64 = self.a[j][..ne].iter().sum();
                        worst = worst.max((c[j] - 4.6) / atoms); // ln(100 mol/kg)
                    }
                    pi[..ne].fill(-worst);
                }
            }
            for it in 0..400 {
                let mut r = self.b;
                hess = [[0.; MAX_EL]; MAX_EL];
                for j in 0..ns {
                    let mut l = c[j];
                    for i in 0..ne {
                        l += self.a[j][i] * pi[i];
                    }
                    ln[j] = l;
                    n[j] = l.min(60.).exp();
                    for i in 0..ne {
                        let q = self.a[j][i] * n[j];
                        r[i] -= q;
                        for k in 0..ne {
                            hess[i][k] += q * self.a[j][k];
                        }
                    }
                }
                let err = (0..ne).map(|i| (r[i] / self.b[i]).abs()).fold(0., f64::max);
                if err < 1e-13 || (it > 60 && err < 1e-10) {
                    break;
                }
                let d = solve_spd(hess, r, ne);
                // Damp so that no species that matters changes by more than a factor e^2 in one step. A trace may first climb to where it
                // starts to matter, however far that is.
                const MATTERS: f64 = -23.; // ln(1e-10 mol/kg)
                let mut lam: f64 = 1.;
                for j in 0..ns {
                    let q: f64 = (0..ne).map(|i| self.a[j][i] * d[i]).sum();
                    if ln[j] + q > MATTERS || ln[j] > MATTERS {
                        lam = lam.min(if q > 0. { (MATTERS - ln[j]).max(2.) } else { 2. } / q.abs().max(1e-300));
                    }
                }
                for i in 0..ne {
                    pi[i] += lam * d[i];
                }
                assert!(it < 399, "equilibrium did not converge at T {t} rho {rho} (error {err:e})");
            }
        }
        // Derivatives of ln n_j with temperature and with ln(rho), from the same matrix.
        let mut rt = [0.; MAX_EL];
        for j in 0..ns {
            for i in 0..ne {
                rt[i] -= self.a[j][i] * n[j] * (props[j][1] - 1.) / t;
            }
        }
        let (dt, dr) = if self.frozen.is_some() { ([0.; MAX_EL], [0.; MAX_EL]) } else { (solve_spd(hess, rt, ne), solve_spd(hess, self.b, ne)) };
        let mut st = State { t, rho, pi, ..Default::default() };
        let (mut nt, mut n_t, mut n_r) = (0., 0., 0.);
        for j in 0..ns {
            let [cp, h, s] = props[j];
            let (mut lt, mut lr) = (0., 0.);
            if self.frozen.is_none() {
                lt = (h - 1.) / t + (0..ne).map(|i| self.a[j][i] * dt[i]).sum::<f64>();
                lr = -1. + (0..ne).map(|i| self.a[j][i] * dr[i]).sum::<f64>();
            }
            nt += n[j];
            n_t += n[j] * lt;
            n_r += n[j] * lr;
            st.e += n[j] * RU * t * (h - 1.);
            st.cv += n[j] * RU * ((cp - 1.) + t * (h - 1.) * lt);
            if n[j] > 0. {
                st.s += n[j] * RU * (s - (n[j].ln() + shift));
            }
        }
        st.n_tot = nt;
        st.p = rho * RU * t * nt;
        st.h = st.e + st.p / rho;
        st.p_t = rho * RU * (nt + t * n_t);
        st.p_rho = RU * t * (nt + n_r);
        st.cp = st.cv + t * st.p_t * st.p_t / (rho * rho * st.p_rho);
        st.a = (st.p_rho * st.cp / st.cv).sqrt();
        st.n = n;
        st
    }

    /// State at given density and internal energy.
    pub fn at_rho_e(&self, rho: f64, e: f64, guess: &State) -> State {
        let mut st = self.at(guess.t, rho, Some(&guess.pi));
        for _ in 0..60 {
            let d = (e - st.e) / st.cv;
            if d.abs() < 1e-10 * st.t {
                break;
            }
            let t = (st.t + d.clamp(-0.3 * st.t, 0.3 * st.t)).max(20.);
            st = self.at(t, rho, Some(&st.pi));
        }
        st
    }

    /// State at given pressure and entropy (`by_h` false) or enthalpy (`by_h` true).
    pub fn at_p(&self, p: f64, target: f64, by_h: bool, guess: &State) -> State {
        let mut st = guess.clone();
        for _ in 0..200 {
            let r1 = p - st.p;
            let (r2, a21, a22) = if by_h {
                (target - st.h, st.cv + st.p_t / st.rho, st.p_rho / st.rho - st.t * st.p_t / (st.rho * st.rho))
            } else {
                (target - st.s, st.cv / st.t, -st.p_t / (st.rho * st.rho))
            };
            let det = st.p_t * a22 - st.p_rho * a21;
            let (dt, dr) = ((r1 * a22 - st.p_rho * r2) / det, (st.p_t * r2 - a21 * r1) / det);
            let big = (dt / st.t).abs().max((dr / st.rho).abs());
            if big < 1e-11 {
                break;
            }
            let l = (0.4 / big).min(1.);
            st = self.at(st.t + l * dt, st.rho + l * dr, Some(&st.pi));
        }
        st
    }

    /// State at given pressure and temperature.
    pub fn at_pt(&self, p: f64, t: f64, guess: &State) -> State {
        // Walk the temperature down in steps so the composition can follow.
        let mut st = guess.clone();
        loop {
            let next = if (t / st.t).ln().abs() > 0.3 { st.t * (0.3f64).copysign(t - st.t).exp() } else { t };
            st = self.at(next, p / (RU * next * st.n_tot), Some(&st.pi));
            for _ in 0..40 {
                let d = (p - st.p) / st.p_rho / st.rho;
                if d.abs() < 1e-12 {
                    break;
                }
                st = self.at(next, st.rho * (1. + d.clamp(-0.4, 0.4)), Some(&st.pi));
            }
            if next == t {
                return st;
            }
        }
    }

    /// Adiabatic combustion at chamber pressure `p` with total enthalpy `h0`.
    pub fn chamber(&self, p: f64, h0: f64) -> State {
        let t = 3000.;
        let rho = p / (RU * t * 50.);
        self.at_p(p, h0, true, &self.at(t, rho, None))
    }
}
