//! The ideal rocket: one-dimensional isentropic expansion from the chamber, shifting or frozen composition.
//! It is the reference every real loss is measured from, and the thing NASA CEA computes.
use crate::{
    equilibrium::{Mixture, State},
    G0,
};

#[derive(Clone, Debug)]
pub struct Ideal {
    pub chamber: State,
    pub throat: State,
    pub exit: State,
    pub cstar: f64,
    /// Vacuum specific impulse [s].
    pub isp_vac: f64,
    pub u_exit: f64,
}

fn speed(h0: f64, s: &State) -> f64 {
    (2. * (h0 - s.h)).max(0.).sqrt()
}

pub fn throat(gas: &Mixture, ch: &State) -> State {
    // Newton on ln p for u = a, from the perfect-gas guess.
    let g = ch.cp / ch.cv;
    let mut p = ch.p * (2. / (g + 1.)).powf(g / (g - 1.));
    let mut st = ch.clone();
    for _ in 0..50 {
        st = gas.at_p(p, ch.s, false, &st);
        let u = speed(ch.h, &st);
        let r = (u / st.a).powi(2) - 1.;
        let g = st.a * st.a * st.rho / st.p;
        let step = r / (g + 1.) * g;
        p *= 1. + step.clamp(-0.2, 0.2);
        if step.abs() < 1e-12 {
            break;
        }
    }
    st
}

/// Expand at constant entropy to the supersonic station where the area ratio is `eps`.
pub fn expand(gas: &Mixture, ch: &State, th: &State, eps: f64) -> State {
    let flux = th.rho * speed(ch.h, th);
    let mut st = th.clone();
    let mut lnp = (th.p * 0.5 / eps.powf(1.2)).ln();
    for _ in 0..200 {
        st = gas.at_p(lnp.exp(), ch.s, false, &st);
        let u = speed(ch.h, &st);
        let f = (flux / (st.rho * u)).ln() - eps.ln(); // too small an area: lower the pressure
        let m2 = (u / st.a).powi(2);
        let d = st.p / (st.rho * u * u) * (1. - m2); // d ln A / d ln p
        let step = (-f / d).clamp(-0.5, 0.5);
        lnp = (lnp + step).min((th.p * 0.98).ln());
        if step.abs() < 1e-12 {
            break;
        }
    }
    st
}

pub fn ideal(gas: &Mixture, p0: f64, h0: f64, eps: f64, frozen_from_throat: bool) -> Ideal {
    let chamber = gas.chamber(p0, h0);
    let th = throat(gas, &chamber);
    let exit = if frozen_from_throat { expand(&gas.freeze(&th), &chamber, &th, eps) } else { expand(gas, &chamber, &th, eps) };
    let flux = th.rho * speed(chamber.h, &th);
    let u = speed(chamber.h, &exit);
    Ideal { cstar: p0 / flux, isp_vac: (u + exit.p / (exit.rho * u)) / G0, u_exit: u, chamber, throat: th, exit }
}
