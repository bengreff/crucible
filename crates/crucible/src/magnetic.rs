//! A magnetic nozzle: plasma let into the field of a set of coils, widening and speeding up with nothing solid around it.
//!
//! The plasma's edge is not a wall. The grid follows the coils' field lines well past it, and the space between is filled with a trace of
//! plasma (`HALO`) so that one set of equations holds everywhere. The coils feel the plasma's currents, and that push is the thrust the
//! nozzle adds; it is worked out twice, from what leaves and from the currents themselves.
//!
//! **Valid for** a plasma dense enough to act as one fluid, tied to the field lines. **Left out:** resistance, so nothing diffuses across the
//! field; separate electron and ion behavior; conduction. How a real plasma lets go of the lines far downstream is therefore not decided here.
//! **Checked:** thrust from the exhaust against the push on the coils: 0.7 to 1.6% of the thrust apart at 48 cells, for plasma pressures of 1 to
//! 40% of the field's, falling with the cell size. Below about 0.3% the calculation gives steady numbers but does not settle fully.
use crate::{coils::*, flow::*, mesh::*, plasma::*};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Density of the filling between the plasma and the edge of the grid, over the plasma's own at the entrance.
/// Thinner than about 0.003 the magnetic waves in it outrun the plasma's sound so far that the solver no longer settles.
pub const HALO: f64 = 1e-2;

/// What arrives at the entrance plane, and the field it meets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MagneticNozzle {
    pub coils: Vec<Coil>,
    /// Entrance plane, and how far the calculation follows the plasma [m].
    pub from: f64,
    pub to: f64,
    /// Radius of the plasma at the entrance [m]. Its edge fades out over about a tenth of that either way.
    pub radius: f64,
    /// Density [kg/m^3], pressure of ions and electrons together [Pa], and Mach number, at least 1.
    pub density: f64,
    pub pressure: f64,
    pub mach: f64,
    #[serde(default = "bare")]
    pub gamma: f64,
}
fn bare() -> f64 { 5. / 3. }

#[derive(Clone, Debug)]
pub struct PlasmaOutcome {
    pub mdot: f64,
    /// Momentum and pressure of the plasma as it enters, and as it leaves [N].
    pub enters: f64,
    pub leaves: f64,
    /// Push on the coils along the axis against the exhaust, from the currents in the plasma [N].
    pub on_coils: f64,
    /// Pull of the plasma's own field across the edge of the calculation [N]: with the push of the coils it makes up `leaves - enters`.
    /// It is force still being handed over downstream, so where it is not small the calculation ends too early.
    pub own_field: f64,
    /// Plasma pressure over field pressure at the entrance.
    pub beta: f64,
    /// Largest speed over the magnetic waves' speed inside the plasma: above 1 the plasma can drag the field along.
    pub alfven_mach: f64,
    /// Power carried by the plasma along the axis over the power that enters.
    pub efficiency: f64,
    pub steps: usize,
    pub converged: bool,
    pub mesh: Mesh,
    pub w: Vec<W9>,
}
impl PlasmaOutcome {
    pub fn isp(&self) -> f64 { self.leaves / self.mdot / crate::G0 }
}

impl MagneticNozzle {
    /// Solve on `nr` cells from the axis to the edge of the grid.
    pub fn run(&self, nr: usize) -> PlasmaOutcome {
        let set = CoilSet::new(&self.coils);
        let field = |z: f64, r: f64| { let [br, bz, _] = set.field(r, z); [bz, br] };
        let flux = |z: f64, r: f64| set.field(r, z)[2];
        // The outermost line starts at 1.8 plasma radii: a halo thick enough for the plasma to swell into.
        let out = 1.8 * self.radius;
        let nz = (nr as f64 * 1.6 * ((self.to - self.from) / (2.5 * out)).max(1.)) as usize;
        let z: Vec<f64> = (0..=nz).map(|i| self.from + (self.to - self.from) * (i as f64 / nz as f64).powf(1.3)).collect();
        // Radius of the line that starts at `r0`, followed downstream.
        let line = |r0: f64| -> Vec<[f64; 2]> {
            let want = flux(self.from, r0);
            let mut last = r0;
            z.iter().map(|z| {
                let (mut lo, mut hi) = (0.9 * last, 1.02 * last);
                while flux(*z, hi) < want && hi < 100. * last { hi = 1.05 * hi }
                for _ in 0..50 { let m = 0.5 * (lo + hi); if flux(*z, m) < want { lo = m } else { hi = m } }
                last = 0.5 * (lo + hi);
                [*z, last]
            }).collect()
        };
        let edge = line(out);
        let axis: Vec<[f64; 2]> = z.iter().map(|z| [*z, 0.]).collect();
        let eta: Vec<f64> = (0..=nr).map(|j| j as f64 / nr as f64).collect();
        let mesh = Mesh::between(&axis, &edge, &eta, (0..=nz).map(|i| i as f64 / nz as f64).collect(), false, &|w, _| if w == 0 { Side::Axis } else { Side::Free });

        let g = self.gamma;
        let b0 = field(self.from, 0.)[0];
        let a = (g * self.pressure / self.density).sqrt();
        // The entering plasma: full inside, fading to the filling at its edge, at one temperature, its own field making up for its pressure.
        let entering = |r: f64| -> W9 {
            let share = HALO + (1. - HALO) * 0.5 * (1. - ((r / self.radius - 1.) / 0.1).tanh());
            let (rho, p) = (self.density * share, self.pressure * share);
            let b = field(self.from, r);
            let size = (b[0] * b[0] + b[1] * b[1]).sqrt();
            let own = (size * size - 2. * MU0 * p).max(0.).sqrt() - size;
            let u = self.mach * a;
            [rho, u * b[0] / size, u * b[1] / size, p / (g - 1.) / rho, 0., own * b[0] / size, own * b[1] / size, 0., 0.]
        };
        // The magnetic waves are fastest in the filling, but the cleaning only has to keep up inside the plasma.
        let p = Plasma::with_flux(&mesh, g, 1.5 * b0 / (MU0 * self.density).sqrt() + 3. * a, &field, &flux);
        let start: Vec<W9> = mesh.centers.iter().zip(&p.at_cell).map(|(c, b)| {
            // Along each line as in a nozzle whose area grows as the field weakens.
            let size = (b[0] * b[0] + b[1] * b[1]).sqrt();
            let f = flux(c[0], c[1]);
            let (mut lo, mut hi) = (0., out);
            for _ in 0..50 { let m = 0.5 * (lo + hi); if flux(self.from, m) < f { lo = m } else { hi = m } }
            let w = entering(lo);
            let area = |m: f64| (2. / (g + 1.) * (1. + (g - 1.) / 2. * m * m)).powf((g + 1.) / (2. * (g - 1.))) / m;
            let want = area(self.mach) * (field(self.from, lo)[0] / size).max(1.);
            let (mut lo, mut hi) = (1., 100.);
            for _ in 0..60 { let m = 0.5 * (lo + hi); if area(m) < want { lo = m } else { hi = m } }
            let t = (1. + (g - 1.) / 2. * self.mach * self.mach) / (1. + (g - 1.) / 2. * lo * lo);
            let u = lo * a * t.sqrt();
            [w[0] * t.powf(1. / (g - 1.)), u * b[0] / size, u * b[1] / size, w[3] * t, 0., 0., 0., 0., 0.]
        }).collect();
        let inlet: Vec<W9> = (0..nr).map(|j| entering(mesh.centers[j][1])).collect();
        let boundary: Boundary<9> = Box::new(|f, w, _| match f.side {
            Side::Inlet => p.flux(w, &inlet[f.l as usize], f.n, f.number as usize),
            Side::Axis | Side::Body | Side::Shell => p.physical_wall(w, f),
            _ => p.open(w, f),
        });
        let mut f = Flow::new(mesh, &p, boundary, start);
        f.sweeps = 20;
        let s = f.settle(1e-6, 1500, true, None, &|f| vec![f.through(Side::Exit)[1]]);

        // What crosses the entrance and the open sides: the gas alone, then the push of the coils from the currents.
        let (mut enters, mut leaves, mut power_in, mut along, mut own_field) = (0., 0., 0., 0., 0.);
        for q in f.mesh.faces.iter().filter(|q| q.r == NONE && q.s > 0. && matches!(q.side, Side::Inlet | Side::Exit | Side::Free)) {
            // Just inside the edge on every side, where the currents below begin and end.
            let w = &f.w[q.l as usize];
            let un = w[1] * q.n[0] + w[2] * q.n[1];
            let area = 2. * PI * q.s;
            let (pr, dm) = (p.pressure(w), w[0] * un * area);
            let push = dm * w[1] + pr * q.n[0] * area;
            let b = [w[5], w[6]];
            own_field += (b[0] * (b[0] * q.n[0] + b[1] * q.n[1]) - 0.5 * (b[0] * b[0] + b[1] * b[1]) * q.n[0]) / MU0 * area;
            if q.side == Side::Inlet {
                enters -= push;
                power_in -= dm * (0.5 * (w[1] * w[1] + w[2] * w[2]) + w[3] + pr / w[0]);
            } else {
                leaves += push;
                along += 0.5 * dm * w[1] * w[1];
            }
        }
        let on_coils = currents(&f.mesh, &f.w).iter().enumerate().map(|(k, i)| -i * 2. * PI * f.mesh.centers[k][1] * p.at_cell[k][1]).sum::<f64>();
        let alfven_mach = f.w.iter().zip(&p.at_cell).filter(|(w, _)| w[0] > 0.).map(|(w, b)| {
            let b = [b[0] + w[5], b[1] + w[6], w[7]];
            (w[1] * w[1] + w[2] * w[2]).sqrt() / ((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / (MU0 * w[0])).sqrt()
        }).fold(0., f64::max);
        let mdot = -f.through(Side::Inlet)[0];
        PlasmaOutcome { mdot, enters, leaves, on_coils, own_field, beta: self.pressure / (b0 * b0 / (2. * MU0)), alfven_mach, efficiency: along / power_in, steps: s.steps, converged: s.converged, w: f.w.clone(), mesh: f.mesh.clone() }
    }
}

/// Current around the axis through each cell [A]: the plasma's own field once around the cell's edge.
pub fn currents(m: &Mesh, w: &[W9]) -> Vec<f64> {
    let nj = m.nj;
    (0..m.cells.len()).map(|k| {
        let (i, j) = (k / nj, k % nj);
        let n = m.cells[k].map(|n| m.nodes[n as usize]);
        // Corners in order: this plane inner, next plane inner, next plane outer, this plane outer.
        let beside = [if j > 0 { k - 1 } else { k }, if i + 1 < m.ni { k + nj } else { k }, if j + 1 < nj { k + 1 } else { k }, if i > 0 { k - nj } else { k }];
        (0..4).map(|e| {
            let (a, b, o) = (n[e], n[(e + 1) % 4], &w[beside[e]]);
            0.5 * ((w[k][5] + o[5]) * (b[0] - a[0]) + (w[k][6] + o[6]) * (b[1] - a[1]))
        }).sum::<f64>() / MU0
    }).collect()
}
