//! The wall-fitted grid of the resolved flow: evenly spaced lines from the axis to one outer wall.
use crucible::contour::Contour;

#[derive(Clone)]
pub struct Grid {
    pub nz: usize,
    pub nr: usize,
    pub z: Vec<f64>,
    pub rw: Vec<f64>,
}

impl Grid {
    /// `nr` cells across; planes spaced in proportion to the local radius, `aspect` cell widths long, with one plane at the throat.
    pub fn new(c: &Contour, nr: usize, aspect: f64) -> Self {
        let (z0, zt, z1) = (c.inlet().0, c.throat().0, c.exit().0);
        let side = |a: f64, b: f64| {
            let m = 4000;
            let mut acc = vec![0.; m + 1];
            for k in 0..m {
                let z = a + (b - a) * (k as f64 + 0.5) / m as f64;
                acc[k + 1] = acc[k] + (b - a) / m as f64 / c.radius(z);
            }
            let n = ((acc[m] * nr as f64 / aspect).ceil() as usize).max(4);
            (0..=n)
                .map(|i| {
                    let t = acc[m] * i as f64 / n as f64;
                    let k = acc.partition_point(|x| *x < t).clamp(1, m);
                    a + (b - a) * (k as f64 - 1. + (t - acc[k - 1]) / (acc[k] - acc[k - 1])) / m as f64
                })
                .collect::<Vec<_>>()
        };
        let mut z = side(z0, zt);
        z.pop();
        z.extend(side(zt, z1));
        let rw: Vec<f64> = z.iter().map(|z| c.radius(*z)).collect();
        Self { nz: z.len() - 1, nr, z, rw }
    }
    /// Radius of grid line j at plane i.
    #[inline(always)]
    pub fn r(&self, i: usize, j: usize) -> f64 {
        self.rw[i] * j as f64 / self.nr as f64
    }
    pub fn center(&self, i: usize, j: usize) -> (f64, f64) {
        (0.5 * (self.z[i] + self.z[i + 1]), 0.25 * (self.r(i, j) + self.r(i, j + 1) + self.r(i + 1, j) + self.r(i + 1, j + 1)))
    }
}
