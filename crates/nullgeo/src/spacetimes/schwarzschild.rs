use crate::geometry::{Chart, Mat4, Metric, Vec4};
use crate::spacetimes::{cartesian_circular_four_velocity, kerr_schild, CircularOrbits, Spacetime};
use crate::{Error, Result};

#[derive(Clone, Copy, Debug)]
pub struct Schwarzschild {
    m: f64,
    r_capture_sq: f64,
}

impl Schwarzschild {
    pub fn new(m: f64) -> Result<Self> {
        if !(m >= 0.0 && m.is_finite()) {
            return Err(Error::InvalidArg(format!(
                "Schwarzschild requires M >= 0 and finite, got M = {m}"
            )));
        }
        let r_cap = 2.0 * m * (1.0 + 1e-3);
        Ok(Self {
            m,
            r_capture_sq: r_cap * r_cap,
        })
    }

    pub fn mass(&self) -> f64 {
        self.m
    }
}

impl Chart for Schwarzschild {}

impl Spacetime for Schwarzschild {
    fn is_captured(&self, x: &Vec4) -> bool {
        let r2 = x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
        r2 <= self.r_capture_sq
    }

    fn guaranteed_capture(&self, x: &Vec4, _p: &Vec4, dx: &Vec4) -> Option<f64> {
        if self.m <= 0.0 {
            return None;
        }
        let r2 = x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
        let r_limit = 2.99 * self.m;
        if r2 < r_limit * r_limit && x[1] * dx[1] + x[2] * dx[2] + x[3] * dx[3] < 0.0 {
            Some(2.0 * self.m)
        } else {
            None
        }
    }

    fn circular_orbits(&self) -> Option<&dyn CircularOrbits> {
        Some(self)
    }
}

impl CircularOrbits for Schwarzschild {
    fn isco_radius(&self) -> f64 {
        6.0 * self.m
    }

    fn four_velocity(&self, x: &Vec4) -> Option<Vec4> {
        let r = self.radius(x);
        cartesian_circular_four_velocity(self, x, (self.m / (r * r * r)).sqrt())
    }
}

impl Metric for Schwarzschild {
    fn g(&self, x: &Vec4) -> Mat4 {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::g(self.m / r, n)
    }

    fn g_inv(&self, x: &Vec4) -> Mat4 {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::g_inv(self.m / r, n)
    }

    fn dg_inv(&self, x: &Vec4) -> [Mat4; 4] {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::dg_inv(self.m / r, -self.m / (r * r), r, n)
    }

    fn hamiltonian_rhs(&self, x: &Vec4, p: &Vec4) -> (Vec4, Vec4) {
        let (r, n) = kerr_schild::radial_unit(x);
        let h = self.m / r;
        kerr_schild::hamiltonian_rhs(h, -h / r, r, n, p)
    }
}
