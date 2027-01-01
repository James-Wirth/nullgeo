use crate::geometry::{Chart, Mat4, Metric, Vec4};
use crate::spacetimes::{kerr_schild, Spacetime};
use crate::{Error, Result};

#[derive(Clone, Copy, Debug)]
pub struct ReissnerNordstrom {
    m: f64,
    q: f64,
    r_capture_sq: f64,
}

impl ReissnerNordstrom {
    pub fn new(m: f64, q: f64) -> Result<Self> {
        if q.abs() > m {
            return Err(Error::InvalidArg(format!(
                "Reissner-Nordstrom requires |Q| <= M, got Q = {q}, M = {m}"
            )));
        }
        let r_cap = (m + (m * m - q * q).sqrt()) * (1.0 + 1e-3);
        Ok(Self {
            m,
            q,
            r_capture_sq: r_cap * r_cap,
        })
    }

    pub fn mass(&self) -> f64 {
        self.m
    }

    pub fn charge(&self) -> f64 {
        self.q
    }

    pub fn outer_horizon(&self) -> f64 {
        self.m + (self.m * self.m - self.q * self.q).sqrt()
    }

    fn h(&self, r: f64) -> f64 {
        (self.m - 0.5 * self.q * self.q / r) / r
    }

    fn h_prime(&self, r: f64) -> f64 {
        (self.q * self.q / r - self.m) / (r * r)
    }
}

impl Chart for ReissnerNordstrom {}

impl Spacetime for ReissnerNordstrom {
    fn is_captured(&self, x: &Vec4) -> bool {
        let r2 = x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
        r2 <= self.r_capture_sq
    }
}

impl Metric for ReissnerNordstrom {
    fn g(&self, x: &Vec4) -> Mat4 {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::g(self.h(r), n)
    }

    fn g_inv(&self, x: &Vec4) -> Mat4 {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::g_inv(self.h(r), n)
    }

    fn dg_inv(&self, x: &Vec4) -> [Mat4; 4] {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::dg_inv(self.h(r), self.h_prime(r), r, n)
    }

    fn hamiltonian_rhs(&self, x: &Vec4, p: &Vec4) -> (Vec4, Vec4) {
        let (r, n) = kerr_schild::radial_unit(x);
        kerr_schild::hamiltonian_rhs(self.h(r), self.h_prime(r), r, n, p)
    }
}
