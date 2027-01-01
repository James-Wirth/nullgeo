use super::{fd_partials, Mat4, Vec4};

pub trait Metric {
    fn g(&self, x: &Vec4) -> Mat4;

    fn g_inv(&self, x: &Vec4) -> Mat4;

    fn dg_inv(&self, x: &Vec4) -> [Mat4; 4] {
        fd_partials(|y| self.g_inv(y), x)
    }

    fn hamiltonian_rhs(&self, x: &Vec4, p: &Vec4) -> (Vec4, Vec4) {
        let dx = self.g_inv(x) * p;
        let dginv = self.dg_inv(x);
        let mut dp = Vec4::zeros();
        for mu in 0..4 {
            let v = dginv[mu] * p;
            dp[mu] = -0.5 * p.dot(&v);
        }
        (dx, dp)
    }
}
