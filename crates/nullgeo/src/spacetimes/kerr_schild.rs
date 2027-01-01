use crate::geometry::{Mat4, Vec4};

pub fn eta() -> Mat4 {
    Mat4::from_diagonal(&[-1.0, 1.0, 1.0, 1.0].into())
}

pub fn radial_unit(x: &Vec4) -> (f64, [f64; 3]) {
    let (px, py, pz) = (x[1], x[2], x[3]);
    let r = (px * px + py * py + pz * pz).sqrt().max(1e-20);
    (r, [px / r, py / r, pz / r])
}

fn l_dn(n: [f64; 3]) -> Vec4 {
    Vec4::new(1.0, n[0], n[1], n[2])
}

fn l_up(n: [f64; 3]) -> Vec4 {
    Vec4::new(-1.0, n[0], n[1], n[2])
}

pub fn g(h: f64, n: [f64; 3]) -> Mat4 {
    let l = l_dn(n);
    eta() + 2.0 * h * l * l.transpose()
}

pub fn g_inv(h: f64, n: [f64; 3]) -> Mat4 {
    let l = l_up(n);
    eta() - 2.0 * h * l * l.transpose()
}

pub fn dg_inv(h: f64, h_prime: f64, r: f64, n: [f64; 3]) -> [Mat4; 4] {
    let l = l_up(n);
    let ll = l * l.transpose();
    let mut out = [Mat4::zeros(); 4];
    for i in 0..3 {
        let mut dl = Vec4::zeros();
        for a in 0..3 {
            dl[a + 1] = ((i == a) as i32 as f64 - n[i] * n[a]) / r;
        }
        let dll = dl * l.transpose() + l * dl.transpose();
        out[i + 1] = -2.0 * (h_prime * n[i] * ll + h * dll);
    }
    out
}

pub fn hamiltonian_rhs(h: f64, h_prime: f64, r: f64, n: [f64; 3], p: &Vec4) -> (Vec4, Vec4) {
    let np = n[0] * p[1] + n[1] * p[2] + n[2] * p[3];
    let lp = np - p[0];
    let two_h_lp = 2.0 * h * lp;
    let dx = Vec4::new(
        -p[0] + two_h_lp,
        p[1] - two_h_lp * n[0],
        p[2] - two_h_lp * n[1],
        p[3] - two_h_lp * n[2],
    );
    let c_p = two_h_lp / r;
    let c_n = lp * lp * h_prime - c_p * np;
    let dp = Vec4::new(
        0.0,
        c_n * n[0] + c_p * p[1],
        c_n * n[1] + c_p * p[2],
        c_n * n[2] + c_p * p[3],
    );
    (dx, dp)
}
