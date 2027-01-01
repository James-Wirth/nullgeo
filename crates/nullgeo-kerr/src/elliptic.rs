pub fn rf(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    const TOL: f64 = 0.0025;
    loop {
        let sx = x.sqrt();
        let sy = y.sqrt();
        let sz = z.sqrt();
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
        let mean = (x + y + z) / 3.0;
        let dx = (mean - x) / mean;
        let dy = (mean - y) / mean;
        let dz = -dx - dy;
        if dx.abs().max(dy.abs()).max(dz.abs()) < TOL {
            let e2 = dx * dy - dz * dz;
            let e3 = dx * dy * dz;
            let poly = 1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0;
            return poly / mean.sqrt();
        }
    }
}

pub fn complete_k(m: f64) -> f64 {
    rf(0.0, 1.0 - m, 1.0)
}

pub fn jacobi_sncndn(u: f64, m: f64) -> (f64, f64, f64) {
    if m < 0.0 {
        let k_inv = (1.0 - m).sqrt();
        let m1 = -m / (1.0 - m);
        let (s, c, d) = jacobi_sncndn(u * k_inv, m1);
        let inv_d = 1.0 / d;
        return (s * inv_d / k_inv, c * inv_d, inv_d);
    }
    if m >= 1.0 {
        let ch = u.cosh();
        let sech = 1.0 / ch;
        return (u.tanh(), sech, sech);
    }
    if m == 0.0 {
        let (s, c) = u.sin_cos();
        return (s, c, 1.0);
    }

    let mut a = [0.0f64; 16];
    let mut c = [0.0f64; 16];
    a[0] = 1.0;
    let mut b = (1.0 - m).sqrt();
    c[0] = m.sqrt();
    let mut n = 0usize;
    while n + 1 < 16 && c[n].abs() > 1e-15 * a[n] {
        let an = a[n];
        let bn = b;
        a[n + 1] = 0.5 * (an + bn);
        b = (an * bn).sqrt();
        c[n + 1] = 0.5 * (an - bn);
        n += 1;
    }

    let mut phi = ((1u64 << n) as f64) * a[n] * u;
    for i in (1..=n).rev() {
        let ratio = (c[i] / a[i]) * phi.sin();
        phi = 0.5 * (phi + ratio.clamp(-1.0, 1.0).asin());
    }
    let (sn, cn) = phi.sin_cos();
    let dn = (1.0 - m * sn * sn).max(0.0).sqrt();
    (sn, cn, dn)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn rf_and_complete_k_match_known_values() {
        assert!((rf(1.0, 1.0, 1.0) - 1.0).abs() < 1e-15);
        assert!((complete_k(0.0) - FRAC_PI_2).abs() < 1e-14);
        assert!((complete_k(0.5) - 1.854_074_677_301_371_9).abs() < 1e-14);
        assert!((complete_k(-1.0) - 1.311_028_777_146_059_9).abs() < 1e-14);
    }

    #[test]
    fn jacobi_identities_hold_across_moduli() {
        for m in [-2.5, -0.5, 0.0, 0.3, 0.7, 0.99, 1.0] {
            for u in [-2.3, -0.7, 0.0, 0.4, 1.9, 4.1] {
                let (sn, cn, dn) = jacobi_sncndn(u, m);
                assert!((sn * sn + cn * cn - 1.0).abs() < 1e-13, "m={m}, u={u}");
                assert!((dn * dn + m * sn * sn - 1.0).abs() < 1e-13, "m={m}, u={u}");
            }
        }
    }

    #[test]
    fn jacobi_sn_inverts_elliptic_integral_f() {
        for m in [0.1, 0.5, 0.9] {
            for phi in [0.1f64, 0.5, 1.0, 1.4] {
                let s = phi.sin();
                let c = phi.cos();
                let u = s * rf(c * c, 1.0 - m * s * s, 1.0);
                let (sn, cn, _) = jacobi_sncndn(u, m);
                assert!((sn - s).abs() < 1e-13, "sn mismatch at m={m}, phi={phi}");
                assert!((cn - c).abs() < 1e-13, "cn mismatch at m={m}, phi={phi}");
            }
        }
    }
}
