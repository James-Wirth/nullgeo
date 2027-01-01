use crate::geometry::{inner, Metric, PhasePoint, Vec4};

#[derive(Debug, Clone, Copy)]
pub struct Tolerances {
    pub rtol: f64,
    pub atol: f64,
}
impl Default for Tolerances {
    fn default() -> Self {
        Self {
            rtol: 1e-9,
            atol: 1e-9,
        }
    }
}

fn rhs_hamiltonian<M: Metric + ?Sized>(m: &M, s: &PhasePoint) -> (Vec4, Vec4) {
    m.hamiltonian_rhs(&s.x, &s.p)
}

pub fn rk4_step<M: Metric + ?Sized>(m: &M, s: &PhasePoint, dl: f64) -> PhasePoint {
    let (k1x, k1p) = rhs_hamiltonian(m, s);

    let s2 = PhasePoint {
        x: s.x + 0.5 * dl * k1x,
        p: s.p + 0.5 * dl * k1p,
    };
    let (k2x, k2p) = rhs_hamiltonian(m, &s2);

    let s3 = PhasePoint {
        x: s.x + 0.5 * dl * k2x,
        p: s.p + 0.5 * dl * k2p,
    };
    let (k3x, k3p) = rhs_hamiltonian(m, &s3);

    let s4 = PhasePoint {
        x: s.x + dl * k3x,
        p: s.p + dl * k3p,
    };
    let (k4x, k4p) = rhs_hamiltonian(m, &s4);

    let x = s.x + (dl / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
    let p = s.p + (dl / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);

    PhasePoint { x, p }
}

#[derive(Debug, Clone, Copy)]
pub struct StepResult {
    pub state: PhasePoint,
    pub dx_start: Vec4,
    pub dx_end: Vec4,
    pub err: f64,
    pub dl_used: f64,
    pub dl_next: f64,
    pub accepted: bool,
}

const STEP_SAFETY: f64 = 0.9;
const STEP_SHRINK_MIN: f64 = 0.2;
const STEP_GROW_MAX: f64 = 5.0;

pub fn rk45_step<M: Metric + ?Sized>(
    m: &M,
    s: &PhasePoint,
    dl: f64,
    tol: &Tolerances,
) -> StepResult {
    let k0 = rhs_hamiltonian(m, s);
    rk45_step_fsal(m, s, k0, dl, tol).0
}

pub fn rk45_step_fsal<M: Metric + ?Sized>(
    m: &M,
    s: &PhasePoint,
    k0: (Vec4, Vec4),
    dl: f64,
    tol: &Tolerances,
) -> (StepResult, (Vec4, Vec4)) {
    let (k0x, k0p) = k0;

    let stage1 = PhasePoint {
        x: s.x + dl * (1.0 / 5.0) * k0x,
        p: s.p + dl * (1.0 / 5.0) * k0p,
    };
    let (k1x, k1p) = rhs_hamiltonian(m, &stage1);

    let stage2 = PhasePoint {
        x: s.x + dl * ((3.0 / 40.0) * k0x + (9.0 / 40.0) * k1x),
        p: s.p + dl * ((3.0 / 40.0) * k0p + (9.0 / 40.0) * k1p),
    };
    let (k2x, k2p) = rhs_hamiltonian(m, &stage2);

    let stage3 = PhasePoint {
        x: s.x + dl * ((44.0 / 45.0) * k0x - (56.0 / 15.0) * k1x + (32.0 / 9.0) * k2x),
        p: s.p + dl * ((44.0 / 45.0) * k0p - (56.0 / 15.0) * k1p + (32.0 / 9.0) * k2p),
    };
    let (k3x, k3p) = rhs_hamiltonian(m, &stage3);

    let stage4 = PhasePoint {
        x: s.x
            + dl * ((19372.0 / 6561.0) * k0x - (25360.0 / 2187.0) * k1x + (64448.0 / 6561.0) * k2x
                - (212.0 / 729.0) * k3x),
        p: s.p
            + dl * ((19372.0 / 6561.0) * k0p - (25360.0 / 2187.0) * k1p + (64448.0 / 6561.0) * k2p
                - (212.0 / 729.0) * k3p),
    };
    let (k4x, k4p) = rhs_hamiltonian(m, &stage4);

    let stage5 = PhasePoint {
        x: s.x
            + dl * ((9017.0 / 3168.0) * k0x - (355.0 / 33.0) * k1x
                + (46732.0 / 5247.0) * k2x
                + (49.0 / 176.0) * k3x
                - (5103.0 / 18656.0) * k4x),
        p: s.p
            + dl * ((9017.0 / 3168.0) * k0p - (355.0 / 33.0) * k1p
                + (46732.0 / 5247.0) * k2p
                + (49.0 / 176.0) * k3p
                - (5103.0 / 18656.0) * k4p),
    };
    let (k5x, k5p) = rhs_hamiltonian(m, &stage5);

    let s5 = PhasePoint {
        x: s.x
            + dl * ((35.0 / 384.0) * k0x + (500.0 / 1113.0) * k2x + (125.0 / 192.0) * k3x
                - (2187.0 / 6784.0) * k4x
                + (11.0 / 84.0) * k5x),
        p: s.p
            + dl * ((35.0 / 384.0) * k0p + (500.0 / 1113.0) * k2p + (125.0 / 192.0) * k3p
                - (2187.0 / 6784.0) * k4p
                + (11.0 / 84.0) * k5p),
    };
    let (k6x, k6p) = rhs_hamiltonian(m, &s5);

    let err_x = dl
        * ((71.0 / 57600.0) * k0x - (71.0 / 16695.0) * k2x + (71.0 / 1920.0) * k3x
            - (17253.0 / 339200.0) * k4x
            + (22.0 / 525.0) * k5x
            - (1.0 / 40.0) * k6x);
    let err_p = dl
        * ((71.0 / 57600.0) * k0p - (71.0 / 16695.0) * k2p + (71.0 / 1920.0) * k3p
            - (17253.0 / 339200.0) * k4p
            + (22.0 / 525.0) * k5p
            - (1.0 / 40.0) * k6p);

    let err = error_norm(s, &s5, &err_x, &err_p, tol);
    let accepted = err <= 1.0;
    let scale = if err > 0.0 {
        (STEP_SAFETY * err.powf(-0.2)).clamp(STEP_SHRINK_MIN, STEP_GROW_MAX)
    } else {
        STEP_GROW_MAX
    };

    let result = StepResult {
        state: if accepted { s5 } else { *s },
        dx_start: k0x,
        dx_end: k6x,
        err,
        dl_used: dl,
        dl_next: dl * scale,
        accepted,
    };
    let k_next = if accepted { (k6x, k6p) } else { k0 };
    (result, k_next)
}

fn error_norm(
    s0: &PhasePoint,
    s5: &PhasePoint,
    err_x: &Vec4,
    err_p: &Vec4,
    tol: &Tolerances,
) -> f64 {
    let mut sum = 0.0;
    for i in 0..4 {
        let sc_x = tol.atol + tol.rtol * s0.x[i].abs().max(s5.x[i].abs());
        let rx = err_x[i] / sc_x;
        sum += rx * rx;
        let sc_p = tol.atol + tol.rtol * s0.p[i].abs().max(s5.p[i].abs());
        let rp = err_p[i] / sc_p;
        sum += rp * rp;
    }
    (sum / 8.0).sqrt()
}

pub fn hamiltonian<M: Metric + ?Sized>(m: &M, s: &PhasePoint) -> f64 {
    0.5 * inner(&m.g_inv(&s.x), &s.p, &s.p)
}
