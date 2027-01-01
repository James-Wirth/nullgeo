use std::f64::consts::PI;

use nullgeo::geometry::{Chart, Metric, PhasePoint, Vec4};
use nullgeo::spacetimes::Kerr;

use crate::elliptic::{complete_k, jacobi_sncndn, rf};
use crate::quartic::{solve_depressed_quartic, QuarticRoots};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RayFate {
    Captured,
    Escaped,
}

#[derive(Debug, Clone, Copy)]
pub struct EquatorialCrossing {
    pub order: u32,
    pub radius: f64,
    pub g: Option<f64>,
    pub mino_time: f64,
}

#[derive(Debug, Clone)]
pub struct KerrRayTrace {
    pub fate: RayFate,
    pub crossings: Vec<EquatorialCrossing>,
    pub min_radius: f64,
}

#[derive(Debug, Clone, Copy)]
struct KerrConstants {
    m: f64,
    a: f64,
    r_plus: f64,
    r0: f64,
    mu0: f64,
    energy: f64,
    xi: f64,
    eta: f64,
    nu_r: f64,
    nu_mu: f64,
}

fn extract_constants(kerr: &Kerr, ray: &PhasePoint) -> Option<KerrConstants> {
    let m = kerr.mass();
    let a = kerr.spin();
    let a2 = a * a;
    let r_plus = kerr.outer_horizon();
    let r0 = kerr.radius(&ray.x);
    if !(r0 > r_plus && ray.p[0].is_finite() && ray.p[0] != 0.0) {
        return None;
    }

    let (dx, _) = kerr.hamiltonian_rhs(&ray.x, &ray.p);
    let (px, py, pz) = (ray.x[1], ray.x[2], ray.x[3]);
    let r2 = r0 * r0;
    let mu0 = (pz / r0).clamp(-1.0, 1.0);
    let sigma = r2 + a2 * mu0 * mu0;
    let delta = r2 - 2.0 * m * r0 + a2;
    if delta <= 0.0 {
        return None;
    }

    let energy = ray.p[0];
    let l_z = -(px * ray.p[2] - py * ray.p[1]);
    let xi = l_z / energy;

    let r_dot = (r2 * r0 * (px * dx[1] + py * dx[2]) + r0 * (r2 + a2) * pz * dx[3])
        / (r2 * r2 + a2 * pz * pz).max(1e-300);
    let mu_dot = (dx[3] - mu0 * r_dot) / r0;

    let term = r2 + a2 - a * xi;
    let k_norm = (term * term - (sigma * r_dot / energy).powi(2)) / delta;
    let eta = k_norm - (xi - a) * (xi - a);

    Some(KerrConstants {
        m,
        a,
        r_plus,
        r0,
        mu0,
        energy,
        xi,
        eta,
        nu_r: if r_dot < 0.0 { -1.0 } else { 1.0 },
        nu_mu: if mu_dot < 0.0 { -1.0 } else { 1.0 },
    })
}

struct PolarSchedule {
    tau0: f64,
    half_period: f64,
}

impl PolarSchedule {
    fn from_constants(c: &KerrConstants) -> Option<Self> {
        if c.eta <= 0.0 {
            return None;
        }
        let a2 = c.a * c.a;
        let (g0, quarter_period) = if a2 <= 1e-24 * (c.xi * c.xi + c.eta) {
            let l = (c.xi * c.xi + c.eta).sqrt();
            let mu_plus = (c.eta / (c.xi * c.xi + c.eta)).sqrt();
            let ratio = (c.mu0.abs() / mu_plus).clamp(0.0, 1.0);
            (ratio.asin() / l, 0.5 * PI / l)
        } else {
            let delta = 0.5 * (1.0 - (c.xi * c.xi + c.eta) / a2);
            let disc = (delta * delta + c.eta / a2).sqrt();
            let (u_plus, u_minus) = if delta >= 0.0 {
                let up = delta + disc;
                (up, c.eta / (a2 * up))
            } else {
                let um = disc - delta;
                (c.eta / (a2 * um), um)
            };
            let mu2 = c.mu0 * c.mu0;
            let x1 = (1.0 - mu2 / u_plus).max(0.0);
            let x2 = 1.0 + mu2 / u_minus;
            let g0 = (c.mu0.abs() / c.eta.sqrt()) * rf(1.0, x1, x2);
            let k_theta = u_plus / (u_plus + u_minus);
            let alpha = c.a.abs() * (u_plus + u_minus).sqrt();
            let quarter = complete_k(k_theta) / alpha;
            (g0, quarter)
        };

        let half_period = 2.0 * quarter_period;
        let tau0 = if c.mu0 == 0.0 {
            half_period
        } else if c.nu_mu * c.mu0 < 0.0 {
            g0
        } else {
            half_period - g0
        };
        Some(Self { tau0, half_period })
    }

    fn crossing_time(&self, order: u32) -> f64 {
        self.tau0 + (order as f64) * self.half_period
    }
}

enum RadialMotion {
    FourRealOuter {
        roots: [f64; 4],
        r31: f64,
        r41: f64,
        k: f64,
        inv_g: f64,
        tau_turn: f64,
        tau_max: f64,
        bounces: bool,
        tau_start: f64,
    },
    FourRealInner {
        roots: [f64; 4],
        r32: f64,
        r42: f64,
        k: f64,
        inv_g: f64,
        tau_turn: f64,
        tau_max: f64,
        bounces: bool,
        tau_start: f64,
    },
    TwoRealOuter {
        r1: f64,
        r2: f64,
        a_len: f64,
        b_len: f64,
        k: f64,
        sqrt_ab: f64,
        tau_turn: f64,
        tau_max: f64,
        bounces: bool,
        tau_start: f64,
        inward_capture: bool,
    },
    NoCrossings,
}

fn four_real_outer_integral(roots: [f64; 4], r: f64) -> f64 {
    let [r1, r2, r3, r4] = roots;
    if r <= r4 {
        return 0.0;
    }
    let r31 = r3 - r1;
    let r32 = r3 - r2;
    let r41 = r4 - r1;
    let r42 = r4 - r2;
    let r43 = r4 - r3;
    let inv_g = 0.5 * (r31 * r42).sqrt();
    let k = (r32 * r41) / (r31 * r42);
    if r.is_infinite() {
        let x_inf = (r31 / r41).sqrt();
        return x_inf * rf(r43 / r41, r43 / r42, 1.0) / inv_g;
    }
    let x2 = ((r - r4) * r31) / ((r - r3) * r41);
    let x = x2.max(0.0).sqrt();
    x * rf((1.0 - x2).max(0.0), (1.0 - k * x2).max(0.0), 1.0) / inv_g
}

fn four_real_inner_integral(roots: [f64; 4], r: f64) -> f64 {
    let [r1, r2, r3, r4] = roots;
    if r >= r3 {
        return 0.0;
    }
    let r31 = r3 - r1;
    let r32 = r3 - r2;
    let r41 = r4 - r1;
    let r42 = r4 - r2;
    let inv_g = 0.5 * (r31 * r42).sqrt();
    let k = (r32 * r41) / (r31 * r42);
    let x2 = ((r3 - r) * r42) / ((r4 - r) * r32);
    let x = x2.max(0.0).sqrt();
    x * rf((1.0 - x2).max(0.0), (1.0 - k * x2).max(0.0), 1.0) / inv_g
}

fn two_real_integral(r1: f64, r2: f64, a_len: f64, b_len: f64, k: f64, r: f64) -> f64 {
    if r <= r2 {
        return 0.0;
    }
    let c = if r.is_infinite() {
        (a_len - b_len) / (a_len + b_len)
    } else {
        let t1 = a_len * (r - r1);
        let t2 = b_len * (r - r2);
        ((t1 - t2) / (t1 + t2)).clamp(-1.0, 1.0)
    };
    let s2 = (1.0 - c * c).max(0.0);
    let s = s2.sqrt();
    let f_val = if c >= 0.0 {
        s * rf(c * c, (1.0 - k * s2).max(0.0), 1.0)
    } else {
        2.0 * complete_k(k) - s * rf(c * c, (1.0 - k * s2).max(0.0), 1.0)
    };
    f_val / (a_len * b_len).sqrt()
}

impl RadialMotion {
    fn from_constants(c: &KerrConstants) -> (Self, RayFate, f64) {
        let a2 = c.a * c.a;
        let qa = a2 - c.xi * c.xi - c.eta;
        let qb = 2.0 * c.m * (c.eta + (c.xi - c.a) * (c.xi - c.a));
        let qc = -a2 * c.eta;

        match solve_depressed_quartic(qa, qb, qc) {
            QuarticRoots::FourReal(roots) => {
                let [r1, r2, r3, r4] = roots;
                let r31 = r3 - r1;
                let r32 = r3 - r2;
                let r41 = r4 - r1;
                let r42 = r4 - r2;
                let inv_g = 0.5 * (r31 * r42).sqrt();
                let k = (r32 * r41) / (r31 * r42);

                if c.r0 >= r4 - 1e-11 && r4 > c.r_plus {
                    let i_r0 = four_real_outer_integral(roots, c.r0.max(r4));
                    let i_inf = four_real_outer_integral(roots, f64::INFINITY);
                    if c.nu_r < 0.0 {
                        let motion = Self::FourRealOuter {
                            roots,
                            r31,
                            r41,
                            k,
                            inv_g,
                            tau_turn: i_r0,
                            tau_max: i_r0 + i_inf,
                            bounces: true,
                            tau_start: 0.0,
                        };
                        (motion, RayFate::Escaped, r4)
                    } else {
                        let motion = Self::FourRealOuter {
                            roots,
                            r31,
                            r41,
                            k,
                            inv_g,
                            tau_turn: 0.0,
                            tau_max: i_inf - i_r0,
                            bounces: false,
                            tau_start: i_r0,
                        };
                        (motion, RayFate::Escaped, c.r0)
                    }
                } else if c.r0 >= r4 - 1e-11 {
                    let i_r0 = four_real_outer_integral(roots, c.r0.max(r4));
                    let i_rp = four_real_outer_integral(roots, c.r_plus.max(r4));
                    let i_inf = four_real_outer_integral(roots, f64::INFINITY);
                    if c.nu_r < 0.0 {
                        let motion = Self::FourRealOuter {
                            roots,
                            r31,
                            r41,
                            k,
                            inv_g,
                            tau_turn: i_r0,
                            tau_max: (i_r0 - i_rp).max(0.0),
                            bounces: true,
                            tau_start: 0.0,
                        };
                        (motion, RayFate::Captured, c.r_plus)
                    } else {
                        let motion = Self::FourRealOuter {
                            roots,
                            r31,
                            r41,
                            k,
                            inv_g,
                            tau_turn: 0.0,
                            tau_max: (i_inf - i_r0).max(0.0),
                            bounces: false,
                            tau_start: i_r0,
                        };
                        (motion, RayFate::Escaped, c.r0)
                    }
                } else {
                    let i_r0 = four_real_inner_integral(roots, c.r0.min(r3));
                    let i_rp = four_real_inner_integral(roots, c.r_plus.max(r2));
                    if c.nu_r > 0.0 {
                        let motion = Self::FourRealInner {
                            roots,
                            r32,
                            r42,
                            k,
                            inv_g,
                            tau_turn: i_r0,
                            tau_max: i_r0 + i_rp,
                            bounces: true,
                            tau_start: 0.0,
                        };
                        (motion, RayFate::Captured, c.r_plus)
                    } else {
                        let motion = Self::FourRealInner {
                            roots,
                            r32,
                            r42,
                            k,
                            inv_g,
                            tau_turn: 0.0,
                            tau_max: (i_rp - i_r0).max(0.0),
                            bounces: false,
                            tau_start: i_r0,
                        };
                        (motion, RayFate::Captured, c.r_plus)
                    }
                }
            }
            QuarticRoots::TwoRealTwoComplex {
                r1,
                r2,
                alpha,
                beta,
            } => {
                let a_len = ((alpha - r2).powi(2) + beta * beta).sqrt();
                let b_len = ((alpha - r1).powi(2) + beta * beta).sqrt();
                let k = (((a_len + b_len).powi(2) - (r2 - r1).powi(2)) / (4.0 * a_len * b_len))
                    .clamp(0.0, 1.0 - 1e-15);
                let sqrt_ab = (a_len * b_len).sqrt();

                let i_r0 = two_real_integral(r1, r2, a_len, b_len, k, c.r0.max(r2));
                let i_inf = two_real_integral(r1, r2, a_len, b_len, k, f64::INFINITY);

                if r2 > c.r_plus {
                    if c.nu_r < 0.0 {
                        let motion = Self::TwoRealOuter {
                            r1,
                            r2,
                            a_len,
                            b_len,
                            k,
                            sqrt_ab,
                            tau_turn: i_r0,
                            tau_max: i_r0 + i_inf,
                            bounces: true,
                            tau_start: 0.0,
                            inward_capture: false,
                        };
                        (motion, RayFate::Escaped, r2)
                    } else {
                        let motion = Self::TwoRealOuter {
                            r1,
                            r2,
                            a_len,
                            b_len,
                            k,
                            sqrt_ab,
                            tau_turn: 0.0,
                            tau_max: (i_inf - i_r0).max(0.0),
                            bounces: false,
                            tau_start: i_r0,
                            inward_capture: false,
                        };
                        (motion, RayFate::Escaped, c.r0)
                    }
                } else if c.nu_r < 0.0 {
                    let i_rp = two_real_integral(r1, r2, a_len, b_len, k, c.r_plus.max(r2));
                    let motion = Self::TwoRealOuter {
                        r1,
                        r2,
                        a_len,
                        b_len,
                        k,
                        sqrt_ab,
                        tau_turn: i_r0,
                        tau_max: (i_r0 - i_rp).max(0.0),
                        bounces: false,
                        tau_start: i_r0,
                        inward_capture: true,
                    };
                    (motion, RayFate::Captured, c.r_plus)
                } else {
                    let motion = Self::TwoRealOuter {
                        r1,
                        r2,
                        a_len,
                        b_len,
                        k,
                        sqrt_ab,
                        tau_turn: 0.0,
                        tau_max: (i_inf - i_r0).max(0.0),
                        bounces: false,
                        tau_start: i_r0,
                        inward_capture: false,
                    };
                    (motion, RayFate::Escaped, c.r0)
                }
            }
            QuarticRoots::FourComplex { .. } => {
                let fate = if c.nu_r < 0.0 {
                    RayFate::Captured
                } else {
                    RayFate::Escaped
                };
                let min_r = if fate == RayFate::Captured {
                    c.r_plus
                } else {
                    c.r0
                };
                (Self::NoCrossings, fate, min_r)
            }
        }
    }

    fn tau_max(&self) -> f64 {
        match *self {
            Self::FourRealOuter { tau_max, .. }
            | Self::FourRealInner { tau_max, .. }
            | Self::TwoRealOuter { tau_max, .. } => tau_max,
            Self::NoCrossings => 0.0,
        }
    }

    fn radius_at(&self, tau: f64) -> Option<f64> {
        match *self {
            Self::FourRealOuter {
                roots,
                r31,
                r41,
                k,
                inv_g,
                tau_turn,
                tau_max,
                bounces,
                tau_start,
                ..
            } => {
                if tau <= 0.0 || tau >= tau_max {
                    return None;
                }
                let u = if bounces {
                    (tau - tau_turn).abs()
                } else {
                    tau_start + tau
                };
                let (sn, _, _) = jacobi_sncndn(inv_g * u, k);
                let s2 = sn * sn;
                let denom = r31 - r41 * s2;
                if denom <= 0.0 {
                    return None;
                }
                Some((roots[3] * r31 - roots[2] * r41 * s2) / denom)
            }
            Self::FourRealInner {
                roots,
                r32,
                r42,
                k,
                inv_g,
                tau_turn,
                tau_max,
                bounces,
                tau_start,
            } => {
                if tau <= 0.0 || tau >= tau_max {
                    return None;
                }
                let u = if bounces {
                    (tau - tau_turn).abs()
                } else {
                    tau_start + tau
                };
                let (sn, _, _) = jacobi_sncndn(inv_g * u, k);
                let s2 = sn * sn;
                let denom = r42 - r32 * s2;
                if denom <= 0.0 {
                    return None;
                }
                Some((roots[2] * r42 - roots[3] * r32 * s2) / denom)
            }
            Self::TwoRealOuter {
                r1,
                r2,
                a_len,
                b_len,
                k,
                sqrt_ab,
                tau_turn,
                tau_max,
                bounces,
                tau_start,
                inward_capture,
            } => {
                if tau <= 0.0 || tau >= tau_max {
                    return None;
                }
                let u = if inward_capture {
                    tau_start - tau
                } else if bounces {
                    (tau - tau_turn).abs()
                } else {
                    tau_start + tau
                };
                let (_, cn, _) = jacobi_sncndn(sqrt_ab * u, k);
                let denom = b_len * (1.0 + cn) - a_len * (1.0 - cn);
                if denom <= 0.0 {
                    return None;
                }
                Some((b_len * r2 * (1.0 + cn) - a_len * r1 * (1.0 - cn)) / denom)
            }
            Self::NoCrossings => None,
        }
    }
}

pub fn circular_orbit_g(kerr: &Kerr, r: f64, energy: f64, xi: f64, numerator: f64) -> Option<f64> {
    let m = kerr.mass();
    let a = kerr.spin();
    let sqrt_m = m.sqrt();
    let sense = if a >= 0.0 { 1.0 } else { -1.0 };
    let omega = sense * sqrt_m / (r.powf(1.5) + a.abs() * sqrt_m);

    let g_tt = -(1.0 - 2.0 * m / r);
    let g_tphi = -2.0 * m * a / r;
    let g_phiphi = r * r + a * a + 2.0 * m * a * a / r;
    let norm_sq = g_tt + 2.0 * omega * g_tphi + omega * omega * g_phiphi;
    if norm_sq >= 0.0 {
        return None;
    }
    let u_t = 1.0 / (-norm_sq).sqrt();
    let denom = energy * u_t * (1.0 - omega * xi);
    (denom != 0.0 && denom.is_finite()).then_some(numerator / denom)
}

pub fn trace_kerr_ray(kerr: &Kerr, ray: &PhasePoint, u_obs: &Vec4, max_order: u32) -> KerrRayTrace {
    let Some(c) = extract_constants(kerr, ray) else {
        return KerrRayTrace {
            fate: RayFate::Captured,
            crossings: Vec::new(),
            min_radius: kerr.radius(&ray.x),
        };
    };

    let (radial, fate, min_radius) = RadialMotion::from_constants(&c);
    let mut crossings = Vec::new();

    if let Some(polar) = PolarSchedule::from_constants(&c) {
        let tau_max = radial.tau_max();
        let numerator = ray.p.dot(u_obs);
        for order in 0..=max_order {
            let tau = polar.crossing_time(order);
            if tau >= tau_max {
                break;
            }
            if let Some(r) = radial.radius_at(tau) {
                if r > c.r_plus && r.is_finite() {
                    let g = circular_orbit_g(kerr, r, c.energy, c.xi, numerator);
                    crossings.push(EquatorialCrossing {
                        order,
                        radius: r,
                        g,
                        mino_time: tau,
                    });
                }
            }
        }
    }

    KerrRayTrace {
        fate,
        crossings,
        min_radius,
    }
}
