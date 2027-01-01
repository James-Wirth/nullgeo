use std::f64::consts::PI;

#[derive(Debug, Clone, Copy)]
pub enum QuarticRoots {
    FourReal([f64; 4]),
    TwoRealTwoComplex {
        r1: f64,
        r2: f64,
        alpha: f64,
        beta: f64,
    },
    FourComplex {
        a1: f64,
        b1: f64,
        a2: f64,
        b2: f64,
    },
}

#[derive(Clone, Copy)]
struct C64(f64, f64);

impl C64 {
    fn add(self, o: Self) -> Self {
        Self(self.0 + o.0, self.1 + o.1)
    }
    fn sub(self, o: Self) -> Self {
        Self(self.0 - o.0, self.1 - o.1)
    }
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: Self) -> Self {
        let d = o.0 * o.0 + o.1 * o.1;
        Self(
            (self.0 * o.0 + self.1 * o.1) / d,
            (self.1 * o.0 - self.0 * o.1) / d,
        )
    }
    fn scale(self, s: f64) -> Self {
        Self(self.0 * s, self.1 * s)
    }
}

fn eval_quartic(r: f64, a: f64, b: f64, c: f64) -> f64 {
    ((r * r + a) * r + b) * r + c
}

fn polish_real(mut r: f64, a: f64, b: f64, c: f64) -> f64 {
    for _ in 0..4 {
        let f = eval_quartic(r, a, b, c);
        let df = (4.0 * r * r + 2.0 * a) * r + b;
        if df.abs() < 1e-30 {
            break;
        }
        let step = f / df;
        r -= step;
        if step.abs() <= 1e-14 * (1.0 + r.abs()) {
            break;
        }
    }
    r
}

fn polish_complex(mut z: C64, a: f64, b: f64, c: f64) -> C64 {
    for _ in 0..4 {
        let z2 = z.mul(z);
        let z3 = z2.mul(z);
        let z4 = z2.mul(z2);
        let f = z4.add(z2.scale(a)).add(z.scale(b)).add(C64(c, 0.0));
        let df = z3.scale(4.0).add(z.scale(2.0 * a)).add(C64(b, 0.0));
        if df.0 * df.0 + df.1 * df.1 < 1e-60 {
            break;
        }
        let step = f.div(df);
        z = z.sub(step);
        if step.0.abs() + step.1.abs() <= 1e-14 * (1.0 + z.0.abs() + z.1.abs()) {
            break;
        }
    }
    z
}

fn largest_real_cubic_root(c2: f64, c1: f64, c0: f64) -> f64 {
    let shift = c2 / 3.0;
    let p = c1 - c2 * shift;
    let q = (2.0 * c2 * c2 * c2 - 9.0 * c2 * c1 + 27.0 * c0) / 27.0;
    let disc = 0.25 * q * q + (p / 3.0).powi(3);

    let mut y = if disc >= 0.0 {
        let s = disc.sqrt();
        (-0.5 * q + s).cbrt() + (-0.5 * q - s).cbrt() - shift
    } else {
        let r = (-p / 3.0).sqrt();
        let cos_phi = (-0.5 * q / (r * r * r)).clamp(-1.0, 1.0);
        let phi = cos_phi.acos();
        let t0 = 2.0 * r * (phi / 3.0).cos() - shift;
        let t1 = 2.0 * r * ((phi + 2.0 * PI) / 3.0).cos() - shift;
        let t2 = 2.0 * r * ((phi + 4.0 * PI) / 3.0).cos() - shift;
        t0.max(t1).max(t2)
    };

    for _ in 0..5 {
        let f = ((y + c2) * y + c1) * y + c0;
        let df = (3.0 * y + 2.0 * c2) * y + c1;
        if df.abs() < 1e-30 {
            break;
        }
        y -= f / df;
    }
    y
}

fn solve_quadratic(b: f64, c: f64) -> Result<(f64, f64), (f64, f64)> {
    let disc = b * b - 4.0 * c;
    if disc >= 0.0 {
        let s = disc.sqrt();
        let q = -0.5 * (b + if b >= 0.0 { s } else { -s });
        let (r1, r2) = if q.abs() > 1e-30 {
            (q, c / q)
        } else {
            (-0.5 * b - 0.5 * s, -0.5 * b + 0.5 * s)
        };
        Ok(if r1 <= r2 { (r1, r2) } else { (r2, r1) })
    } else {
        Err((-0.5 * b, 0.5 * (-disc).sqrt()))
    }
}

pub fn solve_depressed_quartic(a: f64, b: f64, c: f64) -> QuarticRoots {
    let scale = 1.0 + a.abs() + c.abs();
    if b.abs() <= 1e-14 * scale {
        let disc = a * a - 4.0 * c;
        if disc >= 0.0 {
            let s = disc.sqrt();
            let u1 = 0.5 * (-a - s);
            let u2 = 0.5 * (-a + s);
            return match (u1 >= 0.0, u2 >= 0.0) {
                (true, true) => {
                    let s1 = u1.sqrt();
                    let s2 = u2.sqrt();
                    let mut roots = [-s2, -s1, s1, s2];
                    roots.sort_by(|x, y| x.total_cmp(y));
                    QuarticRoots::FourReal(roots)
                }
                (false, true) => {
                    let s2 = u2.sqrt();
                    QuarticRoots::TwoRealTwoComplex {
                        r1: -s2,
                        r2: s2,
                        alpha: 0.0,
                        beta: (-u1).sqrt(),
                    }
                }
                (true, false) => {
                    let s1 = u1.sqrt();
                    QuarticRoots::TwoRealTwoComplex {
                        r1: -s1,
                        r2: s1,
                        alpha: 0.0,
                        beta: (-u2).sqrt(),
                    }
                }
                (false, false) => QuarticRoots::FourComplex {
                    a1: 0.0,
                    b1: (-u1).sqrt(),
                    a2: 0.0,
                    b2: (-u2).sqrt(),
                },
            };
        } else {
            let re = -0.5 * a;
            let im = 0.5 * (-disc).sqrt();
            let mod_u = (re * re + im * im).sqrt();
            let rx = (0.5 * (mod_u + re)).max(0.0).sqrt();
            let ry = (0.5 * (mod_u - re)).max(0.0).sqrt();
            return QuarticRoots::FourComplex {
                a1: -rx,
                b1: ry,
                a2: rx,
                b2: ry,
            };
        }
    }

    let y = largest_real_cubic_root(2.0 * a, a * a - 4.0 * c, -b * b).max(1e-30);
    let z = 0.5 * y.sqrt();
    let p = 0.5 * (a + y - b / (2.0 * z));
    let q = 0.5 * (a + y + b / (2.0 * z));

    match (solve_quadratic(2.0 * z, p), solve_quadratic(-2.0 * z, q)) {
        (Ok((r1, r2)), Ok((r3, r4))) => {
            let mut roots = [
                polish_real(r1, a, b, c),
                polish_real(r2, a, b, c),
                polish_real(r3, a, b, c),
                polish_real(r4, a, b, c),
            ];
            roots.sort_by(|x, y| x.total_cmp(y));
            QuarticRoots::FourReal(roots)
        }
        (Ok((r1, r2)), Err((al, be))) | (Err((al, be)), Ok((r1, r2))) => {
            let mut r1 = polish_real(r1, a, b, c);
            let mut r2 = polish_real(r2, a, b, c);
            if r1 > r2 {
                std::mem::swap(&mut r1, &mut r2);
            }
            let zc = polish_complex(C64(al, be), a, b, c);
            QuarticRoots::TwoRealTwoComplex {
                r1,
                r2,
                alpha: zc.0,
                beta: zc.1.abs(),
            }
        }
        (Err((a1, b1)), Err((a2, b2))) => {
            let z1 = polish_complex(C64(a1, b1), a, b, c);
            let z2 = polish_complex(C64(a2, b2), a, b, c);
            if z1.0 <= z2.0 {
                QuarticRoots::FourComplex {
                    a1: z1.0,
                    b1: z1.1.abs(),
                    a2: z2.0,
                    b2: z2.1.abs(),
                }
            } else {
                QuarticRoots::FourComplex {
                    a1: z2.0,
                    b1: z2.1.abs(),
                    a2: z1.0,
                    b2: z1.1.abs(),
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_four_real_roots() {
        let roots = [-4.0, -1.0, 2.0, 3.0];
        let a = roots[0] * roots[1]
            + roots[0] * roots[2]
            + roots[0] * roots[3]
            + roots[1] * roots[2]
            + roots[1] * roots[3]
            + roots[2] * roots[3];
        let b = -(roots[0] * roots[1] * roots[2]
            + roots[0] * roots[1] * roots[3]
            + roots[0] * roots[2] * roots[3]
            + roots[1] * roots[2] * roots[3]);
        let c = roots[0] * roots[1] * roots[2] * roots[3];
        let QuarticRoots::FourReal(got) = solve_depressed_quartic(a, b, c) else {
            panic!("expected FourReal");
        };
        for (g, w) in got.iter().zip(roots) {
            assert!((g - w).abs() < 1e-12, "got {got:?}, want {roots:?}");
        }
    }

    #[test]
    fn solves_two_real_two_complex_roots() {
        let (r1, r2, al, be) = (-3.0, -1.0, 2.0, 1.5);
        let a = r1 * r2 + (r1 + r2) * (2.0 * al) + al * al + be * be;
        let b = -(r1 * r2 * 2.0 * al + (r1 + r2) * (al * al + be * be));
        let c = r1 * r2 * (al * al + be * be);
        let QuarticRoots::TwoRealTwoComplex {
            r1: gr1,
            r2: gr2,
            alpha,
            beta,
        } = solve_depressed_quartic(a, b, c)
        else {
            panic!("expected TwoRealTwoComplex");
        };
        assert!((gr1 - r1).abs() < 1e-12);
        assert!((gr2 - r2).abs() < 1e-12);
        assert!((alpha - al).abs() < 1e-12);
        assert!((beta - be).abs() < 1e-12);
    }

    #[test]
    fn solves_four_complex_roots() {
        let (a1, b1, a2, b2) = (-1.5, 2.0, 1.5, 1.2);
        let p1 = a1 * a1 + b1 * b1;
        let p2 = a2 * a2 + b2 * b2;
        let a = p1 + p2 + 4.0 * a1 * a2;
        let b = -(2.0 * a1 * p2 + 2.0 * a2 * p1);
        let c = p1 * p2;
        let QuarticRoots::FourComplex {
            a1: ga1,
            b1: gb1,
            a2: ga2,
            b2: gb2,
        } = solve_depressed_quartic(a, b, c)
        else {
            panic!("expected FourComplex");
        };
        assert!((ga1 - a1).abs() < 1e-12);
        assert!((gb1 - b1).abs() < 1e-12);
        assert!((ga2 - a2).abs() < 1e-12);
        assert!((gb2 - b2).abs() < 1e-12);
    }
}
