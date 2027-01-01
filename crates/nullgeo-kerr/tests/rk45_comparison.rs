use nullgeo::geometry::Vec4;
use nullgeo::integrator::Tolerances;
use nullgeo::spacetimes::Kerr;
use nullgeo::{
    shade_beauty, trace_geometry, Camera, CameraPose, CameraSpec, Disk, RayOutcome, Scene, SkyMap,
    TraceConfig,
};
use nullgeo_kerr::{trace_kerr_geometry, trace_kerr_ray, RayFate};

fn test_camera(position: [f64; 3], res: (usize, usize), fov_deg: f64) -> Camera {
    Camera::new(
        CameraSpec {
            fov_deg,
            res,
            energy: 1.0,
            supersample: 1,
            supersample_max: 1,
            jitter: false,
        },
        CameraPose {
            position: Vec4::new(0.0, position[0], position[1], position[2]),
            look_at: [0.0, 0.0, 0.0],
            up: [0.0, 0.0, 1.0],
            velocity: [0.0; 3],
        },
    )
    .unwrap()
}

#[test]
fn analytic_kerr_matches_rk45_across_spins_and_inclinations() {
    let cases = [
        (0.0, [-60.0, 0.0, 20.0], 18.0),
        (0.7, [-60.1040764, 0.0, 60.1040764], 24.0),
        (0.9, [-45.0, 0.0, 6.0], 24.0),
        (-0.8, [-50.0, 0.0, 15.0], 22.0),
    ];

    for (spin, pos, fov) in cases {
        let kerr = Kerr::new(1.0, spin).unwrap();
        let cam = test_camera(pos, (24, 18), fov);
        let scene = Scene {
            sky: SkyMap::Uniform([0.0; 3]),
            sky_secondary: None,
            disk: Some(Disk::stylized(16.0)),
        };
        let cfg = TraceConfig {
            tol: Tolerances {
                rtol: 1e-10,
                atol: 1e-10,
            },
            escape_radius: 400.0,
            max_steps: 200_000,
            ..TraceConfig::default()
        };

        let rk45 = trace_geometry(&kerr, &cam, &scene, &cfg).unwrap();
        let analytic = trace_kerr_geometry(&kerr, &cam, &scene, 6).unwrap();

        let mut hits = 0usize;
        let mut captures = 0usize;
        let mut escapes = 0usize;
        let mut max_r_err = 0.0f64;
        let mut max_g_err = 0.0f64;

        for p in 0..rk45.pixel_count() {
            let a = rk45.primary(p);
            let b = analytic.primary(p);
            match (a.outcome, b.outcome) {
                (RayOutcome::Captured, RayOutcome::Captured) => captures += 1,
                (RayOutcome::Escaped { .. }, RayOutcome::Escaped { .. }) => escapes += 1,
                (RayOutcome::Saturated, RayOutcome::Saturated) => {
                    hits += 1;
                    let ca = a.first_crossing.unwrap();
                    let cb = b.first_crossing.unwrap();
                    let r_err = (ca.radius - cb.radius).abs();
                    max_r_err = max_r_err.max(r_err);
                    assert!(
                        r_err < 1e-5 * ca.radius,
                        "spin={spin} pixel={p}: r mismatch rk45={} analytic={} (err={r_err:.3e})",
                        ca.radius,
                        cb.radius
                    );
                    if let (Some(ga), Some(gb)) = (ca.g, cb.g) {
                        let g_err = (ga - gb).abs();
                        max_g_err = max_g_err.max(g_err);
                        assert!(
                            g_err < 1e-5 * ga.abs().max(1.0),
                            "spin={spin} pixel={p}: g mismatch rk45={ga} analytic={gb} (err={g_err:.3e})"
                        );
                    }
                }
                (oa, ob) => {
                    panic!("spin={spin} pixel={p}: outcome mismatch rk45={oa:?} analytic={ob:?}")
                }
            }
        }

        assert!(hits > 10, "spin={spin}: expected disk hits, got {hits}");
        assert!(captures > 0, "spin={spin}: expected captures");
        assert!(escapes > 0, "spin={spin}: expected escapes");
        assert!(
            max_r_err < 1e-5,
            "spin={spin}: max_r_err={max_r_err:.3e}, max_g_err={max_g_err:.3e}"
        );

        let img_rk45 = shade_beauty(&rk45, &scene);
        let img_an = shade_beauty(&analytic, &scene);
        for (p, (pa, pb)) in img_rk45.data.iter().zip(&img_an.data).enumerate() {
            for c in 0..3 {
                assert!(
                    (pa[c] - pb[c]).abs() < 1e-4 * pa[c].abs().max(1.0),
                    "spin={spin} pixel={p} ch={c}: beauty {} vs {}",
                    pa[c],
                    pb[c]
                );
            }
        }
    }
}

#[test]
fn multi_crossing_finds_lensed_photon_ring_orders() {
    let kerr = Kerr::new(1.0, 0.9).unwrap();
    let cam = test_camera([-45.0, 0.0, 6.0], (48, 32), 24.0);
    let u_obs = cam.observer_four_velocity(&kerr).unwrap();
    let gen = cam.ray_generator(&kerr).unwrap();

    let mut has_n0 = 0usize;
    let mut has_n1 = 0usize;
    let mut has_n2 = 0usize;
    let mut captured = 0usize;

    for pixel in 0..48 * 32 {
        let ray = gen(pixel, (0.5, 0.5));
        let tr = trace_kerr_ray(&kerr, &ray, &u_obs, 4);
        if tr.fate == RayFate::Captured {
            captured += 1;
        }
        for c in &tr.crossings {
            match c.order {
                0 => has_n0 += 1,
                1 => has_n1 += 1,
                2 => has_n2 += 1,
                _ => {}
            }
        }
        for w in tr.crossings.windows(2) {
            assert!(w[1].mino_time > w[0].mino_time);
            assert!(w[1].order > w[0].order);
        }
    }

    assert!(has_n0 > 100);
    assert!(has_n1 > 20, "expected n=1 lensed crossings, got {has_n1}");
    assert!(
        has_n2 > 0,
        "expected n=2 photon-ring crossings, got {has_n2}"
    );
    assert!(captured > 20);
}
