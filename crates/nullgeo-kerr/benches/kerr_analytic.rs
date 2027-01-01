use std::time::Instant;

use nullgeo::geometry::Vec4;
use nullgeo::spacetimes::Kerr;
use nullgeo::{trace_geometry, Camera, CameraPose, CameraSpec, Disk, Scene, SkyMap, TraceConfig};
use nullgeo_kerr::{trace_kerr_geometry, trace_kerr_image};

const WIDTH: usize = 96;
const HEIGHT: usize = 54;

fn camera(supersample: usize) -> Camera {
    Camera::new(
        CameraSpec {
            fov_deg: 24.0,
            res: (WIDTH, HEIGHT),
            energy: 1.0,
            supersample,
            supersample_max: supersample,
            jitter: false,
        },
        CameraPose {
            position: Vec4::new(0.0, -45.0, 0.0, 6.0),
            look_at: [0.0, 0.0, 0.0],
            up: [0.0, 0.0, 1.0],
            velocity: [0.0; 3],
        },
    )
    .unwrap()
}

fn time<T>(label: &str, run: impl FnOnce() -> T) -> T {
    let start = Instant::now();
    let value = run();
    println!("{label:<32} {:>8.4} s", start.elapsed().as_secs_f64());
    value
}

fn main() {
    let kerr = Kerr::new(1.0, 0.9).unwrap();
    let scene = Scene {
        sky: SkyMap::Uniform([0.0; 3]),
        sky_secondary: None,
        disk: Some(Disk::blackbody(14.0, 10_000.0)),
    };
    let cfg = TraceConfig {
        escape_radius: 200.0,
        max_steps: 50_000,
        ..TraceConfig::default()
    };

    println!("Kerr a=0.9 thin blackbody disk, {WIDTH}x{HEIGHT}");
    time("RK45 uniform 3x3", || {
        trace_geometry(&kerr, &camera(3), &scene, &cfg).unwrap()
    });
    time("Analytic uniform 3x3 (n<=4)", || {
        trace_kerr_geometry(&kerr, &camera(3), &scene, 4).unwrap()
    });
    time("Analytic multi-cross 3x3 (n<=4)", || {
        trace_kerr_image(&kerr, &camera(3), 4).unwrap()
    });
}
