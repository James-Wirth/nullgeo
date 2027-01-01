use super::camera::Camera;
use super::scene::Scene;
use super::DiskShader;
use crate::geometry::PhasePoint;
use crate::spacetimes::{SkySide, Spacetime};
use crate::tracer::{
    trace_disk, trace_with_stats, DiskCrossing, EquatorialAnnulus, Termination, TraceConfig,
    TraceStats,
};
use crate::{Error, Result};

const DISK_OPACITY_THRESHOLD: f32 = 0.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RayClass {
    Captured,
    EscapedPrimary,
    EscapedSecondary,
    Disk,
    MaxSteps,
    Stalled,
}

#[derive(Debug, Clone, Copy)]
pub enum RayOutcome {
    Captured,
    Escaped {
        side: SkySide,
        dir: [f64; 3],
        g: Option<f64>,
    },
    MaxSteps,
    Stalled,
    Saturated,
}

#[derive(Debug, Clone, Copy)]
pub struct RayInfo {
    pub outcome: RayOutcome,
    pub stats: TraceStats,
    pub disk_radiance: [f32; 3],
    pub disk_transmission: f32,
    pub first_crossing: Option<DiskCrossing>,
}

impl RayInfo {
    pub fn class(&self) -> RayClass {
        if self.disk_transmission < DISK_OPACITY_THRESHOLD {
            return RayClass::Disk;
        }
        match self.outcome {
            RayOutcome::Captured => RayClass::Captured,
            RayOutcome::Escaped {
                side: SkySide::Primary,
                ..
            } => RayClass::EscapedPrimary,
            RayOutcome::Escaped {
                side: SkySide::Secondary,
                ..
            } => RayClass::EscapedSecondary,
            RayOutcome::MaxSteps => RayClass::MaxSteps,
            RayOutcome::Stalled => RayClass::Stalled,
            RayOutcome::Saturated => RayClass::Disk,
        }
    }
}

#[derive(Debug, Clone)]
pub struct GeometryBuffer {
    pub width: usize,
    pub height: usize,
    pub samples: usize,
    pub annulus: Option<EquatorialAnnulus>,
    pub rays: Vec<RayInfo>,
    pub refined: Vec<Vec<RayInfo>>,
}

impl GeometryBuffer {
    pub fn ray(&self, sample: usize, pixel: usize) -> &RayInfo {
        &self.rays[sample * self.width * self.height + pixel]
    }

    pub fn primary(&self, pixel: usize) -> &RayInfo {
        self.ray(0, pixel)
    }

    pub fn pixel_count(&self) -> usize {
        self.width * self.height
    }

    pub fn for_each_sample<F: FnMut(&RayInfo)>(&self, pixel: usize, mut f: F) {
        let refined = &self.refined[pixel];
        if refined.is_empty() {
            for sample in 0..self.samples {
                f(self.ray(sample, pixel));
            }
        } else {
            for info in refined {
                f(info);
            }
        }
    }

    pub fn sample_count(&self, pixel: usize) -> usize {
        let refined = self.refined[pixel].len();
        if refined == 0 {
            self.samples
        } else {
            refined
        }
    }
}

pub fn trace_geometry<S: Spacetime + Sync + ?Sized>(
    spacetime: &S,
    camera: &Camera,
    scene: &Scene,
    cfg: &TraceConfig,
) -> Result<GeometryBuffer> {
    let mut cfg = *cfg;
    let mut disk_volume = None;
    if let Some(disk) = &scene.disk {
        let orbits = spacetime.circular_orbits().ok_or_else(|| {
            Error::InvalidArg("this spacetime does not support an equatorial disk".into())
        })?;
        let r_in = disk.r_in.max(orbits.isco_radius());
        if disk.r_out <= r_in {
            return Err(Error::InvalidArg(format!(
                "disk r_out = {} must exceed inner radius {} (after ISCO clamp)",
                disk.r_out, r_in
            )));
        }
        if let crate::render::DiskModel::Blackbody { t_in, .. } = disk.model {
            if !(t_in > 0.0 && t_in.is_finite()) {
                return Err(Error::InvalidArg(format!(
                    "blackbody disk needs a positive finite t_in, got {t_in}"
                )));
            }
        }
        cfg.disk = Some(EquatorialAnnulus {
            r_in,
            r_out: disk.r_out,
        });
        disk_volume = Some((disk.volume(r_in), DiskShader::new(scene, Some(r_in))));
    }

    let u_obs = camera.observer_four_velocity(spacetime)?;

    let background = |termination: Termination, ray: &PhasePoint| -> RayOutcome {
        match termination {
            Termination::Captured { .. } => RayOutcome::Captured,
            Termination::Escaped { side, dir, state } => {
                let killing_energy = state.p[0];
                let g = (killing_energy > 0.0 && killing_energy.is_finite())
                    .then(|| ray.p.dot(&u_obs) / killing_energy);
                RayOutcome::Escaped { side, dir, g }
            }
            Termination::MaxSteps { .. } => RayOutcome::MaxSteps,
            Termination::Stalled { .. } => RayOutcome::Stalled,
            Termination::Saturated { .. } | Termination::HitSurface { .. } => RayOutcome::Saturated,
        }
    };

    let probe = |ray: &PhasePoint| -> RayInfo {
        match &disk_volume {
            Some((volume, shader)) => {
                let numerator = ray.p.dot(&u_obs);
                let emission = |radius: f64, g: Option<f64>| shader.emit(radius, g);
                let result = trace_disk(spacetime, *ray, &cfg, volume, numerator, &emission);
                RayInfo {
                    outcome: background(result.termination, ray),
                    stats: result.stats,
                    disk_radiance: result.disk_radiance,
                    disk_transmission: result.disk_transmission,
                    first_crossing: result.first_crossing,
                }
            }
            None => {
                let (termination, stats) = trace_with_stats(spacetime, *ray, &cfg);
                RayInfo {
                    outcome: background(termination, ray),
                    stats,
                    disk_radiance: [0.0; 3],
                    disk_transmission: 1.0,
                    first_crossing: None,
                }
            }
        }
    };

    let (width, height) = camera.spec.res;
    let pixels = width * height;
    let generator = camera.ray_generator(spacetime)?;

    let base_offsets = camera.subpixel_offsets_for(camera.spec.supersample);
    let samples = base_offsets.len();
    let total = pixels * samples;
    let trace_index = |index: usize| {
        let sample = index / pixels;
        let pixel = index % pixels;
        probe(&generator(pixel, base_offsets[sample]))
    };
    #[cfg(feature = "parallel")]
    let rays: Vec<RayInfo> = {
        use rayon::prelude::*;
        (0..total).into_par_iter().map(trace_index).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let rays: Vec<RayInfo> = (0..total).map(trace_index).collect();

    let mut refined = vec![Vec::new(); pixels];
    if camera.spec.supersample_max > camera.spec.supersample {
        let pixel_angle = camera.spec.fov_deg.to_radians() / width.max(1) as f64;
        let mask = refinement_mask(
            &rays[..pixels],
            width,
            height,
            REFINE_CURVATURE * pixel_angle,
        );
        let flagged: Vec<usize> = (0..pixels).filter(|&p| mask[p]).collect();
        let refine_offsets = camera.subpixel_offsets_for(camera.spec.supersample_max);
        let refine_samples = refine_offsets.len();
        let refine_total = flagged.len() * refine_samples;
        let trace_refined = |index: usize| {
            let pixel = flagged[index / refine_samples];
            let offset = refine_offsets[index % refine_samples];
            probe(&generator(pixel, offset))
        };
        #[cfg(feature = "parallel")]
        let flat_refined: Vec<RayInfo> = {
            use rayon::prelude::*;
            (0..refine_total)
                .into_par_iter()
                .map(trace_refined)
                .collect()
        };
        #[cfg(not(feature = "parallel"))]
        let flat_refined: Vec<RayInfo> = (0..refine_total).map(trace_refined).collect();
        for (chunk, &pixel) in flat_refined.chunks_exact(refine_samples).zip(&flagged) {
            refined[pixel] = chunk.to_vec();
        }
    }

    Ok(GeometryBuffer {
        width,
        height,
        samples,
        annulus: cfg.disk,
        rays,
        refined,
    })
}

const REFINE_CURVATURE: f64 = 1.0;

const NEIGHBORS: [(isize, isize); 8] = [
    (-1, -1),
    (0, -1),
    (1, -1),
    (-1, 0),
    (1, 0),
    (-1, 1),
    (0, 1),
    (1, 1),
];

const AXES: [[(isize, isize); 2]; 2] = [[(-1, 0), (1, 0)], [(0, -1), (0, 1)]];

fn refinement_mask(
    primary: &[RayInfo],
    width: usize,
    height: usize,
    curvature_threshold: f64,
) -> Vec<bool> {
    let at = |i: isize, j: isize| -> Option<&RayInfo> {
        (i >= 0 && j >= 0 && i < width as isize && j < height as isize)
            .then(|| &primary[j as usize * width + i as usize])
    };
    (0..width * height)
        .map(|pixel| {
            let (i, j) = ((pixel % width) as isize, (pixel / width) as isize);
            let here = &primary[pixel];

            let on_boundary = NEIGHBORS
                .iter()
                .any(|&(di, dj)| at(i + di, j + dj).is_some_and(|n| n.class() != here.class()));
            if on_boundary {
                return true;
            }

            let RayOutcome::Escaped { dir: center, .. } = here.outcome else {
                return false;
            };
            let curvature: f64 = AXES
                .iter()
                .filter_map(|[(adi, adj), (bdi, bdj)]| {
                    let a = escaped_dir(at(i + adi, j + adj)?)?;
                    let b = escaped_dir(at(i + bdi, j + bdj)?)?;
                    Some(second_difference(a, center, b))
                })
                .sum();
            curvature > curvature_threshold
        })
        .collect()
}

fn escaped_dir(info: &RayInfo) -> Option<[f64; 3]> {
    match info.outcome {
        RayOutcome::Escaped { dir, .. } => Some(dir),
        _ => None,
    }
}

fn second_difference(a: [f64; 3], center: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [
        a[0] + b[0] - 2.0 * center[0],
        a[1] + b[1] - 2.0 * center[1],
        a[2] + b[2] - 2.0 * center[2],
    ];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}
