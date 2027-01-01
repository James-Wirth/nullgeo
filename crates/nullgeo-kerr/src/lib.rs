#![forbid(unsafe_code)]

pub mod elliptic;
pub mod quartic;
pub mod solver;

pub use solver::{circular_orbit_g, trace_kerr_ray, EquatorialCrossing, KerrRayTrace, RayFate};

use nullgeo::spacetimes::Kerr;
use nullgeo::{
    planck_xyz, shakura_sunyaev_peak_radius, shakura_sunyaev_temperature, xyz_to_linear_srgb,
    Camera, CircularOrbits, Disk, DiskCrossing, DiskModel, EquatorialAnnulus, Error,
    GeometryBuffer, RayInfo, RayOutcome, Result, Scene, SkySide, TraceStats,
};

pub fn trace_kerr_image(kerr: &Kerr, camera: &Camera, max_order: u32) -> Result<Vec<KerrRayTrace>> {
    let u_obs = camera.observer_four_velocity(kerr)?;
    let generator = camera.ray_generator(kerr)?;
    let (width, height) = camera.spec.res;
    let pixels = width * height;
    let offsets = camera.subpixel_offsets_for(camera.spec.supersample);
    let total = pixels * offsets.len();

    let trace_index = |index: usize| {
        let sample = index / pixels;
        let pixel = index % pixels;
        let ray = generator(pixel, offsets[sample]);
        trace_kerr_ray(kerr, &ray, &u_obs, max_order)
    };

    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        Ok((0..total).into_par_iter().map(trace_index).collect())
    }
    #[cfg(not(feature = "parallel"))]
    {
        Ok((0..total).map(trace_index).collect())
    }
}

fn shade_thin_disk(disk: &Disk, r_in: f64, y_ref: f64, radius: f64, g: Option<f64>) -> [f32; 3] {
    let Some(g) = g else {
        return [0.0; 3];
    };
    match disk.model {
        DiskModel::Stylized {
            emissivity_index,
            g_power,
        } => {
            let brightness = (g.powf(g_power) * (radius / r_in).powf(-emissivity_index)) as f32;
            [brightness; 3]
        }
        DiskModel::Blackbody {
            t_in,
            doppler_beaming,
            redshift_color,
            ..
        } => {
            let t_emitted = shakura_sunyaev_temperature(t_in, r_in, radius);
            let t_color = if redshift_color {
                g * t_emitted
            } else {
                t_emitted
            };
            let t_bright = if doppler_beaming {
                g * t_emitted
            } else {
                t_emitted
            };
            let xyz = planck_xyz(t_color);
            if xyz[1] <= 0.0 || y_ref <= 0.0 {
                return [0.0; 3];
            }
            let scale = if t_bright == t_color {
                1.0 / y_ref
            } else {
                planck_xyz(t_bright)[1] / (xyz[1] * y_ref)
            };
            xyz_to_linear_srgb(xyz.map(|c| c * scale)).map(|c| c as f32)
        }
    }
}

pub fn trace_kerr_geometry(
    kerr: &Kerr,
    camera: &Camera,
    scene: &Scene,
    max_order: u32,
) -> Result<GeometryBuffer> {
    let disk_setup = if let Some(disk) = scene.disk {
        let r_in = disk.r_in.max(kerr.isco_radius());
        if disk.r_out <= r_in {
            return Err(Error::InvalidArg(format!(
                "disk r_out = {} must exceed inner radius {} (after ISCO clamp)",
                disk.r_out, r_in
            )));
        }
        let y_ref = match disk.model {
            DiskModel::Stylized { .. } => 1.0,
            DiskModel::Blackbody {
                t_in,
                optical_depth,
                aspect_ratio,
                ..
            } => {
                if !(t_in > 0.0 && t_in.is_finite()) {
                    return Err(Error::InvalidArg(format!(
                        "blackbody disk needs a positive finite t_in, got {t_in}"
                    )));
                }
                if aspect_ratio != 0.0 || !optical_depth.is_infinite() {
                    return Err(Error::InvalidArg(
                        "trace_kerr_geometry supports thin opaque disks (aspect_ratio = 0, optical_depth = inf)".into(),
                    ));
                }
                let t_peak =
                    shakura_sunyaev_temperature(t_in, r_in, shakura_sunyaev_peak_radius(r_in));
                planck_xyz(t_peak)[1]
            }
        };
        Some((
            disk,
            EquatorialAnnulus {
                r_in,
                r_out: disk.r_out,
            },
            y_ref,
        ))
    } else {
        None
    };

    let u_obs = camera.observer_four_velocity(kerr)?;
    let generator = camera.ray_generator(kerr)?;
    let (width, height) = camera.spec.res;
    let pixels = width * height;
    let offsets = camera.subpixel_offsets_for(camera.spec.supersample);
    let samples = offsets.len();
    let total = pixels * samples;

    let probe = |pixel: usize, offset: (f64, f64)| -> RayInfo {
        let ray = generator(pixel, offset);
        let trace = trace_kerr_ray(kerr, &ray, &u_obs, max_order);
        let mut stats = TraceStats {
            affine_length: 0.0,
            coord_time: 0.0,
            equatorial_crossings: trace.crossings.len(),
            min_radius: trace.min_radius,
            steps_accepted: 0,
            steps_rejected: 0,
        };

        if let Some((disk, annulus, y_ref)) = disk_setup {
            if let Some(hit) = trace
                .crossings
                .iter()
                .find(|c| (annulus.r_in..=annulus.r_out).contains(&c.radius))
            {
                stats.equatorial_crossings = hit.order as usize;
                let radiance = shade_thin_disk(&disk, annulus.r_in, y_ref, hit.radius, hit.g);
                return RayInfo {
                    outcome: RayOutcome::Saturated,
                    stats,
                    disk_radiance: radiance,
                    disk_transmission: 0.0,
                    first_crossing: Some(DiskCrossing {
                        radius: hit.radius,
                        g: hit.g,
                    }),
                };
            }
        }

        let outcome = match trace.fate {
            RayFate::Captured => RayOutcome::Captured,
            RayFate::Escaped => {
                let killing_energy = ray.p[0];
                let g = (killing_energy > 0.0 && killing_energy.is_finite())
                    .then(|| ray.p.dot(&u_obs) / killing_energy);
                RayOutcome::Escaped {
                    side: SkySide::Primary,
                    dir: [0.0, 0.0, 1.0],
                    g,
                }
            }
        };

        RayInfo {
            outcome,
            stats,
            disk_radiance: [0.0; 3],
            disk_transmission: 1.0,
            first_crossing: None,
        }
    };

    let trace_index = |index: usize| {
        let sample = index / pixels;
        let pixel = index % pixels;
        probe(pixel, offsets[sample])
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
        let mask = class_boundary_mask(&rays[..pixels], width, height);
        let flagged: Vec<usize> = (0..pixels).filter(|&p| mask[p]).collect();
        let refine_offsets = camera.subpixel_offsets_for(camera.spec.supersample_max);
        let refine_samples = refine_offsets.len();
        let refine_total = flagged.len() * refine_samples;
        let trace_refined = |index: usize| {
            let pixel = flagged[index / refine_samples];
            let offset = refine_offsets[index % refine_samples];
            probe(pixel, offset)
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
        annulus: disk_setup.map(|(_, a, _)| a),
        rays,
        refined,
    })
}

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

fn class_boundary_mask(primary: &[RayInfo], width: usize, height: usize) -> Vec<bool> {
    let at = |i: isize, j: isize| -> Option<&RayInfo> {
        (i >= 0 && j >= 0 && i < width as isize && j < height as isize)
            .then(|| &primary[j as usize * width + i as usize])
    };
    (0..width * height)
        .map(|pixel| {
            let (i, j) = ((pixel % width) as isize, (pixel / width) as isize);
            let here = primary[pixel].class();
            NEIGHBORS
                .iter()
                .any(|&(di, dj)| at(i + di, j + dj).is_some_and(|n| n.class() != here))
        })
        .collect()
}
