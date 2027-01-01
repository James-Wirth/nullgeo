use assert_cmd::Command;

fn parse_pfm_floats(bytes: &[u8]) -> Vec<f32> {
    let mut newlines = 0;
    let mut pos = 0;
    while pos < bytes.len() && newlines < 3 {
        if bytes[pos] == b'\n' {
            newlines += 1;
        }
        pos += 1;
    }
    bytes[pos..]
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

#[test]
fn analytic_cli_matches_rk45_and_supports_transfer_export() {
    let dir = std::env::temp_dir().join(format!("nullgeo_analytic_cli_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let config = dir.join("scene.toml");
    let pfm_rk = dir.join("rk45.pfm");
    let pfm_an = dir.join("analytic.pfm");
    let export = dir.join("export");

    let make_scene = |out: &std::path::Path| {
        format!(
            r#"
[metric]
kind = "kerr"
spin = 0.7
[camera]
position = [-40.0, 0.0, 20.0]
width = 16
height = 12
fov_deg = 30.0
supersample = 2
supersample_max = 2
[disk]
model = "stylized"
r_in = 0.0
r_out = 16.0
[sky]
uniform = [0.0, 0.0, 0.0]
[integrator]
tol = 1e-9
max_steps = 20000
[[output]]
path = "{}"
"#,
            out.display()
        )
    };

    std::fs::write(&config, make_scene(&pfm_rk)).unwrap();
    Command::cargo_bin("nullgeo")
        .unwrap()
        .args(["render", config.to_str().unwrap(), "--solver", "rk45"])
        .assert()
        .success();

    std::fs::write(&config, make_scene(&pfm_an)).unwrap();
    Command::cargo_bin("nullgeo")
        .unwrap()
        .args([
            "render",
            config.to_str().unwrap(),
            "--solver",
            "analytic",
            "--transfer-export",
            export.to_str().unwrap(),
        ])
        .assert()
        .success();

    let rk = parse_pfm_floats(&std::fs::read(&pfm_rk).unwrap());
    let an = parse_pfm_floats(&std::fs::read(&pfm_an).unwrap());
    assert_eq!(rk.len(), an.len());
    let mut nonzero = 0usize;
    for (i, (&a, &b)) in rk.iter().zip(&an).enumerate() {
        if a > 0.0 {
            nonzero += 1;
        }
        assert!(
            (a - b).abs() < 1e-3 * a.abs().max(1.0),
            "float {i} mismatch: rk45={a} vs analytic={b}"
        );
    }
    assert!(nonzero > 30, "expected nonzero disk pixels, got {nonzero}");
    assert!(export.join("samples.npy").exists());
    assert!(export.join("metadata.toml").exists());

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn analytic_cli_rejects_unsupported_metrics_and_skies() {
    let dir = std::env::temp_dir().join(format!(
        "nullgeo_analytic_cli_reject_{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let config = dir.join("scene.toml");
    let out = dir.join("out.pfm");

    let ellis = format!(
        r#"
[metric]
kind = "ellis"
b0 = 1.0
[camera]
position = [10.0, 1.57, 0.0]
width = 4
height = 4
[sky]
uniform = [0.0, 0.0, 0.0]
[[output]]
path = "{}"
"#,
        out.display()
    );
    std::fs::write(&config, ellis).unwrap();
    Command::cargo_bin("nullgeo")
        .unwrap()
        .args(["render", config.to_str().unwrap(), "--solver", "analytic"])
        .assert()
        .failure();

    let checker = format!(
        r#"
[metric]
kind = "kerr"
spin = 0.5
[camera]
position = [-30.0, 0.0, 10.0]
width = 4
height = 4
[sky]
checker_deg = 15.0
[[output]]
path = "{}"
"#,
        out.display()
    );
    std::fs::write(&config, checker).unwrap();
    Command::cargo_bin("nullgeo")
        .unwrap()
        .args(["render", config.to_str().unwrap(), "--solver", "analytic"])
        .assert()
        .failure();

    std::fs::remove_dir_all(&dir).ok();
}
