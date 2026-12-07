//! End-to-end tests for `vane-cli airfoil`, run through the built binary.

use std::process::Command;

fn airfoil(args: &[&str]) -> (i32, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_vane-cli"))
        .arg("airfoil")
        .args(args)
        .env("NO_COLOR", "1")
        .output()
        .expect("run vane-cli");
    (
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stdout).into_owned(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// Parse the "Trailing edge: x=..., y=..." line.
fn trailing_edge(stdout: &str) -> (f64, f64) {
    let line = stdout.lines().find(|l| l.starts_with("Trailing edge:")).expect("trailing edge line");
    let nums: Vec<f64> = line
        .split(|c: char| c == '=' || c == ',')
        .filter_map(|s| s.trim().parse().ok())
        .collect();
    (nums[0], nums[1])
}

#[test]
fn trailing_edge_is_at_the_chord_for_small_point_counts() {
    for points in ["0", "1", "6", "10", "50"] {
        let (code, stdout, stderr) = airfoil(&["--code", "0012", "--chord", "100", "--points", points]);
        assert_eq!(code, 0, "--points {}: {}", points, stderr);
        let (x, _) = trailing_edge(&stdout);
        assert!((x - 100.0).abs() < 1e-3, "--points {}: trailing edge x={}", points, x);
    }
}

#[test]
fn any_four_digit_code_is_honoured() {
    // 6409 is listed in the README; it used to fall back silently to 0012.
    let (_, s0012, _) = airfoil(&["--code", "0012", "--points", "50"]);
    let (code, s6409, stderr) = airfoil(&["--code", "6409", "--points", "50"]);
    assert_eq!(code, 0, "{}", stderr);
    assert_ne!(trailing_edge(&s0012), trailing_edge(&s6409));
    // A cambered section's trailing edge sits close to the chord line, unlike the
    // symmetric one which keeps the open-trailing-edge half thickness.
    let (_, y) = trailing_edge(&s6409);
    assert!(y.abs() < 0.2, "6409 trailing edge y={}", y);
}

#[test]
fn invalid_codes_are_rejected() {
    for bad in ["12", "abcd", "00120", "2012", "0000"] {
        let (code, _, stderr) = airfoil(&["--code", bad]);
        assert_eq!(code, 2, "code {} should be rejected", bad);
        assert!(stderr.contains("invalid NACA 4-digit code"), "code {}: {}", bad, stderr);
    }
}
