//! Test the documented export command through the built executable.

use std::{fs, process::Command};

#[test]
fn export_failures_return_nonzero_without_discarding_the_other_output() {
    let dir = std::env::temp_dir().join(format!("vane-export-test-{}", std::process::id()));
    fs::create_dir(&dir).expect("create isolated test directory");

    let bad_vtk = dir.join("missing").join("flow.vti");
    let good_csv = dir.join("force.csv");
    let output = Command::new(env!("CARGO_BIN_EXE_vane-cli"))
        .args(["run", "--steps", "1", "--vtk"])
        .arg(&bad_vtk)
        .arg("--csv")
        .arg(&good_csv)
        .output()
        .expect("run vane-cli");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let csv = fs::read_to_string(&good_csv).expect("successful CSV remains available");

    let successful = Command::new(env!("CARGO_BIN_EXE_vane-cli"))
        .args(["run", "--steps", "1", "--csv"])
        .arg(&good_csv)
        .output()
        .expect("run normal CSV export");
    fs::remove_dir_all(dir).expect("remove isolated test directory");

    assert!(!output.status.success(), "failed export returned success: {stderr}");
    assert!(stderr.contains("Failed to export VTK"), "{stderr}");
    assert_eq!(csv.lines().count(), 2);
    assert!(successful.status.success(), "{successful:?}");
}
