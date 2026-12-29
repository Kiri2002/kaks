//! End-to-end tests for the `knks` binary against reference output.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn data_path(name: &str) -> PathBuf {
    manifest_dir().join("tests").join("data").join(name)
}

fn temp_output(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!("kaks-knks-{label}-{}.out", std::process::id()))
}

fn run_knks(
    label: &str,
    coding_argument: &std::ffi::OsStr,
    extra: &[&str],
) -> (std::process::Output, PathBuf, PathBuf) {
    let output = temp_output(label);
    let details = temp_output(&format!("{label}-details"));
    let mut command = Command::new(env!("CARGO_BIN_EXE_knks"));
    command
        .arg("-i")
        .arg(data_path("noncoding.axt"))
        .arg("-j")
        .arg(coding_argument)
        .arg("-o")
        .arg(&output)
        .args(extra);
    let result = command.output().expect("failed to run knks");
    (result, output, details)
}

#[test]
fn coding_ks_matches_cpp_reference() {
    let coding = data_path("coding.axt");
    let output = temp_output("coding");
    let details = temp_output("coding-details");

    let result = Command::new(env!("CARGO_BIN_EXE_knks"))
        .arg("-i")
        .arg(data_path("noncoding.axt"))
        .arg("-j")
        .arg(&coding)
        .arg("-o")
        .arg(&output)
        .arg("-d")
        .arg(&details)
        .output()
        .expect("failed to run knks");

    assert!(
        result.status.success(),
        "knks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read_to_string(&output).expect("non-coding output was not written");
    let expected = fs::read_to_string(data_path("knks.out")).expect("missing non-coding golden");
    assert_eq!(
        actual, expected,
        "non-coding output differs from the reference"
    );

    let actual_details = fs::read_to_string(&details).expect("coding details were not written");
    let expected_details =
        fs::read_to_string(data_path("knks.cds")).expect("missing coding-details golden");
    assert_eq!(
        actual_details, expected_details,
        "coding details differ from the reference"
    );

    let _ = fs::remove_file(output);
    let _ = fs::remove_file(details);
}

#[test]
fn numeric_rate_mode_matches_cpp_reference() {
    let (result, output, _details) = run_knks("rate", std::ffi::OsStr::new("0.5"), &[]);
    assert!(
        result.status.success(),
        "knks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read_to_string(&output).expect("non-coding output was not written");
    let expected =
        fs::read_to_string(data_path("knks.rate.out")).expect("missing rate-mode golden");
    assert_eq!(
        actual, expected,
        "rate-mode output differs from the reference"
    );
    let _ = fs::remove_file(output);
}

#[test]
fn mitochondrial_code_matches_cpp_reference() {
    let coding = data_path("coding.axt");
    let output = temp_output("code2");
    let details = temp_output("code2-details");

    let result = Command::new(env!("CARGO_BIN_EXE_knks"))
        .arg("-i")
        .arg(data_path("noncoding.axt"))
        .arg("-j")
        .arg(&coding)
        .arg("-o")
        .arg(&output)
        .arg("-d")
        .arg(&details)
        .arg("-c")
        .arg("2")
        .output()
        .expect("failed to run knks");

    assert!(
        result.status.success(),
        "knks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read_to_string(&output).expect("non-coding output was not written");
    let expected = fs::read_to_string(data_path("knks.code2.out")).expect("missing code-2 golden");
    assert_eq!(
        actual, expected,
        "code-2 non-coding output differs from the reference"
    );

    let actual_details = fs::read_to_string(&details).expect("coding details were not written");
    let expected_details =
        fs::read_to_string(data_path("knks.code2.cds")).expect("missing code-2 details golden");
    assert_eq!(
        actual_details, expected_details,
        "code-2 coding details differ from the reference"
    );

    let _ = fs::remove_file(output);
    let _ = fs::remove_file(details);
}
