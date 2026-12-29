//! End-to-end tests for the companion binaries against reference output.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn temp_output(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!("kaks-helper-{label}-{}.out", std::process::id()))
}

#[test]
fn axtconvertor_matches_cpp_reference_for_supported_formats() {
    let formats = [
        ("clustal.aln", "clustal.axt"),
        ("msf.msf", "msf.axt"),
        ("nexus.nex", "nexus.axt"),
        ("phylip.phy", "phylip.axt"),
        ("pir.pir", "pir.axt"),
    ];

    for (input_name, golden_name) in formats {
        let input = manifest_dir()
            .join("tests")
            .join("data")
            .join("formats")
            .join(input_name);
        let golden = manifest_dir()
            .join("tests")
            .join("data")
            .join("formats")
            .join(golden_name);
        let output = temp_output(input_name);

        let result = Command::new(env!("CARGO_BIN_EXE_axtconvertor"))
            .arg(&input)
            .arg(&output)
            .output()
            .expect("failed to run axtconvertor");

        assert!(
            result.status.success(),
            "axtconvertor failed for {input_name}: {}",
            String::from_utf8_lossy(&result.stderr)
        );

        let actual = fs::read(&output).expect("axtconvertor output was not written");
        let expected = fs::read(&golden).expect("missing golden file");
        let _ = fs::remove_file(&output);

        assert_eq!(
            actual, expected,
            "axtconvertor output differs from the reference for {input_name}"
        );
    }
}

#[test]
fn conpairs_matches_cpp_reference() {
    let output = temp_output("conpairs");
    let result = Command::new(env!("CARGO_BIN_EXE_conpairs"))
        .current_dir(manifest_dir())
        .arg("tests/data/coding.axt")
        .arg(&output)
        .output()
        .expect("failed to run conpairs");

    assert!(
        result.status.success(),
        "conpairs failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read(&output).expect("conpairs output was not written");
    let expected =
        fs::read(manifest_dir().join("tests/data/conpairs.axt")).expect("missing golden file");
    let _ = fs::remove_file(&output);

    assert_eq!(
        actual, expected,
        "conpairs output differs from the reference"
    );
}

#[test]
fn companion_binaries_require_two_arguments() {
    for binary in ["axtconvertor", "conpairs"] {
        let path = match binary {
            "axtconvertor" => env!("CARGO_BIN_EXE_axtconvertor"),
            "conpairs" => env!("CARGO_BIN_EXE_conpairs"),
            other => panic!("unexpected binary {other}"),
        };
        let result = Command::new(path)
            .output()
            .expect("failed to run companion binary");
        assert!(!result.status.success());
    }
}
