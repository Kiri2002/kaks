//! MS/MA tests against reference output and through the library API.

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
    std::env::temp_dir().join(format!("kaks-msma-{label}-{}.out", std::process::id()))
}

fn run_msma(label: &str, extra: &[&str]) -> (std::process::Output, PathBuf, PathBuf) {
    let output = temp_output(&format!("{label}-main"));
    let details = temp_output(&format!("{label}-details"));
    let result = Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-i")
        .arg(data_path("coding.single.axt"))
        .arg("-o")
        .arg(&output)
        .arg("-d")
        .arg(&details)
        .arg("-m")
        .arg("MS")
        .arg("-m")
        .arg("MA")
        .args(extra)
        .output()
        .expect("failed to run kaks");
    (result, output, details)
}

fn assert_msma(label: &str, main_golden: &str, details_golden: &str, extra: &[&str]) {
    let (result, output, details) = run_msma(label, extra);
    assert!(
        result.status.success(),
        "kaks MS/MA failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual_main = fs::read_to_string(&output).expect("MS/MA output was not written");
    let expected_main = fs::read_to_string(data_path(main_golden)).expect("missing MS/MA golden");
    assert_eq!(
        actual_main, expected_main,
        "MS/MA main output differs from the reference"
    );

    let actual_details = fs::read_to_string(&details).expect("MS/MA details were not written");
    let expected_details =
        fs::read_to_string(data_path(details_golden)).expect("missing MS/MA details golden");
    assert_eq!(
        actual_details, expected_details,
        "MS/MA candidate-model details differ from the reference"
    );

    let _ = fs::remove_file(output);
    let _ = fs::remove_file(details);
}

#[test]
fn msma_matches_cpp_reference() {
    assert_msma(
        "standard",
        "coding.single.msma.kaks",
        "coding.single.msma.details",
        &[],
    );
}

#[test]
fn msma_with_mitochondrial_code_matches_cpp_reference() {
    assert_msma(
        "code2",
        "coding.single.code2.msma.kaks",
        "coding.single.code2.msma.details",
        &["-c", "2"],
    );
}

#[test]
fn library_ms_and_ma_match_reference() {
    let records =
        kaks::axt::read_axt_file(data_path("coding.single.axt")).expect("failed to read fixture");
    let (first, second) =
        kaks::seq::split_combined(&records[0].sequence).expect("failed to split AXT record");
    let code = kaks::GeneticCode::standard();

    let ms = kaks::calculate_pair(first, second, kaks::Method::Ms, code)
        .expect("library MS calculation failed");
    let ma = kaks::calculate_pair(first, second, kaks::Method::Ma, code)
        .expect("library MA calculation failed");
    let actual = format!(
        "{}{}",
        kaks::format_row(&records[0].name, &ms),
        kaks::format_row(&records[0].name, &ma)
    );

    let expected =
        fs::read_to_string(data_path("coding.single.msma.kaks")).expect("missing MS/MA golden");
    let expected_rows: String = expected
        .lines()
        .skip(1)
        .map(|line| format!("{line}\n"))
        .collect();
    assert_eq!(
        actual, expected_rows,
        "library MS/MA output differs from the reference"
    );
}

#[test]
fn all_methods_match_cpp_reference() {
    let output = temp_output("all-main");
    let details = temp_output("all-details");
    let result = Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-i")
        .arg(data_path("coding.single.axt"))
        .arg("-o")
        .arg(&output)
        .arg("-d")
        .arg(&details)
        .arg("-m")
        .arg("ALL")
        .output()
        .expect("failed to run kaks");
    assert!(
        result.status.success(),
        "kaks -m ALL failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read_to_string(&output).expect("output file was not written");
    let expected =
        fs::read_to_string(data_path("coding.single.all.kaks")).expect("missing ALL golden");
    assert_eq!(actual, expected, "-m ALL output differs from the reference");

    let actual_details = fs::read_to_string(&details).expect("details file was not written");
    let expected_details = fs::read_to_string(data_path("coding.single.msma.details"))
        .expect("missing MS/MA details golden");
    assert_eq!(
        actual_details, expected_details,
        "-m ALL candidate details differ from the reference"
    );

    let _ = fs::remove_file(output);
    let _ = fs::remove_file(details);
}
