//! End-to-end tests against golden output produced by the C++ reference.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn data_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("data")
        .join(name)
}

fn temp_output(test_name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("kaks-{test_name}-{}.kaks", std::process::id()))
}

fn run_with_method(method: &str, output: &PathBuf) -> std::process::Output {
    run_with_method_and_extra(method, output, &[])
}

fn run_with_method_and_extra(
    method: &str,
    output: &PathBuf,
    extra: &[&str],
) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-i")
        .arg(data_path("coding.axt"))
        .arg("-o")
        .arg(output)
        .arg("-m")
        .arg(method)
        .args(extra)
        .output()
        .expect("failed to run the kaks binary")
}

fn assert_golden(test_name: &str, method: &str, golden_file: &str) {
    let output = temp_output(test_name);
    let result = run_with_method(method, &output);
    assert!(
        result.status.success(),
        "kaks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    let actual = fs::read_to_string(&output).expect("output file was not written");
    let expected = fs::read_to_string(data_path(golden_file)).expect("missing golden file");
    let _ = fs::remove_file(&output);
    assert_eq!(actual, expected, "output differs from the C++ reference");
}

#[test]
fn ng_matches_cpp_reference() {
    assert_golden("ng", "NG", "coding.ng.kaks");
}

#[test]
fn none_matches_cpp_reference() {
    assert_golden("none", "NONE", "coding.none.kaks");
}

#[test]
fn lwl_matches_cpp_reference() {
    assert_golden("lwl", "LWL", "coding.lwl.kaks");
}

#[test]
fn lpb_matches_cpp_reference() {
    assert_golden("lpb", "LPB", "coding.lpb.kaks");
}

#[test]
fn mlwl_matches_cpp_reference() {
    assert_golden("mlwl", "MLWL", "coding.mlwl.kaks");
}

#[test]
fn mlpb_matches_cpp_reference() {
    assert_golden("mlpb", "MLPB", "coding.mlpb.kaks");
}

#[test]
fn gy_matches_cpp_reference() {
    assert_golden("gy", "GY", "coding.gy.kaks");
}

#[test]
fn yn_matches_cpp_reference() {
    assert_golden("yn", "YN", "coding.yn.kaks");
}

#[test]
fn myn_matches_cpp_reference() {
    assert_golden("myn", "MYN", "coding.myn.kaks");
}

#[test]
fn vertebrate_mitochondrial_code_matches_cpp_reference() {
    let output = temp_output("code2");
    let result = run_with_method_and_extra("NG", &output, &["-c", "2"]);
    assert!(
        result.status.success(),
        "kaks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let actual = fs::read_to_string(&output).expect("output file was not written");
    let expected = fs::read_to_string(data_path("coding.code2.ng.kaks"))
        .expect("missing golden file for genetic code 2");
    let _ = fs::remove_file(&output);
    assert_eq!(actual, expected, "output differs from the C++ reference");
}

#[test]
fn methods_with_mitochondrial_code_match_cpp_reference() {
    for (method, golden_file) in [
        ("LWL", "coding.code2.lwl.kaks"),
        ("LPB", "coding.code2.lpb.kaks"),
        ("MLWL", "coding.code2.mlwl.kaks"),
        ("MLPB", "coding.code2.mlpb.kaks"),
        ("GY", "coding.code2.gy.kaks"),
        ("YN", "coding.code2.yn.kaks"),
        ("MYN", "coding.code2.myn.kaks"),
    ] {
        let output = temp_output(&format!("code2-{}", method.to_ascii_lowercase()));
        let result = run_with_method_and_extra(method, &output, &["-c", "2"]);
        assert!(
            result.status.success(),
            "kaks failed for {method}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        let actual = fs::read_to_string(&output).expect("output file was not written");
        let expected =
            fs::read_to_string(data_path(golden_file)).expect("missing code-2 golden file");
        let _ = fs::remove_file(&output);
        assert_eq!(
            actual, expected,
            "{method} output differs from the C++ reference for genetic code 2"
        );
    }
}

#[test]
fn default_method_is_ma() {
    let output = temp_output("default");
    let result = Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-i")
        .arg(data_path("coding.single.axt"))
        .arg("-o")
        .arg(&output)
        .output()
        .expect("failed to run the kaks binary");
    assert!(
        result.status.success(),
        "kaks failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let actual = fs::read_to_string(&output).expect("output file was not written");
    let golden = fs::read_to_string(data_path("coding.single.msma.kaks")).unwrap();
    let mut expected = String::new();
    for (index, line) in golden.lines().enumerate() {
        if index == 0 || index == 2 {
            expected.push_str(line);
            expected.push('\n');
        }
    }
    let _ = fs::remove_file(&output);
    assert_eq!(actual, expected);
}

#[test]
fn unknown_method_fails_clearly() {
    let output = temp_output("unsupported");
    let result = run_with_method("BOGUS", &output);
    let _ = fs::remove_file(&output);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("unknown method"),
        "unexpected stderr: {stderr}"
    );
}

#[test]
fn methods_are_emitted_in_dispatch_order() {
    let output = temp_output("order");
    let result = Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-i")
        .arg(data_path("coding.axt"))
        .arg("-o")
        .arg(&output)
        .arg("-m")
        .arg("NG")
        .arg("-m")
        .arg("NONE")
        .output()
        .expect("failed to run the kaks binary");
    assert!(result.status.success());

    let text = fs::read_to_string(&output).expect("output file was not written");
    let methods: Vec<&str> = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').nth(1).expect("Method column"))
        .collect();
    let _ = fs::remove_file(&output);
    assert_eq!(
        methods,
        vec!["NONE", "NG", "NONE", "NG", "NONE", "NG"],
        "methods must follow the C++ dispatch order"
    );
}

#[test]
fn help_exits_successfully() {
    let result = Command::new(env!("CARGO_BIN_EXE_kaks"))
        .arg("-h")
        .output()
        .expect("failed to run the kaks binary");
    assert!(result.status.success());
    let stdout = String::from_utf8_lossy(&result.stdout);
    assert!(stdout.contains("Usage: kaks"));
    assert!(stdout.contains("KaKs_Calculator"));
}
