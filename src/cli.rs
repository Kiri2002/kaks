//! Command-line interface for the `kaks` binary.

use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use crate::axt::read_axt_file;
use crate::error::Error;
use crate::genetic_code::GeneticCode;
use crate::methods::{calculate, msma, Method, MethodSet};
use crate::output::{format_row, header};
use crate::seq::{normalize_pair, split_combined};

/// Parsed command-line options.
#[derive(Debug, Clone)]
pub struct Cli {
    /// Input AXT file (`-i`).
    pub input: Option<PathBuf>,
    /// Output result file (`-o`).
    pub output: Option<PathBuf>,
    /// Details file for model selection (`-d`).
    pub detail: Option<PathBuf>,
    /// Requested methods (`-m`, repeatable).
    pub methods: MethodSet,
    /// NCBI genetic code number (`-c`).
    pub genetic_code: u8,
    /// Help requested (`-h` / `--help`).
    pub help: bool,
    /// Version requested (`--version`).
    pub version: bool,
}

impl Default for Cli {
    fn default() -> Self {
        Self {
            input: None,
            output: None,
            detail: None,
            methods: MethodSet::new(),
            genetic_code: 1,
            help: false,
            version: false,
        }
    }
}

/// Parse command-line arguments, ignoring ASCII case for options and method names.
pub fn parse_args<I>(args: I) -> Result<Cli, Error>
where
    I: IntoIterator<Item = OsString>,
{
    let args: Vec<OsString> = args.into_iter().collect();
    let mut cli = Cli::default();
    let mut input_seen = false;
    let mut output_seen = false;
    let mut code_seen = false;

    let mut i = 0;
    while i < args.len() {
        let flag = args[i]
            .to_str()
            .ok_or_else(|| Error::InvalidInput("option is not valid UTF-8".to_string()))?
            .to_ascii_uppercase();

        match flag.as_str() {
            "-H" | "--HELP" => cli.help = true,
            "-V" | "--VERSION" => cli.version = true,
            "-I" => {
                let value = next_value(&args, &mut i, &flag)?;
                if input_seen {
                    return Err(Error::InvalidInput(
                        "option -i may only be given once".to_string(),
                    ));
                }
                cli.input = Some(PathBuf::from(value));
                input_seen = true;
            }
            "-O" => {
                let value = next_value(&args, &mut i, &flag)?;
                if output_seen {
                    return Err(Error::InvalidInput(
                        "option -o may only be given once".to_string(),
                    ));
                }
                cli.output = Some(PathBuf::from(value));
                output_seen = true;
            }
            "-C" => {
                let value = next_value(&args, &mut i, &flag)?;
                if code_seen {
                    return Err(Error::InvalidInput(
                        "option -c may only be given once".to_string(),
                    ));
                }
                let text = value.to_str().ok_or_else(|| {
                    Error::InvalidInput("genetic code must be a number".to_string())
                })?;
                let code: u8 = text
                    .parse()
                    .map_err(|_| Error::InvalidInput(format!("invalid genetic code '{text}'")))?;
                if GeneticCode::new(code).is_none() {
                    return Err(Error::InvalidInput(format!(
                        "genetic code {code} is not available (defined codes: 1-6, 9-14, 16, 21-31, 33)"
                    )));
                }
                cli.genetic_code = code;
                code_seen = true;
            }
            "-D" => {
                let value = next_value(&args, &mut i, &flag)?;
                cli.detail = Some(PathBuf::from(value));
            }
            "-M" => {
                let value = next_value(&args, &mut i, &flag)?;
                let text = value.to_str().ok_or_else(|| {
                    Error::InvalidInput("method name is not valid UTF-8".to_string())
                })?;
                if text.eq_ignore_ascii_case("ALL") {
                    cli.methods.insert_all_except_none();
                } else {
                    let method = Method::from_name(text).ok_or_else(|| {
                        Error::InvalidInput(format!(
                            "unknown method '{text}' (run 'kaks -h' for the method list)"
                        ))
                    })?;
                    cli.methods.insert(method);
                }
            }
            other => {
                return Err(Error::InvalidInput(format!(
                    "unknown option '{other}' (run 'kaks -h' for help)"
                )));
            }
        }

        i += 1;
    }

    if !cli.help && !cli.version {
        if cli.input.is_none() {
            return Err(Error::InvalidInput(
                "missing required option -i <input.axt> (run 'kaks -h' for help)".to_string(),
            ));
        }
        if cli.output.is_none() {
            return Err(Error::InvalidInput(
                "missing required option -o <output> (run 'kaks -h' for help)".to_string(),
            ));
        }
        if cli.methods.is_empty() {
            // Upstream defaults to MA.
            cli.methods.insert(Method::Ma);
        }
    }

    Ok(cli)
}

fn next_value(args: &[OsString], index: &mut usize, flag: &str) -> Result<OsString, Error> {
    *index += 1;
    args.get(*index)
        .cloned()
        .ok_or_else(|| Error::InvalidInput(format!("missing value after {flag}")))
}

/// Run the command-line workflow. Returns `Ok(())` after writing results.
pub fn run<I>(args: I) -> Result<(), Error>
where
    I: IntoIterator<Item = OsString>,
{
    let cli = parse_args(args)?;

    if cli.help {
        print!("{}", help_text());
        return Ok(());
    }
    if cli.version {
        println!("kaks {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    let input = cli
        .input
        .as_ref()
        .expect("parse_args requires the input file");
    let output = cli
        .output
        .as_ref()
        .expect("parse_args requires the output file");
    let code = GeneticCode::new(cli.genetic_code).expect("parse_args validates the genetic code");

    let unsupported: Vec<&str> = cli
        .methods
        .iter()
        .filter(|method| !method.is_implemented())
        .map(|method| method.name())
        .collect();
    if !unsupported.is_empty() {
        return Err(Error::Unsupported(format!(
            "method(s) {} not implemented yet; currently available: NONE, NG, LWL, LPB, MLWL, MLPB, GY, YN, MYN, MS, MA",
            unsupported.join(", ")
        )));
    }

    let started = Instant::now();
    print_banner();
    println!("Input file: {}", input.display());
    println!("Output file: {}", output.display());
    println!(
        "Method(s): {}",
        cli.methods
            .iter()
            .map(Method::name)
            .collect::<Vec<_>>()
            .join(" ")
    );
    println!("Genetic code: {}", code.name());
    println!("Please wait while reading sequences and calculating...");

    let records = read_axt_file(input)?;
    if records.is_empty() {
        return Err(Error::InvalidInput(format!(
            "no sequence pairs found in {}",
            input.display()
        )));
    }

    let mut writer = BufWriter::new(File::create(output)?);
    writer.write_all(header().as_bytes())?;

    // The details file is created for any run that requests -d. Without MS/MA it
    // contains only the header, as in the reference.
    let mut detail_writer = match cli.detail.as_ref() {
        Some(path) => {
            let mut details = BufWriter::new(File::create(path)?);
            details.write_all(header().as_bytes())?;
            Some(details)
        }
        None => None,
    };

    let mut valid_pairs = 0usize;
    for record in &records {
        let (first, second) = match split_combined(&record.sequence) {
            Ok(parts) => parts,
            Err(error) => {
                eprintln!("[skip] {}: {error}", record.name);
                continue;
            }
        };

        let pair = match normalize_pair(first, second, code) {
            Ok(pair) => pair,
            Err(error) => {
                eprintln!("[skip] {}: {error}", record.name);
                continue;
            }
        };

        let mut model_selection = None;
        for method in cli.methods.iter() {
            let estimate = match method {
                Method::Ms | Method::Ma => {
                    if model_selection.is_none() {
                        model_selection = Some(msma::select_models(&pair, code)?);
                    }
                    let selection = model_selection
                        .as_ref()
                        .expect("model selection is populated above");
                    if method == Method::Ms {
                        selection.ms_estimate()
                    } else {
                        selection.ma_estimate(&pair, code)?
                    }
                }
                _ => calculate(&pair, method, code)?,
            };
            writer.write_all(format_row(&record.name, &estimate).as_bytes())?;
        }

        if let (Some(selection), Some(details)) = (model_selection.as_ref(), detail_writer.as_mut())
        {
            details.write_all(selection.details(&record.name).as_bytes())?;
        }

        valid_pairs += 1;
        println!("[{valid_pairs}] {}\t[OK]", record.name);
    }

    writer.flush()?;
    if let Some(details) = detail_writer.as_mut() {
        details.flush()?;
    }

    if valid_pairs == 0 {
        return Err(Error::InvalidInput(format!(
            "no valid aligned coding pairs found in {}",
            input.display()
        )));
    }

    println!("Wrote {valid_pairs} pair(s) to {}", output.display());
    println!(
        "Mission accomplished. (Time elapsed: {:.3}s)",
        started.elapsed().as_secs_f64()
    );

    Ok(())
}

fn print_banner() {
    println!("********************************************************************");
    println!(
        "  Package: kaks ({}) — pure-Rust port of KaKs_Calculator",
        env!("CARGO_PKG_VERSION")
    );
    println!("  Program: kaks");
    println!("  Description: calculating selective pressure on coding sequences.");
    println!("  Credit: KaKs_Calculator 3.0 by Zhang Zhang and colleagues");
    println!("********************************************************************");
}

/// Help text printed by `-h` / `--help`.
pub fn help_text() -> String {
    let mut help = String::new();
    help.push_str(&format!(
        "kaks {} — pure-Rust port of KaKs_Calculator 3.0\n\
         Credit: original KaKs_Calculator by Zhang Zhang and colleagues\n\
         https://ngdc.cncb.ac.cn/biocode/tools/BT000001\n\n",
        env!("CARGO_PKG_VERSION")
    ));
    help.push_str("Usage: kaks -i <input.axt> -o <output> [options]\n\n");
    help.push_str("Options:\n");
    help.push_str("  -i <file>    Input AXT file with aligned coding sequences (required)\n");
    help.push_str("  -o <file>    Output file for Ka/Ks results (required)\n");
    help.push_str(
        "  -m <method>  Method: NONE, NG, LWL, LPB, MLWL, MLPB, GY, YN, MYN, MS, MA, or ALL.\n\
         \x20              May be repeated. Default: MA\n",
    );
    help.push_str("  -c <1-33>    Genetic code table (default 1 = Standard Code)\n");
    help.push_str("  -d <file>    Details file with all candidate models for MS/MA\n");
    help.push_str("  -h           Show this help\n");
    help.push_str("  --version    Show version\n\n");

    help.push_str("Methods:\n");
    help.push_str("  NONE  in-house BIG method, NG without correction             [available]\n");
    help.push_str("  NG    Nei & Gojobori (1986) Mol Biol Evol                     [available]\n");
    help.push_str("  LWL   Li, Wu & Luo (1985) Mol Biol Evol                       [available]\n");
    help.push_str("  LPB   Li (1993) J Mol Evol / Pamilo & Bianchi (1993)          [available]\n");
    help.push_str("  MLWL  Tzeng, Pan & Li (2004) Mol Biol Evol                    [available]\n");
    help.push_str("  MLPB  Tzeng, Pan & Li (2004) Mol Biol Evol                    [available]\n");
    help.push_str("  GY    Goldman & Yang (1994) Mol Biol Evol                     [available]\n");
    help.push_str("  YN    Yang & Nielsen (2000) Mol Biol Evol                     [available]\n");
    help.push_str("  MYN   Zhang, Li & Yu (2006) BMC Evol Biol                     [available]\n");
    help.push_str("  MS    Zhang et al. (2006) model selection                     [available]\n");
    help.push_str("  MA    Zhang et al. (2006) model averaging                     [available]\n");
    help.push_str("  ALL   all methods above except NONE\n\n");

    help.push_str("Genetic codes:\n");
    for id in 1..=33u8 {
        if let Some(code) = GeneticCode::new(id) {
            help.push_str(&format!("  {}\n", code.name()));
        }
    }
    help.push_str("\nExamples:\n");
    help.push_str("  kaks -i examples/coding.axt -o coding.kaks -m NG\n");
    help.push_str("  kaks -i examples/coding.axt -o coding.kaks -m NONE -m NG\n");
    help.push_str("  kaks -i examples/coding.axt -o coding.kaks -m NG -c 2\n");
    help.push_str(
        "\nOptions and method names are case-insensitive. See README.md and AGENT.md for details.\n",
    );
    help
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(values: &[&str]) -> Vec<OsString> {
        values.iter().map(OsString::from).collect()
    }

    #[test]
    fn parses_required_options_and_methods() {
        let cli = parse_args(args(&[
            "-I", "in.axt", "-o", "out.kaks", "-m", "ng", "-m", "NONE", "-c", "2",
        ]))
        .unwrap();
        assert_eq!(cli.input.unwrap().to_str().unwrap(), "in.axt");
        assert_eq!(cli.output.unwrap().to_str().unwrap(), "out.kaks");
        assert_eq!(cli.genetic_code, 2);
        let methods: Vec<Method> = cli.methods.iter().collect();
        assert_eq!(methods, vec![Method::None, Method::Ng]);
    }

    #[test]
    fn defaults_to_ma() {
        let cli = parse_args(args(&["-i", "in.axt", "-o", "out.kaks"])).unwrap();
        assert_eq!(cli.methods.iter().collect::<Vec<_>>(), vec![Method::Ma]);
    }

    #[test]
    fn all_expands_to_all_but_none() {
        let cli = parse_args(args(&["-i", "in.axt", "-o", "out.kaks", "-m", "ALL"])).unwrap();
        assert!(!cli.methods.contains(Method::None));
        assert!(cli.methods.contains(Method::Ma));
    }

    #[test]
    fn rejects_missing_or_unknown_options() {
        assert!(parse_args(args(&["-i", "in.axt"])).is_err());
        assert!(parse_args(args(&["-i", "in.axt", "-o", "out.kaks", "-x"])).is_err());
        assert!(parse_args(args(&["-i", "in.axt", "-o", "out.kaks", "-m", "XX"])).is_err());
        assert!(parse_args(args(&["-i", "in.axt", "-o", "out.kaks", "-c", "7"])).is_err());
        assert!(parse_args(args(&["-i"])).is_err());
    }

    #[test]
    fn help_does_not_require_files() {
        let cli = parse_args(args(&["-h"])).unwrap();
        assert!(cli.help);
        assert!(cli.input.is_none());
    }
}
