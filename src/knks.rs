//! `knks` — estimates of selective pressure on non-coding sequences.
//!
//! This is a port of the reference `KnKs.cpp`. For each non-coding pair it counts
//! transitions, transversions, base frequencies and GC content, then applies the HKY
//! distance formula. The neutral mutation rate (`Ks`) can either be supplied as a
//! number or inferred from the adjacent coding pair with the GY-HKY model, whose
//! random-number state is deliberately carried across pairs as in the reference.

use std::ffi::OsString;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use crate::axt::read_axt_file;
use crate::constants::{NA, SMALL_VALUE};
use crate::error::Error;
use crate::genetic_code::{base_index, GeneticCode};
use crate::methods::Gy;
use crate::output::{format_row, header};
use crate::seq::{normalize_pair, split_combined};
use crate::stats::format_float;

/// Column titles of the non-coding output table, in order.
pub const NONCODING_HEADER_FIELDS: [&str; 15] = [
    "Sequence",
    "Kn",
    "Ks",
    "Kn/Ks",
    "Length",
    "Substitutions",
    "Kappa",
    "GC",
    "CDS",
    "Ka",
    "Ka/Ks",
    "CDS-Length",
    "CDS-Substitutions",
    "CDS-Kappa",
    "GC(1:2:3)",
];

/// Non-coding estimates for one pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoncodingStats {
    /// HKY-corrected non-coding distance (`Kn`).
    pub kn: f64,
    /// Number of positions where both bases were valid.
    pub length: f64,
    /// Number of transitional + transversional differences.
    pub substitutions: f64,
    /// Transition/transversion ratio reported in the `Kappa` column.
    pub kappa: f64,
    /// GC fraction over valid positions in both sequences.
    pub gc: f64,
}

/// Source of the neutral mutation rate (`Ks`).
#[derive(Debug, Clone, PartialEq)]
pub enum CodingSource {
    /// Infer `Ks` from adjacent coding pairs in this AXT file.
    File(PathBuf),
    /// Use a numeric mutation rate (`Ks`).
    Rate(f64),
}

/// Options for a `knks` run.
#[derive(Debug, Clone)]
pub struct KnKsOptions {
    /// Path to the non-coding AXT input.
    pub input_noncoding: PathBuf,
    /// Source of the neutral mutation rate.
    pub coding: CodingSource,
    /// Path to the non-coding results file.
    pub output_noncoding: PathBuf,
    /// Optional path for the 22-column coding details.
    pub output_coding: Option<PathBuf>,
    /// Genetic code used for filtering and coding calculations.
    pub genetic_code: GeneticCode,
}

/// Summary of a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct KnKsReport {
    /// Number of non-coding pairs written.
    pub written: usize,
    /// Number of invalid pairs skipped.
    pub skipped: usize,
}

/// Non-coding table header, terminated by a newline.
pub fn noncoding_header() -> String {
    let mut line = NONCODING_HEADER_FIELDS.join("\t");
    line.push('\n');
    line
}

/// Compute the non-coding statistics using the reference's HKY distance.
pub fn calculate_noncoding(seq1: &str, seq2: &str) -> NoncodingStats {
    NoncodingCalculator::new().calculate(seq1, seq2)
}

/// Stateful non-coding calculator.
///
/// The reference `KnKs` does not reset its `nc_GC` member between pairs: the final
/// GC value of one pair is carried into the numerator of the next pair. Reusing one
/// calculator reproduces that behaviour. Use a fresh calculator for an isolated
/// pair.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoncodingCalculator {
    gc: f64,
}

impl NoncodingCalculator {
    /// Create a calculator with zero carried GC.
    pub fn new() -> Self {
        Self::default()
    }

    /// Compute statistics for the next pair.
    pub fn calculate(&mut self, seq1: &str, seq2: &str) -> NoncodingStats {
        let mut length = 0.0;
        let mut pi = [0.0f64; 4];
        let mut transitions = 0.0;
        let mut transversions = 0.0;
        let mut gc_count = 0.0;

        for (first, second) in seq1.as_bytes().iter().zip(seq2.as_bytes().iter()) {
            let c1 = base_index(*first);
            let c2 = base_index(*second);
            if let (Some(c1), Some(c2)) = (c1, c2) {
                length += 1.0;
                pi[c1] += 1.0;
                pi[c2] += 1.0;
                if c1 != c2 {
                    if c1 + c2 == 1 || c1 + c2 == 5 {
                        transitions += 1.0;
                    } else {
                        transversions += 1.0;
                    }
                }
                if c1 == 1 || c1 == 3 {
                    gc_count += 1.0;
                }
                if c2 == 1 || c2 == 3 {
                    gc_count += 1.0;
                }
            }
        }

        let factor = 0.5 / length;
        for frequency in &mut pi {
            *frequency *= factor;
        }
        let gc = 0.5 * (self.gc + gc_count) / length;
        self.gc = gc;

        let mut kappa = 0.0;
        let kn = distance_hky(
            transitions / length,
            transversions / length,
            pi[2],
            pi[0],
            pi[3],
            pi[1],
            &mut kappa,
        );

        NoncodingStats {
            kn,
            length,
            substitutions: transitions + transversions,
            kappa,
            gc,
        }
    }
}

/// HKY-corrected distance, matching `KNKS::getDistanceHKY`.
fn distance_hky(ts: f64, tv: f64, pa: f64, pt: f64, pg: f64, pc: f64, kappa: &mut f64) -> f64 {
    let pr = pa + pg;
    let py = pt + pc;
    let p1 = pt * pc / py + pa * pg / pr;
    let p2 = pt * pc * pr / py + pa * pg * py / pr;

    let a = 1.0 - ts / (2.0 * p1) - tv * p2 / (2.0 * (pt * pc * pr + pa * pg * py));
    let b = 1.0 - tv / (2.0 * py * pr);

    let mut distance = NA;
    if a > 0.0 && b > 0.0 {
        let a_log = -a.ln();
        let b_log = -b.ln();
        distance = 2.0 * p1 * a_log - 2.0 * (p2 - py * pr) * b_log;
        *kappa = 2.0 * ts / tv;
    }
    distance
}

fn format_gc(gc: [f64; 4]) -> String {
    format!(
        "{}({}:{}:{})",
        format_float(gc[0]),
        format_float(gc[1]),
        format_float(gc[2]),
        format_float(gc[3])
    )
}

struct CodingFields {
    name: String,
    ka: f64,
    ks: f64,
    length: usize,
    substitutions: f64,
    kappa: f64,
    gc: [f64; 4],
}

fn format_noncoding_row(
    name: &str,
    stats: &NoncodingStats,
    ks: f64,
    coding: Option<&CodingFields>,
) -> String {
    let mut fields: Vec<String> = Vec::with_capacity(NONCODING_HEADER_FIELDS.len());

    fields.push(name.to_string());
    fields.push(format_float(stats.kn));
    fields.push(format_float(ks));
    fields.push(if ks < SMALL_VALUE || ks == NA || stats.kn == NA {
        "NA".to_string()
    } else {
        format_float(stats.kn / ks)
    });
    fields.push(format_float(stats.length));
    fields.push(format_float(stats.substitutions));
    fields.push(format_float(stats.kappa));
    fields.push(format_float(stats.gc));

    if let Some(coding) = coding {
        fields.push(coding.name.clone());
        fields.push(format_float(coding.ka));
        fields.push(format_float(coding.ka / coding.ks));
        fields.push(coding.length.to_string());
        fields.push(format_float(coding.substitutions));
        fields.push(format_float(coding.kappa));
        fields.push(format_gc(coding.gc));
    } else {
        for _ in 0..7 {
            fields.push("NA".to_string());
        }
    }

    let mut line = fields.join("\t");
    line.push('\n');
    line
}

/// Process one non-coding file and write the outputs.
pub fn process(options: &KnKsOptions) -> Result<KnKsReport, Error> {
    if matches!(options.coding, CodingSource::Rate(_)) && options.output_coding.is_some() {
        return Err(Error::InvalidInput(
            "option -d cannot be used with a numeric mutation rate".to_string(),
        ));
    }

    let noncoding_records = read_axt_file(&options.input_noncoding)?;

    let (coding_records, mut gy) = match &options.coding {
        CodingSource::File(path) => {
            let records = read_axt_file(path)?;
            if records.len() != noncoding_records.len() {
                return Err(Error::InvalidInput(format!(
                    "non-coding and coding AXT files contain different numbers of pairs ({} vs {})",
                    noncoding_records.len(),
                    records.len()
                )));
            }
            // The reference constructs its GY object before parsing -c, so the
            // internal model always uses code row 0 while sequence filtering and
            // frequency flags use the selected NCBI code.
            let engine = Gy::new_hky(options.genetic_code, Some(0))?;
            (Some(records), Some(engine))
        }
        CodingSource::Rate(_) => (None, None),
    };

    let mut nc_output = noncoding_header();
    let mut cds_output = header();
    let mut written = 0usize;
    let mut skipped = 0usize;
    let mut noncoding_calculator = NoncodingCalculator::new();

    for (index, nc_record) in noncoding_records.iter().enumerate() {
        let (nc1, nc2) = match split_combined(&nc_record.sequence) {
            Ok(parts) => parts,
            Err(_) => {
                skipped += 1;
                continue;
            }
        };
        let stats = noncoding_calculator.calculate(nc1, nc2);

        let (ks, coding_fields) = match &options.coding {
            CodingSource::Rate(rate) => (*rate, None),
            CodingSource::File(_) => {
                let coding_record = match coding_records
                    .as_ref()
                    .and_then(|records| records.get(index))
                {
                    Some(record) => record,
                    None => {
                        skipped += 1;
                        continue;
                    }
                };

                let pair =
                    match split_combined(&coding_record.sequence).and_then(|(coding1, coding2)| {
                        normalize_pair(coding1, coding2, options.genetic_code)
                    }) {
                        Ok(pair) => pair,
                        Err(_) => {
                            skipped += 1;
                            continue;
                        }
                    };

                let estimate = match gy
                    .as_mut()
                    .expect("GY engine exists in coding-file mode")
                    .calculate(&pair)
                {
                    Ok(estimate) => estimate,
                    Err(_) => {
                        skipped += 1;
                        continue;
                    }
                };

                cds_output.push_str(&format_row(&coding_record.name, &estimate));
                let fields = CodingFields {
                    name: coding_record.name.clone(),
                    ka: estimate.ka,
                    ks: estimate.ks,
                    length: pair.length(),
                    substitutions: estimate.snp,
                    kappa: estimate.kappa[0],
                    gc: estimate.gc,
                };
                (estimate.ks, Some(fields))
            }
        };

        nc_output.push_str(&format_noncoding_row(
            &nc_record.name,
            &stats,
            ks,
            coding_fields.as_ref(),
        ));
        written += 1;
    }

    fs::write(&options.output_noncoding, nc_output)?;
    if let Some(path) = &options.output_coding {
        fs::write(path, cds_output)?;
    }

    Ok(KnKsReport { written, skipped })
}

struct ParsedArgs {
    help: bool,
    options: Option<KnKsOptions>,
}

fn parse_rate(text: &str) -> Option<f64> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    trimmed.parse::<f64>().ok()
}

fn next_value(args: &[OsString], index: &mut usize, flag: &str) -> Result<OsString, Error> {
    *index += 1;
    args.get(*index)
        .cloned()
        .ok_or_else(|| Error::InvalidInput(format!("missing value after {flag}")))
}

fn parse_args<I>(args: I) -> Result<ParsedArgs, Error>
where
    I: IntoIterator<Item = OsString>,
{
    let args: Vec<OsString> = args.into_iter().collect();
    let mut input_noncoding = None;
    let mut coding = None;
    let mut output_noncoding = None;
    let mut output_coding = None;
    let mut genetic_code = 1u8;
    let mut help = false;

    let mut index = 0;
    while index < args.len() {
        let flag = args[index]
            .to_str()
            .ok_or_else(|| Error::InvalidInput("option is not valid UTF-8".to_string()))?
            .to_ascii_uppercase();

        match flag.as_str() {
            "-H" | "--HELP" => help = true,
            "-I" => {
                if input_noncoding.is_some() {
                    return Err(Error::InvalidInput(
                        "option -i may only be given once".to_string(),
                    ));
                }
                input_noncoding = Some(PathBuf::from(next_value(&args, &mut index, &flag)?));
            }
            "-J" => {
                if coding.is_some() {
                    return Err(Error::InvalidInput(
                        "option -j may only be given once".to_string(),
                    ));
                }
                let value = next_value(&args, &mut index, &flag)?;
                coding = Some(match value.to_str().and_then(parse_rate) {
                    Some(rate) => CodingSource::Rate(rate),
                    None => CodingSource::File(PathBuf::from(value)),
                });
            }
            "-O" => {
                if output_noncoding.is_some() {
                    return Err(Error::InvalidInput(
                        "option -o may only be given once".to_string(),
                    ));
                }
                output_noncoding = Some(PathBuf::from(next_value(&args, &mut index, &flag)?));
            }
            "-D" => {
                if output_coding.is_some() {
                    return Err(Error::InvalidInput(
                        "option -d may only be given once".to_string(),
                    ));
                }
                output_coding = Some(PathBuf::from(next_value(&args, &mut index, &flag)?));
            }
            "-C" => {
                let value = next_value(&args, &mut index, &flag)?;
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
                genetic_code = code;
            }
            other => {
                return Err(Error::InvalidInput(format!(
                    "unknown option '{other}' (run 'knks -h' for help)"
                )));
            }
        }
        index += 1;
    }

    if help {
        return Ok(ParsedArgs {
            help: true,
            options: None,
        });
    }

    let input_noncoding = input_noncoding.ok_or_else(|| {
        Error::InvalidInput(
            "missing required option -i <noncoding.axt> (run 'knks -h' for help)".to_string(),
        )
    })?;
    let coding = coding.ok_or_else(|| {
        Error::InvalidInput(
            "missing required option -j <coding.axt | rate> (run 'knks -h' for help)".to_string(),
        )
    })?;
    let output_noncoding = output_noncoding.ok_or_else(|| {
        Error::InvalidInput(
            "missing required option -o <output> (run 'knks -h' for help)".to_string(),
        )
    })?;

    if matches!(coding, CodingSource::Rate(_)) && output_coding.is_some() {
        return Err(Error::InvalidInput(
            "option -d cannot be used with a numeric mutation rate".to_string(),
        ));
    }

    Ok(ParsedArgs {
        help: false,
        options: Some(KnKsOptions {
            input_noncoding,
            coding,
            output_noncoding,
            output_coding,
            genetic_code: GeneticCode::new(genetic_code).expect("validated genetic code"),
        }),
    })
}

/// Parse command-line arguments and run KnKs.
pub fn run<I>(args: I) -> Result<(), Error>
where
    I: IntoIterator<Item = OsString>,
{
    let parsed = parse_args(args)?;
    if parsed.help {
        print!("{}", help_text());
        return Ok(());
    }
    let options = parsed.options.expect("non-help runs have options");

    let started = Instant::now();
    println!("********************************************************************");
    println!(
        "  Package: knks ({}) — pure-Rust port of KaKs_Calculator",
        env!("CARGO_PKG_VERSION")
    );
    println!("  Program: knks");
    println!("  Description: calculating selective pressure on non-coding sequences.");
    println!("  Credit: KaKs_Calculator 3.0 by Zhang Zhang and colleagues");
    println!("********************************************************************");
    println!(
        "Input noncoding file: {}",
        options.input_noncoding.display()
    );
    match &options.coding {
        CodingSource::File(path) => println!("Input coding file: {}", path.display()),
        CodingSource::Rate(rate) => {
            println!("Input neutral mutation rate or Ks: {}", format_float(*rate))
        }
    }
    if let Some(path) = &options.output_coding {
        println!(
            "Output files: {}\t{}",
            options.output_noncoding.display(),
            path.display()
        );
    } else {
        println!("Output file: {}", options.output_noncoding.display());
    }
    println!("Genetic code: {}", options.genetic_code.name());
    println!("Please wait while reading sequences and calculating...");

    let report = process(&options)?;
    if report.written == 0 {
        return Err(Error::InvalidInput(
            "no valid non-coding sequence pairs were processed".to_string(),
        ));
    }

    println!(
        "Wrote {} pair(s) to {}",
        report.written,
        options.output_noncoding.display()
    );
    if report.skipped > 0 {
        eprintln!("Skipped {} invalid pair(s).", report.skipped);
    }
    println!(
        "Mission accomplished. (Time elapsed: {:.3}s)",
        started.elapsed().as_secs_f64()
    );

    Ok(())
}

/// Help text printed by `-h` / `--help`.
pub fn help_text() -> String {
    let mut help = String::new();
    help.push_str(&format!(
        "knks {} — pure-Rust port of KaKs_Calculator 3.0\n\
         Credit: original KaKs_Calculator by Zhang Zhang and colleagues\n\
         https://ngdc.cncb.ac.cn/biocode/tools/BT000001\n\n",
        env!("CARGO_PKG_VERSION")
    ));
    help.push_str(
        "Usage: knks -i <noncoding.axt> -j <coding.axt | rate> -o <output> [options]\n\n",
    );
    help.push_str("Options:\n");
    help.push_str("  -i <file>    Input AXT file of non-coding aligned sequences (required)\n");
    help.push_str(
        "  -j <value>   Adjacent coding AXT file, or a numeric neutral mutation rate/Ks (required)\n",
    );
    help.push_str("  -o <file>    Output file for non-coding estimates (required)\n");
    help.push_str(
        "  -d <file>    Output file for detailed coding estimates (coding-file mode only)\n",
    );
    help.push_str("  -c <1-33>    Genetic code table (default 1 = Standard Code)\n");
    help.push_str("  -h           Show this help\n\n");
    help.push_str("Genetic codes:\n");
    for id in 1..=33u8 {
        if let Some(code) = GeneticCode::new(id) {
            help.push_str(&format!("  {}\n", code.name()));
        }
    }
    help.push_str("\nExamples:\n");
    help.push_str(
        "  knks -i examples/noncoding.axt -j examples/coding.axt -o nc.knks -d cds.knks\n",
    );
    help.push_str("  knks -i examples/noncoding.axt -j 0.5 -o nc.knks\n");
    help.push_str(
        "\nThe non-coding output has 15 columns: Sequence, Kn, Ks, Kn/Ks, Length,\n\
         Substitutions, Kappa, GC, CDS, Ka, Ka/Ks, CDS-Length, CDS-Substitutions,\n\
         CDS-Kappa, GC(1:2:3).\n",
    );
    help
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_has_expected_columns() {
        let line = noncoding_header();
        let titles: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
        assert_eq!(titles, NONCODING_HEADER_FIELDS);
        assert_eq!(titles.len(), 15);
    }

    #[test]
    fn noncoding_skips_invalid_positions() {
        let stats = calculate_noncoding("ACGTN", "TCGTN");
        assert_eq!(stats.length, 4.0);
        assert_eq!(stats.substitutions, 1.0);
        assert_eq!(stats.gc, 0.5);
        assert!(stats.kn > 0.0);
        assert_eq!(stats.kappa, 0.0);
    }

    #[test]
    fn gc_state_carries_between_pairs() {
        let mut calculator = NoncodingCalculator::new();
        let first = calculator.calculate("ACGT", "ACGT");
        let second = calculator.calculate("ACGT", "ACGT");
        assert_eq!(first.gc, 0.5);
        assert_eq!(second.gc, 0.5625);
    }

    #[test]
    fn parses_numeric_rate_and_coding_file() {
        let parsed = parse_args([
            OsString::from("-i"),
            OsString::from("nc.axt"),
            OsString::from("-j"),
            OsString::from("0.5"),
            OsString::from("-o"),
            OsString::from("out.txt"),
        ])
        .unwrap();
        let options = parsed.options.unwrap();
        assert_eq!(options.coding, CodingSource::Rate(0.5));
        assert_eq!(options.genetic_code, GeneticCode::standard());

        let parsed = parse_args([
            OsString::from("-I"),
            OsString::from("nc.axt"),
            OsString::from("-J"),
            OsString::from("cds.axt"),
            OsString::from("-O"),
            OsString::from("out.txt"),
        ])
        .unwrap();
        assert_eq!(
            parsed.options.unwrap().coding,
            CodingSource::File(PathBuf::from("cds.axt"))
        );
    }

    #[test]
    fn rejects_details_with_numeric_rate() {
        let result = parse_args([
            OsString::from("-i"),
            OsString::from("nc.axt"),
            OsString::from("-j"),
            OsString::from("0.5"),
            OsString::from("-o"),
            OsString::from("out.txt"),
            OsString::from("-d"),
            OsString::from("details.txt"),
        ]);
        assert!(result.is_err());
    }
}
