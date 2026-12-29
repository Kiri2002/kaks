//! `axtconvertor` — convert Clustal, MSF, NEXUS, PHYLIP and PIR alignments to AXT.
//!
//! This is a port of the reference `AXTConvertor.cpp`. The reference tries formats
//! in the order Clustal, PHYLIP, MSF, NEXUS, PIR and then writes every pairwise
//! combination of the parsed sequences.
//!
//! The parsing rules intentionally follow the reference, including its quirks
//! (case-insensitive format detection, blank-line rules and removal of a trailing
//! non-alphabetic character before trimming). A few unsafe or clearly accidental
//! failure cases are handled safely:
//!
//! * PHYLIP detection requires the dimension line to start with a number, so PIR
//!   headers containing digits are not misdetected as PHYLIP;
//! * NEXUS parsing stops at the `;` terminator even when `END;` follows;
//! * end-of-file conditions and missing separators do not panic.

use std::fs;
use std::path::Path;

use crate::error::Error;

/// One aligned sequence parsed from an input format.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sequence {
    /// Trimmed sequence name.
    pub name: String,
    /// Trimmed sequence (including gaps, if present).
    pub seq: String,
}

/// Supported input alignment formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignmentFormat {
    /// Clustal W alignment.
    Clustal,
    /// PHYLIP sequential alignment.
    Phylip,
    /// GCG MSF alignment.
    Msf,
    /// NEXUS alignment.
    Nexus,
    /// PIR alignment.
    Pir,
}

impl AlignmentFormat {
    /// Human-readable format name.
    pub fn name(self) -> &'static str {
        match self {
            AlignmentFormat::Clustal => "Clustal",
            AlignmentFormat::Phylip => "Phylip",
            AlignmentFormat::Msf => "Msf",
            AlignmentFormat::Nexus => "Nexus",
            AlignmentFormat::Pir => "Pir",
        }
    }
}

/// Parse AXT pairs from an alignment in any supported format.
///
/// Returns the detected format and the sequences, or `None` when no parser
/// recognizes the input.
pub fn parse_sequences(text: &str) -> Option<(AlignmentFormat, Vec<Sequence>)> {
    if !text.is_ascii() {
        return None;
    }

    let lines: Vec<String> = text.lines().map(str::to_string).collect();

    if let Some(sequences) = parse_clustal(&lines) {
        return Some((AlignmentFormat::Clustal, sequences));
    }
    if let Some(sequences) = parse_phylip(&lines) {
        return Some((AlignmentFormat::Phylip, sequences));
    }
    if let Some(sequences) = parse_msf(&lines) {
        return Some((AlignmentFormat::Msf, sequences));
    }
    if let Some(sequences) = parse_nexus(&lines) {
        return Some((AlignmentFormat::Nexus, sequences));
    }
    if let Some(sequences) = parse_pir(&lines) {
        return Some((AlignmentFormat::Pir, sequences));
    }

    None
}

/// Convert alignment text to an AXT string, or `None` if the format is unknown.
pub fn convert_text(text: &str) -> Option<String> {
    parse_sequences(text).map(|(_, sequences)| format_axt(&sequences))
}

/// Write a converted AXT file.
pub fn convert_file(input: impl AsRef<Path>, output: impl AsRef<Path>) -> Result<(), Error> {
    let text = fs::read_to_string(input)?;
    let (_, sequences) = parse_sequences(&text).ok_or_else(|| {
        Error::InvalidInput(
            "The sequence format can not be recognized. Please check it.".to_string(),
        )
    })?;

    fs::write(output, format_axt(&sequences))?;
    Ok(())
}

/// Format every pair of sequences as AXT records (`name_i&name_j`).
pub fn format_axt(sequences: &[Sequence]) -> String {
    let mut output = String::new();
    for i in 0..sequences.len() {
        for j in (i + 1)..sequences.len() {
            output.push_str(&sequences[i].name);
            output.push('&');
            output.push_str(&sequences[j].name);
            output.push('\n');
            output.push_str(&sequences[i].seq);
            output.push('\n');
            output.push_str(&sequences[j].seq);
            output.push('\n');
            output.push('\n');
        }
    }
    output
}

fn parse_clustal(lines: &[String]) -> Option<Vec<Sequence>> {
    let first = lines.first()?;
    if !first.to_ascii_uppercase().contains("CLUSTAL") {
        return None;
    }

    let mut sequences = Vec::new();
    for line in lines.iter().skip(1) {
        if is_blank(line) {
            continue;
        }
        let (name, seq) = split_named_line(line, true);
        push_sequence(&mut sequences, name, seq);
    }
    Some(sequences)
}

fn parse_phylip(lines: &[String]) -> Option<Vec<Sequence>> {
    let first = lines.first()?;
    let leading = first.trim_start();
    let digits: String = leading
        .chars()
        .take_while(|character| character.is_ascii_digit())
        .collect();
    if digits.is_empty() {
        return None;
    }
    let expected: usize = digits.parse().ok()?;

    let mut sequences = Vec::new();
    let mut index = 1usize;
    while index < lines.len() && !is_blank(&lines[index]) {
        let (name, seq) = split_named_line(&lines[index], false);
        push_sequence(&mut sequences, name, seq);
        index += 1;
    }

    if sequences.len() != expected {
        return None;
    }

    // Remaining blocks are unnamed and reuse the names of the first block.
    let mut sequence_index = 0usize;
    while index < lines.len() {
        if is_blank(&lines[index]) {
            sequence_index = 0;
        } else {
            let name = sequences.get(sequence_index)?.name.clone();
            let seq = lines[index].clone();
            push_sequence(&mut sequences, name, seq);
            sequence_index += 1;
        }
        index += 1;
    }

    Some(sequences)
}

fn parse_msf(lines: &[String]) -> Option<Vec<Sequence>> {
    let marker = lines.iter().position(|line| trim_like_cpp(line) == "//")?;

    let mut sequences = Vec::new();
    for line in lines.iter().skip(marker + 1) {
        if is_blank(line) {
            continue;
        }
        let (name, seq) = split_named_line(line, false);
        push_sequence(&mut sequences, name, seq);
    }

    Some(sequences)
}

fn parse_nexus(lines: &[String]) -> Option<Vec<Sequence>> {
    let first = lines.first()?;
    if trim_like_cpp(&first.to_ascii_uppercase()) != "#NEXUS" {
        return None;
    }

    let mut expected: Option<usize> = None;
    let mut matrix_index = None;

    for (index, line) in lines.iter().enumerate().skip(1) {
        let trimmed = trim_like_cpp(line);
        let upper = trimmed.to_ascii_uppercase();

        if expected.is_none() {
            if let Some(position) = upper.find("NTAX=") {
                let digits: String = trimmed[position + 5..]
                    .chars()
                    .take_while(|character| character.is_ascii_digit())
                    .collect();
                if !digits.is_empty() {
                    expected = Some(digits.parse().unwrap_or(0));
                }
            }
        }

        if upper.contains("MATRIX") {
            matrix_index = Some(index);
            break;
        }
    }

    let matrix_index = matrix_index?;
    let mut sequences = Vec::new();

    for line in lines.iter().skip(matrix_index + 1) {
        // The reference checks `isBlank` first; that makes ";" look blank and skips
        // it. Check the terminator first so valid NEXUS blocks with an END block work.
        if trim_like_cpp(line) == ";" {
            break;
        }
        if is_blank(line) {
            continue;
        }
        let (name, seq) = split_named_line(line, false);
        push_sequence(&mut sequences, name, seq);
    }

    if sequences.len() != expected.unwrap_or(0) {
        return None;
    }

    Some(sequences)
}

fn parse_pir(lines: &[String]) -> Option<Vec<Sequence>> {
    let first = lines.first()?;
    if !first.starts_with('>') {
        return None;
    }

    let mut sequences = Vec::new();
    let mut index = 0usize;

    while index < lines.len() {
        if let Some(header) = lines[index].strip_prefix('>') {
            let semicolon = header.find(';')?;
            let name = header[semicolon + 1..].to_string();
            let mut seq = String::new();

            // Skip the description line.
            index += 2;
            while index < lines.len() && !is_blank(&lines[index]) {
                seq.push_str(&lines[index]);
                if lines[index].ends_with('*') {
                    break;
                }
                index += 1;
            }

            push_sequence(&mut sequences, name, seq);
        }
        index += 1;
    }

    Some(sequences)
}

/// Split a line using the reference's first-space rule.
///
/// Clustal retries after a leading space; the other formats do not. When there is
/// no space at all, the reference treats the whole line as the name and removes its
/// last character for the sequence; this helper preserves that behaviour.
fn split_named_line(line: &str, retry_after_leading_space: bool) -> (String, String) {
    let mut space = line.find(' ');
    if retry_after_leading_space && space == Some(0) {
        space = line[1..].find(' ').map(|index| index + 1);
    }

    match space {
        Some(index) => (line[..index].to_string(), line[index + 1..].to_string()),
        None => {
            let name = line.to_string();
            let seq = if line.is_empty() {
                String::new()
            } else {
                line[..line.len() - 1].to_string()
            };
            (name, seq)
        }
    }
}

/// The reference's `pushintoVector`: trim the name, drop a trailing non-alphabetic
/// character from the sequence, trim it, and merge records with the same name.
fn push_sequence(sequences: &mut Vec<Sequence>, name: String, mut seq: String) {
    let name = trim_like_cpp(&name);

    if let Some(last) = seq.as_bytes().last() {
        if !last.is_ascii_alphabetic() {
            seq.pop();
        }
    }
    let seq = trim_like_cpp(&seq);

    if let Some(existing) = sequences.iter_mut().find(|item| item.name == name) {
        existing.seq.push_str(&seq);
    } else {
        sequences.push(Sequence { name, seq });
    }
}

/// The reference's `trim`: remove spaces and control characters anywhere.
fn trim_like_cpp(line: &str) -> String {
    line.bytes()
        .filter(|byte| *byte != b' ' && !byte.is_ascii_control())
        .map(char::from)
        .collect()
}

/// The reference's `isBlank`: an empty line or a line with only non-alphanumerics.
fn is_blank(line: &str) -> bool {
    line.bytes().all(|byte| !byte.is_ascii_alphanumeric())
}

#[cfg(test)]
mod tests {
    use super::*;

    const CLUSTAL: &str = "CLUSTAL W (1.7) multiple sequence alignment\n\n\
        Seq1      ATGGCCGCC\nSeq2      ATGGCTGCC\nSeq3      ATGGCCGCT\n";

    #[test]
    fn parses_clustal_and_orders_pairs() {
        let (format, sequences) = parse_sequences(CLUSTAL).unwrap();
        assert_eq!(format, AlignmentFormat::Clustal);
        assert_eq!(sequences.len(), 3);
        assert_eq!(sequences[0].name, "Seq1");
        assert_eq!(
            format_axt(&sequences),
            "Seq1&Seq2\nATGGCCGCC\nATGGCTGCC\n\n\
             Seq1&Seq3\nATGGCCGCC\nATGGCCGCT\n\n\
             Seq2&Seq3\nATGGCTGCC\nATGGCCGCT\n\n"
        );
    }

    #[test]
    fn parses_nexus_with_end_block() {
        let text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=3 NCHAR=9;\nMATRIX\n\
            Seq1 ATGGCCGCC\nSeq2 ATGGCTGCC\nSeq3 ATGGCCGCT\n;\nEND;\n";
        let (format, sequences) = parse_sequences(text).unwrap();
        assert_eq!(format, AlignmentFormat::Nexus);
        assert_eq!(sequences.len(), 3);
        assert_eq!(sequences[2].seq, "ATGGCCGCT");
    }

    #[test]
    fn parses_pir_headers_containing_digits() {
        let text = ">RL1;Homo sapiens\ndescription\nATGGCCGCC*\n\
                    >RL2;Pan paniscus\ndescription\nATGGCTGCC*\n";
        let (format, sequences) = parse_sequences(text).unwrap();
        assert_eq!(format, AlignmentFormat::Pir);
        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].name, "Homosapiens");
        assert_eq!(sequences[0].seq, "ATGGCCGCC");
        assert_eq!(sequences[1].name, "Panpaniscus");
    }

    #[test]
    fn parses_phylip_without_trailing_blank_line() {
        let text = " 2 9\nSeq1  ATGGCCGCC\nSeq2  ATGGCTGCC\n";
        let (format, sequences) = parse_sequences(text).unwrap();
        assert_eq!(format, AlignmentFormat::Phylip);
        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].name, "Seq1");
        assert_eq!(sequences[1].seq, "ATGGCTGCC");
    }

    #[test]
    fn rejects_unknown_format() {
        assert!(convert_text("not an alignment at all\n").is_none());
    }
}
