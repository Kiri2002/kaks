//! Reader for the AXT alignment format used by KaKs_Calculator.

use std::fs;
use std::path::Path;

use crate::error::Error;

/// One raw AXT record: a name and the concatenated sequence lines.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AxtRecord {
    /// Name printed in the `Sequence` column.
    pub name: String,
    /// All non-blank sequence lines of the record, concatenated.
    pub sequence: String,
}

/// Read AXT records from a file.
pub fn read_axt_file(path: impl AsRef<Path>) -> Result<Vec<AxtRecord>, Error> {
    let text = fs::read_to_string(path)?;
    Ok(parse_axt(&text))
}

/// Parse AXT records from text.
///
/// A record starts with a non-blank name line, followed by one or more non-blank
/// sequence lines. Records are separated by one or more blank lines; leading, trailing
/// and repeated blank lines are ignored.
pub fn parse_axt(text: &str) -> Vec<AxtRecord> {
    let mut records = Vec::new();
    let mut name: Option<String> = None;
    let mut sequence = String::new();

    for raw_line in text.lines() {
        // `str::lines` removes `\n` but not a preceding `\r`; accept CRLF input.
        let line = raw_line.strip_suffix('\r').unwrap_or(raw_line);

        if line.is_empty() {
            if let Some(record_name) = name.take() {
                records.push(AxtRecord {
                    name: record_name,
                    sequence: std::mem::take(&mut sequence),
                });
            }
            continue;
        }

        match &name {
            None => name = Some(line.to_string()),
            Some(_) => sequence.push_str(line),
        }
    }

    if let Some(record_name) = name {
        records.push(AxtRecord {
            name: record_name,
            sequence,
        });
    }

    records
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_records_separated_by_blank_lines() {
        let text = "pair1\nATG\nGCC\n\npair2\nTTT\nTTC\n";
        let records = parse_axt(text);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].name, "pair1");
        assert_eq!(records[0].sequence, "ATGGCC");
        assert_eq!(records[1].name, "pair2");
        assert_eq!(records[1].sequence, "TTTTTC");
    }

    #[test]
    fn handles_crlf_and_extra_blank_lines() {
        let text = "\r\npair1\r\nATG\r\nGCC\r\n\r\n\r\n";
        let records = parse_axt(text);
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].name, "pair1");
        assert_eq!(records[0].sequence, "ATGGCC");
    }
}
