//! `conpairs` — concatenate all AXT sequence pairs into one pair.
//!
//! This is a port of the reference `ConcatenatePairs.cpp`. The output starts with
//! `Concatenate-<input filename>` and contains the concatenation of the first and
//! second halves of every AXT record.

use std::fs;
use std::path::Path;

use crate::axt::parse_axt;
use crate::error::Error;

/// Build the concatenated-pair file content.
pub fn concatenate_text(text: &str, input_name: &str) -> Vec<u8> {
    let records = parse_axt(text);
    let mut first = Vec::new();
    let mut second = Vec::new();

    for record in &records {
        let sequence = record.sequence.as_bytes();
        let half = sequence.len() / 2;
        first.extend_from_slice(&sequence[..half]);
        // The reference splits the concatenated record at its midpoint. For an odd
        // length it drops the final leftover byte.
        second.extend_from_slice(&sequence[half..half + half]);
    }

    let mut output = Vec::new();
    output.extend_from_slice(b"Concatenate-");
    output.extend_from_slice(input_name.as_bytes());
    output.push(b'\n');
    output.extend_from_slice(&first);
    output.push(b'\n');
    output.extend_from_slice(&second);
    output.push(b'\n');
    output.push(b'\n');
    output
}

/// Read an AXT file, concatenate its pairs, and write the result.
pub fn concatenate_file(input: impl AsRef<Path>, output: impl AsRef<Path>) -> Result<(), Error> {
    let input = input.as_ref();
    let text = fs::read_to_string(input)?;
    let input_name = input.to_string_lossy();
    let content = concatenate_text(&text, &input_name);
    fs::write(output, content)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn concatenates_pair_halves() {
        let text = "first\nATGGCC\nTTTCCC\n\nsecond\nAAAA\nGGGG\n";
        let content = concatenate_text(text, "input.axt");
        assert_eq!(
            String::from_utf8(content).unwrap(),
            "Concatenate-input.axt\nATGGCCAAAA\nTTTCCCGGGG\n\n"
        );
    }
}
