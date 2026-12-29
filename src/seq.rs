//! Pairwise sequence handling: AXT splitting, filtering and GC content.

use crate::error::Error;
use crate::genetic_code::{self, GeneticCode, STOP};

/// A pair of filtered, gap-free, stop-free coding sequences.
///
/// Values can only be built through [`normalize_pair`], which guarantees that both
/// sequences have the same length, a multiple of three, and contain only valid codons.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PairSeqs {
    pub(crate) seq1: Vec<u8>,
    pub(crate) seq2: Vec<u8>,
}

impl PairSeqs {
    /// First sequence, uppercased and filtered.
    pub fn seq1(&self) -> &[u8] {
        &self.seq1
    }

    /// Second sequence, uppercased and filtered.
    pub fn seq2(&self) -> &[u8] {
        &self.seq2
    }

    /// Number of nucleotides in one sequence (not codons).
    pub fn length(&self) -> usize {
        self.seq1.len()
    }

    /// Number of nucleotide positions in each sequence (twice the nucleotide length).
    pub fn total_length(&self) -> usize {
        self.seq1.len() + self.seq2.len()
    }
}

/// Split the concatenation of the two sequences at its midpoint.
///
/// AXT records store the two aligned sequences one after the other (usually on two
/// lines); the reference program concatenates the lines and splits the result in half.
#[allow(clippy::manual_is_multiple_of)]
pub fn split_combined(sequence: &str) -> Result<(&str, &str), Error> {
    if !sequence.is_ascii() {
        return Err(Error::InvalidInput(
            "sequence contains non-ASCII characters".to_string(),
        ));
    }
    if sequence.len() % 2 != 0 {
        return Err(Error::InvalidInput(
            "the two sequences are not equal in length".to_string(),
        ));
    }
    let half = sequence.len() / 2;
    Ok((&sequence[..half], &sequence[half..]))
}

/// Validate and filter a pair of coding sequences.
///
/// The behaviour mirrors `KAKS::checkValid` in the C++ reference:
///
/// * both sequences must have the same length and be a multiple of three;
/// * each codon is examined in both sequences — if either sequence has a gap, a
///   non-ACGT(U) character, or a stop codon, the codon is removed from both sequences;
/// * remaining characters are converted to uppercase.
#[allow(clippy::manual_is_multiple_of)]
pub fn normalize_pair(seq1: &str, seq2: &str, code: GeneticCode) -> Result<PairSeqs, Error> {
    if !seq1.is_ascii() || !seq2.is_ascii() {
        return Err(Error::InvalidInput(
            "sequence contains non-ASCII characters".to_string(),
        ));
    }

    let first = seq1.as_bytes();
    let second = seq2.as_bytes();

    if first.len() != second.len() {
        return Err(Error::InvalidInput(format!(
            "the two sequences are not equal in length ({} vs {})",
            first.len(),
            second.len()
        )));
    }
    if first.len() % 3 != 0 {
        return Err(Error::InvalidInput(
            "the sequences are not codon-based alignments".to_string(),
        ));
    }

    let mut out1 = Vec::with_capacity(first.len());
    let mut out2 = Vec::with_capacity(second.len());

    for offset in (0..first.len()).step_by(3) {
        let mut keep = true;
        let mut codon1 = [0u8; 3];
        let mut codon2 = [0u8; 3];

        for position in 0..3 {
            let a = first[offset + position];
            let b = second[offset + position];

            if a == b'-' || b == b'-' {
                keep = false;
            }

            let upper_a = a.to_ascii_uppercase();
            let upper_b = b.to_ascii_uppercase();
            if genetic_code::base_index(upper_a).is_none()
                || genetic_code::base_index(upper_b).is_none()
            {
                keep = false;
            }

            codon1[position] = upper_a;
            codon2[position] = upper_b;
        }

        if keep && (code.aa_unchecked(&codon1) == STOP || code.aa_unchecked(&codon2) == STOP) {
            keep = false;
        }

        if keep {
            out1.extend_from_slice(&codon1);
            out2.extend_from_slice(&codon2);
        }
    }

    Ok(PairSeqs {
        seq1: out1,
        seq2: out2,
    })
}

/// GC content of the concatenated sequences and of the three codon positions.
///
/// This mirrors `Base::getGCContent(seq1 + seq2, 1)`:
///
/// * index `0` is the GC fraction over all nucleotides of both sequences;
/// * indices `1..=3` are the GC fractions at the first, second and third codon
///   positions, averaged over both sequences.
// `chunks_exact` is used instead of the newer `as_chunks` so that the crate keeps a
// conservative minimum supported Rust version.
#[allow(clippy::chunks_exact_to_as_chunks)]
pub fn gc_content(pair: &PairSeqs) -> [f64; 4] {
    let mut gc = [0.0f64; 4];

    for sequence in [&pair.seq1, &pair.seq2] {
        for codon in sequence.chunks_exact(3) {
            for (position, base) in codon.iter().enumerate() {
                if *base == b'G' || *base == b'C' {
                    gc[position + 1] += 1.0;
                }
            }
        }
    }

    let total = (pair.seq1.len() + pair.seq2.len()) as f64;
    gc[0] = (gc[1] + gc[2] + gc[3]) / total;
    for value in gc.iter_mut().skip(1) {
        *value /= total / 3.0;
    }

    gc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filters_gaps_and_stop_codons() {
        let pair = normalize_pair("ATGGCC---TAA", "ATGGCC---TAA", GeneticCode::standard())
            .expect("valid alignment");
        assert_eq!(pair.seq1(), b"ATGGCC");
        assert_eq!(pair.seq2(), b"ATGGCC");
        assert_eq!(pair.length(), 6);
    }

    #[test]
    fn lowercases_are_uppercased_and_invalid_codons_dropped() {
        let pair = normalize_pair("atgNNNccc", "atgNNNccc", GeneticCode::standard()).unwrap();
        assert_eq!(pair.seq1(), b"ATGCCC");
        assert_eq!(pair.seq2(), b"ATGCCC");
    }

    #[test]
    fn gap_in_either_sequence_removes_the_codon_from_both() {
        let pair = normalize_pair("ATGGCCTAA", "ATG--CTAA", GeneticCode::standard()).unwrap();
        assert_eq!(pair.seq1(), b"ATG");
        assert_eq!(pair.seq2(), b"ATG");
    }

    #[test]
    fn rejects_unaligned_pairs() {
        assert!(normalize_pair("ATG", "AT", GeneticCode::standard()).is_err());
        assert!(normalize_pair("AT", "AT", GeneticCode::standard()).is_err());
        assert!(split_combined("ATGA").is_ok());
        assert!(split_combined("ATG").is_err());
    }

    #[test]
    fn splits_concatenated_sequences_in_half() {
        let (first, second) = split_combined("ATGGCCATGGCC").unwrap();
        assert_eq!(first, "ATGGCC");
        assert_eq!(second, "ATGGCC");
    }

    #[test]
    fn gc_content_of_known_codons() {
        let pair = normalize_pair("ATGCCC", "ATGCCC", GeneticCode::standard()).unwrap();
        let gc = gc_content(&pair);
        // Per sequence, codon ATG contributes a G at position 3 and codon CCC
        // contributes a C at positions 1, 2 and 3. Across both sequences the three
        // codon positions therefore contain 2, 2 and 4 GC bases respectively.
        assert!((gc[0] - 8.0 / 12.0).abs() < 1e-12);
        assert!((gc[1] - 0.5).abs() < 1e-12);
        assert!((gc[2] - 0.5).abs() < 1e-12);
        assert!((gc[3] - 1.0).abs() < 1e-12);
    }
}
