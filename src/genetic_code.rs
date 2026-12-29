//! NCBI genetic code tables used by KaKs_Calculator (tables 1–33).
//!
//! The codon order follows the original program: `T=0`, `C=1`, `A=2`, `G=3`, so the
//! table index of a codon is `first * 16 + second * 4 + third`. `U` is treated as `T`.
//! `!` marks a stop codon and `*` is not used in the 64-codon tables.
//!
//! Tables and names are taken from the reference implementation (`base.cpp`), which in
//! turn follows NCBI's genetic code definitions.

/// Character used for stop codons in [`TABLES`].
pub const STOP: u8 = b'!';

/// Nucleotide order matching the codon table index.
pub const BASES: [u8; 4] = *b"TCAG";

/// Codon tables indexed by `genetic code number - 1`. Unavailable codes are empty.
pub const TABLES: [&str; 33] = [
    "FFLLSSSSYY!!CC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS!!VVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYYQQCC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "",
    "",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CC!WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
    "FFLLSSSSYYY!CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "",
    "FFLLSSSSYY!LCC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "",
    "",
    "",
    "",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "FFLLSS!SYY!LCC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FF!LSSSSYY!!CC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY!!CC!WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYYYYCC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYYEECC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "",
    "FFLLSSSSYYY!CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
];

/// Human-readable names indexed by `genetic code number - 1`.
pub const NAMES: [&str; 33] = [
    "1-Standard Code",
    "2-Vertebrate Mitochondrial Code",
    "3-Yeast Mitochondrial Code",
    "4-Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code",
    "5-Invertebrate Mitochondrial Code",
    "6-Ciliate, Dasycladacean and Hexamita Nuclear Code",
    "",
    "",
    "9-Echinoderm and Flatworm Mitochondrial Code",
    "10-Euplotid Nuclear Code",
    "11-Bacterial, Archaeal and Plant Plastid Code",
    "12-Alternative Yeast Nuclear Code",
    "13-Ascidian Mitochondrial Code",
    "14-Alternative Flatworm Mitochondrial Code",
    "",
    "16-Chlorophycean Mitochondrial Code",
    "",
    "",
    "",
    "",
    "21-Trematode Mitochondrial Code",
    "22-Scenedesmus obliquus Mitochondrial Code",
    "23-Thraustochytrium Mitochondrial Code",
    "24-Rhabdopleuridae Mitochondrial Code",
    "25-Candidate Division SR1 and Gracilibacteria Code",
    "26-Pachysolen tannophilus Nuclear Code",
    "27-Karyorelict Nuclear Code",
    "28-Condylostoma Nuclear Code",
    "29-Mesodinium Nuclear Code",
    "30-Peritrich Nuclear Code",
    "31-Blastocrithidia Nuclear Code",
    "",
    "33-Cephalodiscidae Mitochondrial UAA-Tyr Code",
];

/// A validated NCBI genetic code table (1–33).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GeneticCode {
    id: u8,
}

impl GeneticCode {
    /// Return the genetic code with the given NCBI number, if it exists.
    ///
    /// Codes 7, 8, 15, 17, 18, 19, 20 and 32 are not defined by NCBI and are rejected,
    /// matching the reference program.
    pub fn new(id: u8) -> Option<Self> {
        if (1..=33).contains(&id) && !TABLES[(id - 1) as usize].is_empty() {
            Some(Self { id })
        } else {
            None
        }
    }

    /// The standard genetic code (table 1).
    pub fn standard() -> Self {
        Self { id: 1 }
    }

    /// NCBI table number.
    pub fn id(self) -> u8 {
        self.id
    }

    /// Human-readable name, e.g. `1-Standard Code`.
    pub fn name(self) -> &'static str {
        NAMES[(self.id - 1) as usize]
    }

    /// The 64-character codon table.
    pub fn table(self) -> &'static [u8] {
        TABLES[(self.id - 1) as usize].as_bytes()
    }

    /// Amino acid for a codon, or `None` if the codon contains a non-ACGT(U) base.
    pub fn amino_acid(self, codon: &[u8; 3]) -> Option<u8> {
        codon_index(codon).map(|index| self.table()[index])
    }

    /// Like [`GeneticCode::amino_acid`], but for codons already validated by
    /// [`crate::seq::normalize_pair`].
    pub(crate) fn aa_unchecked(self, codon: &[u8; 3]) -> u8 {
        self.table()[codon_index(codon).expect("normalised codons contain only ACGT(U)")]
    }

    /// Whether a codon is a stop codon in this table.
    pub fn is_stop(self, codon: &[u8; 3]) -> bool {
        self.amino_acid(codon) == Some(STOP)
    }
}

/// Index of a nucleotide in the codon table: `T/U=0`, `C=1`, `A=2`, `G=3`.
pub fn base_index(base: u8) -> Option<usize> {
    match base {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Index of a codon in a 64-character genetic code table.
pub fn codon_index(codon: &[u8; 3]) -> Option<usize> {
    Some(base_index(codon[0])? * 16 + base_index(codon[1])? * 4 + base_index(codon[2])?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_have_expected_shape() {
        assert_eq!(TABLES.len(), 33);
        for (index, table) in TABLES.iter().enumerate() {
            assert!(
                table.is_empty() || table.len() == 64,
                "table {} has length {}",
                index + 1,
                table.len()
            );
            assert_eq!(table.is_empty(), NAMES[index].is_empty());
        }
        assert!(GeneticCode::new(7).is_none());
        assert!(GeneticCode::new(32).is_none());
        assert!(GeneticCode::new(0).is_none());
        assert!(GeneticCode::new(33).is_some());
    }

    #[test]
    fn standard_code_amino_acids() {
        let code = GeneticCode::standard();
        assert_eq!(code.amino_acid(b"TTT"), Some(b'F'));
        assert_eq!(code.amino_acid(b"TTC"), Some(b'F'));
        assert_eq!(code.amino_acid(b"TTA"), Some(b'L'));
        assert_eq!(code.amino_acid(b"ATG"), Some(b'M'));
        assert_eq!(code.amino_acid(b"TGG"), Some(b'W'));
        assert_eq!(code.amino_acid(b"TAA"), Some(b'!'));
        assert_eq!(code.amino_acid(b"TAG"), Some(b'!'));
        assert_eq!(code.amino_acid(b"TGA"), Some(b'!'));
        assert_eq!(code.amino_acid(b"AGA"), Some(b'R'));
        assert_eq!(code.amino_acid(b"AGN"), None);
    }

    #[test]
    fn mitochondrial_code_differences() {
        let code = GeneticCode::new(2).unwrap();
        assert_eq!(code.amino_acid(b"TGA"), Some(b'W'));
        assert_eq!(code.amino_acid(b"ATA"), Some(b'M'));
        assert_eq!(code.amino_acid(b"AGA"), Some(b'!'));
        assert_eq!(code.amino_acid(b"AGG"), Some(b'!'));
        assert_eq!(code.amino_acid(b"TAA"), Some(b'!'));
    }

    #[test]
    fn uracil_is_treated_as_thymine() {
        assert_eq!(codon_index(b"UUC"), codon_index(b"TTC"));
        assert_eq!(base_index(b'U'), Some(0));
    }
}
