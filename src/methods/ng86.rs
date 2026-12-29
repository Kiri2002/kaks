//! `NONE` and `NG` (Nei and Gojobori 1986) methods.
//!
//! This is a direct translation of `NG86.cpp`. `NONE` is the in-house BIG variant of
//! NG86 without the Jukes–Cantor multiple-substitution correction.

use super::{initial_estimate, Estimate};
use crate::constants::NA;
use crate::genetic_code::{base_index, GeneticCode, BASES, STOP};
use crate::seq::PairSeqs;

/// Implementation of the `NG` method.
pub(crate) fn ng(pair: &PairSeqs, code: GeneticCode) -> Estimate {
    let mut estimate = initial_estimate("NG", pair);
    preprocess(pair, code, &mut estimate);

    estimate.ks = kaks_formula(estimate.sd / estimate.s);
    estimate.ka = kaks_formula(estimate.nd / estimate.n);
    estimate.t = (estimate.s * estimate.ks + estimate.n * estimate.ka) / (estimate.s + estimate.n);

    estimate
}

/// Implementation of the `NONE` method.
pub(crate) fn none(pair: &PairSeqs, code: GeneticCode) -> Estimate {
    let mut estimate = initial_estimate("NONE", pair);
    preprocess(pair, code, &mut estimate);

    estimate.ks = estimate.sd / estimate.s;
    estimate.ka = estimate.nd / estimate.n;
    estimate.t = (estimate.s * estimate.ks + estimate.n * estimate.ka) / (estimate.s + estimate.n);

    estimate
}

/// Count sites and differences over all codons, then rescale to the sequence length.
#[allow(clippy::chunks_exact_to_as_chunks)]
fn preprocess(pair: &PairSeqs, code: GeneticCode, estimate: &mut Estimate) {
    for (codon1, codon2) in pair.seq1.chunks_exact(3).zip(pair.seq2.chunks_exact(3)) {
        let first = [codon1[0], codon1[1], codon1[2]];
        let second = [codon2[0], codon2[1], codon2[2]];

        codon_sites(first, code, estimate);
        codon_sites(second, code, estimate);
        codon_difference(first, second, code, estimate);
    }

    estimate.s /= 2.0;
    estimate.n /= 2.0;

    let scale = pair.length() as f64 / (estimate.s + estimate.n);
    estimate.s *= scale;
    estimate.n *= scale;
}

/// Count synonymous (`S`) and nonsynonymous (`N`) sites for one codon.
fn codon_sites(codon: [u8; 3], code: GeneticCode, estimate: &mut Estimate) {
    let amino_acid = code.aa_unchecked(&codon);
    if amino_acid == STOP {
        return;
    }

    let mut synonymous = 0.0;
    let mut stop = 0;

    // Synonymous sites only occur at the first and third codon positions.
    for position in [0usize, 2] {
        let original = base_index(codon[position]).expect("normalised codon");
        for (replacement, base) in BASES.iter().enumerate() {
            if replacement != original {
                let mut mutated = codon;
                mutated[position] = *base;
                let mutated_amino_acid = code.aa_unchecked(&mutated);
                if mutated_amino_acid == STOP {
                    stop += 1;
                } else if mutated_amino_acid == amino_acid {
                    synonymous += 1.0;
                }
            }
        }
    }

    estimate.s += synonymous / 3.0;
    estimate.n += 3.0 - f64::from(stop) / 3.0 - synonymous / 3.0;
}

/// Count synonymous (`Sd`) and nonsynonymous (`Nd`) differences for a codon pair.
fn codon_difference(codon1: [u8; 3], codon2: [u8; 3], code: GeneticCode, estimate: &mut Estimate) {
    let amino_acid1 = code.aa_unchecked(&codon1);
    let amino_acid2 = code.aa_unchecked(&codon2);

    if amino_acid1 == STOP || amino_acid2 == STOP {
        return;
    }

    let mut positions = [0usize; 3];
    let mut number = 0usize;
    for position in 0..3 {
        if codon1[position] != codon2[position] {
            positions[number] = position;
            number += 1;
        }
    }

    if number == 0 {
        return;
    }

    estimate.snp += number as f64;

    let paths = match number {
        1 => 1,
        2 => 2,
        _ => 6,
    };

    let mut synonymous = 0.0;
    let mut nonsynonymous = 0.0;
    let mut stop = 0;

    match number {
        1 => {
            if amino_acid1 == amino_acid2 {
                synonymous += 1.0;
            } else {
                nonsynonymous += 1.0;
            }
        }
        2 => {
            for i in 0..number {
                for j in 0..number {
                    if i == j {
                        continue;
                    }
                    let mut intermediate = codon1;
                    intermediate[positions[i]] = codon2[positions[i]];
                    let intermediate_amino_acid = code.aa_unchecked(&intermediate);

                    if intermediate_amino_acid != STOP {
                        // codon1 <-> intermediate
                        if intermediate_amino_acid == amino_acid1 {
                            synonymous += 1.0;
                        } else {
                            nonsynonymous += 1.0;
                        }

                        // intermediate <-> codon2
                        if intermediate_amino_acid == amino_acid2 {
                            synonymous += 1.0;
                        } else {
                            nonsynonymous += 1.0;
                        }
                    } else {
                        stop += 1;
                    }
                }
            }
        }
        3 => {
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        if i == j || i == k || j == k {
                            continue;
                        }
                        let mut first = codon1;
                        first[positions[i]] = codon2[positions[i]];
                        let mut second = first;
                        second[positions[j]] = codon2[positions[j]];

                        let first_amino_acid = code.aa_unchecked(&first);
                        let second_amino_acid = code.aa_unchecked(&second);

                        if first_amino_acid != STOP && second_amino_acid != STOP {
                            // codon1 <-> first
                            if first_amino_acid == amino_acid1 {
                                synonymous += 1.0;
                            } else {
                                nonsynonymous += 1.0;
                            }

                            // first <-> second
                            if second_amino_acid == first_amino_acid {
                                synonymous += 1.0;
                            } else {
                                nonsynonymous += 1.0;
                            }

                            // second <-> codon2
                            if amino_acid2 == second_amino_acid {
                                synonymous += 1.0;
                            } else {
                                nonsynonymous += 1.0;
                            }
                        } else {
                            stop += 1;
                        }
                    }
                }
            }
        }
        _ => unreachable!("at most three positions can differ between codons"),
    }

    if paths == stop {
        // Every pathway passes through a stop codon.
        if number == 2 {
            estimate.sd += 0.5;
            estimate.nd += 1.5;
        } else {
            estimate.sd += 1.0;
            estimate.nd += 2.0;
        }
    } else {
        let valid_paths = (paths - stop) as f64;
        estimate.sd += synonymous / valid_paths;
        estimate.nd += nonsynonymous / valid_paths;
    }
}

/// Jukes–Cantor correction used by NG86.
fn kaks_formula(p: f64) -> f64 {
    let mut distance = 1.0 - (4.0 * p) / 3.0;
    if distance < 0.0 {
        distance = NA;
    } else {
        distance = distance.ln();
        if distance > 0.0 {
            distance = NA;
        } else {
            distance = (-3.0) * distance / 4.0;
        }
    }
    distance
}
