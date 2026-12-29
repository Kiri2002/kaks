//! Li-series approximate methods: `LWL`, `LPB`, `MLWL` and `MLPB`.
//!
//! This is a translation of `LWL85.cpp` and `LPB93.cpp`. The four methods share the
//! codon-site and codon-difference counting of LWL85; they differ in how transitions
//! and transversions are classified and in the final formulas:
//!
//! * `LWL`: Li, Wu and Luo (1985), simple transition/transversion rule.
//! * `LPB`: Li (1993) / Pamilo and Bianchi (1993), different Ka/Ks formulas.
//! * `MLWL`: modified LWL85 (Tzeng, Pan and Li 2004), modified transition rule and
//!   kappa-dependent synonymous/nonsynonymous site counts.
//! * `MLPB`: modified LPB93 (Tzeng, Pan and Li 2004), modified transition rule with the
//!   LPB formulas.

use super::{initial_estimate, Estimate};
use crate::constants::SMALL_VALUE;
use crate::genetic_code::{base_index, GeneticCode, BASES, STOP};
use crate::methods::Method;
use crate::seq::PairSeqs;

/// How a single-base change is classified as a transition or a transversion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rules {
    /// Classification used by LWL85 and LPB93.
    Lwl85,
    /// Classification used by MLWL85 and MLPB93 (Tzeng et al. 2004).
    Modified,
}

/// Run one of the Li-series methods on a validated sequence pair.
#[allow(clippy::chunks_exact_to_as_chunks)]
pub(crate) fn run(pair: &PairSeqs, code: GeneticCode, method: Method) -> Estimate {
    debug_assert!(matches!(
        method,
        Method::Lwl | Method::Lpb | Method::Mlwl | Method::Mlpb
    ));

    let rules = match method {
        Method::Mlwl | Method::Mlpb => Rules::Modified,
        _ => Rules::Lwl85,
    };

    let mut counts = LiCounts::new();
    for (first, second) in pair.seq1.chunks_exact(3).zip(pair.seq2.chunks_exact(3)) {
        counts.add_pair(
            [first[0], first[1], first[2]],
            [second[0], second[1], second[2]],
            code,
            rules,
        );
    }

    let LiCounts { mut l, si, vi, snp } = counts;

    let mut estimate = initial_estimate(method.name(), pair);
    estimate.snp = snp;

    // Convert raw site/difference counts to distances, following LWL85::preProcess
    // (also used by LPB and MLPB) and the matching loop in MLWL85::Run.
    let mut pi = [0.0; 5];
    let mut qi = [0.0; 5];
    let mut ai = [0.0; 5];
    let mut bi = [0.0; 5];
    let mut a = [0.0; 5];
    let mut b = [0.0; 5];
    let mut k = [0.0; 5];
    let mut ts = 0.0;
    let mut tv = 0.0;

    for index in [0usize, 2, 4] {
        ts += si[index];
        tv += vi[index];

        l[index] /= 2.0;
        pi[index] = si[index] / l[index];
        qi[index] = vi[index] / l[index];

        if (1.0 - 2.0 * pi[index] - qi[index]) > 0.0 && (1.0 - 2.0 * qi[index]) > 0.0 {
            ai[index] = 1.0 / (1.0 - 2.0 * pi[index] - qi[index]);
            bi[index] = 1.0 / (1.0 - 2.0 * qi[index]);
        }

        if ai[index] > 0.0 && bi[index] > 0.0 {
            let log_b = bi[index].ln();
            if log_b >= 0.0 {
                b[index] = 0.5 * log_b;
            }

            let a_value = 0.5 * ai[index].ln() - 0.25 * bi[index].ln();
            if a_value >= 0.0 {
                a[index] = a_value;
            }

            k[index] = a[index] + b[index];
        }
    }

    let kappa = match method {
        // MLWL85 differs from LWL85 in how kappa is computed and used.
        Method::Mlwl => {
            let mut kappa = 2.0 * ts / tv;
            if ts < SMALL_VALUE || tv < SMALL_VALUE {
                kappa = 1.0;
            }
            kappa
        }
        _ => {
            if tv > 0.0 {
                2.0 * ts / tv
            } else {
                2.0
            }
        }
    };

    estimate.l = l;
    estimate.si = si;
    estimate.vi = vi;
    estimate.kappa[0] = kappa;
    estimate.kappa[1] = kappa;

    match method {
        Method::Lwl => {
            estimate.s = l[2] / 3.0 + l[4];
            estimate.n = l[0] + 2.0 * l[2] / 3.0;

            estimate.sd = l[2] * a[2] + l[4] * k[4];
            estimate.ks = estimate.sd / estimate.s;

            estimate.nd = l[0] * k[0] + l[2] * b[2];
            estimate.ka = estimate.nd / estimate.n;

            estimate.t =
                (estimate.s * estimate.ks + estimate.n * estimate.ka) / (estimate.s + estimate.n);
        }
        Method::Lpb | Method::Mlpb => {
            estimate.ks = b[4] + (l[2] * a[2] + l[4] * a[4]) / (l[2] + l[4]);
            estimate.ka = a[0] + (l[0] * b[0] + l[2] * b[2]) / (l[0] + l[2]);

            estimate.sd = l[2] * a[2] + l[4] * k[4];
            estimate.nd = l[2] * b[2] + l[0] * k[0];

            estimate.s = estimate.sd / estimate.ks;
            estimate.n = estimate.nd / estimate.ka;

            estimate.t = (l[0] * k[0] + l[2] * k[2] + l[4] * k[4]) / (l[0] + l[2] + l[4]);
        }
        Method::Mlwl => {
            if kappa > 2.0 {
                estimate.s = (kappa - 1.0) * l[2] / (kappa + 1.0) + l[4];
                estimate.n = l[0] + 2.0 * l[2] / (kappa + 1.0);
            } else if kappa > 0.5 {
                estimate.s = (kappa - 0.5) * l[2] / (kappa + 1.5) + l[4];
                estimate.n = l[0] + 2.0 * l[2] / (kappa + 1.5);
            } else {
                estimate.s = l[2] / 3.0 + l[4];
                estimate.n = 2.0 * l[2] / 3.0 + l[0];
            }

            estimate.sd = l[2] * a[2] + l[4] * k[4];
            estimate.ks = estimate.sd / estimate.s;

            estimate.nd = l[0] * k[0] + l[2] * b[2];
            estimate.ka = estimate.nd / estimate.n;

            estimate.t =
                (estimate.s * estimate.ks + estimate.n * estimate.ka) / (estimate.s + estimate.n);
        }
        _ => unreachable!("run() is only called for Li-series methods"),
    }

    estimate
}

struct LiCounts {
    l: [f64; 5],
    si: [f64; 5],
    vi: [f64; 5],
    snp: f64,
}

impl LiCounts {
    fn new() -> Self {
        Self {
            l: [0.0; 5],
            si: [0.0; 5],
            vi: [0.0; 5],
            snp: 0.0,
        }
    }

    fn add_pair(&mut self, codon1: [u8; 3], codon2: [u8; 3], code: GeneticCode, rules: Rules) {
        // Count the 0-, 2- and 4-fold class of each codon position.
        for position in 0..3 {
            self.l[codon_class(codon1, position, code)] += 1.0;
            self.l[codon_class(codon2, position, code)] += 1.0;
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

        let paths = match number {
            1 => 1,
            2 => 2,
            _ => 6,
        };

        self.snp += number as f64;

        let mut si_temp = [0.0; 5];
        let mut vi_temp = [0.0; 5];
        let mut stop = 0usize;

        match number {
            1 => {
                transition_transversion(
                    codon1,
                    codon2,
                    positions[0],
                    code,
                    rules,
                    &mut si_temp,
                    &mut vi_temp,
                );
            }
            2 => {
                for i in 0..number {
                    for j in 0..number {
                        if i == j {
                            continue;
                        }

                        let mut intermediate = codon1;
                        intermediate[positions[i]] = codon2[positions[i]];

                        if code.aa_unchecked(&intermediate) != STOP {
                            transition_transversion(
                                codon1,
                                intermediate,
                                positions[i],
                                code,
                                rules,
                                &mut si_temp,
                                &mut vi_temp,
                            );
                            transition_transversion(
                                intermediate,
                                codon2,
                                positions[j],
                                code,
                                rules,
                                &mut si_temp,
                                &mut vi_temp,
                            );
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

                            if code.aa_unchecked(&first) != STOP
                                && code.aa_unchecked(&second) != STOP
                            {
                                transition_transversion(
                                    codon1,
                                    first,
                                    positions[i],
                                    code,
                                    rules,
                                    &mut si_temp,
                                    &mut vi_temp,
                                );
                                transition_transversion(
                                    first,
                                    second,
                                    positions[j],
                                    code,
                                    rules,
                                    &mut si_temp,
                                    &mut vi_temp,
                                );
                                transition_transversion(
                                    second,
                                    codon2,
                                    positions[k],
                                    code,
                                    rules,
                                    &mut si_temp,
                                    &mut vi_temp,
                                );
                            } else {
                                stop += 1;
                            }
                        }
                    }
                }
            }
            _ => unreachable!("at most three positions can differ between codons"),
        }

        let valid_paths = paths - stop;
        if valid_paths > 0 {
            for index in 0..3 {
                self.si[2 * index] += si_temp[2 * index] / valid_paths as f64;
                self.vi[2 * index] += vi_temp[2 * index] / valid_paths as f64;
            }
        }
    }
}

/// Codon degeneracy class at one position: `0`, `2` or `4` fold.
fn codon_class(codon: [u8; 3], position: usize, code: GeneticCode) -> usize {
    let original_base = base_index(codon[position]).expect("normalised codon");
    let original_amino_acid = code.aa_unchecked(&codon);
    let mut synonymous_alternatives = 0usize;

    for (replacement, base) in BASES.iter().enumerate() {
        if replacement != original_base {
            let mut mutated = codon;
            mutated[position] = *base;
            let amino_acid = code.aa_unchecked(&mutated);
            if amino_acid != STOP && amino_acid == original_amino_acid {
                synonymous_alternatives += 1;
            }
        }
    }

    if synonymous_alternatives > 0 && synonymous_alternatives < 3 {
        2
    } else if synonymous_alternatives == 3 {
        4
    } else {
        0
    }
}

/// Classify a single-base difference and accumulate it into `si_temp`/`vi_temp`.
#[allow(clippy::too_many_arguments)]
fn transition_transversion(
    codon1: [u8; 3],
    codon2: [u8; 3],
    position: usize,
    code: GeneticCode,
    rules: Rules,
    si_temp: &mut [f64; 5],
    vi_temp: &mut [f64; 5],
) {
    match rules {
        Rules::Lwl85 => {
            // The original LWL85 treats the CGA<->AGA and CGG<->AGG changes at the
            // first codon position specially: the first codon contributes a transition
            // and the second a transversion.
            let first_position = position == 0;
            let special = first_position
                && ((codon1 == *b"CGA" && codon2 == *b"AGA")
                    || (codon1 == *b"AGA" && codon2 == *b"CGA"))
                || first_position
                    && ((codon1 == *b"CGG" && codon2 == *b"AGG")
                        || (codon1 == *b"AGG" && codon2 == *b"CGG"));

            if special {
                let class1 = codon_class(codon1, position, code);
                let class2 = codon_class(codon2, position, code);
                si_temp[class1] += 0.5;
                vi_temp[class2] += 0.5;
                return;
            }

            let sum = base_index(codon1[position]).expect("normalised codon")
                + base_index(codon2[position]).expect("normalised codon");
            let is_synonymous = sum == 5 || sum == 1;

            let class1 = codon_class(codon1, position, code);
            let class2 = codon_class(codon2, position, code);
            if is_synonymous {
                si_temp[class1] += 0.5;
                si_temp[class2] += 0.5;
            } else {
                vi_temp[class1] += 0.5;
                vi_temp[class2] += 0.5;
            }
        }
        Rules::Modified => {
            // Tzeng et al. (2004) special cases for Ile/Met and Arg codons.
            let mut is_synonymous: Option<bool> = None;

            if position == 2
                && ((codon1 == *b"ATA" && codon2 == *b"ATG")
                    || (codon1 == *b"ATG" && codon2 == *b"ATA"))
            {
                is_synonymous = Some(false);
            }

            if position == 2
                && ((codon1 == *b"ATA" && (codon2 == *b"ATC" || codon2 == *b"ATT"))
                    || ((codon1 == *b"ATC" || codon1 == *b"ATT") && codon2 == *b"ATA"))
            {
                is_synonymous = Some(true);
            }

            if position == 0
                && ((codon1 == *b"CGA" && codon2 == *b"AGA")
                    || (codon1 == *b"AGA" && codon2 == *b"CGA"))
            {
                is_synonymous = Some(true);
            }
            if position == 0
                && ((codon1 == *b"CGG" && codon2 == *b"AGG")
                    || (codon1 == *b"AGG" && codon2 == *b"CGG"))
            {
                is_synonymous = Some(true);
            }

            let is_synonymous = is_synonymous.unwrap_or_else(|| {
                let sum = base_index(codon1[position]).expect("normalised codon")
                    + base_index(codon2[position]).expect("normalised codon");
                sum == 5 || sum == 1
            });

            let class1 = codon_class(codon1, position, code);
            let class2 = codon_class(codon2, position, code);
            if is_synonymous {
                si_temp[class1] += 0.5;
                si_temp[class2] += 0.5;
            } else {
                vi_temp[class1] += 0.5;
                vi_temp[class2] += 0.5;
            }
        }
    }
}
