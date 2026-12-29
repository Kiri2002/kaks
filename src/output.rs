//! Result-table formatting compatible with KaKs_Calculator 3.0.

use crate::constants::{NA, SMALL_VALUE};
use crate::methods::Estimate;
use crate::stats::{fisher, format_float};

/// Column titles of the KaKs output table, in order.
pub const HEADER_FIELDS: [&str; 22] = [
    "Sequence",
    "Method",
    "Ka",
    "Ks",
    "Ka/Ks",
    "P-Value(Fisher)",
    "Length",
    "S-Sites",
    "N-Sites",
    "Fold-Sites(0:2:4)",
    "Substitutions",
    "Syn-Subs",
    "Nonsyn-Subs",
    "Fold-Syn-Subs(0:2:4)",
    "Fold-Nonsyn-Subs(0:2:4)",
    "Divergence-Distance",
    "Substitution-Rate-Ratio(rTC:rAG:rTA:rCG:rTG:rCA/rCA)",
    "GC(1:2:3)",
    "ML-Score",
    "AICc",
    "Akaike-Weight",
    "Model",
];

/// Tab-separated header line, terminated by a newline.
pub fn header() -> String {
    let mut line = HEADER_FIELDS.join("\t");
    line.push('\n');
    line
}

/// Format one result row, terminated by a newline.
///
/// The rules match `Base::parseOutput` in the C++ reference.
pub fn format_row(sequence_name: &str, estimate: &Estimate) -> String {
    let mut fields: Vec<String> = Vec::with_capacity(HEADER_FIELDS.len());

    fields.push(sequence_name.to_string());
    fields.push(estimate.method.clone());

    // Ka and Ks.
    fields.push(na_if(estimate.ka, estimate.ka < SMALL_VALUE));
    fields.push(na_if(estimate.ks, estimate.ks < SMALL_VALUE));

    // Ka/Ks.
    fields.push(
        if estimate.ks < SMALL_VALUE || estimate.ks == NA || estimate.ka == NA {
            "NA".to_string()
        } else {
            format_float(estimate.ka / estimate.ks)
        },
    );

    // Fisher's exact test.
    fields.push(
        if estimate.sd < SMALL_VALUE
            || estimate.nd < SMALL_VALUE
            || estimate.s < SMALL_VALUE
            || estimate.n < SMALL_VALUE
        {
            "NA".to_string()
        } else {
            format_float(fisher(
                estimate.sd,
                estimate.nd,
                estimate.s - estimate.sd,
                estimate.n - estimate.nd,
            ))
        },
    );

    // Length in nucleotides.
    fields.push(estimate.length.to_string());

    // S and N sites.
    fields.push(na_if(estimate.s, estimate.s < SMALL_VALUE));
    fields.push(na_if(estimate.n, estimate.n < SMALL_VALUE));

    // Fold sites: L[0]:L[2]:L[4].
    fields.push(
        if estimate.l[0] < SMALL_VALUE && estimate.l[2] < SMALL_VALUE && estimate.l[4] < SMALL_VALUE
        {
            "NA".to_string()
        } else {
            format!(
                "{}:{}:{}",
                format_float(estimate.l[0]),
                format_float(estimate.l[2]),
                format_float(estimate.l[4])
            )
        },
    );

    // Total substitutions and the synonymous/nonsynonymous split.
    fields.push(format_float(estimate.snp));
    fields.push(if estimate.sd > SMALL_VALUE {
        format_float(estimate.sd)
    } else {
        "NA".to_string()
    });
    fields.push(if estimate.nd > SMALL_VALUE {
        format_float(estimate.nd)
    } else {
        "NA".to_string()
    });

    // Fold synonymous and nonsynonymous substitutions.
    fields.push(triple(&estimate.si));
    fields.push(triple(&estimate.vi));

    // Divergence distance.
    fields.push(na_if(estimate.t, estimate.t < SMALL_VALUE));

    // Six substitution-rate ratios.
    fields.push(
        estimate
            .kappa
            .iter()
            .map(|value| format_float(*value))
            .collect::<Vec<_>>()
            .join(":"),
    );

    // GC content: overall (first : second : third codon position).
    fields.push(format!(
        "{}({}:{}:{})",
        format_float(estimate.gc[0]),
        format_float(estimate.gc[1]),
        format_float(estimate.gc[2]),
        format_float(estimate.gc[3])
    ));

    // Maximum-likelihood statistics and selected model.
    fields.push(na_if(estimate.ln_l, estimate.ln_l == NA));
    fields.push(na_if(estimate.aicc, estimate.aicc == NA));
    fields.push(na_if(estimate.akaike_weight, estimate.akaike_weight == NA));
    fields.push(if estimate.model.is_empty() {
        "NA".to_string()
    } else {
        estimate.model.clone()
    });

    let mut line = fields.join("\t");
    line.push('\n');
    line
}

fn na_if(value: f64, is_na: bool) -> String {
    if is_na {
        "NA".to_string()
    } else {
        format_float(value)
    }
}

/// Format `array[0]:array[2]:array[4]`, or `NA` when all three are zero.
///
/// The C++ code tests these entries with `!= 0`, not with `< SMALLVALUE`.
fn triple(array: &[f64; 5]) -> String {
    if array[0] != 0.0 || array[2] != 0.0 || array[4] != 0.0 {
        format!(
            "{}:{}:{}",
            format_float(array[0]),
            format_float(array[2]),
            format_float(array[4])
        )
    } else {
        "NA".to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genetic_code::GeneticCode;
    use crate::methods::calculate_pair;
    use crate::methods::Method;

    #[test]
    fn header_contains_every_title_once() {
        let line = header();
        let titles: Vec<&str> = line.trim_end_matches('\n').split('\t').collect();
        assert_eq!(titles, HEADER_FIELDS);
    }

    #[test]
    fn row_has_22_columns() {
        let estimate = calculate_pair(
            "ATGGCCGCCGCC",
            "ATGGCCGCCGCC",
            Method::Ng,
            GeneticCode::standard(),
        )
        .unwrap();
        let row = format_row("test-pair", &estimate);
        assert_eq!(row.trim_end_matches('\n').split('\t').count(), 22);
        assert!(row.starts_with("test-pair\tNG\t"));
    }
}
