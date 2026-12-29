//! Numerical helpers: C++-compatible float formatting and Fisher's exact test.

/// Format a float like C++ `std::ostream` in its default mode.
///
/// This is general format with six significant digits (`printf("%g")` with precision
/// 6): exponents below `-4` or at least `6` use scientific notation, and trailing
/// zeros are removed.
pub fn format_float(value: f64) -> String {
    format_float_with_precision(value, 6)
}

/// Like [`format_float`] with an explicit number of significant digits.
pub fn format_float_with_precision(value: f64, precision: usize) -> String {
    assert!(precision > 0, "precision must be greater than zero");

    if value.is_nan() {
        return if value.is_sign_negative() {
            "-nan".to_string()
        } else {
            "nan".to_string()
        };
    }
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }

    // Round to the requested number of significant digits, then reconstruct the
    // representation that C++ would choose.
    let scientific = format!("{:.*e}", precision - 1, value);
    let (mantissa, exponent) = scientific
        .split_once('e')
        .expect("scientific formatting always contains an exponent");
    let exponent: i32 = exponent.parse().expect("valid exponent");

    if exponent < -4 || exponent >= precision as i32 {
        let mantissa = trim_decimal_zeros(mantissa);
        format!("{mantissa}e{exponent:+03}")
    } else {
        let decimals = (precision as i32 - 1 - exponent).max(0) as usize;
        let fixed = format!("{value:.decimals$}");
        trim_decimal_zeros(&fixed)
    }
}

fn trim_decimal_zeros(value: &str) -> String {
    if !value.contains('.') {
        return value.to_string();
    }
    value
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

/// Log-factorial approximation used by the original KaKs_Calculator.
///
/// Despite the name this returns `ln(n!)`; it shares the implementation of
/// `Base::factorial` in the C++ code so that Fisher p-values agree.
pub fn factorial(n: f64) -> f64 {
    let mut temp = 1.0;
    if n > 0.0 {
        let shifted = n + 1.0;
        let mut x = 0.0;
        x += 0.1659470187408462e-06 / (shifted + 7.0);
        x += 0.9934937113930748e-05 / (shifted + 6.0);
        x -= 0.1385710331296526 / (shifted + 5.0);
        x += 12.50734324009056 / (shifted + 4.0);
        x -= 176.6150291498386 / (shifted + 3.0);
        x += 771.3234287757674 / (shifted + 2.0);
        x -= 1259.139216722289 / (shifted + 1.0);
        x += 676.5203681218835 / shifted;
        x += 0.9999999999995183;
        temp = x.ln() - 5.581061466795328 - shifted + (shifted - 0.5) * (shifted + 6.5).ln();
    }
    temp
}

/// Two-tailed Fisher exact test, matching `Base::fisher` in the C++ reference.
///
/// The inputs correspond to the 2×2 table
/// `[[sd, s], [nd, n]]`, where `sd`/`nd` are synonymous/nonsynonymous differences and
/// `s`/`n` are the remaining synonymous/nonsynonymous sites.
pub fn fisher(sd: f64, nd: f64, s: f64, n: f64) -> f64 {
    let mut matrix = [sd, s, nd, n];
    let row = [matrix[0] + matrix[2], matrix[1] + matrix[3]];
    let column = [matrix[0] + matrix[1], matrix[2] + matrix[3]];
    let total = row[0] + row[1];

    let numerator =
        factorial(row[0]) + factorial(row[1]) + factorial(column[0]) + factorial(column[1]);
    let factorial_sum = factorial(total);

    let mut denominator = factorial_sum;
    for value in matrix {
        denominator += factorial(value);
    }
    let prob_current = (numerator - denominator).exp();

    let mut prob_total = 0.0;
    let mut i = 0.0;
    let upper = row[0].floor();
    while i <= upper {
        matrix[0] = i;
        matrix[1] = column[0] - i;
        matrix[2] = row[0] - i;
        matrix[3] = row[1] - column[0] + i;

        if matrix.iter().all(|value| *value >= 0.0) {
            let mut denominator = factorial_sum;
            for value in matrix {
                denominator += factorial(value);
            }
            let temp = (numerator - denominator).exp();
            if temp <= prob_current {
                prob_total += temp;
            }
        }

        i += 1.0;
    }

    prob_total
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_like_cpp_default_ostream() {
        // Expectations captured from the C++ reference (`std::ostringstream << value`).
        let cases: &[(f64, &str)] = &[
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (0.0976356, "0.0976356"),
            (1.44981e-19, "1.44981e-19"),
            (1e-5, "1e-05"),
            (1e-4, "0.0001"),
            (0.001, "0.001"),
            (0.000123456789, "0.000123457"),
            (123456.0, "123456"),
            (1234567.0, "1.23457e+06"),
            (999999.5, "1e+06"),
            (1.23456789e20, "1.23457e+20"),
            (0.5, "0.5"),
            (1e6, "1e+06"),
            (1e7, "1e+07"),
            (1234.5678, "1234.57"),
            (0.000012345, "1.2345e-05"),
            (1.0 / 3.0, "0.333333"),
        ];

        for (value, expected) in cases {
            assert_eq!(&format_float(*value), expected, "value {value}");
        }
        assert_eq!(format_float(f64::INFINITY), "inf");
        assert_eq!(format_float(f64::NEG_INFINITY), "-inf");
        assert_eq!(format_float(f64::NAN), "nan");
    }

    #[test]
    fn log_factorial_of_small_integers() {
        assert_eq!(factorial(0.0), 1.0);
        assert!(factorial(1.0).abs() < 1e-12);
        assert!((factorial(2.0) - 2.0_f64.ln()).abs() < 1e-12);
        assert!((factorial(5.0) - 120.0_f64.ln()).abs() < 1e-10);
    }
}
