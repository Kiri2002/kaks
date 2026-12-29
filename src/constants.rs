//! Sentinels shared with the original KaKs_Calculator implementation.

/// Quantities below this value are printed as `NA` in the result table.
pub const SMALL_VALUE: f64 = 1e-6;

/// Marker used by the original implementation for not-available values
/// (maximum-likelihood score, AICc and Akaike weight).
pub const NA: f64 = -1.0;
