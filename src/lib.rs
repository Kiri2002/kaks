#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! `kaks` is a pure-Rust port of KaKs_Calculator 3.0.
//!
//! It provides the four command-line tools of the original distribution (`kaks`,
//! `knks`, `axtconvertor`, `conpairs`) and a library for estimating synonymous (`Ks`)
//! and nonsynonymous (`Ka`) substitution rates from aligned coding sequences. The
//! original methods, genetic code tables and output formats are credited to Zhang
//! Zhang and colleagues: <https://ngdc.cncb.ac.cn/biocode/tools/BT000001>.
//!
//! All methods of the reference tool are implemented: `NONE`, `NG`, the Li series
//! (`LWL`, `LPB`, `MLWL`, `MLPB`), `GY` (Goldman–Yang, HKY), `YN` (Yang–Nielsen),
//! `MYN` (modified YN), and `MS`/`MA` (model selection and averaging). The default
//! method is `MA`, matching the reference.
//!
//! # Example
//!
//! ```
//! use kaks::{calculate_pair, format_row, GeneticCode, Method};
//!
//! let estimate = calculate_pair(
//!     "ATGGCCGCCGCC",
//!     "ATGGCTGCCGCC",
//!     Method::Ng,
//!     GeneticCode::standard(),
//! )?;
//! let row = format_row("example", &estimate);
//! assert!(row.starts_with("example\tNG\t"));
//! # Ok::<(), kaks::Error>(())
//! ```

pub mod axt;
pub mod axt_convertor;
pub mod cli;
pub mod concatenate_pairs;
pub mod constants;
mod eigen;
pub mod error;
pub mod genetic_code;
pub mod knks;
pub mod methods;
pub mod output;
pub mod seq;
pub mod stats;

pub use error::Error;
pub use genetic_code::GeneticCode;
pub use methods::{calculate, calculate_pair, Estimate, Method, MethodSet};
pub use output::format_row;
pub use seq::{normalize_pair, PairSeqs};
