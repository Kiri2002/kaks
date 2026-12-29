//! Ka/Ks estimation methods.

mod gy;
mod li;
pub(crate) mod msma;
mod myn;
mod ng86;
mod yn;

pub(crate) use gy::Gy;

use crate::constants::NA;
use crate::error::Error;
use crate::genetic_code::GeneticCode;
use crate::seq::{gc_content, normalize_pair, PairSeqs};

/// A Ka/Ks estimation method supported (or planned) by the tool.
///
/// Variants follow the names used on the command line and in KaKs_Calculator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Method {
    /// `NONE`: the in-house method of BIG, i.e. NG86 without correction.
    None,
    /// `NG`: Nei and Gojobori (1986).
    Ng,
    /// `LWL`: Li, Wu and Luo (1985).
    Lwl,
    /// `MLWL`: modified LWL85 (Tzeng et al. 2004).
    Mlwl,
    /// `LPB`: Li (1993) / Pamilo and Bianchi (1993).
    Lpb,
    /// `MLPB`: modified LPB93 (Tzeng et al. 2004).
    Mlpb,
    /// `GY`: Goldman and Yang (1994).
    Gy,
    /// `YN`: Yang and Nielsen (2000).
    Yn,
    /// `MYN`: modified YN (Zhang et al. 2006).
    Myn,
    /// `MS`: model selection.
    Ms,
    /// `MA`: model averaging.
    Ma,
}

/// Order in which methods are dispatched and emitted.
///
/// This intentionally follows `KAKS::calculateKaKs` in the C++ reference, which is not
/// the same as the order in which options are given or listed in the help text.
pub const METHOD_ORDER: [Method; 11] = [
    Method::None,
    Method::Ng,
    Method::Lwl,
    Method::Mlwl,
    Method::Lpb,
    Method::Mlpb,
    Method::Gy,
    Method::Yn,
    Method::Myn,
    Method::Ms,
    Method::Ma,
];

impl Method {
    /// Name used on the command line and in the `Method` column.
    pub fn name(self) -> &'static str {
        match self {
            Method::None => "NONE",
            Method::Ng => "NG",
            Method::Lwl => "LWL",
            Method::Mlwl => "MLWL",
            Method::Lpb => "LPB",
            Method::Mlpb => "MLPB",
            Method::Gy => "GY",
            Method::Yn => "YN",
            Method::Myn => "MYN",
            Method::Ms => "MS",
            Method::Ma => "MA",
        }
    }

    /// Parse a method name, ignoring ASCII case.
    pub fn from_name(name: &str) -> Option<Self> {
        match name.to_ascii_uppercase().as_str() {
            "NONE" => Some(Method::None),
            "NG" => Some(Method::Ng),
            "LWL" => Some(Method::Lwl),
            "MLWL" => Some(Method::Mlwl),
            "LPB" => Some(Method::Lpb),
            "MLPB" => Some(Method::Mlpb),
            "GY" => Some(Method::Gy),
            "YN" => Some(Method::Yn),
            "MYN" => Some(Method::Myn),
            "MS" => Some(Method::Ms),
            "MA" => Some(Method::Ma),
            _ => None,
        }
    }

    /// Position in [`METHOD_ORDER`].
    fn index(self) -> usize {
        METHOD_ORDER
            .iter()
            .position(|method| *method == self)
            .expect("every method appears in METHOD_ORDER")
    }

    /// Whether this method has been ported to Rust.
    pub fn is_implemented(self) -> bool {
        matches!(
            self,
            Method::None
                | Method::Ng
                | Method::Lwl
                | Method::Lpb
                | Method::Mlwl
                | Method::Mlpb
                | Method::Gy
                | Method::Yn
                | Method::Myn
                | Method::Ms
                | Method::Ma
        )
    }
}

/// A set of requested methods. Duplicates are ignored and iteration uses
/// [`METHOD_ORDER`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MethodSet {
    flags: [bool; METHOD_ORDER.len()],
}

impl MethodSet {
    /// An empty set.
    pub fn new() -> Self {
        Self::default()
    }

    /// Add a method to the set.
    pub fn insert(&mut self, method: Method) {
        self.flags[method.index()] = true;
    }

    /// Add every method except `NONE` (the meaning of `-m ALL` upstream).
    pub fn insert_all_except_none(&mut self) {
        for method in METHOD_ORDER.iter().skip(1) {
            self.insert(*method);
        }
    }

    /// Whether a method is in the set.
    pub fn contains(&self, method: Method) -> bool {
        self.flags[method.index()]
    }

    /// Whether no method has been selected.
    pub fn is_empty(&self) -> bool {
        !self.flags.iter().any(|flag| *flag)
    }

    /// Iterate over selected methods in dispatch order.
    pub fn iter(&self) -> impl Iterator<Item = Method> + '_ {
        METHOD_ORDER
            .iter()
            .copied()
            .filter(move |method| self.flags[method.index()])
    }
}

/// Result of one method for one sequence pair.
///
/// The fields mirror the protected `Base` members of the C++ reference.
#[derive(Debug, Clone)]
pub struct Estimate {
    /// Name of the method, e.g. `NG`.
    pub method: String,
    /// Nucleotide length of one filtered sequence.
    pub length: usize,
    /// Nonsynonymous substitutions per nonsynonymous site.
    pub ka: f64,
    /// Synonymous substitutions per synonymous site.
    pub ks: f64,
    /// Synonymous sites.
    pub s: f64,
    /// Nonsynonymous sites.
    pub n: f64,
    /// Synonymous substitutions.
    pub sd: f64,
    /// Nonsynonymous substitutions.
    pub nd: f64,
    /// Total substitutions (SNP count before path averaging).
    pub snp: f64,
    /// Divergence distance: `(S * Ks + N * Ka) / (S + N)`.
    pub t: f64,
    /// Number of 0-, 2- and 4-fold sites (used by the Li-series methods).
    pub l: [f64; 5],
    /// Number of transitional substitutions (used by the Li-series methods).
    pub si: [f64; 5],
    /// Number of transversional substitutions (used by the Li-series methods).
    pub vi: [f64; 5],
    /// Six substitution-rate parameters, initialized to one like the C++ reference.
    pub kappa: [f64; 6],
    /// GC content: overall plus first, second and third codon positions.
    pub gc: [f64; 4],
    /// Maximum-likelihood score (`-1` when not available).
    pub ln_l: f64,
    /// Small-sample corrected AIC (`-1` when not available).
    pub aicc: f64,
    /// Akaike weight (`-1` when not available).
    pub akaike_weight: f64,
    /// Selected substitution model (empty when not available).
    pub model: String,
}

impl Estimate {
    /// Create an estimate with the same defaults as the C++ `Base` constructor.
    pub fn new(method: impl Into<String>, length: usize, gc: [f64; 4]) -> Self {
        Self {
            method: method.into(),
            length,
            ka: 0.0,
            ks: 0.0,
            s: 0.0,
            n: 0.0,
            sd: 0.0,
            nd: 0.0,
            snp: 0.0,
            t: 0.0,
            l: [0.0; 5],
            si: [0.0; 5],
            vi: [0.0; 5],
            kappa: [1.0; 6],
            gc,
            ln_l: NA,
            aicc: NA,
            akaike_weight: NA,
            model: String::new(),
        }
    }
}

/// Run one method on an already validated pair.
pub fn calculate(pair: &PairSeqs, method: Method, code: GeneticCode) -> Result<Estimate, Error> {
    match method {
        Method::None => Ok(ng86::none(pair, code)),
        Method::Ng => Ok(ng86::ng(pair, code)),
        Method::Lwl | Method::Lpb | Method::Mlwl | Method::Mlpb => Ok(li::run(pair, code, method)),
        Method::Gy => gy::run(pair, code),
        Method::Yn => yn::run(pair, code),
        Method::Myn => myn::run(pair, code),
        Method::Ms => {
            let selection = msma::select_models(pair, code)?;
            Ok(selection.ms_estimate())
        }
        Method::Ma => {
            let selection = msma::select_models(pair, code)?;
            selection.ma_estimate(pair, code)
        }
    }
}

/// Normalise raw sequences and run one method.
pub fn calculate_pair(
    seq1: &str,
    seq2: &str,
    method: Method,
    code: GeneticCode,
) -> Result<Estimate, Error> {
    let pair = normalize_pair(seq1, seq2, code)?;
    calculate(&pair, method, code)
}

/// Helper shared by the NG/NONE implementations.
pub(crate) fn initial_estimate(method: &str, pair: &PairSeqs) -> Estimate {
    Estimate::new(method, pair.length(), gc_content(pair))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn method_names_round_trip() {
        for method in METHOD_ORDER {
            assert_eq!(Method::from_name(method.name()), Some(method));
            assert_eq!(
                Method::from_name(&method.name().to_ascii_lowercase()),
                Some(method)
            );
        }
        assert_eq!(Method::from_name("all"), None);
        assert_eq!(Method::from_name("bogus"), None);
    }

    #[test]
    fn method_set_iterates_in_dispatch_order() {
        let mut set = MethodSet::new();
        assert!(set.is_empty());
        set.insert(Method::Ng);
        set.insert(Method::None);
        set.insert(Method::Ng);
        let methods: Vec<Method> = set.iter().collect();
        assert_eq!(methods, vec![Method::None, Method::Ng]);
        assert!(set.contains(Method::Ng));
        assert!(!set.contains(Method::Ma));
        assert_eq!(set.iter().count(), 2);
    }

    #[test]
    fn all_selects_everything_except_none() {
        let mut set = MethodSet::new();
        set.insert_all_except_none();
        assert!(!set.contains(Method::None));
        for method in METHOD_ORDER.iter().skip(1) {
            assert!(set.contains(*method));
        }
    }

    #[test]
    fn implemented_methods() {
        assert!(Method::None.is_implemented());
        assert!(Method::Ng.is_implemented());
        assert!(Method::Lwl.is_implemented());
        assert!(Method::Lpb.is_implemented());
        assert!(Method::Mlwl.is_implemented());
        assert!(Method::Mlpb.is_implemented());
        assert!(Method::Gy.is_implemented());
        assert!(Method::Yn.is_implemented());
        assert!(Method::Myn.is_implemented());
        assert!(Method::Ms.is_implemented());
        assert!(Method::Ma.is_implemented());
    }
}
