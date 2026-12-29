//! `MS` model selection and `MA` model averaging.
//!
//! This is a translation of `MSMA.cpp`. `MS` fits the 14 candidate GY94 models and
//! selects the one with the smallest AICc. `MA` averages the fitted parameters of all
//! 14 models using Akaike weights and evaluates the likelihood once with those
//! averaged parameters.

use crate::constants::NA;
use crate::error::Error;
use crate::genetic_code::GeneticCode;
use crate::output::format_row;
use crate::seq::PairSeqs;

use super::gy::Gy;
use super::Estimate;

const CODON: usize = 64;
const MODEL_COUNT: usize = 14;

/// Candidate models in the order used by the reference `MS::Run`.
pub(crate) const CANDIDATE_MODELS: [&str; MODEL_COUNT] = [
    "JC", "F81", "K2P", "HKY", "TNEF", "TN", "K3P", "K3PUF", "TIMEF", "TIM", "TVMEF", "TVM", "SYM",
    "GTR",
];

/// Which of the first five substitution-rate parameters each candidate model uses.
const RATE_INDICATORS: [[u8; 5]; MODEL_COUNT] = [
    [0, 0, 0, 0, 0], // JC
    [0, 0, 0, 0, 0], // F81
    [1, 1, 0, 0, 0], // K2P
    [1, 1, 0, 0, 0], // HKY
    [1, 1, 0, 0, 0], // TNEF
    [1, 1, 0, 0, 0], // TN
    [1, 1, 1, 1, 0], // K3P
    [1, 1, 1, 1, 0], // K3PUF
    [1, 1, 1, 1, 0], // TIMEF
    [1, 1, 1, 1, 0], // TIM
    [1, 1, 1, 1, 1], // TVMEF
    [1, 1, 1, 1, 1], // TVM
    [1, 1, 1, 1, 1], // SYM
    [1, 1, 1, 1, 1], // GTR
];

struct ModelFit {
    estimate: Estimate,
    freq: [f64; CODON],
    rate: [f64; 6],
    omega: f64,
    t: f64,
}

/// The 14 candidate fits and their Akaike weights for one sequence pair.
pub(crate) struct ModelSelection {
    fits: Vec<ModelFit>,
    weights: [f64; MODEL_COUNT],
    best: usize,
}

impl ModelSelection {
    /// Result row for `MS`: the best-AICc model, with the method name replaced.
    pub(crate) fn ms_estimate(&self) -> Estimate {
        let mut estimate = self.fits[self.best].estimate.clone();
        estimate.method = "MS".to_string();
        estimate.akaike_weight = self.weights[self.best];
        estimate
    }

    /// Result row for `MA`: evaluate the model-averaged parameters.
    pub(crate) fn ma_estimate(
        &self,
        pair: &PairSeqs,
        code: GeneticCode,
    ) -> Result<Estimate, Error> {
        let mut blength = 0.0;
        for (index, fit) in self.fits.iter().enumerate() {
            blength += self.weights[index] * fit.t;
        }

        let mut rates = [0.0f64; 5];
        let mut rate_weight_sums = [0.0f64; 5];
        for rate_index in 0..5 {
            for (model_index, fit) in self.fits.iter().enumerate() {
                if RATE_INDICATORS[model_index][rate_index] != 0 {
                    rates[rate_index] += self.weights[model_index] * fit.rate[rate_index];
                    rate_weight_sums[rate_index] += self.weights[model_index];
                }
            }
            if rate_weight_sums[rate_index] < 1e-50 {
                rates[rate_index] = 1.0;
            } else {
                rates[rate_index] /= rate_weight_sums[rate_index];
            }
        }

        let mut omega = 0.0;
        for (index, fit) in self.fits.iter().enumerate() {
            omega += self.weights[index] * fit.omega;
        }

        let mut pi = [0.0f64; CODON];
        for (freq_index, value) in pi.iter_mut().enumerate() {
            for (model_index, fit) in self.fits.iter().enumerate() {
                *value += self.weights[model_index] * fit.freq[freq_index];
            }
        }

        // The reference MA class does not set a model name; its nkappa=5 and empty
        // model mean the five rates are used directly and codon frequencies are not
        // replaced by uniform values. GTR has the same numerical behaviour here.
        let mut gy = Gy::new("GTR", code)?;
        let mut estimate = gy.calculate_averaged(pair, pi, rates, omega, blength)?;
        estimate.method = "MA".to_string();
        estimate.model = String::new();
        estimate.aicc = NA;
        estimate.akaike_weight = NA;
        Ok(estimate)
    }

    /// All 14 candidate rows with their Akaike weights, for `-d`.
    pub(crate) fn details(&self, sequence_name: &str) -> String {
        let mut details = String::new();
        for (index, fit) in self.fits.iter().enumerate() {
            let mut estimate = fit.estimate.clone();
            estimate.akaike_weight = self.weights[index];
            details.push_str(&format_row(sequence_name, &estimate));
        }
        details
    }
}

/// Fit all 14 candidate models for one pair and compute their Akaike weights.
pub(crate) fn select_models(pair: &PairSeqs, code: GeneticCode) -> Result<ModelSelection, Error> {
    let mut fits = Vec::with_capacity(MODEL_COUNT);

    for model in CANDIDATE_MODELS {
        let mut gy = Gy::new(model, code)?;
        let estimate = gy.calculate(pair)?;
        fits.push(ModelFit {
            freq: *gy.frequencies(),
            rate: gy.rate_ratios(),
            omega: gy.omega(),
            t: 3.0 * estimate.t,
            estimate,
        });
    }

    let (best, weights) = best_and_weights(&fits);
    Ok(ModelSelection {
        fits,
        weights,
        best,
    })
}

/// Find the model with the smallest AICc and compute the reference Akaike weights.
fn best_and_weights(fits: &[ModelFit]) -> (usize, [f64; MODEL_COUNT]) {
    let mut best = 0usize;
    for (index, fit) in fits.iter().enumerate() {
        if fit.estimate.aicc < fits[best].estimate.aicc {
            best = index;
        }
    }

    let mut diff = [0.0f64; MODEL_COUNT];
    for (index, value) in diff.iter_mut().enumerate() {
        *value = fits[index].estimate.aicc - fits[best].estimate.aicc;
    }

    let mut weights = [0.0f64; MODEL_COUNT];
    for (index, weight) in weights.iter_mut().enumerate() {
        let mut sum = 0.0;
        for other in 0..MODEL_COUNT {
            let mut power = -0.5 * diff[other] - (-0.5 * diff[index]);
            if power > 709.0 {
                power = 700.0;
            } else if power < -709.0 {
                power = -700.0;
            }
            sum += power.exp();
        }
        *weight = 1.0 / sum;
    }

    (best, weights)
}
