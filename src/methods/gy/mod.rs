//! `GY` — Goldman and Yang (1994) codon-substitution maximum-likelihood method.
//!
//! This is a translation of `GY94.cpp` from KaKs_Calculator. The original code was
//! itself adapted from PAML's `codeml`. The command-line `GY` method is fitted with
//! the HKY substitution model (`GY-HKY`), which is what `run` constructs.
//!
//! The implementation follows the reference numerically: the same pattern compression,
//! F3x4 frequency estimation, genetic-code class table, eigendecomposition, BFGS
//! optimizer, line search and deterministic random-number generator are used so that
//! the optimizer follows the same path.

mod codes;
mod eigen;
mod optimize;

use crate::error::Error;
use crate::genetic_code::{base_index, GeneticCode, BASES, STOP};
use crate::seq::PairSeqs;

use super::{initial_estimate, Estimate};

/// Number of codon states in the largest genetic code table.
const CODON: usize = 64;
/// Size of the preallocated codon-by-codon matrices.
const MATRIX_SIZE: usize = CODON * CODON;

/// `min` matching the `min2(a,b)` macro of the reference.
fn min2(a: f64, b: f64) -> f64 {
    if a < b {
        a
    } else {
        b
    }
}

/// `max` matching the `max2(a,b)` macro of the reference.
fn max2(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

#[derive(Debug, Clone, Copy)]
struct QcStats {
    s: f64,
    ds: f64,
    dn: f64,
}

/// State for one GY94 maximum-likelihood calculation.
pub(crate) struct Gy {
    model: &'static str,
    ncbi_code: GeneticCode,
    /// Genetic-code index used by the reference GY94 tables.
    icode: usize,
    nkappa: usize,
    np: usize,
    ncode: usize,
    from61: [usize; CODON],
    from64: [i16; CODON],

    // Filtered nucleotide sequences and encoded codon patterns.
    str1: Vec<u8>,
    str2: Vec<u8>,
    length_nt: usize,
    ls_codons: usize,
    z0: Vec<u8>,
    z1: Vec<u8>,
    fpatt: Vec<f64>,
    npatt: usize,

    // Codon frequencies and eigendecomposition of the rate matrix.
    pi: [f64; CODON],
    root: [f64; CODON],
    u: Vec<f64>,
    v: Vec<f64>,

    // Substitution-rate and selection parameters.
    kappa_rates: [f64; 8],
    omega: f64,

    // Optimizer / likelihood state.
    w_rndu: u32,
    size_p: f64,
    small_diff: f64,

    // Final estimates.
    snp: f64,
    ln_l: f64,
    aicc: f64,
    s: f64,
    n: f64,
    sd: f64,
    nd: f64,
    ka: f64,
    ks: f64,
    t: f64,
}

/// Run the command-line GY method (`GY-HKY`) on a validated pair.
pub(crate) fn run(pair: &PairSeqs, code: GeneticCode) -> Result<Estimate, Error> {
    let mut gy = Gy::new_hky(code, None)?;
    gy.calculate(pair)
}

impl Gy {
    /// Create a reusable HKY engine.
    ///
    /// `icode` overrides the internal PAML-style genetic-code row. The reference
    /// `KnKs` program constructs its GY object before parsing `-c`, so its model
    /// always uses row 0 while the selected NCBI code is used for sequence filtering
    /// and frequency-presence flags. Passing `Some(0)` reproduces that behaviour.
    pub(crate) fn new_hky(ncbi_code: GeneticCode, icode: Option<usize>) -> Result<Self, Error> {
        match icode {
            Some(index) => {
                if index > 11 {
                    return Err(Error::InvalidInput(format!(
                        "invalid internal GY genetic-code index {index}"
                    )));
                }
                Self::with_icode("HKY", ncbi_code, index)
            }
            None => Self::new("HKY", ncbi_code),
        }
    }

    /// Run the model on a validated pair and return the updated estimates.
    ///
    /// The optimizer's random-number state intentionally persists between calls;
    /// `KnKs` relies on reusing one engine across coding pairs.
    pub(crate) fn calculate(&mut self, pair: &PairSeqs) -> Result<Estimate, Error> {
        self.preprocess(pair)?;
        self.pairwise_codon();
        Ok(self.estimate(pair))
    }

    /// Run one model with externally supplied final parameters, as MA does.
    ///
    /// The parameters are the model-averaged branch length (`blength`), the first
    /// five substitution-rate parameters, and omega. Codon frequencies are supplied
    /// separately. This does not optimise; it only evaluates the likelihood and
    /// branch statistics for the averaged parameters.
    pub(crate) fn calculate_averaged(
        &mut self,
        pair: &PairSeqs,
        pi: [f64; CODON],
        rates: [f64; 5],
        omega: f64,
        blength: f64,
    ) -> Result<Estimate, Error> {
        self.pi = pi;
        self.preprocess(pair)?;

        let mut x = [0.0f64; 7];
        x[0] = blength;
        for (index, rate) in rates.iter().enumerate() {
            x[1 + index] = *rate;
        }
        x[6] = omega;

        let lnl = self.lfun2dsdn(&x);
        let stats = self.eigen_qc(true, blength);

        self.ka = stats.dn;
        self.ks = stats.ds;
        self.s = stats.s;
        self.n = self.ls_codons as f64 * 3.0 - stats.s;
        self.sd = self.ks * self.s;
        self.nd = self.ka * self.n;
        let scale = (self.sd + self.nd) / self.snp;
        self.sd /= scale;
        self.nd /= scale;

        self.ln_l = -lnl;
        self.aicc = crate::constants::NA;
        self.t = blength / 3.0;

        Ok(self.estimate(pair))
    }

    /// Codon frequencies after the final likelihood evaluation.
    pub(crate) fn frequencies(&self) -> &[f64; CODON] {
        &self.pi
    }

    /// The six substitution-rate parameters after model-specific parsing.
    pub(crate) fn rate_ratios(&self) -> [f64; 6] {
        let mut rates = [0.0f64; 6];
        rates.copy_from_slice(&self.kappa_rates[..6]);
        rates
    }

    /// The final Ka/Ks ratio parameter.
    pub(crate) fn omega(&self) -> f64 {
        self.omega
    }

    pub(crate) fn new(model: &'static str, ncbi_code: GeneticCode) -> Result<Self, Error> {
        // The reference treats the NCBI number as an index into its own table and
        // falls back to the universal code for numbers above 12.
        let raw_index = ncbi_code.id() as usize - 1;
        let icode = if raw_index > 11 { 0 } else { raw_index };
        Self::with_icode(model, ncbi_code, icode)
    }

    fn with_icode(
        model: &'static str,
        ncbi_code: GeneticCode,
        icode: usize,
    ) -> Result<Self, Error> {
        let nkappa = match model {
            "JC" | "F81" => 0,
            "K2P" | "HKY" => 1,
            "TNEF" | "TN" | "K3P" | "K3PUF" => 2,
            "TIMEF" | "TIM" => 3,
            "TVMEF" | "TVM" => 4,
            "SYM" | "GTR" => 5,
            other => {
                return Err(Error::Unsupported(format!(
                    "GY substitution model '{other}' is not supported"
                )))
            }
        };

        Ok(Self {
            model,
            ncbi_code,
            icode,
            nkappa,
            np: 2 + nkappa,
            ncode: 0,
            from61: [0; CODON],
            from64: [-1; CODON],
            str1: Vec::new(),
            str2: Vec::new(),
            length_nt: 0,
            ls_codons: 0,
            z0: Vec::new(),
            z1: Vec::new(),
            fpatt: Vec::new(),
            npatt: 0,
            pi: [0.0; CODON],
            root: [0.0; CODON],
            u: vec![0.0; MATRIX_SIZE],
            v: vec![0.0; MATRIX_SIZE],
            kappa_rates: [0.0; 8],
            omega: 0.0,
            w_rndu: 123456757,
            size_p: 0.0,
            small_diff: 1e-6,
            snp: 0.0,
            ln_l: 0.0,
            aicc: 0.0,
            s: 0.0,
            n: 0.0,
            sd: 0.0,
            nd: 0.0,
            ka: 0.0,
            ks: 0.0,
            t: 0.0,
        })
    }

    /// Build the sense-codon mappings from the reference's 64-codon table.
    fn setmark_61_64(&mut self) {
        let table = &codes::GY_CODES[self.icode];
        let mut sense = 0usize;
        for index in 0..CODON {
            if table[index] == -1 {
                self.from64[index] = -1;
            } else {
                self.from61[sense] = index;
                self.from64[index] = sense as i16;
                sense += 1;
            }
        }
        self.ncode = sense;
    }

    #[allow(clippy::chunks_exact_to_as_chunks)]
    fn preprocess(&mut self, pair: &PairSeqs) -> Result<(), Error> {
        self.omega = 0.4;
        self.setmark_61_64();

        self.length_nt = pair.length();
        self.str1 = pair.seq1().to_vec();
        self.str2 = pair.seq2().to_vec();
        self.ls_codons = self.length_nt / 3;

        let mut snp = 0usize;
        for (first, second) in self.str1.iter().zip(self.str2.iter()) {
            if first != second {
                snp += 1;
            }
        }
        self.snp = snp as f64;

        // Encode both sequences into sense-codon ordinals.
        let mut encoded: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
        for (slot, sequence) in [&self.str1, &self.str2].into_iter().enumerate() {
            let mut codons = Vec::with_capacity(self.ls_codons);
            for codon in sequence.chunks_exact(3) {
                let index = codon_index(codon)?;
                let encoded_codon = self.from64[index];
                if encoded_codon < 0 {
                    return Err(Error::InvalidInput(format!(
                        "GY94 cannot encode a codon that is a stop codon in its internal genetic code table (genetic code {})",
                        self.ncbi_code.id()
                    )));
                }
                codons.push(encoded_codon as u8);
            }
            encoded[slot] = codons;
        }

        // PatternWeight: collapse sites to unique (codon1, codon2) patterns.
        let mut patterns: Vec<(u8, u8)> = Vec::new();
        let mut counts: Vec<f64> = Vec::new();
        for site in 0..self.ls_codons {
            let pattern = (encoded[0][site], encoded[1][site]);
            if let Some(index) = patterns.iter().position(|&p| p == pattern) {
                counts[index] += 1.0;
            } else {
                patterns.push(pattern);
                counts.push(1.0);
            }
        }

        self.z0 = patterns.iter().map(|pattern| pattern.0).collect();
        self.z1 = patterns.iter().map(|pattern| pattern.1).collect();
        self.fpatt = counts;
        self.npatt = self.z0.len();

        Ok(())
    }

    /// The reference's deterministic random-number generator (`rndu`).
    fn rndu(&mut self) -> f64 {
        self.w_rndu = self.w_rndu.wrapping_mul(69069).wrapping_add(1);
        f64::from(self.w_rndu) / 4_294_967_296.0
    }

    /// `x[i] = x0[i] + t * p[i]`, returning the negative log-likelihood.
    pub(super) fn fun_ls(&mut self, t: f64, x0: &[f64], p: &[f64], n: usize) -> f64 {
        let mut x = vec![0.0; n];
        for i in 0..n {
            x[i] = x0[i] + t * p[i];
        }
        self.lfun2dsdn(&x)
    }

    /// Number of sense codons in the selected NCBI genetic code.
    fn ncbi_sense_codon_count(&self) -> usize {
        let mut sense = 0;
        for index in 0..CODON {
            let codon = [BASES[index / 16], BASES[(index / 4) % 4], BASES[index % 4]];
            if self.ncbi_code.amino_acid(&codon) != Some(STOP) {
                sense += 1;
            }
        }
        sense
    }

    /// Estimate codon frequencies empirically, or from nucleotide frequencies when
    /// not all sense codons are observed (F3x4, matching `GetCodonFreqs`).
    #[allow(clippy::chunks_exact_to_as_chunks)]
    fn get_codon_freqs(&mut self) {
        let n = self.ncode;
        let mut flag = [0u8; CODON];

        for sequence in [&self.str1, &self.str2] {
            for codon in sequence.chunks_exact(3) {
                let index = codon_index(codon).expect("filtered sequences contain valid codons");
                let codon_array = [codon[0], codon[1], codon[2]];
                if self.ncbi_code.amino_acid(&codon_array) != Some(STOP) {
                    flag[index] = 1;
                }
            }
        }

        let observed: usize = flag.iter().map(|value| usize::from(*value)).sum();
        if observed == n {
            return;
        }

        let mut fb3x4 = [0.0f64; 12];
        for i in 0..n {
            let index = self.from61[i];
            let bases = [index / 16, (index / 4) % 4, index % 4];
            for position in 0..3 {
                fb3x4[position * 4 + bases[position]] += self.pi[i];
            }
        }

        for i in 0..n {
            let index = self.from61[i];
            let b0 = index / 16;
            let b1 = (index / 4) % 4;
            let b2 = index % 4;
            self.pi[i] = fb3x4[b0] * fb3x4[4 + b1] * fb3x4[8 + b2];
        }

        let mut total = 0.0;
        for value in self.pi.iter().take(n) {
            total += *value;
        }
        let factor = 1.0 / total;
        for value in self.pi.iter_mut().take(n) {
            *value *= factor;
        }
    }

    /// Parse model-specific substitution-rate parameters.
    fn parse_sub_rates(&mut self) {
        let model = self.model;
        let kappa = &mut self.kappa_rates;
        kappa[5] = 1.0;

        match model {
            "JC" | "F81" => {
                kappa[0] = kappa[5];
                kappa[1] = kappa[5];
                kappa[2] = kappa[5];
                kappa[3] = kappa[5];
                kappa[4] = kappa[5];
            }
            "K2P" | "HKY" => {
                kappa[1] = kappa[0];
                kappa[2] = kappa[5];
                kappa[3] = kappa[5];
                kappa[4] = kappa[5];
            }
            "TNEF" | "TN" => {
                kappa[2] = kappa[5];
                kappa[3] = kappa[5];
                kappa[4] = kappa[5];
            }
            "K3P" | "K3PUF" => {
                kappa[4] = kappa[5];
                kappa[2] = kappa[1];
                kappa[3] = kappa[1];
                kappa[1] = kappa[0];
            }
            "TIMEF" | "TIM" => {
                kappa[4] = kappa[5];
                kappa[3] = kappa[2];
            }
            "TVMEF" | "TVM" => {
                kappa[4] = kappa[3];
                kappa[3] = kappa[2];
                kappa[2] = kappa[1];
                kappa[1] = kappa[0];
            }
            "SYM" | "GTR" => {}
            _ => {}
        }
    }

    /// Build the codon rate matrix and either eigen-decompose it or return dS/dN.
    fn eigen_qc(&mut self, getstats: bool, blength: f64) -> QcStats {
        let n = self.ncode;
        let mut q = vec![0.0f64; n * n];

        if matches!(
            self.model,
            "JC" | "K2P" | "TNEF" | "K3P" | "TIMEF" | "TVMEF" | "SYM"
        ) {
            let value = 1.0 / self.ncbi_sense_codon_count() as f64;
            for entry in self.pi.iter_mut() {
                *entry = value;
            }
        }

        self.parse_sub_rates();

        let mut ra0 = 0.0;
        let mut rs = 0.0;
        let mut ra = 0.0;

        for i in 0..n {
            let codon_i = self.from61[i];
            let from = [codon_i / 16, (codon_i / 4) % 4, codon_i % 4];

            for j in 0..i {
                let codon_j = self.from61[j];
                let to = [codon_j / 16, (codon_j / 4) % 4, codon_j % 4];

                let mut differences = 0;
                let mut position = 0;
                for k in 0..3 {
                    if from[k] != to[k] {
                        differences += 1;
                        position = k;
                    }
                }
                if differences != 1 {
                    continue;
                }

                let b1 = from[position].min(to[position]);
                let b2 = from[position].max(to[position]);
                let rate = match (b1, b2) {
                    (0, 1) => self.kappa_rates[0],
                    (2, 3) => self.kappa_rates[1],
                    (0, 2) => self.kappa_rates[2],
                    (1, 3) => self.kappa_rates[3],
                    (0, 3) => self.kappa_rates[4],
                    (1, 2) => self.kappa_rates[5],
                    _ => 0.0,
                };

                q[i * n + j] = rate;
                q[j * n + i] = rate;
                q[i * n + j] *= self.pi[j];
                q[j * n + i] *= self.pi[i];

                let pij_qij = 2.0 * self.pi[i] * q[i * n + j];

                let aa_i = codes::GY_CODES[self.icode][codon_i];
                let aa_j = codes::GY_CODES[self.icode][codon_j];
                if aa_i == aa_j {
                    rs += pij_qij;
                } else {
                    ra0 += pij_qij;
                    q[i * n + j] *= self.omega;
                    q[j * n + i] *= self.omega;
                    ra += pij_qij * self.omega;
                }
            }
        }

        let mr = rs + ra;

        if getstats {
            let total = rs + ra0;
            let rs_fraction = rs / total;
            let ra_fraction = ra0 / total;

            let s = rs_fraction * 3.0 * self.ls_codons as f64;
            let mut ds = 0.0;
            let mut dn = 0.0;
            if blength > 0.0 {
                let rs_norm = rs / mr;
                let ra_norm = ra / mr;
                ds = blength * rs_norm / (3.0 * rs_fraction);
                dn = blength * ra_norm / (3.0 * ra_fraction);
            }

            QcStats { s, ds, dn }
        } else {
            for i in 0..n {
                let mut row_sum = 0.0;
                for j in 0..n {
                    row_sum += q[i * n + j];
                }
                q[i * n + i] = -row_sum;
            }

            let mut sqrt_space = [0.0f64; CODON];
            eigen::eigen_q_rev(
                &q,
                &self.pi,
                n,
                &mut self.root,
                &mut self.u,
                &mut self.v,
                &mut sqrt_space,
            );

            for value in self.root.iter_mut().take(n) {
                *value /= mr;
            }

            QcStats {
                s: 0.0,
                ds: 0.0,
                dn: 0.0,
            }
        }
    }

    /// Negative log-likelihood for the current parameter vector.
    pub(super) fn lfun2dsdn(&mut self, x: &[f64]) -> f64 {
        let n = self.ncode;

        let mut k = 1usize;
        let mut ik = 0usize;
        while ik < self.nkappa {
            self.kappa_rates[ik] = x[k];
            k += 1;
            ik += 1;
        }
        self.omega = x[1 + self.nkappa];

        self.eigen_qc(false, -1.0);

        let mut expt = [0.0f64; CODON];
        for index in 0..n {
            expt[index] = (x[0] * self.root[index]).exp();
        }

        let mut lnl = 0.0;
        for h in 0..self.npatt {
            if self.fpatt[h] < self.small_diff {
                continue;
            }

            let z0 = self.z0[h] as usize;
            let z1 = self.z1[h] as usize;

            let mut fh = 0.0;
            for index in 0..n {
                fh += self.u[z0 * n + index] * expt[index] * self.v[index * n + z1];
            }
            fh *= self.pi[z0];

            lnl -= fh.ln() * self.fpatt[h];
        }

        lnl
    }

    /// Fold observed patterns, fit the model, and fill in the result fields.
    fn pairwise_codon(&mut self) {
        let npatt0 = self.npatt;
        let fpatt0 = self.fpatt.clone();
        let ls0 = self.ls_codons;
        let z0_original = self.z0.clone();
        let z1_original = self.z1.clone();
        let n = self.ncode;

        let mut x = [0.0f64; 10];
        x[0] = 0.3;
        x[1] = 1.0;
        x[2] = 0.5;
        x[3] = 0.5;
        x[4] = 0.5;
        x[5] = 0.5;
        x[6] = 0.3;

        let mut xb = [[0.0f64; 2]; 10];
        xb[0] = [1e-6, 3.0];
        let kappa_bounds = [0.01, 30.0];
        let omega_bounds = [0.001, 50.0];
        let e = 1e-6;

        let snp = self.snp;
        let length = self.length_nt as f64;
        if snp / length > 1e-6 {
            xb[0][0] = 3.0 * snp / length;
        }

        for j in 0..self.nkappa {
            xb[1 + j] = kappa_bounds;
        }
        let omega_index = 1 + self.nkappa;
        xb[omega_index] = omega_bounds;

        // Fold the patterns so that the larger codon index comes first.
        let mut fp = vec![0.0f64; MATRIX_SIZE];
        for h in 0..npatt0 {
            let j = z0_original[h].max(z1_original[h]) as usize;
            let k = z0_original[h].min(z1_original[h]) as usize;
            fp[j * n + k] += fpatt0[h];
        }

        let mut z0_folded = Vec::new();
        let mut z1_folded = Vec::new();
        let mut fpatt_folded = Vec::new();
        for j in 0..n {
            for k in 0..=j {
                if fp[j * n + k] != 0.0 {
                    z0_folded.push(j as u8);
                    z1_folded.push(k as u8);
                    fpatt_folded.push(fp[j * n + k]);
                }
            }
        }

        self.z0 = z0_folded;
        self.z1 = z1_folded;
        self.fpatt = fpatt_folded;
        self.npatt = self.z0.len();

        for value in self.pi.iter_mut() {
            *value = 0.0;
        }
        for h in 0..self.npatt {
            let z0 = self.z0[h] as usize;
            let z1 = self.z1[h] as usize;
            self.pi[z0] += self.fpatt[h] / (2.0 * ls0 as f64);
            self.pi[z1] += self.fpatt[h] / (2.0 * ls0 as f64);
        }

        self.get_codon_freqs();

        // Initial values and bounds.
        x[0] = -1.0;
        if x[0] > 3.0 {
            x[0] = 1.5 + self.rndu();
        }
        if x[0] < 1e-6 {
            x[0] = 0.5 * self.rndu();
        }

        for j in 0..self.nkappa {
            x[1 + j] = 0.2 + 0.4 * self.rndu();
        }

        let omega_index = 1 + self.nkappa;
        x[omega_index] = (3.0 * x[omega_index] + 0.6 * self.rndu()) / 4.0;
        x[omega_index] = max2(x[omega_index], 0.01);
        x[omega_index] = min2(x[omega_index], 2.0);

        if snp / length > 1e-6 {
            x[0] = 3.0 * snp / length;
        }

        let mut lnl = 0.0;
        self.ming2(&mut lnl, &mut x, &xb, e, self.np);

        let stats = self.eigen_qc(true, x[0]);

        self.ka = stats.dn;
        self.ks = stats.ds;
        self.s = stats.s;
        self.n = self.ls_codons as f64 * 3.0 - stats.s;
        self.sd = self.ks * self.s;
        self.nd = self.ka * self.n;
        let scale = (self.sd + self.nd) / self.snp;
        self.sd /= scale;
        self.nd /= scale;

        self.ln_l = -lnl;
        let sites = (self.length_nt / 3) as f64;
        let parameters = (self.nkappa + 2) as f64;
        self.aicc = -2.0 * self.ln_l + 2.0 * parameters * sites / (sites - parameters - 1.0);

        self.t = x[0] / 3.0;

        self.parse_sub_rates();

        // Restore the original (unfolded) patterns, as the reference does.
        self.z0 = z0_original;
        self.z1 = z1_original;
        self.fpatt = fpatt0;
        self.npatt = npatt0;
    }

    pub(crate) fn estimate(&self, pair: &PairSeqs) -> Estimate {
        let method_name = format!("GY-{}", self.model);
        let mut estimate = initial_estimate(&method_name, pair);

        estimate.snp = self.snp;
        estimate.ka = self.ka;
        estimate.ks = self.ks;
        estimate.s = self.s;
        estimate.n = self.n;
        estimate.sd = self.sd;
        estimate.nd = self.nd;
        estimate.t = self.t;
        estimate.ln_l = self.ln_l;
        estimate.aicc = self.aicc;
        estimate.model = self.model.to_string();
        for index in 0..6 {
            estimate.kappa[index] = self.kappa_rates[index];
        }

        estimate
    }
}

fn codon_index(codon: &[u8]) -> Result<usize, Error> {
    if codon.len() != 3 {
        return Err(Error::InvalidInput(
            "codon must contain exactly three nucleotides".to_string(),
        ));
    }

    let b0 = base_index(codon[0])
        .ok_or_else(|| Error::InvalidInput("invalid nucleotide in codon".to_string()))?;
    let b1 = base_index(codon[1])
        .ok_or_else(|| Error::InvalidInput("invalid nucleotide in codon".to_string()))?;
    let b2 = base_index(codon[2])
        .ok_or_else(|| Error::InvalidInput("invalid nucleotide in codon".to_string()))?;

    Ok(b0 * 16 + b1 * 4 + b2)
}
