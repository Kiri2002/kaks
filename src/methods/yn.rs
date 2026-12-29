//! `YN` — Yang and Nielsen (2000) codon-based method.
//!
//! This is a translation of `YN00.cpp`. The reference implementation was adapted from
//! `yn00.c` in PAML. It estimates codon frequencies from the two sequences, corrects
//! distances with the F84 model, and iterates synonymous/nonsynonymous distances and
//! the transition/transversion ratio using a codon transition-probability matrix.
//!
//! The arithmetic and iteration order follow the C++ code closely so that the results
//! match the reference.

use crate::eigen::eigen_real_sym;
use crate::error::Error;
use crate::genetic_code::{base_index, GeneticCode, STOP};
use crate::seq::PairSeqs;

use super::{initial_estimate, Estimate};

pub(super) const CODON: usize = 64;
pub(super) const MATRIX_SIZE: usize = CODON * CODON;
const BY: [usize; 3] = [16, 4, 1];

/// Run `YN` on a validated pair.
pub(crate) fn run(pair: &PairSeqs, code: GeneticCode) -> Result<Estimate, Error> {
    let mut yn = Yn::new(code);
    yn.run(pair.seq1(), pair.seq2());

    let mut estimate = initial_estimate("YN", pair);
    estimate.ka = yn.ka;
    estimate.ks = yn.ks;
    estimate.s = yn.s;
    estimate.n = yn.n;
    estimate.sd = yn.sd;
    estimate.nd = yn.nd;
    estimate.snp = yn.snp;
    estimate.t = yn.t;
    estimate.kappa[0] = yn.kappa;
    estimate.kappa[1] = yn.kappa;
    Ok(estimate)
}

/// Codon index (0–63) at a codon boundary of a normalised sequence.
pub(super) fn codon_id(seq: &[u8], offset: usize) -> usize {
    let first = base_index(seq[offset]).expect("normalised codons contain only ACGT(U)");
    let second = base_index(seq[offset + 1]).expect("normalised codons contain only ACGT(U)");
    let third = base_index(seq[offset + 2]).expect("normalised codons contain only ACGT(U)");
    first * 16 + second * 4 + third
}

/// The three base indices of a codon.
pub(super) fn codon_bases(id: usize) -> [usize; 3] {
    [id / 16, (id % 16) / 4, id % 4]
}

/// Return the smaller value, matching the C++ `min` macro's comparison order.
pub(super) fn min2(a: f64, b: f64) -> f64 {
    if a < b {
        a
    } else {
        b
    }
}

/// Return the larger value, matching the C++ `max` macro's comparison order.
pub(super) fn max2(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

/// F3x4 codon frequencies shared by YN and MYN (`YN00::getFreqency`).
///
/// Returns `(pi, pi_sqrt, npi0)`. `pi_sqrt` contains the square roots of the nonzero
/// frequencies packed in codon order, as expected by `eigen_q_rev`.
pub(super) fn f3x4_frequencies(
    code: GeneticCode,
    seq1: &[u8],
    seq2: &[u8],
) -> ([f64; CODON], [f64; CODON], usize) {
    let mut f12pos = [0.0f64; 12];

    for i in 0..seq1.len() {
        let b1 = base_index(seq1[i]).expect("normalised sequences contain only ACGT(U)");
        let b2 = base_index(seq2[i]).expect("normalised sequences contain only ACGT(U)");
        f12pos[(i % 3) * 4 + b1] += 1.0;
        f12pos[(i % 3) * 4 + b2] += 1.0;
    }
    let divisor = ((seq1.len() + seq2.len()) / 3) as f64;
    for value in &mut f12pos {
        *value /= divisor;
    }

    let mut pi = [0.0f64; CODON];
    let mut fstop = 0.0;
    for i in 0..CODON {
        let mut value = f12pos[i / 16] * f12pos[4 + (i % 16) / 4] * f12pos[8 + i % 4];
        if code.table()[i] == STOP {
            fstop += value;
            value = 0.0;
        }
        pi[i] = value;
    }
    for value in &mut pi {
        *value /= 1.0 - fstop;
    }

    let mut pi_sqrt = [0.0f64; CODON];
    let mut nonzero = 0usize;
    for value in &pi {
        if *value != 0.0 {
            pi_sqrt[nonzero] = value.sqrt();
            nonzero += 1;
        }
    }
    (pi, pi_sqrt, CODON - nonzero)
}

/// Build the 0-fold and fourfold F matrices and total site counts used for kappa.
///
/// This is the shared part of `YN00::GetKappa` and `MYN::GetKappa`. The returned
/// matrices have not yet been normalised by the total site counts.
pub(super) fn degenerate_site_counts(
    code: GeneticCode,
    seq1: &[u8],
    seq2: &[u8],
) -> ([[f64; 16]; 2], [f64; 2]) {
    let mut f = [[0.0f64; 16]; 2];

    for h in (0..seq1.len()).step_by(3) {
        let c = [codon_id(seq1, h), codon_id(seq2, h)];
        let aa = [code.table()[c[0]], code.table()[c[1]]];
        let b = [codon_bases(c[0]), codon_bases(c[1])];

        // Find non-degenerate sites.
        for pos in 0..3 {
            let mut nondeg = 0u32;
            for k in 0..2 {
                let mut synonymous = false;
                for i in 0..4 {
                    if i != b[k][pos] {
                        let id =
                            c[k] as isize + (i as isize - b[k][pos] as isize) * BY[pos] as isize;
                        if code.table()[id as usize] == aa[k] {
                            synonymous = true;
                            break;
                        }
                    }
                }
                if !synonymous {
                    nondeg += 1;
                }
            }
            if nondeg == 2 {
                f[0][b[0][pos] * 4 + b[1][pos]] += 0.5;
                f[0][b[1][pos] * 4 + b[0][pos]] += 0.5;
            }
        }

        // Find fourfold degenerate sites at the third codon position.
        let mut fourdeg = 0u32;
        for k in 0..2 {
            let base_codon = c[k] - b[k][2];
            let mut j = 0usize;
            while j < 4 {
                if j != b[k][2] && code.table()[base_codon + j] != aa[k] {
                    break;
                }
                j += 1;
            }
            if aa[0] == aa[1] && j == 4 {
                fourdeg += 1;
            }
        }
        if fourdeg == 2 {
            f[1][b[0][2] * 4 + b[1][2]] += 0.5;
            f[1][b[1][2] * 4 + b[0][2]] += 0.5;
        }
    }

    let mut s = [0.0f64; 2];
    for k in 0..2 {
        s[k] = f[k].iter().sum();
    }
    (f, s)
}

struct Yn {
    code: GeneticCode,
    pi: [f64; CODON],
    pi_sqrt: [f64; CODON],
    npi0: usize,
    kappa: f64,
    omega: f64,
    t: f64,
    s: f64,
    n: f64,
    sd: f64,
    nd: f64,
    snp: f64,
    ka: f64,
    ks: f64,
}

impl Yn {
    fn new(code: GeneticCode) -> Self {
        Self {
            code,
            pi: [0.0; CODON],
            pi_sqrt: [0.0; CODON],
            npi0: 0,
            kappa: -1.0,
            omega: 1.0,
            t: 0.0,
            s: 0.0,
            n: 0.0,
            sd: 0.0,
            nd: 0.0,
            snp: 0.0,
            ka: 0.1,
            ks: 0.1,
        }
    }

    fn run(&mut self, seq1: &[u8], seq2: &[u8]) {
        // YN00::Run
        self.t = 0.4;
        self.kappa = -1.0;
        self.omega = 1.0;
        self.ks = 0.1;
        self.ka = 0.1;

        self.get_frequency(seq1, seq2);
        self.get_kappa(seq1, seq2);
        self.distance_yn00(seq1, seq2);

        self.t = (self.s * self.ks + self.n * self.ka) / (self.s + self.n);
    }

    /// `YN00::getFreqency`: F3x4 codon frequencies, with stop codons removed.
    fn get_frequency(&mut self, seq1: &[u8], seq2: &[u8]) {
        let (pi, pi_sqrt, npi0) = f3x4_frequencies(self.code, seq1, seq2);
        self.pi = pi;
        self.pi_sqrt = pi_sqrt;
        self.npi0 = npi0;
    }

    /// `YN00::GetKappa`: estimate kappa from 0-fold and fourfold degenerate sites.
    fn get_kappa(&mut self, seq1: &[u8], seq2: &[u8]) {
        let (mut f, s) = degenerate_site_counts(self.code, seq1, seq2);
        let mut wk = [0.0f64; 2];
        let mut ka = [-1.0f64; 2];

        for k in 0..2 {
            if s[k] <= 0.0 {
                wk[k] = 0.0;
                continue;
            }
            for value in &mut f[k] {
                *value /= s[k];
            }

            let t = (f[k][1] + f[k][11]) * 2.0;
            let v = 1.0 - t - (f[k][0] + f[k][5] + f[k][10] + f[k][15]);
            let mut pi4 = [0.0f64; 4];
            for j in 0..4 {
                pi4[j] = f[k][j * 4..j * 4 + 4].iter().sum();
            }

            let (k_hky, _) = distance_f84(s[k], t, v, &pi4);
            ka[k] = k_hky;
            wk[k] = if ka[k] > 0.0 { s[k] } else { 0.0 };
        }

        if wk[0] + wk[1] == 0.0 {
            self.kappa = 2.0;
        } else {
            self.kappa = (ka[0] * wk[0] + ka[1] * wk[1]) / (wk[0] + wk[1]);
        }
    }

    /// `YN00::DistanceYN00`: iterate distances, omega and the transition matrix.
    fn distance_yn00(&mut self, seq1: &[u8], seq2: &[u8]) {
        let mut fb_s = [0.0f64; 4];
        let mut fb_n = [0.0f64; 4];

        if self.t == 0.0 {
            self.t = 0.5;
        }
        if self.omega <= 0.0 {
            self.omega = 1.0;
        }
        for value in fb_s.iter_mut().chain(fb_n.iter_mut()) {
            *value = 0.0;
        }

        self.s = 0.0;
        self.n = 0.0;

        let (st, nt, fbs, fbn) = self.count_sites(seq1);
        self.s += st / 2.0;
        self.n += nt / 2.0;
        for j in 0..4 {
            fb_s[j] += fbs[j] / 2.0;
            fb_n[j] += fbn[j] / 2.0;
        }

        let (st, nt, fbs, fbn) = self.count_sites(seq2);
        self.s += st / 2.0;
        self.n += nt / 2.0;
        for j in 0..4 {
            fb_s[j] += fbs[j] / 2.0;
            fb_n[j] += fbn[j] / 2.0;
        }

        if self.t < 0.001 || self.t > 5.0 {
            self.t = 0.5;
        }
        if self.omega < 0.01 || self.omega > 5.0 {
            self.omega = 0.5;
        }

        let nround = 10usize;
        let accu = 5e-4;
        let min_omega = 1e-5;
        let max_omega = 99.0;
        let mut w0 = 0.0;
        let mut ds0 = 0.0;
        let mut dn0 = 0.0;
        let mut pm = [0.0f64; MATRIX_SIZE];

        for _ in 0..nround {
            self.get_p_mat_codon(&mut pm);
            let counts = self.count_diffs(seq1, seq2, &pm);

            self.snp = counts.snp;
            self.sd = counts.sdts + counts.sdtv;
            self.nd = counts.ndts + counts.ndtv;

            let (_, ds) = distance_f84(self.s, counts.sdts / self.s, counts.sdtv / self.s, &fb_s);
            if let Some(value) = ds {
                self.ks = value;
            }
            let (_, dn) = distance_f84(self.n, counts.ndts / self.n, counts.ndtv / self.n, &fb_n);
            if let Some(value) = dn {
                self.ka = value;
            }

            if self.ks < 1e-9 {
                self.omega = max_omega;
            } else {
                self.omega = max2(min_omega, self.ka / self.ks);
            }

            self.t = self.ks * 3.0 * self.s / (self.s + self.n)
                + self.ka * 3.0 * self.n / (self.s + self.n);

            if (self.ks - ds0).abs() < accu
                && (self.ka - dn0).abs() < accu
                && (self.omega - w0).abs() < accu
            {
                break;
            }
            ds0 = self.ks;
            dn0 = self.ka;
            w0 = self.omega;
        }
    }

    /// `YN00::GetPMatCodon`: transition-probability matrix `exp(Q * t)`.
    fn get_p_mat_codon(&self, p: &mut [f64; MATRIX_SIZE]) {
        transition_matrix(
            self.code,
            &self.pi,
            &self.pi_sqrt,
            self.npi0,
            self.kappa,
            self.kappa,
            self.omega,
            self.t,
            p,
        );
    }

    /// `YN00::CountSites`: synonymous/nonsynonymous site counts and base frequencies.
    fn count_sites(&self, seq: &[u8]) -> (f64, f64, [f64; 4], [f64; 4]) {
        site_counts(self.code, &self.pi, self.kappa, self.kappa, seq)
    }

    /// `YN00::CountDiffs`: pathway-weighted synonymous/nonsynonymous differences.
    fn count_diffs(&self, seq1: &[u8], seq2: &[u8], pm: &[f64]) -> DiffCounts {
        let mut sdts = 0.0;
        let mut sdtv = 0.0;
        let mut ndts = 0.0;
        let mut ndtv = 0.0;
        let mut snp = 0.0;

        for h in (0..seq1.len()).step_by(3) {
            let c = [codon_id(seq1, h), codon_id(seq2, h)];
            if c[0] == c[1] {
                continue;
            }

            let b = [codon_bases(c[0]), codon_bases(c[1])];
            let mut aa = [self.code.table()[c[0]], self.code.table()[c[1]]];

            let mut dmark = [-1isize; 3];
            let mut ndiff = 0usize;
            for k in 0..3 {
                if b[0][k] != b[1][k] {
                    dmark[ndiff] = k as isize;
                    ndiff += 1;
                }
            }
            snp += ndiff as f64;

            let mut sts = 0.0;
            let mut stv = 0.0;
            let mut nts = 0.0;
            let mut ntv = 0.0;

            if ndiff == 1 {
                let pos = dmark[0] as usize;
                let sum = b[0][pos] + b[1][pos];
                let transi = sum == 1 || sum == 5;
                if aa[0] == aa[1] {
                    if transi {
                        sts += 1.0;
                    } else {
                        stv += 1.0;
                    }
                } else if transi {
                    nts += 1.0;
                } else {
                    ntv += 1.0;
                }
            } else {
                let npath = if ndiff == 2 { 2 } else { 6 };
                let mut nstop = 0usize;
                let mut ppath_arr = [0.0f64; 6];
                let mut stspath_arr = [0i32; 6];
                let mut stvpath_arr = [0i32; 6];
                let mut ntspath_arr = [0i32; 6];
                let mut ntvpath_arr = [0i32; 6];

                for k in 0..npath {
                    let mut step = [-1isize; 3];
                    if ndiff == 2 {
                        step[0] = dmark[k];
                        step[1] = dmark[1 - k];
                    } else {
                        step[0] = (k / 2) as isize;
                        step[1] = (k % 2) as isize;
                        if step[0] <= step[1] {
                            step[1] += 1;
                        }
                        step[2] = 3 - step[0] - step[1];
                    }

                    let mut bt1 = b[0];
                    let mut bt2 = b[0];
                    let mut stspath = 0i32;
                    let mut stvpath = 0i32;
                    let mut ntspath = 0i32;
                    let mut ntvpath = 0i32;
                    let mut ppath = 1.0f64;

                    for &step_pos in step.iter().take(ndiff) {
                        let pos = step_pos as usize;
                        bt2[pos] = b[1][pos];

                        let ct = [
                            bt1[0] * 16 + bt1[1] * 4 + bt1[2],
                            bt2[0] * 16 + bt2[1] * 4 + bt2[2],
                        ];
                        ppath *= pm[ct[0] * CODON + ct[1]];

                        aa = [self.code.table()[ct[0]], self.code.table()[ct[1]]];
                        if aa[1] == STOP {
                            nstop += 1;
                            ppath = 0.0;
                            break;
                        }

                        let sum = b[0][pos] + b[1][pos];
                        let transi = sum == 1 || sum == 5;
                        if aa[0] == aa[1] {
                            if transi {
                                stspath += 1;
                            } else {
                                stvpath += 1;
                            }
                        } else if transi {
                            ntspath += 1;
                        } else {
                            ntvpath += 1;
                        }

                        bt1 = bt2;
                    }

                    ppath_arr[k] = ppath;
                    stspath_arr[k] = stspath;
                    stvpath_arr[k] = stvpath;
                    ntspath_arr[k] = ntspath;
                    ntvpath_arr[k] = ntvpath;
                }

                if npath == nstop {
                    if ndiff == 2 {
                        nts = 0.5;
                        ntv = 1.5;
                    } else {
                        nts = 0.5;
                        ntv = 2.5;
                    }
                } else {
                    let sump: f64 = ppath_arr[..npath].iter().sum();
                    if sump > 1e-20 {
                        for k in 0..npath {
                            let p = ppath_arr[k] / sump;
                            sts += stspath_arr[k] as f64 * p;
                            stv += stvpath_arr[k] as f64 * p;
                            nts += ntspath_arr[k] as f64 * p;
                            ntv += ntvpath_arr[k] as f64 * p;
                        }
                    }
                }
            }

            sdts += sts;
            sdtv += stv;
            ndts += nts;
            ndtv += ntv;
        }

        DiffCounts {
            sdts,
            sdtv,
            ndts,
            ndtv,
            snp,
        }
    }
}

/// Count synonymous and nonsynonymous sites and the base frequencies of each class.
///
/// `YN00` uses the same kappa for both transition classes; `MYN` supplies separate
/// pyrimidine (`kappa_tc`) and purine (`kappa_ag`) rates.
pub(super) fn site_counts(
    code: GeneticCode,
    pi: &[f64; CODON],
    kappa_tc: f64,
    kappa_ag: f64,
    seq: &[u8],
) -> (f64, f64, [f64; 4], [f64; 4]) {
    let mut s_tot = 0.0;
    let mut n_tot = 0.0;
    let mut fb_s = [0.0f64; 4];
    let mut fb_n = [0.0f64; 4];

    for h in (0..seq.len()).step_by(3) {
        let c0 = codon_id(seq, h);
        let aa0 = code.table()[c0];
        let b = codon_bases(c0);
        let mut s = 0.0;
        let mut n = 0.0;

        for j in 0..3 {
            for k in 0..4 {
                if k == b[j] {
                    continue;
                }
                let c1 = (c0 as isize + (k as isize - b[j] as isize) * BY[j] as isize) as usize;
                let aa1 = code.table()[c1];
                if aa1 == STOP {
                    continue;
                }
                let mut r = pi[c1];
                let sum = k + b[j];
                if sum == 1 {
                    r *= kappa_tc;
                } else if sum == 5 {
                    r *= kappa_ag;
                }
                if aa0 == aa1 {
                    s += r;
                    fb_s[b[j]] += r;
                } else {
                    n += r;
                    fb_n[b[j]] += r;
                }
            }
        }
        s_tot += s;
        n_tot += n;
    }

    let scale = seq.len() as f64 / (s_tot + n_tot);
    s_tot *= scale;
    n_tot *= scale;

    let sum_s: f64 = fb_s.iter().sum();
    for value in &mut fb_s {
        *value /= sum_s;
    }
    let sum_n: f64 = fb_n.iter().sum();
    for value in &mut fb_n {
        *value /= sum_n;
    }

    (s_tot, n_tot, fb_s, fb_n)
}

/// Build the codon transition-probability matrix `exp(Q * t)`.
///
/// `YN00` uses the same kappa for both transition classes; `MYN` supplies separate
/// pyrimidine (`kappa_tc`) and purine (`kappa_ag`) rates.
#[allow(clippy::too_many_arguments)]
pub(super) fn transition_matrix(
    code: GeneticCode,
    pi: &[f64; CODON],
    pi_sqrt: &[f64; CODON],
    npi0: usize,
    kappa_tc: f64,
    kappa_ag: f64,
    omega: f64,
    t: f64,
    p: &mut [f64; MATRIX_SIZE],
) {
    let mut u = [0.0f64; MATRIX_SIZE];
    let mut v = [0.0f64; MATRIX_SIZE];
    let mut root = [0.0f64; MATRIX_SIZE];

    p.fill(0.0);
    u.fill(0.0);
    v.fill(0.0);
    root.fill(0.0);

    for i in 0..CODON {
        for j in 0..i {
            let from = codon_bases(i);
            let to = codon_bases(j);
            let aa = [code.table()[i], code.table()[j]];
            if aa[0] == STOP || aa[1] == STOP {
                continue;
            }

            let mut ndiff = 0usize;
            let mut pos = 0usize;
            for k in 0..3 {
                if from[k] != to[k] {
                    ndiff += 1;
                    pos = k;
                }
            }
            if ndiff == 1 {
                let mut value = 1.0;
                let sum = from[pos] + to[pos];
                if sum == 1 {
                    value *= kappa_tc;
                } else if sum == 5 {
                    value *= kappa_ag;
                }
                if aa[0] != aa[1] {
                    value *= omega;
                }
                p[i * CODON + j] = value;
                p[j * CODON + i] = value;
            }
        }
    }

    for i in 0..CODON {
        for j in 0..CODON {
            p[i * CODON + j] *= pi[j];
        }
    }

    let mut mr = 0.0;
    for i in 0..CODON {
        let row_sum: f64 = p[i * CODON..i * CODON + CODON].iter().sum();
        p[i * CODON + i] = -row_sum;
        mr -= pi[i] * p[i * CODON + i];
    }

    eigen_q_rev(p, pi, pi_sqrt, CODON, npi0, &mut root, &mut u, &mut v);
    for value in &mut root[..CODON] {
        *value /= mr;
    }
    pm_at_uv_root(p, t, CODON, &u, &v, &root);
}

struct DiffCounts {
    sdts: f64,
    sdtv: f64,
    ndts: f64,
    ndtv: f64,
    snp: f64,
}

/// Correct distances with the F84 model (`YN00::DistanceF84`).
///
/// Returns `(k_HKY, t)`. `t` is `None` when the reference returns early without
/// assigning it; callers leave their previous distance untouched in that case. The
/// reference's standard-error outputs are not needed by YN and are intentionally
/// omitted. `SEt` in the C++ code only guards standard-error assignments and never
/// changes `k_HKY` or `t`.
pub(super) fn distance_f84(n: f64, p: f64, q: f64, pi4: &[f64; 4]) -> (f64, Option<f64>) {
    let mut fail_f84 = false;
    let mut fail_k80 = false;
    let max_kappa = 2.0;
    let max_t = 99.0;
    let mut k_hky = -1.0;
    let mut p = p;

    let y = pi4[0] + pi4[1];
    let r = pi4[2] + pi4[3];
    let tc = pi4[0] * pi4[1];
    let ag = pi4[2] * pi4[3];
    let q_small = min2(1e-10, 0.1 / n);

    if p + q > 1.0 {
        return (1.0, Some(max_t));
    }
    if p < -1e-10 || q < -1e-10 || (y + r - 1.0).abs() > 1e-8 {
        return (-1.0, None);
    }

    let mut t = None;

    // HKY85.
    if q < q_small {
        fail_f84 = true;
        fail_k80 = true;
    } else if y <= 0.0 || r <= 0.0 || (tc <= 0.0 && ag <= 0.0) {
        fail_f84 = true;
    } else {
        let big_a = tc / y + ag / r;
        let big_b = tc + ag;
        let big_c = y * r;
        let mut a = (2.0 * big_b + 2.0 * (tc * r / y + ag * y / r) * (1.0 - q / (2.0 * big_c)) - p)
            / (2.0 * big_a);
        let mut b = 1.0 - q / (2.0 * big_c);
        if a <= 0.0 || b <= 0.0 {
            fail_f84 = true;
        } else {
            a = -0.5 * a.ln();
            b = -0.5 * b.ln();
            if b <= 0.0 {
                fail_f84 = true;
            } else {
                let k_f84 = a / b - 1.0;
                t = Some(4.0 * b * (tc * (1.0 + k_f84 / y) + ag * (1.0 + k_f84 / r) + big_c));
                k_hky = (big_b + (tc / y + ag / r) * k_f84) / big_b;
            }
        }
    }

    // K80.
    if fail_f84 && !fail_k80 {
        let a = 1.0 - 2.0 * p - q;
        let b = 1.0 - 2.0 * q;
        if a <= 0.0 || b <= 0.0 {
            fail_k80 = true;
        } else {
            let a = -a.ln();
            let b = -b.ln();
            if b <= 0.0 {
                fail_k80 = true;
            } else {
                k_hky = (0.5 * a - 0.25 * b) / (0.25 * b);
                t = Some(0.5 * a + 0.25 * b);
            }
        }
    }

    // JC69.
    if fail_k80 {
        p += q;
        if p >= 0.75 {
            p = 0.75 * (n - 1.0) / n;
        }
        let mut value = -0.75 * (1.0 - p * 4.0 / 3.0).ln();
        if value > 99.0 {
            value = max_t;
        }
        t = Some(value);
    }

    if k_hky > 99.0 {
        k_hky = max_kappa;
    }

    (k_hky, t)
}

/// Eigen-decomposition of YN's reversible codon rate matrix (`YN00::eigenQREV`).
///
/// Unlike GY, YN selects active codons with an exact nonzero-frequency test and takes
/// `pi_sqrt` as a compact array supplied by `getFreqency`.
#[allow(clippy::too_many_arguments)]
fn eigen_q_rev(
    q: &[f64],
    pi: &[f64],
    pi_sqrt: &[f64],
    n: usize,
    npi0: usize,
    root: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
) -> i32 {
    let nnew = n - npi0;

    if npi0 == 0 {
        for i in 0..n {
            u[i * n + i] = q[i * n + i];
            for j in 0..i {
                let value = q[i * n + j] * pi_sqrt[i] / pi_sqrt[j];
                u[i * n + j] = value;
                u[j * n + i] = value;
            }
        }

        let status = eigen_real_sym(u, n, root, v);

        for i in 0..n {
            for j in 0..n {
                v[i * n + j] = u[j * n + i] * pi_sqrt[j];
            }
        }
        for i in 0..n {
            for j in 0..n {
                u[i * n + j] /= pi_sqrt[i];
            }
        }

        status
    } else {
        let mut inew = 0usize;
        for i in 0..n {
            if pi[i] != 0.0 {
                let mut jnew = 0usize;
                for j in 0..i {
                    if pi[j] != 0.0 {
                        let value = q[i * n + j] * pi_sqrt[inew] / pi_sqrt[jnew];
                        u[inew * nnew + jnew] = value;
                        u[jnew * nnew + inew] = value;
                        jnew += 1;
                    }
                }
                u[inew * nnew + inew] = q[i * n + i];
                inew += 1;
            }
        }

        let status = eigen_real_sym(u, nnew, root, v);

        // Expand eigenvalues to the full dimension.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] != 0.0 {
                root[i] = root[inew as usize];
                inew -= 1;
            } else {
                root[i] = 0.0;
            }
        }

        // Expand right eigenvectors.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] != 0.0 {
                let mut jnew = nnew as isize - 1;
                for j in (0..n).rev() {
                    if pi[j] != 0.0 {
                        v[i * n + j] =
                            u[jnew as usize * nnew + inew as usize] * pi_sqrt[jnew as usize];
                        jnew -= 1;
                    } else {
                        v[i * n + j] = if i == j { 1.0 } else { 0.0 };
                    }
                }
                inew -= 1;
            } else {
                for j in 0..n {
                    v[i * n + j] = if i == j { 1.0 } else { 0.0 };
                }
            }
        }

        // Expand left eigenvectors.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] != 0.0 {
                let mut jnew = nnew as isize - 1;
                for j in (0..n).rev() {
                    if pi[j] != 0.0 {
                        u[i * n + j] =
                            u[inew as usize * nnew + jnew as usize] / pi_sqrt[inew as usize];
                        jnew -= 1;
                    } else {
                        u[i * n + j] = if i == j { 1.0 } else { 0.0 };
                    }
                }
                inew -= 1;
            } else {
                for j in 0..n {
                    u[i * n + j] = if i == j { 1.0 } else { 0.0 };
                }
            }
        }

        status
    }
}

/// `P(t) = U * exp(Root * t) * V` (`YN00::PMatUVRoot`).
fn pm_at_uv_root(p: &mut [f64], t: f64, n: usize, u: &[f64], v: &[f64], root: &[f64]) {
    p[..n * n].fill(0.0);

    for k in 0..n {
        let expt = (t * root[k]).exp();
        for i in 0..n {
            let uexpt = u[i * n + k] * expt;
            for j in 0..n {
                p[i * n + j] += uexpt * v[k * n + j];
            }
        }
    }

    for value in &mut p[..n * n] {
        if *value < 0.0 {
            *value = 0.0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codon_helpers_round_trip() {
        for id in 0..CODON {
            let bases = codon_bases(id);
            assert_eq!(bases[0] * 16 + bases[1] * 4 + bases[2], id);
        }
    }

    #[test]
    fn f84_falls_back_to_jc69_for_small_q() {
        let pi4 = [0.25, 0.25, 0.25, 0.25];
        let (kappa, t) = distance_f84(100.0, 0.05, 0.0, &pi4);
        assert_eq!(kappa, -1.0);
        assert!(t.is_some_and(|value| value > 0.0));
    }
}
