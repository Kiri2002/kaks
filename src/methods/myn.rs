//! `MYN` — modified Yang and Nielsen (2000) method of Zhang, Li and Yu (2006).
//!
//! This is a translation of `MYN.cpp`, a subclass of the reference `YN00` class. The
//! main differences from YN are separate pyrimidine (`T<->C`) and purine (`A<->G`)
//! transition rates, TN93 corrections for those rates and for Ka/Ks, pathway counts
//! split by transition class, and a longer convergence loop.

use crate::error::Error;
use crate::genetic_code::{GeneticCode, STOP};
use crate::seq::PairSeqs;

use super::yn::{
    codon_bases, codon_id, degenerate_site_counts, distance_f84, f3x4_frequencies, max2, min2,
    site_counts, transition_matrix, CODON, MATRIX_SIZE,
};
use super::{initial_estimate, Estimate};

/// Run `MYN` on a validated pair.
pub(crate) fn run(pair: &PairSeqs, code: GeneticCode) -> Result<Estimate, Error> {
    let mut myn = Myn::new(code);
    myn.run(pair.seq1(), pair.seq2());

    let mut estimate = initial_estimate("MYN", pair);
    estimate.ka = myn.ka;
    estimate.ks = myn.ks;
    estimate.s = myn.s;
    estimate.n = myn.n;
    estimate.sd = myn.sd;
    estimate.nd = myn.nd;
    estimate.snp = myn.snp;
    estimate.t = myn.t;
    estimate.kappa[0] = myn.kappatc;
    estimate.kappa[1] = myn.kappaag;
    Ok(estimate)
}

struct Myn {
    code: GeneticCode,
    pi: [f64; CODON],
    pi_sqrt: [f64; CODON],
    npi0: usize,
    kappatc: f64,
    kappaag: f64,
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

impl Myn {
    fn new(code: GeneticCode) -> Self {
        Self {
            code,
            pi: [0.0; CODON],
            pi_sqrt: [0.0; CODON],
            npi0: 0,
            kappatc: -1.0,
            kappaag: -1.0,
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
        // Inherited YN00::Run. MYN::DistanceYN00 later overwrites t and omega.
        self.t = 0.4;
        self.omega = 1.0;
        self.ks = 0.1;
        self.ka = 0.1;

        let (pi, pi_sqrt, npi0) = f3x4_frequencies(self.code, seq1, seq2);
        self.pi = pi;
        self.pi_sqrt = pi_sqrt;
        self.npi0 = npi0;

        self.get_kappa_tn93(seq1, seq2);
        self.distance_myn(seq1, seq2);

        self.t = (self.s * self.ks + self.n * self.ka) / (self.s + self.n);
    }

    /// `MYN::GetKappa`: separate pyrimidine and purine transition rates.
    fn get_kappa_tn93(&mut self, seq1: &[u8], seq2: &[u8]) {
        let (mut f, s) = degenerate_site_counts(self.code, seq1, seq2);

        let mut kappatc_tn = [-1.0f64; 2];
        let mut kappaag_tn = [-1.0f64; 2];
        let mut wk = [0.0f64; 2];

        for k in 0..2 {
            if s[k] <= 0.0 {
                wk[k] = 0.0;
                continue;
            }
            for value in &mut f[k] {
                *value /= s[k];
            }

            let t1 = 2.0 * f[k][2 * 4 + 3];
            let t2 = 2.0 * f[k][1];
            let v = 1.0 - t1 - t2 - (f[k][0] + f[k][5] + f[k][10] + f[k][15]);
            let mut pi4 = [0.0f64; 4];
            for j in 0..4 {
                pi4[j] = f[k][j * 4..j * 4 + 4].iter().sum();
            }

            let (kappatc, kappaag) = correct_kappa_tn93(s[k], t1, t2, v, &pi4);
            kappatc_tn[k] = kappatc;
            kappaag_tn[k] = kappaag;
            wk[k] = if kappatc > 0.0 && kappaag > 0.0 {
                s[k]
            } else {
                0.0
            };
        }

        if wk[0] + wk[1] == 0.0 {
            self.kappatc = 2.0;
            self.kappaag = 2.0;
        } else {
            self.kappatc = (kappatc_tn[0] * wk[0] + kappatc_tn[1] * wk[1]) / (wk[0] + wk[1]);
            self.kappaag = (kappaag_tn[0] * wk[0] + kappaag_tn[1] * wk[1]) / (wk[0] + wk[1]);
        }
    }

    /// `MYN::CorrectKaksTN93`: TN93 distance for Ka or Ks, with YN's F84 fallback.
    fn correct_kaks_tn93(n: f64, p1: f64, p2: f64, q: f64, pi4: &[f64; 4]) -> Option<f64> {
        let y = pi4[0] + pi4[1];
        let r = pi4[2] + pi4[3];
        let tc = pi4[0] * pi4[1];
        let ag = pi4[2] * pi4[3];

        let mut fail = false;
        let mut kaks = 0.0;

        if p1 + p2 + q > 1.0
            || (y + r - 1.0).abs() > 1e-10
            || y <= 0.0
            || r <= 0.0
            || (tc <= 0.0 && ag <= 0.0)
        {
            fail = true;
        } else {
            let big_c = y * r;
            let mut a1 = 1.0 - r * p1 / (2.0 * ag) - q / (2.0 * r);
            let mut a2 = 1.0 - y * p2 / (2.0 * tc) - q / (2.0 * y);
            let mut b = 1.0 - q / (2.0 * big_c);
            if a1 < 0.0 || a2 < 0.0 || b < 0.0 {
                fail = true;
            } else {
                a1 = a1.ln();
                a2 = a2.ln();
                b = b.ln();
                kaks = (-2.0 * ag * a1 / r)
                    + (-2.0 * tc * a2 / y)
                    + (-2.0 * (big_c - ag * y / r - tc * r / y) * b);
            }
        }

        if fail {
            let (_, value) = distance_f84(n, p1 + p2, q, pi4);
            value
        } else {
            Some(kaks)
        }
    }

    /// `MYN::DistanceYN00`: iterate with separate transition rates and TN93 distances.
    fn distance_myn(&mut self, seq1: &[u8], seq2: &[u8]) {
        let mut fb_s = [0.0f64; 4];
        let mut fb_n = [0.0f64; 4];

        // MYN::DistanceYN00 sets these unconditionally.
        self.t = 0.09;
        self.omega = 0.5;
        self.s = 0.0;
        self.n = 0.0;

        let (st, nt, fbs, fbn) = site_counts(self.code, &self.pi, self.kappatc, self.kappaag, seq1);
        self.s += st / 2.0;
        self.n += nt / 2.0;
        for j in 0..4 {
            fb_s[j] += fbs[j] / 2.0;
            fb_n[j] += fbn[j] / 2.0;
        }

        let (st, nt, fbs, fbn) = site_counts(self.code, &self.pi, self.kappatc, self.kappaag, seq2);
        self.s += st / 2.0;
        self.n += nt / 2.0;
        for j in 0..4 {
            fb_s[j] += fbs[j] / 2.0;
            fb_n[j] += fbn[j] / 2.0;
        }

        let nround = 100usize;
        let accu = 5e-8;
        let min_omega = 1e-5;
        let max_omega = 99.0;
        let mut w0 = 0.0;
        let mut ds0 = 0.0;
        let mut dn0 = 0.0;
        let mut pm = [0.0f64; MATRIX_SIZE];

        for _ in 0..nround {
            transition_matrix(
                self.code,
                &self.pi,
                &self.pi_sqrt,
                self.npi0,
                self.kappatc,
                self.kappaag,
                self.omega,
                self.t,
                &mut pm,
            );
            let counts = self.count_diffs(seq1, seq2, &pm);

            self.snp = counts.snp;
            self.sd = counts.sdts1 + counts.sdts2 + counts.sdtv;
            self.nd = counts.ndts1 + counts.ndts2 + counts.ndtv;

            let mut sdts1 = counts.sdts1;
            let mut sdts2 = counts.sdts2;
            let mut sdtv = counts.sdtv;
            let mut ndts1 = counts.ndts1;
            let mut ndts2 = counts.ndts2;
            let mut ndtv = counts.ndtv;

            if self.sd > self.s {
                sdts1 *= self.s / self.sd;
                sdts2 *= self.s / self.sd;
                sdtv *= self.s / self.sd;
            }
            if self.nd > self.n {
                ndts1 *= self.n / self.nd;
                ndts2 *= self.n / self.nd;
                ndtv *= self.n / self.nd;
            }

            if let Some(value) = Self::correct_kaks_tn93(
                self.s,
                sdts1 / self.s,
                sdts2 / self.s,
                sdtv / self.s,
                &fb_s,
            ) {
                self.ks = value;
            }
            if let Some(value) = Self::correct_kaks_tn93(
                self.n,
                ndts1 / self.n,
                ndts2 / self.n,
                ndtv / self.n,
                &fb_n,
            ) {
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

    /// `MYN::CountDiffs`: pathway counts split by transition class.
    fn count_diffs(&self, seq1: &[u8], seq2: &[u8], pm: &[f64]) -> MynDiffCounts {
        let mut sdts1 = 0.0;
        let mut sdts2 = 0.0;
        let mut sdtv = 0.0;
        let mut ndts1 = 0.0;
        let mut ndts2 = 0.0;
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

            let mut sts1 = 0.0;
            let mut sts2 = 0.0;
            let mut stv = 0.0;
            let mut nts1 = 0.0;
            let mut nts2 = 0.0;
            let mut ntv = 0.0;

            if ndiff == 1 {
                let pos = dmark[0] as usize;
                let sum = b[0][pos] + b[1][pos];
                if aa[0] == aa[1] {
                    if sum == 5 {
                        sts1 += 1.0;
                    } else if sum == 1 {
                        sts2 += 1.0;
                    } else {
                        stv += 1.0;
                    }
                } else if sum == 5 {
                    nts1 += 1.0;
                } else if sum == 1 {
                    nts2 += 1.0;
                } else {
                    ntv += 1.0;
                }
            } else {
                let npath = if ndiff == 2 { 2 } else { 6 };
                let mut nstop = 0usize;
                let mut ppath_arr = [0.0f64; 6];
                let mut sts1path_arr = [0i32; 6];
                let mut sts2path_arr = [0i32; 6];
                let mut stvpath_arr = [0i32; 6];
                let mut nts1path_arr = [0i32; 6];
                let mut nts2path_arr = [0i32; 6];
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
                    let mut sts1path = 0i32;
                    let mut sts2path = 0i32;
                    let mut stvpath = 0i32;
                    let mut nts1path = 0i32;
                    let mut nts2path = 0i32;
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
                        if aa[0] == aa[1] {
                            if sum == 5 {
                                sts1path += 1;
                            } else if sum == 1 {
                                sts2path += 1;
                            } else {
                                stvpath += 1;
                            }
                        } else if sum == 5 {
                            nts1path += 1;
                        } else if sum == 1 {
                            nts2path += 1;
                        } else {
                            ntvpath += 1;
                        }

                        bt1 = bt2;
                    }

                    ppath_arr[k] = ppath;
                    sts1path_arr[k] = sts1path;
                    sts2path_arr[k] = sts2path;
                    stvpath_arr[k] = stvpath;
                    nts1path_arr[k] = nts1path;
                    nts2path_arr[k] = nts2path;
                    ntvpath_arr[k] = ntvpath;
                }

                if npath == nstop {
                    nts1 = 0.25;
                    nts2 = 0.25;
                    if ndiff == 2 {
                        ntv = 1.5;
                    } else {
                        ntv = 2.5;
                    }
                } else {
                    let sump: f64 = ppath_arr[..npath].iter().sum();
                    if sump > 1e-20 {
                        for k in 0..npath {
                            let p = ppath_arr[k] / sump;
                            sts1 += sts1path_arr[k] as f64 * p;
                            sts2 += sts2path_arr[k] as f64 * p;
                            stv += stvpath_arr[k] as f64 * p;
                            nts1 += nts1path_arr[k] as f64 * p;
                            nts2 += nts2path_arr[k] as f64 * p;
                            ntv += ntvpath_arr[k] as f64 * p;
                        }
                    }
                }
            }

            sdts1 += sts1;
            sdts2 += sts2;
            sdtv += stv;
            ndts1 += nts1;
            ndts2 += nts2;
            ndtv += ntv;
        }

        MynDiffCounts {
            sdts1,
            sdts2,
            sdtv,
            ndts1,
            ndts2,
            ndtv,
            snp,
        }
    }
}

struct MynDiffCounts {
    sdts1: f64,
    sdts2: f64,
    sdtv: f64,
    ndts1: f64,
    ndts2: f64,
    ndtv: f64,
    snp: f64,
}

/// `MYN::CorrectKappaTN93`: TN93 correction for the two transition rates.
fn correct_kappa_tn93(n: f64, p1: f64, p2: f64, q: f64, pi4: &[f64; 4]) -> (f64, f64) {
    let mut kappatc = -1.0;
    let mut kappaag = -1.0;
    let mut fail = false;

    let y = pi4[0] + pi4[1];
    let r = pi4[2] + pi4[3];
    let tc = pi4[0] * pi4[1];
    let ag = pi4[2] * pi4[3];
    let q_small = min2(1e-10, 0.1 / n);
    let default_kappa = 2.0;

    if p1 + p2 + q > 1.0 || p1 + p2 < -1e-10 || q < -1e-10 || (y + r - 1.0).abs() > 1e-8 {
        return (kappatc, kappaag);
    }

    if q < q_small || y <= 0.0 || r <= 0.0 || (tc <= 0.0 && ag <= 0.0) {
        fail = true;
    } else {
        let big_c = y * r;
        let mut a1 = 1.0 - r * p1 / (2.0 * ag) - q / (2.0 * r);
        let mut a2 = 1.0 - y * p2 / (2.0 * tc) - q / (2.0 * y);
        let mut b = 1.0 - q / (2.0 * big_c);
        if a1 < 0.0 || a2 < 0.0 || b < 0.0 {
            fail = true;
        } else {
            a1 = a1.ln();
            a2 = a2.ln();
            b = b.ln();
            kappaag = (y * b - a1) / (-r * b);
            kappatc = (r * b - a2) / (-y * b);
        }
    }

    if fail {
        kappatc = default_kappa;
        kappaag = default_kappa;
    }

    (kappatc, kappaag)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tn93_kappa_uses_default_for_tiny_transversions() {
        let pi4 = [0.25, 0.25, 0.25, 0.25];
        assert_eq!(correct_kappa_tn93(100.0, 0.01, 0.01, 0.0, &pi4), (2.0, 2.0));
    }

    #[test]
    fn tn93_kappa_rejects_impossible_distances() {
        let pi4 = [0.25, 0.25, 0.25, 0.25];
        assert_eq!(correct_kappa_tn93(100.0, 0.6, 0.6, 0.0, &pi4), (-1.0, -1.0));
    }
}
