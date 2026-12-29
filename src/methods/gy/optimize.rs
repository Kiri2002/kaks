//! BFGS minimization and line search used by the GY94 maximum-likelihood fit.
//!
//! This is a translation of the corresponding routines in the reference `GY94.cpp`.
//! The original code comes from PAML / codeml.

use super::{max2, min2, Gy};

const MAX_ROUNDS: usize = 2000;
const N_GOOD_TIMES: usize = 2;
const SMALL: f64 = 1e-6;

impl Gy {
    /// Numerical gradient of the negative log-likelihood.
    pub(super) fn gradient_b(&mut self, x: &[f64], f0: f64, g: &mut [f64], xmark: &[i8], n: usize) {
        let eh0 = self.small_diff;

        for i in 0..n {
            let mut eh = eh0 * (x[i].abs() + 1.0);

            if xmark[i] == 0 && self.size_p < 1.0 {
                // Central difference.
                let mut x0 = x.to_vec();
                let mut x1 = x.to_vec();
                eh = eh.powf(0.67);
                x0[i] -= eh;
                x1[i] += eh;
                let f1 = self.lfun2dsdn(&x1);
                let f0_shifted = self.lfun2dsdn(&x0);
                g[i] = (f1 - f0_shifted) / (eh * 2.0);
            } else {
                // Forward or backward difference.
                let mut x1 = x.to_vec();
                if xmark[i] != 0 {
                    eh *= -f64::from(xmark[i]);
                }
                x1[i] += eh;
                let f1 = self.lfun2dsdn(&x1);
                g[i] = (f1 - f0) / eh;
            }
        }
    }

    /// Minimise along `x0 + a * p`, returning the step length `a`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn line_search2(
        &mut self,
        f: &mut f64,
        x0: &[f64],
        p: &[f64],
        step_initial: f64,
        limit: f64,
        e: f64,
        n: usize,
    ) -> f64 {
        let mut step = step_initial;
        let factor = 4.0;
        let small = 1e-6;
        let smallgapa = 0.2;

        let a0 = 0.0;
        let mut a1 = 0.0;
        let f0 = *f;
        let mut f1 = f0;
        let mut a2 = a0 + step;
        let mut f2 = self.fun_ls(a2, x0, p, n);
        let mut a3: f64;
        let mut f3: f64;

        if f2 > f1 {
            loop {
                step /= factor;
                if step < small {
                    return 0.0;
                }
                a3 = a2;
                f3 = f2;
                a2 = a0 + step;
                f2 = self.fun_ls(a2, x0, p, n);
                if f2 <= f1 {
                    break;
                }
            }
        } else {
            loop {
                step *= factor;
                if step > limit {
                    step = limit;
                }
                a3 = a0 + step;
                f3 = self.fun_ls(a3, x0, p, n);

                if f3 >= f2 {
                    break;
                }

                a1 = a2;
                f1 = f2;
                a2 = a3;
                f2 = f3;
                if step >= limit {
                    *f = f3;
                    return a3;
                }
            }
        }

        let mut a4 = -1.0;
        let mut f4 = -1.0;

        for _ in 0..10 {
            let numerator = (a2 - a3) * f1 + (a3 - a1) * f2 + (a1 - a2) * f3;
            if numerator.abs() > 1e-100 {
                a4 = ((a2 * a2 - a3 * a3) * f1
                    + (a3 * a3 - a1 * a1) * f2
                    + (a1 * a1 - a2 * a2) * f3)
                    / (2.0 * numerator);
            } else {
                a4 = numerator;
            }
            if a4 > a3 || a4 < a1 {
                a4 = (a1 + a2) / 2.0;
            }

            f4 = self.fun_ls(a4, x0, p, n);

            if (f2 - f4).abs() < e * (1.0 + f2.abs()) {
                break;
            }

            if a4 <= a2 {
                if a2 - a4 > smallgapa * (a2 - a1) {
                    if f4 <= f2 {
                        a3 = a2;
                        a2 = a4;
                        f3 = f2;
                        f2 = f4;
                    } else {
                        a1 = a4;
                        f1 = f4;
                    }
                } else if f4 > f2 {
                    let a5 = (a2 + a3) / 2.0;
                    let f5 = self.fun_ls(a5, x0, p, n);
                    if f5 > f2 {
                        a1 = a4;
                        a3 = a5;
                        f1 = f4;
                        f3 = f5;
                    } else {
                        a1 = a2;
                        a2 = a5;
                        f1 = f2;
                        f2 = f5;
                    }
                } else {
                    let a5 = (a1 + a4) / 2.0;
                    let f5 = self.fun_ls(a5, x0, p, n);
                    if f5 >= f4 {
                        a3 = a2;
                        a2 = a4;
                        a1 = a5;
                        f3 = f2;
                        f2 = f4;
                        f1 = f5;
                    } else {
                        let a6 = (a1 + a5) / 2.0;
                        let f6 = self.fun_ls(a6, x0, p, n);
                        if f6 > f5 {
                            a1 = a6;
                            a2 = a5;
                            a3 = a4;
                            f1 = f6;
                            f2 = f5;
                            f3 = f4;
                        } else {
                            a2 = a6;
                            a3 = a5;
                            f2 = f6;
                            f3 = f5;
                        }
                    }
                }
            } else if a4 - a2 > smallgapa * (a3 - a2) {
                if f2 >= f4 {
                    a1 = a2;
                    a2 = a4;
                    f1 = f2;
                    f2 = f4;
                } else {
                    a3 = a4;
                    f3 = f4;
                }
            } else if f4 > f2 {
                let a5 = (a1 + a2) / 2.0;
                let f5 = self.fun_ls(a5, x0, p, n);
                if f5 > f2 {
                    a1 = a5;
                    a3 = a4;
                    f1 = f5;
                    f3 = f4;
                } else {
                    a3 = a2;
                    a2 = a5;
                    f3 = f2;
                    f2 = f5;
                }
            } else {
                let a5 = (a3 + a4) / 2.0;
                let f5 = self.fun_ls(a5, x0, p, n);
                if f5 >= f4 {
                    a1 = a2;
                    a2 = a4;
                    a3 = a5;
                    f1 = f2;
                    f2 = f4;
                    f3 = f5;
                } else {
                    let a6 = (a3 + a5) / 2.0;
                    let f6 = self.fun_ls(a6, x0, p, n);
                    if f6 > f5 {
                        a1 = a4;
                        a2 = a5;
                        a3 = a6;
                        f1 = f4;
                        f2 = f5;
                        f3 = f6;
                    } else {
                        a1 = a5;
                        a2 = a6;
                        f1 = f5;
                        f2 = f6;
                    }
                }
            }
        }

        if f2 > f0 && f4 > f0 {
            a4 = 0.0;
        }
        if f2 <= f4 {
            *f = f2;
            a4 = a2;
        } else {
            *f = f4;
        }

        a4
    }

    /// Bounded BFGS minimisation of the negative log-likelihood.
    pub(super) fn ming2(
        &mut self,
        f: &mut f64,
        x: &mut [f64],
        xb: &[[f64; 2]],
        e: f64,
        n: usize,
    ) -> i32 {
        if n == 0 {
            return 0;
        }

        let mut xmark = vec![0i8; n];
        let mut ix: Vec<usize> = (0..n).collect();
        let mut nfree = 0usize;

        for i in 0..n {
            xmark[i] = 0;
            if x[i] <= xb[i][0] {
                x[i] = xb[i][0];
                xmark[i] = -1;
                continue;
            }
            if x[i] >= xb[i][1] {
                x[i] = xb[i][1];
                xmark[i] = 1;
                continue;
            }
            ix[nfree] = i;
            nfree += 1;
        }

        let mut f0 = self.lfun2dsdn(x);
        *f = f0;

        let mut x0 = x[..n].to_vec();
        self.size_p = 999.0;

        let mut g0 = vec![0.0; n];
        let mut g = vec![0.0; n];
        self.gradient_b(x, f0, &mut g0, &xmark, n);

        let mut h_mat = vec![0.0; n * n];
        let mut c_mat = vec![0.0; n * n];
        init_identity_matrix(&mut h_mat, nfree);

        let mut p = vec![0.0; n];
        let mut y = vec![0.0; n];
        let mut s = vec![0.0; n];
        let mut z = vec![0.0; n];
        let mut goodtimes = 0usize;

        for i_round in 0..MAX_ROUNDS {
            for value in p.iter_mut() {
                *value = 0.0;
            }
            for i in 0..nfree {
                for j in 0..nfree {
                    p[ix[i]] -= h_mat[i * nfree + j] * g0[ix[j]];
                }
            }

            let sizep0 = self.size_p;
            self.size_p = norm(&p, n);

            let mut am = 8.0;
            for i in 0..n {
                if p[i] > 0.0 {
                    let candidate = (xb[i][1] - x0[i]) / p[i];
                    if candidate < am {
                        am = candidate;
                    }
                } else if p[i] < 0.0 {
                    let candidate = (xb[i][0] - x0[i]) / p[i];
                    if candidate < am {
                        am = candidate;
                    }
                }
            }

            let mut h = if i_round == 0 {
                let h0 = (2.0 * f0 * 0.01 / innerp(&g0, &p, n)).abs();
                min2(h0, am / 2000.0)
            } else {
                let h0 = norm(&s, nfree) / self.size_p;
                max2(h0, am / 500.0)
            };
            h = max2(h, 1e-5);
            h = min2(h, am / 5.0);

            *f = f0;
            let alpha = self.line_search2(f, &x0, &p, h, am, min2(1e-3, e), n);

            for i in 0..n {
                x[i] = x0[i] + alpha * p[i];
            }

            if i_round == 0 || self.size_p < sizep0 || (self.size_p < 0.001 && sizep0 < 0.001) {
                goodtimes += 1;
            } else {
                goodtimes = 0;
            }

            let size_threshold = if e > 1e-5 { 0.05 } else { 0.001 };
            if (n == 1 || goodtimes >= N_GOOD_TIMES)
                && self.size_p < size_threshold
                && (f0 - *f < 0.001)
                && h_end(&x0, x, f0, *f, e, e, n)
            {
                break;
            }

            self.gradient_b(x, *f, &mut g, &xmark, n);

            // Add constraints and shrink the inverse-Hessian approximation.
            for i in 0..n {
                if xmark[i] != 0 {
                    continue;
                }

                if (x[i] - xb[i][0]).abs() < 1e-6 && -g[i] < 0.0 {
                    xmark[i] = -1;
                } else if (x[i] - xb[i][1]).abs() < 1e-6 && -g[i] > 0.0 {
                    xmark[i] = 1;
                }

                if xmark[i] == 0 {
                    continue;
                }

                for value in c_mat.iter_mut().take(nfree * nfree) {
                    *value = 0.0;
                }
                c_mat[..nfree * nfree].copy_from_slice(&h_mat[..nfree * nfree]);

                let it = (0..nfree)
                    .find(|&index| ix[index] == i)
                    .expect("i is a free variable");

                for index in it..(nfree - 1) {
                    ix[index] = ix[index + 1];
                }

                let old_nfree = nfree;
                nfree -= 1;
                for i1 in 0..nfree {
                    for i2 in 0..nfree {
                        let row = i1 + if i1 >= it { 1 } else { 0 };
                        let column = i2 + if i2 >= it { 1 } else { 0 };
                        h_mat[i1 * nfree + i2] = c_mat[row * old_nfree + column];
                    }
                }
            }

            // Release a constraint if its multiplier is large.
            let mut it = 0usize;
            let mut w = 0.0;
            for i in 0..n {
                if xmark[i] == -1 && -g[i] > w {
                    it = i;
                    w = -g[i];
                } else if xmark[i] == 1 && -g[i] < -w {
                    it = i;
                    w = g[i];
                }
            }

            if w > 10.0 * self.size_p / nfree as f64 {
                c_mat[..nfree * nfree].copy_from_slice(&h_mat[..nfree * nfree]);
                for i1 in 0..nfree {
                    for i2 in 0..nfree {
                        h_mat[i1 * (nfree + 1) + i2] = c_mat[i1 * nfree + i2];
                    }
                }
                for i1 in 0..=nfree {
                    h_mat[i1 * (nfree + 1) + nfree] = 0.0;
                    h_mat[nfree * (nfree + 1) + i1] = 0.0;
                }
                h_mat[(nfree + 1) * (nfree + 1) - 1] = 1.0;

                xmark[it] = 0;
                ix[nfree] = it;
                nfree += 1;
            }

            f0 = *f;
            for i in 0..nfree {
                y[i] = g[ix[i]] - g0[ix[i]];
                s[i] = x[ix[i]] - x0[ix[i]];
            }
            g0.copy_from_slice(&g);
            x0.copy_from_slice(&x[..n]);

            let mut w = 0.0;
            let mut v = 0.0;
            for i in 0..nfree {
                z[i] = 0.0;
                for j in 0..nfree {
                    z[i] += h_mat[i * nfree + j] * y[j];
                }
                w += y[i] * z[i];
                v += y[i] * s[i];
            }

            if v.abs() < SMALL {
                init_identity_matrix(&mut h_mat, nfree);
                continue;
            }

            for i in 0..nfree {
                for j in 0..nfree {
                    h_mat[i * nfree + j] +=
                        ((1.0 + w / v) * s[i] * s[j] - z[i] * s[j] - s[i] * z[j]) / v;
                }
            }
        }

        *f = self.lfun2dsdn(x);

        if nfree == n {
            1
        } else {
            0
        }
    }
}

fn init_identity_matrix(h: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..n {
            h[i * n + j] = if i == j { 1.0 } else { 0.0 };
        }
    }
}

fn norm(x: &[f64], n: usize) -> f64 {
    let mut total = 0.0;
    for value in x.iter().take(n) {
        total += value * value;
    }
    total.sqrt()
}

fn innerp(x: &[f64], y: &[f64], n: usize) -> f64 {
    let mut total = 0.0;
    for i in 0..n {
        total += x[i] * y[i];
    }
    total
}

fn distance(x: &[f64], y: &[f64], n: usize) -> f64 {
    let mut total = 0.0;
    for i in 0..n {
        let difference = x[i] - y[i];
        total += difference * difference;
    }
    total.sqrt()
}

fn h_end(x0: &[f64], x1: &[f64], f0: f64, f1: f64, e1: f64, e2: f64, n: usize) -> bool {
    let mut r = norm(x0, n);
    if r < e2 {
        r = 1.0;
    }
    r *= e1;
    if distance(x1, x0, n) >= r {
        return false;
    }

    r = f0.abs();
    if r < e2 {
        r = 1.0;
    }
    r *= e1;
    (f1 - f0).abs() < r
}
