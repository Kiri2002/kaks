//! Small dense eigendecomposition routines, translated from `GY94.cpp`.
//!
//! These are the routines that the original implementation took from PAML. They are
//! kept structurally close to the C++ code so that the optimization path (and hence
//! the reported results) matches the reference.

use super::sign;

/// `eigenRealSym`: Householder reduction followed by the implicit QL algorithm.
pub(super) fn eigen_real_sym(a: &mut [f64], n: usize, root: &mut [f64], work: &mut [f64]) -> i32 {
    householder_real_sym(a, n, root, work);
    let status = eigen_tridag_ql_implicit(root, work, n, a);
    eigen_sort(root, a, n);
    status
}

/// Householder reduction of a real symmetric matrix to tridiagonal form.
fn householder_real_sym(a: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64]) {
    for i in (1..n).rev() {
        let m = i - 1;
        let mut h = 0.0;
        let mut scale = 0.0;

        if m > 0 {
            for k in 0..=m {
                scale += a[i * n + k].abs();
            }
            if scale == 0.0 {
                e[i] = a[i * n + m];
            } else {
                for k in 0..=m {
                    a[i * n + k] /= scale;
                    h += a[i * n + k] * a[i * n + k];
                }
                let f = a[i * n + m];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                a[i * n + m] = f - g;

                let mut f_acc = 0.0;
                for j in 0..=m {
                    a[j * n + i] = a[i * n + j] / h;
                    let mut g_acc = 0.0;
                    for k in 0..=j {
                        g_acc += a[j * n + k] * a[i * n + k];
                    }
                    for k in (j + 1)..=m {
                        g_acc += a[k * n + j] * a[i * n + k];
                    }
                    e[j] = g_acc / h;
                    f_acc += e[j] * a[i * n + j];
                }

                let hh = f_acc / (h * 2.0);
                for j in 0..=m {
                    let f = a[i * n + j];
                    let g = e[j] - hh * f;
                    e[j] = g;
                    for k in 0..=j {
                        a[j * n + k] -= f * e[k] + g * a[i * n + k];
                    }
                }
            }
        } else {
            e[i] = a[i * n + m];
        }
        d[i] = h;
    }

    d[0] = 0.0;
    e[0] = 0.0;

    // Accumulate the transformation matrix.
    for i in 0..n {
        let m = i as isize - 1;
        if d[i] != 0.0 {
            for j in 0..=m {
                let mut g = 0.0;
                for k in 0..=m {
                    g += a[i * n + k as usize] * a[k as usize * n + j as usize];
                }
                for k in 0..=m {
                    a[k as usize * n + j as usize] -= g * a[k as usize * n + i];
                }
            }
        }
        d[i] = a[i * n + i];
        a[i * n + i] = 1.0;
        for j in 0..=m {
            a[j as usize * n + i] = 0.0;
            a[i * n + j as usize] = 0.0;
        }
    }
}

/// Implicit QL algorithm for a tridiagonal matrix.
fn eigen_tridag_ql_implicit(d: &mut [f64], e: &mut [f64], n: usize, z: &mut [f64]) -> i32 {
    let mut status = 0;

    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for j in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = j;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() + dd == dd {
                    break;
                }
                m += 1;
            }

            if m != j {
                if iter == 30 {
                    status = -1;
                    break;
                }
                iter += 1;

                let mut g = (d[j + 1] - d[j]) / (2.0 * e[j]);
                let mut r = if g.abs() > 1.0 {
                    g.abs() * (1.0 + 1.0 / (g * g)).sqrt()
                } else {
                    (1.0 + g * g).sqrt()
                };

                let denominator = g + sign(r, g);
                g = d[m] - d[j] + e[j] / denominator;

                let mut s = 1.0;
                let mut c = 1.0;
                let mut p = 0.0;
                let mut i = m as isize - 1;

                while i >= j as isize {
                    let index = i as usize;
                    let f = s * e[index];
                    let b = c * e[index];

                    let abs_f = f.abs();
                    let abs_g = g.abs();
                    r = if abs_f > abs_g {
                        let ratio = abs_g / abs_f;
                        abs_f * (1.0 + ratio * ratio).sqrt()
                    } else if abs_g == 0.0 {
                        0.0
                    } else {
                        let ratio = abs_f / abs_g;
                        abs_g * (1.0 + ratio * ratio).sqrt()
                    };

                    e[index + 1] = r;
                    if r == 0.0 {
                        d[index + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }

                    s = f / r;
                    c = g / r;
                    g = d[index + 1] - p;
                    r = (d[index] - g) * s + 2.0 * c * b;
                    let new_p = s * r;
                    d[index + 1] = g + new_p;
                    p = new_p;
                    g = c * r - b;

                    for k in 0..n {
                        let f2 = z[k * n + index + 1];
                        z[k * n + index + 1] = s * z[k * n + index] + c * f2;
                        z[k * n + index] = c * z[k * n + index] - s * f2;
                    }

                    i -= 1;
                }

                if r == 0.0 && i >= j as isize {
                    continue;
                }

                d[j] -= p;
                e[j] = g;
                e[m] = 0.0;
            }

            if m == j {
                break;
            }
        }
    }

    status
}

/// Sort eigenvalues (and corresponding eigenvectors) in descending order.
fn eigen_sort(d: &mut [f64], u: &mut [f64], n: usize) {
    for i in 0..n.saturating_sub(1) {
        let mut k = i;
        let mut p = d[k];
        for (j, value) in d[..n].iter().enumerate().skip(i + 1) {
            if *value >= p {
                p = *value;
                k = j;
            }
        }
        if k != i {
            d[k] = d[i];
            d[i] = p;
            for j in 0..n {
                u.swap(j * n + i, j * n + k);
            }
        }
    }
}

/// Eigen-decomposition of the reversible codon rate matrix Q.
///
/// This mirrors `GY94::eigenQREV`, including the separate branch used when some codon
/// frequencies are (near) zero.
pub(super) fn eigen_q_rev(
    q: &[f64],
    pi: &[f64],
    n: usize,
    root: &mut [f64],
    u: &mut [f64],
    v: &mut [f64],
    sqrt_space: &mut [f64],
) -> i32 {
    const SMALL: f64 = 1e-6;

    let mut nnew = 0usize;
    for value in pi.iter().take(n) {
        if *value > SMALL {
            sqrt_space[nnew] = value.sqrt();
            nnew += 1;
        }
    }

    if nnew == n {
        for i in 0..n {
            u[i * n + i] = q[i * n + i];
            for j in 0..i {
                let value = q[i * n + j] * sqrt_space[i] / sqrt_space[j];
                u[i * n + j] = value;
                u[j * n + i] = value;
            }
        }

        let status = eigen_real_sym(u, n, root, v);

        for i in 0..n {
            for j in 0..n {
                v[i * n + j] = u[j * n + i] * sqrt_space[j];
            }
        }
        for i in 0..n {
            for j in 0..n {
                u[i * n + j] /= sqrt_space[i];
            }
        }

        status
    } else {
        let mut inew = 0usize;
        for i in 0..n {
            if pi[i] > SMALL {
                let mut jnew = 0usize;
                for j in 0..i {
                    if pi[j] > SMALL {
                        let value = q[i * n + j] * sqrt_space[inew] / sqrt_space[jnew];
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

        // Expand the eigenvalues back to the full dimension.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] > SMALL {
                root[i] = root[inew as usize];
                inew -= 1;
            } else {
                root[i] = 0.0;
            }
        }

        // Expand the right eigenvectors.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] > SMALL {
                let mut jnew = nnew as isize - 1;
                for j in (0..n).rev() {
                    if pi[j] > SMALL {
                        v[i * n + j] =
                            u[jnew as usize * nnew + inew as usize] * sqrt_space[jnew as usize];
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

        // Expand the left eigenvectors.
        let mut inew = nnew as isize - 1;
        for i in (0..n).rev() {
            if pi[i] > SMALL {
                let mut jnew = nnew as isize - 1;
                for j in (0..n).rev() {
                    if pi[j] > SMALL {
                        u[i * n + j] =
                            u[inew as usize * nnew + jnew as usize] / sqrt_space[inew as usize];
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

#[cfg(test)]
mod tests {
    use super::eigen_sort;

    #[test]
    fn eigen_sort_ignores_entries_beyond_n() {
        // The root buffers are larger than the number of active codon states; the
        // sort must only consider the first `n` entries.
        let mut d = [1.0, 3.0, 2.0, 100.0, 50.0];
        let mut u = [0.0; 9];
        for index in 0..3 {
            u[index * 3 + index] = 1.0;
        }

        eigen_sort(&mut d, &mut u, 3);

        assert_eq!(&d[..3], &[3.0, 2.0, 1.0]);
        assert_eq!(d[3], 100.0);
        assert_eq!(d[4], 50.0);
        // After sorting, the eigenvector columns of `u` follow the new order
        // (original columns 1, 2, 0 for this input).
        assert_eq!(&u[0..3], &[0.0, 0.0, 1.0]);
        assert_eq!(&u[3..6], &[1.0, 0.0, 0.0]);
        assert_eq!(&u[6..9], &[0.0, 1.0, 0.0]);
    }
}
