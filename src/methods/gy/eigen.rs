//! Reversible codon rate-matrix eigendecomposition for GY.
//!
//! The low-level Householder/QL routines are shared with YN in [`crate::eigen`].

use crate::eigen::eigen_real_sym;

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
