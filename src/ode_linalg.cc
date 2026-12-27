//! \file ode_linalg.cc

#include "ode_linalg.h"

#if defined(__GNUC__) || defined(__clang__)
#define ODE_RESTRICT __restrict__
#elif defined(_MSC_VER)
#define ODE_RESTRICT __restrict
#else
#define ODE_RESTRICT
#endif

namespace ode {

namespace {

inline void axpy_sub_row(double * ODE_RESTRICT dst,
                         const double * ODE_RESTRICT src,
                         int k_start, int k_end, double factor) {
    for (int k = k_start; k < k_end; k++) {
        dst[k] -= factor * src[k];
    }
}

inline void swap_rows(double * ODE_RESTRICT a, double * ODE_RESTRICT b, int n) {
    for (int j = 0; j < n; j++) {
        double td = a[j];
        a[j] = b[j];
        b[j] = td;
    }
}

inline void sub_2rows_4u(double * ODE_RESTRICT r0,
                         double * ODE_RESTRICT r1,
                         const double * ODE_RESTRICT u0,
                         const double * ODE_RESTRICT u1,
                         const double * ODE_RESTRICT u2,
                         const double * ODE_RESTRICT u3,
                         double l00, double l01, double l02, double l03,
                         double l10, double l11, double l12, double l13,
                         int k_start, int n) {
    for (int k = k_start; k < n; k++) {
        const double uk0 = u0[k];
        const double uk1 = u1[k];
        const double uk2 = u2[k];
        const double uk3 = u3[k];
        r0[k] -= (l00 * uk0 + l01 * uk1) + (l02 * uk2 + l03 * uk3);
        r1[k] -= (l10 * uk0 + l11 * uk1) + (l12 * uk2 + l13 * uk3);
    }
}

inline void sub_1row_4u(double * ODE_RESTRICT r0,
                        const double * ODE_RESTRICT u0,
                        const double * ODE_RESTRICT u1,
                        const double * ODE_RESTRICT u2,
                        const double * ODE_RESTRICT u3,
                        double l0, double l1, double l2, double l3,
                        int k_start, int n) {
    for (int k = k_start; k < n; k++) {
        r0[k] -= (l0 * u0[k] + l1 * u1[k]) + (l2 * u2[k] + l3 * u3[k]);
    }
}

inline void sub_2rows_1u(double * ODE_RESTRICT r0,
                         double * ODE_RESTRICT r1,
                         const double * ODE_RESTRICT u0,
                         double l0, double l1,
                         int k_start, int k_end) {
    for (int k = k_start; k < k_end; k++) {
        const double uk = u0[k];
        r0[k] -= l0 * uk;
        r1[k] -= l1 * uk;
    }
}

inline void lu_unblocked(double **A, int n, int *p) {
    for (int i = 0; i < n; i++) {
        double m = 0.0;
        int idx = i;
        for (int j = i; j < n; j++) {
            double td = fabs(A[j][i]);
            if (td > m) {
                m = td;
                idx = j;
            }
        }
        if (!(m > 0.0)) {
            printf("\nLINALG FAILURE: the matrix is singular\n\n");
            exit(EXIT_FAILURE);
        }
        double *row_i = A[i];
        if (idx != i) {
            swap_rows(row_i, A[idx], n);
            int ti = p[i];
            p[i] = p[idx];
            p[idx] = ti;
        }
        const double inv_piv = 1.0 / row_i[i];
        const int k_start = i + 1;
        if (n <= 8) {
            for (int j = i + 1; j < n; j++) {
                double *r0 = A[j];
                const double f0 = r0[i] * inv_piv;
                r0[i] = f0;
                axpy_sub_row(r0, row_i, k_start, n, f0);
            }
        } else {
            int j = i + 1;
            for (; j + 1 < n; j += 2) {
                double *r0 = A[j];
                double *r1 = A[j + 1];
                const double f0 = r0[i] * inv_piv;
                const double f1 = r1[i] * inv_piv;
                r0[i] = f0;
                r1[i] = f1;
                if (f0 != 0.0 && f1 != 0.0) {
                    sub_2rows_1u(r0, r1, row_i, f0, f1, k_start, n);
                } else if (f0 != 0.0) {
                    axpy_sub_row(r0, row_i, k_start, n, f0);
                } else if (f1 != 0.0) {
                    axpy_sub_row(r1, row_i, k_start, n, f1);
                }
            }
            if (j < n) {
                double *r0 = A[j];
                const double f0 = r0[i] * inv_piv;
                r0[i] = f0;
                if (f0 != 0.0) {
                    axpy_sub_row(r0, row_i, k_start, n, f0);
                }
            }
        }
    }
}

} // namespace

void ode_crout_forw_sub (double **L, double *b, int *p, int n, double *out) {

    if (n <= 0) return;
    double prev0 = b[p[0]]; //the permutation is handled here
    out[0] = prev0;
    if (n == 1) return;
    double prev1 = b[p[1]] - L[1][0] * prev0;
    out[1] = prev1;
    if (n == 2) return;

    int i = 2;
    for (; i + 1 < n; i += 2) {
        const double bi0 = b[p[i]];
        const double bi1 = b[p[i + 1]];
        const double * ODE_RESTRICT r0 = L[i];
        const double * ODE_RESTRICT r1 = L[i + 1];
        double s0a = 0.0, s0b = 0.0;
        double s1a = 0.0, s1b = 0.0;
        const int j_end = i - 2;
        for (int j = 0; j < j_end; j += 2) {
            const double x0 = out[j];
            const double x1 = out[j + 1];
            s0a += r0[j]     * x0;
            s0b += r0[j + 1] * x1;
            s1a += r1[j]     * x0;
            s1b += r1[j + 1] * x1;
        }
        //element on the diagonal is 1 for crout LU decomposed matrices
        const double s0 = (s0a + s0b) + (r0[j_end] * prev0 + r0[j_end + 1] * prev1);
        const double s1 = (s1a + s1b) + (r1[j_end] * prev0 + r1[j_end + 1] * prev1);
        const double y0 = bi0 - s0;
        const double y1 = bi1 - (s1 + r1[i] * y0);
        out[i]     = y0;
        out[i + 1] = y1;
        prev0 = y0;
        prev1 = y1;
    }
    if (i < n) {
        const double bi0 = b[p[i]];
        const double * ODE_RESTRICT r0 = L[i];
        double s0 = 0.0, s1 = 0.0;
        const int j_end = i - 2;
        for (int j = 0; j < j_end; j += 2) {
            s0 += r0[j]     * out[j];
            s1 += r0[j + 1] * out[j + 1];
        }
        out[i] = bi0 - ((s0 + s1) + (r0[j_end] * prev0 + r0[j_end + 1] * prev1));
    }
}

void ode_back_sub (double **U, double *b, int n, double *out) {

    if (n <= 0) return;
    double prev0 = b[n - 1] / U[n - 1][n - 1];
    out[n - 1] = prev0;
    if (n == 1) return;
    double prev1 = (b[n - 2] - U[n - 2][n - 1] * prev0) / U[n - 2][n - 2];
    out[n - 2] = prev1;
    if (n == 2) return;

    int i = n - 3;
    for (; i >= 1; i -= 2) {
        const double bi0 = b[i];
        const double bi1 = b[i - 1];
        const double * ODE_RESTRICT r0 = U[i];
        const double * ODE_RESTRICT r1 = U[i - 1];
        double s0a = 0.0, s0b = 0.0;
        double s1a = 0.0, s1b = 0.0;
        for (int j = i + 3; j < n; j += 2) {
            const double x0 = out[j];
            const double x1 = out[j + 1];
            s0a += r0[j]     * x0;
            s0b += r0[j + 1] * x1;
            s1a += r1[j]     * x0;
            s1b += r1[j + 1] * x1;
        }
        const double s0 = (s0a + s0b) + (r0[i + 1] * prev1 + r0[i + 2] * prev0);
        const double s1 = (s1a + s1b) + (r1[i + 1] * prev1 + r1[i + 2] * prev0);
        const double y0 = (bi0 - s0) / r0[i];
        const double y1 = (bi1 - (s1 + r1[i] * y0)) / r1[i - 1];
        out[i]     = y0;
        out[i - 1] = y1;
        prev0 = y0;
        prev1 = y1;
    }
    if (i == 0) {
        const double bi0 = b[0];
        const double * ODE_RESTRICT r0 = U[0];
        double s0 = 0.0, s1 = 0.0;
        for (int j = 3; j < n; j += 2) {
            s0 += r0[j]     * out[j];
            s1 += r0[j + 1] * out[j + 1];
        }
        const double sum = (s0 + s1) + (r0[1] * prev1 + r0[2] * prev0);
        out[0] = (bi0 - sum) / r0[0];
    }
}

void ode_crout_LU (double **A, int n, int *p) {

    //initialize the permutation array
    for (int i = 0; i < n; i++) p[i] = i;

    if (n <= 16) {
        lu_unblocked(A, n, p);
        return;
    }

    const int NB = 16;

    //blocked right-looking LU factorization with partial pivoting
    for (int i0 = 0; i0 < n; i0 += NB) {
        const int i_end = (i0 + NB < n) ? (i0 + NB) : n;

        //factor panel columns [i0, i_end)
        for (int i = i0; i < i_end; i++) {
            //find the largest element in the column beneath A[i][i]
            double m = 0.0;
            int idx = i;
            for (int j = i; j < n; j++) {
                double td = fabs(A[j][i]);
                if (td > m) {
                    m = td;
                    idx = j;
                }
            }
            //if all elements are zero, the matrix is singular
            if (!(m > 0.0)) {
                printf("\nLINALG FAILURE: the matrix is singular\n\n");
                exit(EXIT_FAILURE);
            }
            double *row_i = A[i];
            //if the largest element isn't on the diagonal, pivot
            if (idx != i) {
                swap_rows(row_i, A[idx], n);
                int ti = p[i];
                p[i] = p[idx];
                p[idx] = ti;
            }
            //scale column below diagonal and update remaining columns in panel
            const double inv_piv = 1.0 / row_i[i];
            const int k_start = i + 1;
            if (k_start < i_end) {
                int j = i + 1;
                for (; j + 1 < n; j += 2) {
                    double *r0 = A[j];
                    double *r1 = A[j + 1];
                    const double f0 = r0[i] * inv_piv;
                    const double f1 = r1[i] * inv_piv;
                    r0[i] = f0;
                    r1[i] = f1;
                    if (f0 != 0.0 && f1 != 0.0) {
                        sub_2rows_1u(r0, r1, row_i, f0, f1, k_start, i_end);
                    } else if (f0 != 0.0) {
                        axpy_sub_row(r0, row_i, k_start, i_end, f0);
                    } else if (f1 != 0.0) {
                        axpy_sub_row(r1, row_i, k_start, i_end, f1);
                    }
                }
                if (j < n) {
                    double *r0 = A[j];
                    const double f0 = r0[i] * inv_piv;
                    r0[i] = f0;
                    if (f0 != 0.0) {
                        axpy_sub_row(r0, row_i, k_start, i_end, f0);
                    }
                }
            } else {
                for (int j = i + 1; j < n; j++) {
                    A[j][i] *= inv_piv;
                }
            }
        }

        if (i_end >= n) break;

        //update upper panel rows [i0, i_end) for columns [i_end, n)
        for (int i = i0 + 1; i < i_end; i++) {
            double *row_i = A[i];
            int r = i0;
            for (; r + 3 < i; r += 4) {
                const double l0 = row_i[r];
                const double l1 = row_i[r + 1];
                const double l2 = row_i[r + 2];
                const double l3 = row_i[r + 3];
                if (l0 != 0.0 || l1 != 0.0 || l2 != 0.0 || l3 != 0.0) {
                    sub_1row_4u(row_i, A[r], A[r + 1], A[r + 2], A[r + 3],
                                l0, l1, l2, l3, i_end, n);
                }
            }
            for (; r < i; r++) {
                const double factor = row_i[r];
                if (factor != 0.0) {
                    axpy_sub_row(row_i, A[r], i_end, n, factor);
                }
            }
        }

        //update trailing submatrix A[i_end..n)[i_end..n) -= L[i_end..n)[i0..i_end) * U[i0..i_end)[i_end..n)
        //keep 2 destination rows in L1 across all panel columns [i0, i_end)
        int j = i_end;
        for (; j + 1 < n; j += 2) {
            double *r0 = A[j];
            double *r1 = A[j + 1];
            int r = i0;
            for (; r + 3 < i_end; r += 4) {
                const double l00 = r0[r], l01 = r0[r + 1], l02 = r0[r + 2], l03 = r0[r + 3];
                const double l10 = r1[r], l11 = r1[r + 1], l12 = r1[r + 2], l13 = r1[r + 3];
                const bool nz0 = (l00 != 0.0 || l01 != 0.0 || l02 != 0.0 || l03 != 0.0);
                const bool nz1 = (l10 != 0.0 || l11 != 0.0 || l12 != 0.0 || l13 != 0.0);
                if (nz0 && nz1) {
                    sub_2rows_4u(r0, r1, A[r], A[r + 1], A[r + 2], A[r + 3],
                                 l00, l01, l02, l03,
                                 l10, l11, l12, l13,
                                 i_end, n);
                } else if (nz0) {
                    sub_1row_4u(r0, A[r], A[r + 1], A[r + 2], A[r + 3],
                                l00, l01, l02, l03, i_end, n);
                } else if (nz1) {
                    sub_1row_4u(r1, A[r], A[r + 1], A[r + 2], A[r + 3],
                                l10, l11, l12, l13, i_end, n);
                }
            }
            for (; r < i_end; r++) {
                const double l0 = r0[r];
                const double l1 = r1[r];
                if (l0 != 0.0 && l1 != 0.0) {
                    sub_2rows_1u(r0, r1, A[r], l0, l1, i_end, n);
                } else if (l0 != 0.0) {
                    axpy_sub_row(r0, A[r], i_end, n, l0);
                } else if (l1 != 0.0) {
                    axpy_sub_row(r1, A[r], i_end, n, l1);
                }
            }
        }
        if (j < n) {
            double *r0 = A[j];
            int r = i0;
            for (; r + 3 < i_end; r += 4) {
                const double l00 = r0[r], l01 = r0[r + 1], l02 = r0[r + 2], l03 = r0[r + 3];
                if (l00 != 0.0 || l01 != 0.0 || l02 != 0.0 || l03 != 0.0) {
                    sub_1row_4u(r0, A[r], A[r + 1], A[r + 2], A[r + 3],
                                l00, l01, l02, l03, i_end, n);
                }
            }
            for (; r < i_end; r++) {
                const double l0 = r0[r];
                if (l0 != 0.0) {
                    axpy_sub_row(r0, A[r], i_end, n, l0);
                }
            }
        }
    }
}

void ode_solve_LU (double **LU, int *p, double *b, int n, double *out) {

    //run forward substitution, handling the permutation along the way
    ode_crout_forw_sub(LU, b, p, n, out);
    //run backward substitution, overwriting "out" along the way
    ode_back_sub(LU, out, n, out); //solution is now in "out"
}

void ode_solve_A (double **A, double *b, int n, double *out) {

    //use stack storage for small/medium systems to avoid heap churn
    int p_stack[64];
    int *p = (n <= 64) ? p_stack : new int[n];
    //decompose the matrix
    ode_crout_LU(A, n, p);
    //run forward substitution, handling the permutation along the way
    ode_crout_forw_sub(A, b, p, n, out);
    //run backward substitution, overwriting "out" along the way
    ode_back_sub(A, out, n, out); //solution is now in "out"
    //clear p if heap-allocated
    if (p != p_stack) delete [] p;
}

void ode_solve_tridiag (double **T, double *r, double *temp, int n, double *out) {

    if (n <= 0) return;
    //set pointers to each row of values representing the diagonals
    const double *a = T[2];
    const double *b = T[1];
    const double *c = T[0] + 1;
    //decomposition and forward substitution keeping z and x_prev in registers
    double z = b[0];
    double x_prev = r[0] / z;
    out[0] = x_prev;
    for (int i = 1; i < n; i++) {
        const double ai = a[i - 1];
        const double t = c[i - 1] / z;
        temp[i] = t;
        z = b[i] - ai * t;
        x_prev = (r[i] - ai * x_prev) / z;
        out[i] = x_prev;
    }
    //backward substitution keeping x_next in a register
    double x_next = x_prev;
    for (int i = n - 2; i >= 0; i--) {
        x_next = out[i] - temp[i + 1] * x_next;
        out[i] = x_next;
    }
}

} // namespace ode
