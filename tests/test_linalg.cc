#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "ode_linalg.h"
#include "test_systems.h"

using namespace ode;

namespace {

// Deterministic xorshift64 PRNG for repeatable matrices
struct Rng {
    unsigned long long state;
    explicit Rng(unsigned long long seed) : state(seed) {}
    double next_signed() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return static_cast<double>((state >> 11) & 0xFFFFFFFFULL) /
               static_cast<double>(0x80000000ULL) - 1.0;
    }
};

// Unoptimized reference Crout LU and solve for parity checks
void ref_crout_LU(double **A, int n, int *p) {
    for (int i = 0; i < n; i++) p[i] = i;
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
        if (idx != i) {
            for (int j = 0; j < n; j++) {
                double td = A[i][j];
                A[i][j] = A[idx][j];
                A[idx][j] = td;
            }
            int ti = p[i];
            p[i] = p[idx];
            p[idx] = ti;
        }
        for (int j = i + 1; j < n; j++) A[j][i] /= A[i][i];
        for (int j = i + 1; j < n; j++)
            for (int k = i + 1; k < n; k++)
                A[j][k] -= A[j][i] * A[i][k];
    }
}

void ref_solve_LU(double **LU, int *p, double *b, int n, double *out) {
    for (int i = 0; i < n; i++) {
        out[i] = b[p[i]];
        for (int j = 0; j < i; j++) out[i] -= LU[i][j] * out[j];
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++) out[i] -= LU[i][j] * out[j];
        out[i] /= LU[i][i];
    }
}

void ref_solve_tridiag(double **T, double *r, double *temp, int n, double *out) {
    double *a = T[2];
    double *b = T[1];
    double *c = T[0] + 1;
    double z = b[0];
    out[0] = r[0] / z;
    for (int i = 1; i < n; i++) {
        temp[i] = c[i - 1] / z;
        z = b[i] - a[i - 1] * temp[i];
        out[i] = (r[i] - a[i - 1] * out[i - 1]) / z;
    }
    for (int i = n - 2; i >= 0; i--) out[i] -= temp[i + 1] * out[i + 1];
}

void check_cond(bool ok, const char *msg) {
    if (!ok) {
        fprintf(stderr, "TEST_LINALG FAILURE: %s\n", msg);
        exit(EXIT_FAILURE);
    }
}

void verify_lu_case(int n, bool banded, unsigned long long seed) {
    Rng rng(seed);
    double **A0 = new double*[n];
    double **A_opt = new double*[n];
    double **A_ref = new double*[n];
    double **A_one = new double*[n];
    for (int i = 0; i < n; i++) {
        A0[i] = new double[n];
        A_opt[i] = new double[n];
        A_ref[i] = new double[n];
        A_one[i] = new double[n];
    }
    double *b = new double[n];
    double *x_opt = new double[n];
    double *x_ref = new double[n];
    double *x_one = new double[n];
    double *y_forw = new double[n];
    double *x_sep = new double[n];
    int *p_opt = new int[n];
    int *p_ref = new int[n];
    bool *seen = new bool[n];

    for (int i = 0; i < n; i++) {
        b[i] = rng.next_signed();
        for (int j = 0; j < n; j++) {
            if (banded) {
                A0[i][j] = (abs(i - j) <= 2) ? rng.next_signed() : 0.0;
            } else {
                A0[i][j] = rng.next_signed();
            }
        }
        if (banded) {
            A0[i][i] = (i % 2 == 0 ? 3.5 : -3.5) + 0.25 * rng.next_signed();
            if (i + 1 < n) A0[i][i + 1] += 2.0; // induce occasional pivoting
        } else {
            // Put dominant entry off-diagonal to force partial pivoting
            int piv_col = (i + (n > 1 ? 1 : 0)) % n;
            A0[i][i] = (n > 2 && i % 3 == 0) ? 0.0 : A0[i][i];
            A0[i][piv_col] += (i % 2 == 0 ? 4.0 : -4.0);
        }
        memcpy(A_opt[i], A0[i], static_cast<size_t>(n) * sizeof(double));
        memcpy(A_ref[i], A0[i], static_cast<size_t>(n) * sizeof(double));
        memcpy(A_one[i], A0[i], static_cast<size_t>(n) * sizeof(double));
    }

    ode_crout_LU(A_opt, n, p_opt);
    ref_crout_LU(A_ref, n, p_ref);

    // Check permutation validity and exact pivot parity
    for (int i = 0; i < n; i++) seen[i] = false;
    for (int i = 0; i < n; i++) {
        check_cond(p_opt[i] >= 0 && p_opt[i] < n, "pivot index out of bounds");
        check_cond(!seen[p_opt[i]], "duplicate pivot index");
        seen[p_opt[i]] = true;
        check_cond(p_opt[i] == p_ref[i], "pivot permutation mismatch vs reference");
    }

    // Check P*A = L*U factorization residual
    double norm_A = 0.0;
    for (int i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < n; j++) row_sum += fabs(A0[i][j]);
        if (row_sum > norm_A) norm_A = row_sum;
    }
    double max_lu_err = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double prod = 0.0;
            int k_end = (i < j) ? i : j;
            for (int k = 0; k < k_end; k++) prod += A_opt[i][k] * A_opt[k][j];
            if (i <= j) prod += A_opt[i][j];
            else prod += A_opt[i][j] * A_opt[j][j];
            double err = fabs(prod - A0[p_opt[i]][j]);
            if (err > max_lu_err) max_lu_err = err;
        }
    }
    check_cond(max_lu_err <= 1e-11 * (1.0 + norm_A), "P*A != L*U residual too large");

    // Check ode_solve_LU, separate forw_sub/back_sub, and ode_solve_A
    ode_solve_LU(A_opt, p_opt, b, n, x_opt);
    ref_solve_LU(A_ref, p_ref, b, n, x_ref);
    ode_crout_forw_sub(A_opt, b, p_opt, n, y_forw);
    ode_back_sub(A_opt, y_forw, n, x_sep);
    ode_solve_A(A_one, b, n, x_one);

    double norm_x = 0.0, norm_b = 0.0, max_res = 0.0, max_diff = 0.0;
    for (int i = 0; i < n; i++) {
        if (fabs(x_opt[i]) > norm_x) norm_x = fabs(x_opt[i]);
        if (fabs(b[i]) > norm_b) norm_b = fabs(b[i]);
        double ax = 0.0;
        for (int j = 0; j < n; j++) ax += A0[i][j] * x_opt[j];
        double res = fabs(ax - b[i]);
        if (res > max_res) max_res = res;
        double d1 = fabs(x_opt[i] - x_ref[i]);
        double d2 = fabs(x_sep[i] - x_opt[i]);
        double d3 = fabs(x_one[i] - x_opt[i]);
        if (d1 > max_diff) max_diff = d1;
        if (d2 > max_diff) max_diff = d2;
        if (d3 > max_diff) max_diff = d3;
    }
    const double scale = 1.0 + norm_A * norm_x + norm_b;
    check_cond(max_res <= 1e-11 * scale, "LU solve residual ||Ax - b||_inf too large");
    check_cond(max_diff <= 1e-11 * (1.0 + norm_x), "LU solve parity mismatch vs reference");

    for (int i = 0; i < n; i++) {
        delete [] A0[i];
        delete [] A_opt[i];
        delete [] A_ref[i];
        delete [] A_one[i];
    }
    delete [] A0;
    delete [] A_opt;
    delete [] A_ref;
    delete [] A_one;
    delete [] b;
    delete [] x_opt;
    delete [] x_ref;
    delete [] x_one;
    delete [] y_forw;
    delete [] x_sep;
    delete [] p_opt;
    delete [] p_ref;
    delete [] seen;
}

void verify_tridiag_case(int n, unsigned long long seed) {
    Rng rng(seed);
    double **T = new double*[3];
    for (int i = 0; i < 3; i++) T[i] = new double[n];
    double *r = new double[n];
    double *r_copy = new double[n];
    double *temp_opt = new double[n];
    double *temp_ref = new double[n];
    double *x_opt = new double[n];
    double *x_ref = new double[n];

    T[0][0] = NAN;
    T[2][n - 1] = NAN;
    for (int i = 0; i < n; i++) {
        T[1][i] = (i % 2 == 0 ? 4.5 : -4.5) + 0.3 * rng.next_signed();
        if (i + 1 < n) {
            T[0][i + 1] = 1.2 * rng.next_signed();
            T[2][i] = 1.2 * rng.next_signed();
        }
        r[i] = rng.next_signed();
        r_copy[i] = r[i];
    }

    ode_solve_tridiag(T, r, temp_opt, n, x_opt);
    ref_solve_tridiag(T, r, temp_ref, n, x_ref);
    // Also verify in-place r == out
    ode_solve_tridiag(T, r_copy, temp_opt, n, r_copy);

    double max_res = 0.0, max_diff = 0.0, norm_x = 0.0;
    for (int i = 0; i < n; i++) {
        if (fabs(x_opt[i]) > norm_x) norm_x = fabs(x_opt[i]);
        double tx = T[1][i] * x_opt[i];
        if (i > 0) tx += T[2][i - 1] * x_opt[i - 1];
        if (i + 1 < n) tx += T[0][i + 1] * x_opt[i + 1];
        double res = fabs(tx - r[i]);
        if (res > max_res) max_res = res;
        double d1 = fabs(x_opt[i] - x_ref[i]);
        double d2 = fabs(r_copy[i] - x_opt[i]);
        if (d1 > max_diff) max_diff = d1;
        if (d2 > max_diff) max_diff = d2;
    }
    check_cond(max_res <= 1e-12 * (1.0 + norm_x), "tridiag residual too large");
    check_cond(max_diff <= 1e-12 * (1.0 + norm_x), "tridiag parity mismatch vs reference");

    for (int i = 0; i < 3; i++) delete [] T[i];
    delete [] T;
    delete [] r;
    delete [] r_copy;
    delete [] temp_opt;
    delete [] temp_ref;
    delete [] x_opt;
    delete [] x_ref;
}

// Stiff coupled linear system y'(t) = M y(t) with known exact eigenvalues for implicit solver test
template <class Integrator>
class StiffCoupledLinear : public Integrator {
public:
    int neq;
    double *lambda;
    // M = Q * diag(-lambda) * Q^T using Householder reflection Q = I - 2 v v^T
    double *v;
    double **M;

    explicit StiffCoupledLinear(int n) : Integrator(static_cast<unsigned long>(n)), neq(n) {
        this->set_quiet(true);
        lambda = new double[n];
        v = new double[n];
        M = new double*[n];
        double v2 = 0.0;
        for (int i = 0; i < n; i++) {
            lambda[i] = 0.5 + 100.0 * static_cast<double>(i) / static_cast<double>(n);
            v[i] = (i % 2 == 0 ? 1.0 : -0.7) / (1.0 + 0.1 * static_cast<double>(i));
            v2 += v[i] * v[i];
            M[i] = new double[n];
        }
        double inv_norm = 1.0 / sqrt(v2);
        for (int i = 0; i < n; i++) v[i] *= inv_norm;

        // Build M = Q * diag(-lambda) * Q^T and set y(0) = Q * e_all (all ones in eigenbasis)
        for (int i = 0; i < n; i++) {
            double y0 = 0.0;
            for (int j = 0; j < n; j++) {
                double q_ij = ((i == j) ? 1.0 : 0.0) - 2.0 * v[i] * v[j];
                y0 += q_ij;
                double mij = 0.0;
                for (int k = 0; k < n; k++) {
                    double q_ik = ((i == k) ? 1.0 : 0.0) - 2.0 * v[i] * v[k];
                    double q_jk = ((j == k) ? 1.0 : 0.0) - 2.0 * v[j] * v[k];
                    mij += q_ik * (-lambda[k]) * q_jk;
                }
                M[i][j] = mij;
            }
            this->set_sol(static_cast<unsigned long>(i), y0);
        }
    }

    ~StiffCoupledLinear() {
        for (int i = 0; i < neq; i++) delete [] M[i];
        delete [] M;
        delete [] v;
        delete [] lambda;
    }

    void ode_fun(double *solin, double *fout) override {
        for (int i = 0; i < neq; i++) {
            double s = 0.0;
            for (int j = 0; j < neq; j++) s += M[i][j] * solin[j];
            fout[i] = s;
        }
    }

    void ode_jac(double *solin, double **Jout) override {
        (void)solin;
        for (int i = 0; i < neq; i++) {
            memcpy(Jout[i], M[i], static_cast<size_t>(neq) * sizeof(double));
        }
    }

    double max_exact_error(double t) {
        double max_err = 0.0;
        for (int i = 0; i < neq; i++) {
            double exact = 0.0;
            for (int k = 0; k < neq; k++) {
                double q_ik = ((i == k) ? 1.0 : 0.0) - 2.0 * v[i] * v[k];
                exact += q_ik * exp(-lambda[k] * t);
            }
            double err = fabs(this->get_sol(static_cast<unsigned long>(i)) - exact);
            if (err > max_err) max_err = err;
        }
        return max_err;
    }
};

void verify_stiff_solvers() {
    const double tint = 1.0;

    // OdeSDIRK43 (neq = 24, exercises blocked LU + triangular solves inside Newton)
    StiffCoupledLinear<OdeSDIRK43> sdirk(24);
    sdirk.set_tol(1e-7);
    sdirk.solve_adaptive(tint, 0.01);
    check_cond(sdirk.max_exact_error(tint) < 1e-5, "StiffCoupledLinear<OdeSDIRK43> accuracy failure");

    // OdeGRK4A (neq = 24, exercises Rosenbrock prep_jac + ode_crout_LU + ode_solve_LU)
    StiffCoupledLinear<OdeGRK4A> grk(24);
    grk.set_tol(1e-7);
    grk.solve_adaptive(tint, 0.01);
    check_cond(grk.max_exact_error(tint) < 1e-5, "StiffCoupledLinear<OdeGRK4A> accuracy failure");

    // OdeRadauIIA5 (neq = 16 -> 48x48 Newton system, exercises blocked LU + Newton)
    StiffCoupledLinear<OdeRadauIIA5> radau(16);
    radau.solve_fixed(tint, 0.02);
    check_cond(radau.max_exact_error(tint) < 1e-6, "StiffCoupledLinear<OdeRadauIIA5> accuracy failure");
}

} // namespace

int main () {

    //size of system
    int n = 4;
    //matrices
    double **A = new double*[n];
    for (int i=0; i<n; i++) A[i] = new double[n];
    double **T = new double*[3];
    for (int i=0; i<3; i++) T[i] = new double[n];
    //permutation array
    int *p = new int[n];
    //right side
    double *b = new double[n];
    //temp array
    double *temp = new double[n];
    //solution
    double *x = new double[n];

    //set matrix values
    A[0][0] = 1.0;  A[0][1] = 2.0;  A[0][2] = 3.0; A[0][3] = 10;
    A[1][0] = 5.0;  A[1][1] = -2.;  A[1][2] = 6.0; A[1][3] = -10;
    A[2][0] = 7.0;  A[2][1] = 8.0;  A[2][2] = -1.; A[2][3] = 0.01;
    A[3][0] = 10.0;  A[3][1] = -4.;  A[3][2] = 12.; A[3][3] = -19;

    //fill tridiagonal matrix (before A is LU decomposed in-place)
    T[0][0] = NAN;
    for (int i=0; i<n-1; i++) T[0][i+1] = A[i][i+1];
    for (int i=0; i<n;   i++) T[1][i]   = A[i][i];
    for (int i=0; i<n-1; i++) T[2][i]   = A[i+1][i];
    T[2][n-1] = NAN;

    //set right hand side
    b[0] = 11.;
    b[1] = 2.0;
    b[2] = 3.0;
    b[3] = -2.;

    //print the input elements
    printf("A =\n");
    for (int i=0; i<n; i++) {
        for (int j=0; j<n-1; j++) {
            printf("%8g ", A[i][j]);
        }
        printf("%8g\n", A[i][n-1]);
    }
    printf("b =\n");
    for (int i=0; i<n; i++) {
        printf("%8g\n", b[i]);
    }

    //decompose the matrix in-place
    ode_crout_LU(A, n, p);

    //solve the system
    ode_solve_LU(A, p, b, n, x);

    //print the solution
    //should be [-22.47104762,  22.09780952,  16.42514286,  -6]
    printf("x =\n");
    for (int i=0; i<n; i++) {
        printf("%16g\n", x[i]);
    }
    const double expected_lu[4] = {-22.47104761904762, 22.097809523809524, 16.425142857142857, -6.0};
    for (int i=0; i<n; i++) {
        check_cond(fabs(x[i] - expected_lu[i]) < 1e-10, "4x4 LU solution mismatch");
    }

    //print tridiagonal version of the system
    printf("T =\n");
    for (int i=0; i<3; i++) {
        for (int j=0; j<n-1; j++) {
            printf("%8g ", T[i][j]);
        }
        printf("%8g\n", T[i][n-1]);
    }

    //solve
    ode_solve_tridiag(T, b, temp, n, x);

    //print the solution
    //should be [12.92215219,  -0.9610761 , -10.75548553,  -6.68767507]
    printf("x =\n");
    for (int i=0; i<n; i++) {
        printf("%16g\n", x[i]);
    }
    const double expected_tri[4] = {12.922152194211014, -0.9610760971055087, -10.75548552754435, -6.68767507002801};
    for (int i=0; i<n; i++) {
        check_cond(fabs(x[i] - expected_tri[i]) < 1e-10, "4x4 tridiagonal solution mismatch");
    }

    for (int i=0; i<n; i++) delete [] A[i];
    delete [] A;
    for (int i=0; i<3; i++) delete [] T[i];
    delete [] T;
    delete [] p;
    delete [] b;
    delete [] x;
    delete [] temp;

    // Parity and regression suite across small, medium, and large systems
    const int sizes[] = {1, 2, 3, 4, 5, 7, 8, 15, 16, 17, 31, 32, 64, 128};
    const int nsizes = static_cast<int>(sizeof(sizes) / sizeof(sizes[0]));
    for (int s = 0; s < nsizes; s++) {
        const int sz = sizes[s];
        verify_lu_case(sz, false, 0x9E3779B97F4A7C15ULL ^ static_cast<unsigned long long>(sz * 17));
        verify_lu_case(sz, true,  0xD1B54A32D192ED03ULL ^ static_cast<unsigned long long>(sz * 31));
        verify_tridiag_case(sz,   0x94D049BB133111EBULL ^ static_cast<unsigned long long>(sz * 47));
    }
    verify_stiff_solvers();
    printf("All linalg parity & regression checks passed (%d sizes dense/banded/tridiag + 3 stiff ODE solvers).\n", nsizes);

    return 0;
}
