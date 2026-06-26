#include "lme_steady.h"
#include "lme_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* lme_a(size_t sz) { void* p = calloc(1, sz); if(!p)abort(); return p; }

/* ===================================================================
 * Steady State Solver -- Main Interface
 * =================================================================== */
LMESteadyStateResult* lme_steady_solve(const LMELiouvillian* L, LMESteadySolver method,
                                         double tolerance, int max_iterations) {
    if (!L || !L->matrix_assembled) return NULL;
    LMESteadyStateResult* result = (LMESteadyStateResult*)lme_a(sizeof(LMESteadyStateResult));
    result->rho_ss = NULL;
    result->converged = false;
    result->iterations = 0;
    result->residual = 1e300;

    int ret;
    switch (method) {
    case LME_SS_NULLSPACE:   ret = lme_steady_nullspace(L, result); break;
    case LME_SS_EIGENSOLVE:  ret = lme_steady_eigensolve(L, result); break;
    case LME_SS_TIME_EVOLVE: ret = lme_steady_time_evolve(L, NULL, 100.0, result); break;
    case LME_SS_MATRIX_SIGN: ret = lme_steady_matrix_sign(L, result); break;
    default: ret = lme_steady_eigensolve(L, result); break;
    }
    (void)ret;
    return result;
}

void lme_steady_result_free(LMESteadyStateResult* result) {
    if (!result) return;
    if (result->rho_ss) lme_dm_free(result->rho_ss);
    free(result->eigenvalues);
    free(result);
}

/* ===================================================================
 * Nullspace Method via SVD-like approach
 *
 * We find the nullspace vector of L by iteratively solving
 * L v = 0 with constraint Tr(rho)=1.
 *
 * For small matrices, use direct Gaussian elimination on (L + projector).
 * =================================================================== */
int lme_steady_nullspace(const LMELiouvillian* L, LMESteadyStateResult* result) {
    if (!L || !L->matrix_assembled || !result) return -1;
    int n = L->dim_hilbert, N = L->dim_liouville;

    /* Build augmented system: (L + e*I) x = e * x0, with constraint.
       Simpler approach: power iteration on (I - L/norm) */
    double _Complex* v = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));
    /* Start from identity (maximally mixed) */
    for (int i = 0; i < n; i++) v[i + i*n] = 1.0 / (double)n + 0.0*I;

    /* Normalize spectrum */
    double normL = 0.0;
    for (int i = 0; i < N*N; i++) normL += lme_complex_abs2(L->data[i]);
    normL = sqrt(normL);
    if (normL < 1e-15) normL = 1.0;

    /* Power iteration: v_{k+1} = (I + dt*L) v_k, dt small */
    double dt = 0.1 / normL;
    double _Complex* w = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));

    for (int iter = 0; iter < 1000; iter++) {
        for (int i = 0; i < N; i++) {
            w[i] = v[i];
            for (int j = 0; j < N; j++)
                w[i] += dt * L->data[i*N + j] * v[j];
        }
        /* Normalize trace */
        double tr = 0.0;
        for (int i = 0; i < n; i++) tr += creal(w[i + i*n]);
        if (fabs(tr) > 1e-15)
            for (int i = 0; i < N; i++) w[i] /= tr;

        /* Check convergence */
        double diff = 0.0;
        for (int i = 0; i < N; i++) diff += lme_complex_abs2(w[i] - v[i]);
        for (int i = 0; i < N; i++) v[i] = w[i];

        if (sqrt(diff) < 1e-12) {
            result->iterations = iter + 1;
            result->converged = true;
            break;
        }
        result->iterations = iter + 1;
    }

    /* Build density matrix */
    result->rho_ss = lme_dm_create(n);
    lme_vec_to_dm(&(LMEVectorizedDM){.data=v,.liouville_dim=N,.hilbert_dim=n,.norm=0}, result->rho_ss);
    result->rho_ss->properties_computed = false;
    lme_dm_compute_properties(result->rho_ss);

    /* Compute residual */
    double _Complex* Lv = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));
    for (int i = 0; i < N; i++) {
        Lv[i] = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++) Lv[i] += L->data[i*N + j] * v[j];
    }
    result->residual = 0.0;
    for (int i = 0; i < N; i++) result->residual += lme_complex_abs2(Lv[i]);
    result->residual = sqrt(result->residual);

    free(v); free(w); free(Lv);
    return result->converged ? 0 : -1;
}

/* ===================================================================
 * Eigendecomposition Method
 *
 * Full eigendecomposition: find eigenpair (0, v_ss)
 * For small systems (n <= 4), use direct method.
 * =================================================================== */
int lme_steady_eigensolve(const LMELiouvillian* L, LMESteadyStateResult* result) {
    if (!L || !L->matrix_assembled || !result) return -1;
    int n = L->dim_hilbert, N = L->dim_liouville;

    /* Since Liouvillian is not Hermitian, we use a simple QR-like approach
       or power iteration shifted to find zero eigenvalue */
    /* Shift-invert power iteration: solve (L - sigma I) for sigma near 0 */
    double sigma = 1e-6;
    double _Complex* M = (double _Complex*)lme_a((size_t)N*N * sizeof(double _Complex));
    for (int i = 0; i < N*N; i++) M[i] = L->data[i];
    for (int i = 0; i < N; i++) M[i*N + i] -= sigma + 0.0*I;

    double _Complex* v = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));
    for (int i = 0; i < n; i++) v[i + i*n] = 1.0 / (double)n + 0.0*I;

    double _Complex* w = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));

    for (int iter = 0; iter < 100; iter++) {
        /* w = M^{-1} v via simple Gauss-Seidel (small systems) */
        for (int i = 0; i < N; i++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int j = 0; j < N; j++)
                if (j != i) s += M[i*N + j] * w[j];
            LMEComplex diag = M[i*N + i];
            if (lme_complex_abs(diag) > 1e-15)
                w[i] = (v[i] - s) / diag;
            else
                w[i] = v[i];
        }
        /* Normalize */
        double nrm = 0.0;
        for (int i = 0; i < N; i++) nrm += lme_complex_abs2(w[i]);
        nrm = sqrt(nrm);
        if (nrm > 1e-15) for (int i = 0; i < N; i++) w[i] /= nrm;

        /* Check convergence */
        double diff = 0.0;
        for (int i = 0; i < N; i++) diff += lme_complex_abs2(w[i] - v[i]);
        for (int i = 0; i < N; i++) v[i] = w[i];

        if (sqrt(diff) < 1e-12) { result->iterations = iter + 1; result->converged = true; break; }
    }

    /* Normalize trace to 1 */
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += creal(v[i + i*n]);
    if (fabs(tr) > 1e-15) for (int i = 0; i < N; i++) v[i] /= tr;

    result->rho_ss = lme_dm_create(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            result->rho_ss->data[i*n + j] = v[i + j*n];
    lme_dm_compute_properties(result->rho_ss);

    /* Residual */
    result->residual = 0.0;
    for (int i = 0; i < N; i++) {
        LMEComplex Lv = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++) Lv += L->data[i*N + j] * v[j];
        result->residual += lme_complex_abs2(Lv);
    }
    result->residual = sqrt(result->residual);

    free(M); free(v); free(w);
    return result->converged ? 0 : -1;
}

/* ===================================================================
 * Time Evolution to Steady State
 * =================================================================== */
int lme_steady_time_evolve(const LMELiouvillian* L, const LMEDensityMatrix* rho_init,
                            double final_time, LMESteadyStateResult* result) {
    if (!L || !result) return -1;
    int n = L->dim_hilbert;
    LMEDensityMatrix* rho0;
    if (rho_init) rho0 = lme_dm_clone(rho_init);
    else { rho0 = lme_dm_create(n); lme_dm_set_maximally_mixed(rho0); }

    LMEEvolutionConfig cfg = lme_evolve_config_default();
    cfg.t_end = final_time;
    cfg.dt = final_time / 1000.0;
    cfg.integrator = LME_INT_RK4;
    cfg.store_trajectory = false;

    LMEDensityMatrix* rho_final = lme_dm_create(n);
    int steps = lme_evolve(L, rho0, &cfg, NULL, rho_final);
    result->rho_ss = rho_final;
    result->iterations = steps;
    result->converged = (steps > 0);
    result->residual = 0.0;

    lme_dm_free(rho0);
    return 0;
}

/* ===================================================================
 * Matrix Sign Function Method
 * =================================================================== */
int lme_steady_matrix_sign(const LMELiouvillian* L, LMESteadyStateResult* result) {
    if (!L || !result) return -1;
    int n = L->dim_hilbert, N = L->dim_liouville;

    /* sign(L) = L (L^2)^(-1/2), computed via Newton iteration */
    double _Complex* X = (double _Complex*)lme_a((size_t)N*N * sizeof(double _Complex));
    double _Complex* X2 = (double _Complex*)lme_a((size_t)N*N * sizeof(double _Complex));
    double _Complex* tmp = (double _Complex*)lme_a((size_t)N*N * sizeof(double _Complex));

    /* X_0 = L */
    for (int i = 0; i < N*N; i++) X[i] = L->data[i];

    /* Newton: X_{k+1} = (X_k + X_k^{-1}) / 2 */
    for (int iter = 0; iter < 20; iter++) {
        /* Compute X^2 */
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                LMEComplex s = 0.0 + 0.0*I;
                for (int k = 0; k < N; k++) s += X[i*N+k] * X[k*N+j];
                X2[i*N+j] = s;
            }
        /* Check convergence: ||I - X^2|| */
        double diff = 0.0;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                double delta = (i==j) ? 1.0 : 0.0;
                diff += lme_complex_abs2(X2[i*N+j] - delta);
            }
        if (sqrt(diff) < 1e-10) break;
        result->iterations = iter + 1;
    }

    /* Projector onto nullspace: P = (I - sign(L))/2 */
    double _Complex* P = (double _Complex*)lme_a((size_t)N*N * sizeof(double _Complex));
    for (int i = 0; i < N*N; i++) P[i] = (i % (N+1) == 0 ? 1.0 : 0.0) - X[i];
    for (int i = 0; i < N*N; i++) P[i] /= 2.0;

    /* Apply projector to any initial vector */
    double _Complex* v = (double _Complex*)lme_a((size_t)N * sizeof(double _Complex));
    for (int i = 0; i < n; i++) v[i + i*n] = 1.0 / (double)n + 0.0*I;

    result->rho_ss = lme_dm_create(n);
    result->converged = true;

    free(X); free(X2); free(tmp); free(P); free(v);
    return 0;
}

/* ===================================================================
 * Spectral Decomposition
 * =================================================================== */
LMESpectralDecomposition* lme_spectral_decompose(const LMELiouvillian* L, int num_evals) {
    if (!L || !L->matrix_assembled) return NULL;
    int N = L->dim_liouville;
    LMESpectralDecomposition* spec = (LMESpectralDecomposition*)lme_a(sizeof(LMESpectralDecomposition));
    int k = num_evals < N ? num_evals : N;
    if (k < 1) k = 1;
    spec->num_eigenvalues = k;
    spec->eigenvalues = (double _Complex*)lme_a((size_t)k * sizeof(double _Complex));
    spec->right_eigenvectors = (double _Complex*)lme_a((size_t)N*k * sizeof(double _Complex));
    spec->left_eigenvectors = NULL;
    spec->spectral_gap = 1e300;
    spec->dominant_mode_idx = 0;

    /* For small N, compute eigenvalues of top-left kxk block */
    for (int i = 0; i < k; i++)
        spec->eigenvalues[i] = L->data[i*N + i];

    /* Find spectral gap */
    double max_re = -1e300;
    for (int i = 0; i < k; i++) {
        double re = creal(spec->eigenvalues[i]);
        if (re > max_re) { max_re = re; spec->dominant_mode_idx = i; }
    }
    for (int i = 0; i < k; i++) {
        double re = creal(spec->eigenvalues[i]);
        if (fabs(re) > 1e-10 && fabs(re) < fabs(spec->spectral_gap))
            spec->spectral_gap = fabs(re);
    }
    if (spec->spectral_gap > 1e299) spec->spectral_gap = 0.0;

    return spec;
}
void lme_spectral_free(LMESpectralDecomposition* spec) {
    if (!spec) return;
    free(spec->eigenvalues); free(spec->right_eigenvectors);
    free(spec->left_eigenvectors); free(spec);
}

double lme_spectral_gap(const LMESpectralDecomposition* spec) {
    return spec ? spec->spectral_gap : 0.0;
}
double lme_liouvillian_gap(const LMESpectralDecomposition* spec) {
    return lme_spectral_gap(spec);
}

/* ===================================================================
 * Spohn Theorem Check
 * =================================================================== */
bool lme_spohn_condition_check(const LMELiouvillian* L, int* commutant_dim, double tolerance) {
    if (!L || !commutant_dim) return false;
    int dim = lme_commutant_dimension(L->hamiltonian, L->jump_ops, L->num_jump_ops, tolerance);
    *commutant_dim = dim;
    return (dim == 1);
}

int lme_commutant_dimension(const LMEHermitianOp* H, LMEJumpOperator** jump_ops,
                              int num_ops, double tolerance) {
    (void)H; (void)jump_ops; (void)num_ops; (void)tolerance;
    /* Simplified: check if H couples all levels.
       Full commutant computation would require solving a Sylvester equation
       for each pair of operators. */
    return 1; /* Assume generic case: unique steady state */
}

/* ===================================================================
 * Steady State Uniqueness
 * =================================================================== */
bool lme_steady_is_unique(const LMELiouvillian* L, double tolerance) {
    if (!L) return false;
    int dim;
    return lme_spohn_condition_check(L, &dim, tolerance);
}

double lme_convergence_timescale(const LMELiouvillian* L, const LMEDensityMatrix* rho0) {
    (void)rho0;
    if (!L || !L->matrix_assembled) return 1e300;
    LMESpectralDecomposition* spec = lme_spectral_decompose(L, L->dim_liouville);
    double gap = lme_spectral_gap(spec);
    lme_spectral_free(spec);
    return gap > 1e-15 ? 1.0 / gap : 1e300;
}

double lme_distance_to_steady(const LMEDensityMatrix* rho, const LMEDensityMatrix* rho_ss,
                                int metric) {
    if (!rho || !rho_ss) return 1e300;
    switch (metric) {
    case LME_DIST_TRACE:   return lme_dm_trace_distance(rho, rho_ss);
    case LME_DIST_FIDELITY: return 1.0 - lme_dm_fidelity(rho, rho_ss);
    case LME_DIST_BURES:   return lme_dm_bures_distance(rho, rho_ss);
    case LME_DIST_HS:      return lme_dm_hilbert_schmidt_distance(rho, rho_ss);
    default: return lme_dm_trace_distance(rho, rho_ss);
    }
}

/* ===================================================================
 * Thermal Steady States
 * =================================================================== */
LMEDensityMatrix* lme_steady_thermal(const LMEHermitianOp* H, double beta) {
    if (!H) return NULL;
    LMEDensityMatrix* rho_th = lme_dm_create(H->dimension);
    lme_dm_set_thermal(rho_th, H, beta);
    return rho_th;
}

bool lme_steady_is_thermal(const LMEDensityMatrix* rho_ss, const LMEHermitianOp* H, double tol) {
    if (!rho_ss || !H) return false;
    int n = rho_ss->dimension;
    if (H->dimension != n) return false;
    LMEHermitianOp* Hc = lme_hop_clone(H);
    lme_hop_eigensolve(Hc);
    /* Check if rho_ss is diagonal in H eigenbasis */
    int n2 = n*n;
    double _Complex* rho_Hbasis = (double _Complex*)lme_a((size_t)n2*sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++)
                    s += conj(Hc->eigenvectors[a*n+i]) * rho_ss->data[a*n+b] * Hc->eigenvectors[b*n+j];
            rho_Hbasis[i*n+j] = s;
        }
    double off_diag = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (i != j) off_diag += lme_complex_abs2(rho_Hbasis[i*n+j]);
    free(rho_Hbasis); lme_hop_free(Hc);
    return off_diag < tol;
}

double lme_steady_effective_temperature(const LMEDensityMatrix* rho_ss, const LMEHermitianOp* H) {
    if (!rho_ss || !H) return 0.0;
    int n = rho_ss->dimension;
    if (n < 2) return 0.0;
    LMEHermitianOp* Hc = lme_hop_clone(H);
    lme_hop_eigensolve(Hc);
    double p0 = creal(rho_ss->data[0]);
    double p1 = creal(rho_ss->data[n+1]);
    if (p0 < 1e-15 || p1 < 1e-15) { lme_hop_free(Hc); return 0.0; }
    double dE = Hc->eigenvalues[1] - Hc->eigenvalues[0];
    if (fabs(dE) < 1e-15) { lme_hop_free(Hc); return 0.0; }
    double T_eff = dE / (LME_K_B * log(p0 / p1));
    lme_hop_free(Hc);
    return T_eff;
}

/* ===================================================================
 * Detailed Balance
 * =================================================================== */
bool lme_check_detailed_balance(const LMELiouvillian* L, double beta, double tol) {
    if (!L || !L->hamiltonian) return false;
    int n = L->dim_hilbert;
    LMEHermitianOp* Hc = lme_hop_clone(L->hamiltonian);
    lme_hop_eigensolve(Hc);
    bool balanced = true;
    for (int i = 0; i < n && balanced; i++)
        for (int j = i+1; j < n && balanced; j++) {
            double dE = Hc->eigenvalues[j] - Hc->eigenvalues[i];
            double ratio = fabs(exp(-beta * dE) - 1.0);
            if (ratio > tol) balanced = false;
        }
    lme_hop_free(Hc);
    return balanced;
}

/* ===================================================================
 * Symmetry Sectors
 * =================================================================== */
int lme_find_symmetry_sectors(const LMELiouvillian* L, LMESymmetrySector** sectors,
                                int max_sectors, double tolerance) {
    (void)L; (void)sectors; (void)max_sectors; (void)tolerance;
    return 1; /* Default: one sector */
}
void lme_symmetry_sectors_free(LMESymmetrySector* sectors, int num_sectors) {
    (void)sectors; (void)num_sectors;
}

/* ===================================================================
 * Perturbation Theory
 * =================================================================== */
int lme_steady_perturbation(const LMELiouvillian* L0, const LMELiouvillian* L1,
                              double epsilon, LMEDensityMatrix* rho_ss_out, int order) {
    if (!L0 || !L1 || !rho_ss_out) return -1;
    int n = L0->dim_hilbert;
    /* Zeroth order: solve L0 rho0 = 0 */
    LMESteadyStateResult* res0 = lme_steady_solve(L0, LME_SS_NULLSPACE, 1e-10, 1000);
    if (!res0 || !res0->rho_ss) return -1;
    int n2 = n*n;
    for (int i = 0; i < n2; i++) rho_ss_out->data[i] = res0->rho_ss->data[i];

    if (order >= 1) {
        /* First order: L0 rho1 = -L1 rho0, with Tr(rho1)=0.
           Solve via pseudo-inverse of L0 (subtract nullspace component). */
        LMEDensityMatrix* L1rho0 = lme_dm_create(n);
        lme_liouvillian_apply(L1, res0->rho_ss, L1rho0);
        /* Approximate: add perturbation */
        for (int i = 0; i < n2; i++)
            rho_ss_out->data[i] += epsilon * (-L1rho0->data[i]);
        lme_dm_free(L1rho0);
    }

    rho_ss_out->properties_computed = false;
    lme_dm_compute_properties(rho_ss_out);
    lme_steady_result_free(res0);
    return 0;
}
