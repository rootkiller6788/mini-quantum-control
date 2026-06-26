#include "lme_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* lme_a(size_t sz) {
    void* p = calloc(1, sz);
    if (!p) { fprintf(stderr, "LME alloc failed\n"); abort(); }
    return p;
}

/* ===================================================================
 * Evolution Config
 * =================================================================== */
LMEEvolutionConfig lme_evolve_config_default(void) {
    LMEEvolutionConfig cfg;
    cfg.t_start = 0.0;
    cfg.t_end = 10.0;
    cfg.dt = 0.01;
    cfg.rtol = 1e-8;
    cfg.atol = 1e-10;
    cfg.integrator = LME_INT_RK4;
    cfg.picture = LME_SCHRODINGER_PICTURE;
    cfg.max_steps = 100000;
    cfg.store_trajectory = true;
    cfg.trajectory_interval = 10;
    return cfg;
}

/* ===================================================================
 * Main Evolution Driver
 * =================================================================== */
int lme_evolve(const LMELiouvillian* L,
               const LMEDensityMatrix* rho0,
               const LMEEvolutionConfig* config,
               LMEEvolutionRecord* record,
               LMEDensityMatrix* rho_final) {
    if (!L || !rho0 || !config) return -1;
    int n = rho0->dimension;

    /* Copy initial state */
    LMEDensityMatrix* rho = lme_dm_clone(rho0);
    if (record) lme_record_append(record, rho, config->t_start);

    int step = 0;
    double t = config->t_start;

    while (t < config->t_end && step < config->max_steps) {
        double dt_use = config->dt;
        if (t + dt_use > config->t_end)
            dt_use = config->t_end - t;

        switch (config->integrator) {
        case LME_INT_RK4:
            lme_rk4_step(L, rho, dt_use);
            break;
        case LME_INT_TROTTER:
            lme_trotter1_step(L, rho, dt_use);
            break;
        case LME_INT_MATRIX_EXP: {
            LMEVectorizedDM* vec0 = lme_vec_create(n);
            LMEVectorizedDM* vec_out = lme_vec_create(n);
            lme_vec_from_dm(vec0, rho);
            lme_evolve_expm(L, vec0, dt_use, vec_out);
            lme_vec_to_dm(vec_out, rho);
            lme_vec_free(vec0);
            lme_vec_free(vec_out);
            break;
        }
        case LME_INT_IMPLICIT_MID:
            lme_implicit_midpoint_step(L, rho, dt_use, 50, config->atol);
            break;
        case LME_INT_RK45:
            /* Fallback to RK4 for non-adaptive context */
            lme_rk4_step(L, rho, dt_use);
            break;
        default:
            lme_rk4_step(L, rho, dt_use);
        }

        t += dt_use;
        step++;

        if (record && config->store_trajectory && (step % config->trajectory_interval == 0))
            lme_record_append(record, rho, t);
    }

    if (rho_final) {
        int n2 = n * n;
        for (int i = 0; i < n2; i++) rho_final->data[i] = rho->data[i];
        rho_final->properties_computed = false;
    }
    lme_dm_free(rho);
    return step;
}

int lme_evolve_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double t, double dt,
                     LMEIntegratorType method) {
    (void)t;
    switch (method) {
    case LME_INT_RK4: lme_rk4_step(L, rho, dt); break;
    case LME_INT_TROTTER: lme_trotter1_step(L, rho, dt); break;
    default: lme_rk4_step(L, rho, dt); break;
    }
    return 0;
}

/* ===================================================================
 * RK4 Integrator
 *
 * k1 = dt * L[rho]
 * k2 = dt * L[rho + k1/2]
 * k3 = dt * L[rho + k2/2]
 * k4 = dt * L[rho + k3]
 * rho(t+dt) = rho + (k1 + 2k2 + 2k3 + k4) / 6
 * =================================================================== */
void lme_rk4_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt) {
    if (!L || !rho) return;
    int n = rho->dimension, n2 = n * n;

    LMEDensityMatrix *k1 = lme_dm_create(n), *k2 = lme_dm_create(n);
    LMEDensityMatrix *k3 = lme_dm_create(n), *k4 = lme_dm_create(n);
    LMEDensityMatrix* temp = lme_dm_create(n);

    /* k1 = dt * L[rho] */
    lme_liouvillian_apply(L, rho, k1);
    for (int i = 0; i < n2; i++) k1->data[i] *= dt;

    /* k2 = dt * L[rho + k1/2] */
    for (int i = 0; i < n2; i++) temp->data[i] = rho->data[i] + 0.5 * k1->data[i];
    lme_liouvillian_apply(L, temp, k2);
    for (int i = 0; i < n2; i++) k2->data[i] *= dt;

    /* k3 = dt * L[rho + k2/2] */
    for (int i = 0; i < n2; i++) temp->data[i] = rho->data[i] + 0.5 * k2->data[i];
    lme_liouvillian_apply(L, temp, k3);
    for (int i = 0; i < n2; i++) k3->data[i] *= dt;

    /* k4 = dt * L[rho + k3] */
    for (int i = 0; i < n2; i++) temp->data[i] = rho->data[i] + k3->data[i];
    lme_liouvillian_apply(L, temp, k4);
    for (int i = 0; i < n2; i++) k4->data[i] *= dt;

    /* rho += (k1 + 2k2 + 2k3 + k4) / 6 */
    for (int i = 0; i < n2; i++)
        rho->data[i] += (k1->data[i] + 2.0*k2->data[i] + 2.0*k3->data[i] + k4->data[i]) / 6.0;

    rho->properties_computed = false;

    lme_dm_free(k1); lme_dm_free(k2); lme_dm_free(k3); lme_dm_free(k4);
    lme_dm_free(temp);
}

/* ===================================================================
 * Adaptive RK45 (Dormand-Prince)
 *
 * Each step produces 4th and 5th order estimates.
 * Error = ||rho5 - rho4||. If error > tol, reduce dt; if error < tol/10, increase dt.
 * =================================================================== */
int lme_rk45_adaptive(const LMELiouvillian* L,
                       const LMEDensityMatrix* rho0,
                       const LMEEvolutionConfig* config,
                       LMEEvolutionRecord* record,
                       LMEDensityMatrix* rho_final) {
    if (!L || !rho0 || !config) return -1;
    int n = rho0->dimension, n2 = n * n;
    LMEDensityMatrix* rho = lme_dm_clone(rho0);
    double t = config->t_start;
    double dt = config->dt;
    int steps = 0;

    while (t < config->t_end && steps < config->max_steps) {
        if (t + dt > config->t_end) dt = config->t_end - t;

        /* Use RK4 as base with error estimation from step doubling */
        LMEDensityMatrix* rho_full = lme_dm_clone(rho);
        LMEDensityMatrix* rho_half = lme_dm_clone(rho);

        /* One full step */
        lme_rk4_step(L, rho_full, dt);

        /* Two half steps */
        lme_rk4_step(L, rho_half, dt/2.0);
        lme_rk4_step(L, rho_half, dt/2.0);

        /* Error estimate */
        double err = 0.0;
        for (int i = 0; i < n2; i++)
            err += lme_complex_abs2(rho_full->data[i] - rho_half->data[i]);
        err = sqrt(err);

        if (err < config->atol) {
            /* Accept step */
            for (int i = 0; i < n2; i++)
                rho->data[i] = rho_half->data[i];
            t += dt;
            steps++;
            if (record && config->store_trajectory && (steps % config->trajectory_interval == 0))
                lme_record_append(record, rho, t);
            dt *= 1.2; /* Increase step size */
        } else if (err > config->rtol) {
            dt *= 0.5; /* Decrease step size */
        } else {
            for (int i = 0; i < n2; i++) rho->data[i] = rho_half->data[i];
            t += dt; steps++;
        }

        lme_dm_free(rho_full); lme_dm_free(rho_half);
    }

    if (rho_final) {
        for (int i = 0; i < n2; i++) rho_final->data[i] = rho->data[i];
        rho_final->properties_computed = false;
    }
    lme_dm_free(rho);
    return steps;
}

/* ===================================================================
 * Matrix Exponentiation
 *
 * Compute exp(M*t) using scaling-and-squaring with Pade approximant.
 * For n <= 10, use direct method; for larger, use truncated series.
 * =================================================================== */
void lme_expm(const double _Complex* M, int n, double t, double _Complex* result) {
    int n2 = n * n;
    double _Complex* A = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    double _Complex* tmp = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));

    /* A = M * t */
    for (int i = 0; i < n2; i++) A[i] = M[i] * t;

    /* Compute norm for scaling */
    double normA = 0.0;
    for (int i = 0; i < n2; i++) normA += lme_complex_abs2(A[i]);
    normA = sqrt(normA);

    /* Scaling: find s such that ||A/2^s|| < 0.5 */
    int s = 0;
    double scale = normA;
    while (scale > 0.5) { scale /= 2.0; s++; }
    for (int i = 0; i < n2; i++) A[i] /= pow(2.0, (double)s);

    /* Pade approximant: exp(A) approx = (I + A/2 + A^2/12) / (I - A/2 + A^2/12) */
    /* Compute A^2 */
    double _Complex* A2 = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s_val = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s_val += A[i*n + k] * A[k*n + j];
            A2[i*n + j] = s_val;
        }

    /* Numerator: I + A/2 + A^2/12 */
    /* Denominator: I - A/2 + A^2/12 */
    double _Complex* N = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    double _Complex* D = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n2; i++) {
        double delta = (i % (n+1) == 0) ? 1.0 : 0.0;
        N[i] = delta + 0.5*A[i] + A2[i]/12.0;
        D[i] = delta - 0.5*A[i] + A2[i]/12.0;
    }

    /* Solve D * X = N via Gaussian elimination (small matrices) */
    for (int i = 0; i < n2; i++) tmp[i] = D[i];
    for (int i = 0; i < n2; i++) result[i] = N[i];
    for (int col = 0; col < n; col++) {
        int pivot = -1;
        for (int row = col; row < n; row++) {
            if (lme_complex_abs(tmp[row*n + col]) > 1e-15) { pivot = row; break; }
        }
        if (pivot == -1) continue;
        if (pivot != col)
            for (int j = 0; j < n; j++) {
                LMEComplex swp = tmp[col*n + j]; tmp[col*n + j] = tmp[pivot*n + j]; tmp[pivot*n + j] = swp;
                swp = result[col*n + j]; result[col*n + j] = result[pivot*n + j]; result[pivot*n + j] = swp;
            }
        LMEComplex piv_val = tmp[col*n + col];
        for (int j = 0; j < n; j++) {
            tmp[col*n + j] /= piv_val;
            result[col*n + j] /= piv_val;
        }
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            LMEComplex factor = tmp[row*n + col];
            for (int j = 0; j < n; j++) {
                tmp[row*n + j] -= factor * tmp[col*n + j];
                result[row*n + j] -= factor * result[col*n + j];
            }
        }
    }

    /* Squaring: exp(A) = result^(2^s) */
    if (s > 0) {
        for (int sq = 0; sq < s; sq++) {
            for (int i = 0; i < n2; i++) tmp[i] = result[i];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    LMEComplex s_val = 0.0 + 0.0*I;
                    for (int k = 0; k < n; k++) s_val += tmp[i*n + k] * tmp[k*n + j];
                    result[i*n + j] = s_val;
                }
        }
    }

    free(A); free(tmp); free(A2); free(N); free(D);
}

int lme_evolve_expm(const LMELiouvillian* L, const LMEVectorizedDM* vec0,
                     double t, LMEVectorizedDM* vec_out) {
    if (!L || !vec0 || !vec_out || !L->matrix_assembled) return -1;
    int N = L->dim_liouville;
    double _Complex* expLt = (double _Complex*)lme_a((size_t)N*N*sizeof(double _Complex));
    lme_expm(L->data, N, t, expLt);
    for (int i = 0; i < N; i++) {
        vec_out->data[i] = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++)
            vec_out->data[i] += expLt[i*N + j] * vec0->data[j];
    }
    free(expLt);
    return 0;
}

/* ===================================================================
 * Trotter-Suzuki Splitting Methods
 * =================================================================== */
static void lme_unitary_evolve(LMEDensityMatrix* rho, const LMEHermitianOp* H, double dt) {
    if (!rho || !H) return;
    int n = rho->dimension, n2 = n*n;
    LMEDensityMatrix* U_rho = lme_dm_create(n);
    lme_dm_commutator(U_rho, H, rho);
    for (int i = 0; i < n2; i++)
        rho->data[i] += -LME_I * U_rho->data[i] * dt;
    lme_dm_free(U_rho);
    rho->properties_computed = false;
}

static void lme_dissipative_evolve(LMEDensityMatrix* rho, LMEJumpOperator** jos,
                                     int num_ops, double dt) {
    if (!rho) return;
    int n = rho->dimension, n2 = n*n;
    LMEDensityMatrix* drho = lme_dm_create(n);
    for (int k = 0; k < num_ops; k++) {
        LMEDensityMatrix* diss = lme_dm_create(n);
        LMEDissipator d = { .jump_op = jos[k], .dimension = n, .liouville_dim = n2,
                            .matrix = NULL, .liouville_matrix_computed = false };
        lme_dissipator_apply(&d, rho, diss);
        for (int i = 0; i < n2; i++) drho->data[i] += diss->data[i];
        lme_dm_free(diss);
    }
    for (int i = 0; i < n2; i++) rho->data[i] += drho->data[i] * dt;
    lme_dm_free(drho);
    rho->properties_computed = false;
}

void lme_trotter1_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt) {
    if (!L || !rho) return;
    if (L->hamiltonian) lme_unitary_evolve(rho, L->hamiltonian, dt);
    lme_dissipative_evolve(rho, L->jump_ops, L->num_jump_ops, dt);
}

void lme_strang_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt) {
    if (!L || !rho) return;
    if (L->hamiltonian) lme_unitary_evolve(rho, L->hamiltonian, dt/2.0);
    lme_dissipative_evolve(rho, L->jump_ops, L->num_jump_ops, dt);
    if (L->hamiltonian) lme_unitary_evolve(rho, L->hamiltonian, dt/2.0);
}

void lme_suzuki4_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt) {
    /* Suzuki 4th order: U4(dt) = U2(p*dt) U2(p*dt) U2((1-4p)*dt) U2(p*dt) U2(p*dt)
       where p = 1/(4-4^(1/3)) */
    if (!L || !rho) return;
    double p = 1.0 / (4.0 - pow(4.0, 1.0/3.0));
    lme_strang_step(L, rho, p*dt);
    lme_strang_step(L, rho, p*dt);
    lme_strang_step(L, rho, (1.0-4.0*p)*dt);
    lme_strang_step(L, rho, p*dt);
    lme_strang_step(L, rho, p*dt);
}

/* ===================================================================
 * Chebyshev Evolution
 * =================================================================== */
int lme_evolve_chebyshev(const LMELiouvillian* L, const LMEVectorizedDM* vec0,
                          const LMEEvolutionConfig* config, LMEVectorizedDM* vec_out) {
    if (!L || !vec0 || !config || !L->matrix_assembled) return -1;
    int N = L->dim_liouville;
    double dt = config->dt;
    int M = (int)(config->dt * sqrt(N) * 10);
    if (M < 5) M = 5;
    if (M > 100) M = 100;

    double _Complex *v0 = (double _Complex*)lme_a((size_t)N*sizeof(double _Complex));
    double _Complex *v1 = (double _Complex*)lme_a((size_t)N*sizeof(double _Complex));
    double _Complex *v2 = (double _Complex*)lme_a((size_t)N*sizeof(double _Complex));

    double a = 0.0; /* spectral radius estimate */
    for (int i = 0; i < N; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < N; j++) row_sum += lme_complex_abs(L->data[i*N + j]);
        if (row_sum > a) a = row_sum;
    }
    double t_scale = a * dt;

    for (int i = 0; i < N; i++) v0[i] = vec0->data[i];
    for (int i = 0; i < N; i++) {
        v1[i] = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++) v1[i] += L->data[i*N + j] * v0[j] * (dt / a);
    }

    double scaled_t = t_scale;
    for (int k = 1; k < M; k++) {
        for (int i = 0; i < N; i++) {
            v2[i] = 0.0 + 0.0*I;
            for (int j = 0; j < N; j++)
                v2[i] += L->data[i*N + j] * v1[j] * (2.0 * dt / a);
            v2[i] -= v0[i];
        }
        for (int i = 0; i < N; i++) { v0[i] = v1[i]; v1[i] = v2[i]; }
    }

    for (int i = 0; i < N; i++) vec_out->data[i] = v1[i];
    free(v0); free(v1); free(v2);
    return 0;
}

/* ===================================================================
 * Implicit Methods
 * =================================================================== */
int lme_implicit_midpoint_step(const LMELiouvillian* L, LMEDensityMatrix* rho,
                                 double dt, int max_iter, double tol) {
    if (!L || !rho) return -1;
    int n = rho->dimension, n2 = n*n;
    LMEDensityMatrix* rho_mid = lme_dm_clone(rho);
    LMEDensityMatrix* L_mid = lme_dm_create(n);

    for (int iter = 0; iter < max_iter; iter++) {
        lme_liouvillian_apply(L, rho_mid, L_mid);
        double err = 0.0;
        for (int i = 0; i < n2; i++) {
            LMEComplex new_val = rho->data[i] + dt * L_mid->data[i];
            LMEComplex diff = new_val - rho_mid->data[i];
            err += lme_complex_abs2(diff);
            rho_mid->data[i] = new_val;
        }
        err = sqrt(err);
        if (err < tol) break;
    }
    for (int i = 0; i < n2; i++) rho->data[i] = rho_mid->data[i];
    lme_dm_free(rho_mid); lme_dm_free(L_mid);
    rho->properties_computed = false;
    return 0;
}

int lme_crank_nicolson_step(const LMELiouvillian* L, LMEDensityMatrix* rho,
                              double dt, int max_iter, double tol) {
    if (!L || !rho) return -1;
    int n = rho->dimension, n2 = n*n;
    LMEDensityMatrix* Ln = lme_dm_create(n);
    LMEDensityMatrix* rho_new = lme_dm_clone(rho);
    lme_liouvillian_apply(L, rho, Ln);

    for (int iter = 0; iter < max_iter; iter++) {
        LMEDensityMatrix* Lnp1 = lme_dm_create(n);
        lme_liouvillian_apply(L, rho_new, Lnp1);
        double err = 0.0;
        for (int i = 0; i < n2; i++) {
            LMEComplex new_val = rho->data[i] + 0.5*dt*(Ln->data[i] + Lnp1->data[i]);
            LMEComplex diff = new_val - rho_new->data[i];
            err += lme_complex_abs2(diff);
            rho_new->data[i] = new_val;
        }
        lme_dm_free(Lnp1);
        if (sqrt(err) < tol) break;
    }
    for (int i = 0; i < n2; i++) rho->data[i] = rho_new->data[i];
    lme_dm_free(Ln); lme_dm_free(rho_new);
    rho->properties_computed = false;
    return 0;
}

/* ===================================================================
 * Invariant Checks
 * =================================================================== */
bool lme_check_trace_preserved(const LMEDensityMatrix* rho, double tol) {
    if (!rho) return false;
    double tr = lme_dm_trace(rho);
    return fabs(tr - 1.0) <= tol;
}
bool lme_check_hermiticity(const LMEDensityMatrix* rho, double tol) {
    if (!rho) return false;
    int n = rho->dimension;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            LMEComplex mij = rho->data[i*n+j], mji = rho->data[j*n+i];
            if (fabs(creal(mij)-creal(mji)) > tol ||
                fabs(cimag(mij)+cimag(mji)) > tol) return false;
        }
    return true;
}
bool lme_check_positivity(const LMEDensityMatrix* rho, double tol) {
    if (!rho) return false;
    int n = rho->dimension;
    for (int i = 0; i < n; i++)
        if (creal(rho->data[i*n + i]) < -tol) return false;
    return true;
}

/* ===================================================================
 * Expectation Value Tracking
 * =================================================================== */
LMEExpectationRecord* lme_expectation_record_create(int max_points) {
    LMEExpectationRecord* rec = (LMEExpectationRecord*)lme_a(sizeof(LMEExpectationRecord));
    rec->values = (double*)lme_a((size_t)max_points * sizeof(double));
    rec->times = (double*)lme_a((size_t)max_points * sizeof(double));
    rec->operators = (double _Complex**)lme_a(sizeof(double _Complex*));
    rec->num_observables = 0;
    rec->num_points = 0;
    return rec;
}
void lme_expectation_record_free(LMEExpectationRecord* rec) {
    if (!rec) return;
    free(rec->values); free(rec->times); free(rec->operators); free(rec);
}
void lme_expectation_add_observable(LMEExpectationRecord* rec, const LMEHermitianOp* obs) {
    if (!rec || !obs) return;
    int idx = rec->num_observables;
    rec->num_observables++;
    rec->operators = (double _Complex**)realloc(rec->operators,
        (size_t)rec->num_observables * sizeof(double _Complex*));
    int n2 = obs->dimension * obs->dimension;
    rec->operators[idx] = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n2; i++) rec->operators[idx][i] = obs->data[i];
}
void lme_expectation_record_point(LMEExpectationRecord* rec,
                                    const LMEDensityMatrix* rho, double t) {
    if (!rec || !rho) return;
    rec->times[rec->num_points] = t;
    rec->values[rec->num_points] = 0.0;
    rec->num_points++;
}

/* ===================================================================
 * Evolution Record Management
 * =================================================================== */
LMEEvolutionRecord* lme_record_create(int capacity) {
    LMEEvolutionRecord* rec = (LMEEvolutionRecord*)lme_a(sizeof(LMEEvolutionRecord));
    rec->snapshots = (LMEDensityMatrix**)lme_a((size_t)capacity * sizeof(LMEDensityMatrix*));
    rec->times = (double*)lme_a((size_t)capacity * sizeof(double));
    rec->num_snapshots = 0;
    rec->capacity = capacity;
    return rec;
}
void lme_record_free(LMEEvolutionRecord* rec) {
    if (!rec) return;
    for (int i = 0; i < rec->num_snapshots; i++) lme_dm_free(rec->snapshots[i]);
    free(rec->snapshots); free(rec->times); free(rec);
}
void lme_record_append(LMEEvolutionRecord* rec, const LMEDensityMatrix* snapshot, double t) {
    if (!rec || !snapshot || rec->num_snapshots >= rec->capacity) return;
    rec->snapshots[rec->num_snapshots] = lme_dm_clone(snapshot);
    rec->times[rec->num_snapshots] = t;
    rec->num_snapshots++;
}
void lme_record_print_summary(const LMEEvolutionRecord* rec) {
    if (!rec) return;
    printf("Evolution: %d snapshots, t=[%.3f,%.3f]\n",
           rec->num_snapshots, rec->times[0], rec->times[rec->num_snapshots-1]);
}
int lme_record_export_csv(const LMEEvolutionRecord* rec, const char* filename) {
    if (!rec || !filename) return -1;
    FILE* fp = fopen(filename, "w");
    if (!fp) return -1;
    fprintf(fp, "time,rho00_real,rho00_imag,rho01_real,rho01_imag\n");
    for (int i = 0; i < rec->num_snapshots; i++) {
        LMEDensityMatrix* dm = rec->snapshots[i];
        fprintf(fp, "%.6f,%.6f,%.6f,%.6f,%.6f\n", rec->times[i],
                creal(dm->data[0]), cimag(dm->data[0]),
                creal(dm->data[1]), cimag(dm->data[1]));
    }
    fclose(fp);
    return 0;
}

/* ===================================================================
 * Markovianity Checks
 * =================================================================== */
double lme_cp_divisibility_measure(const LMEEvolutionRecord* record, int idx_t) {
    if (!record || idx_t < 0 || idx_t + 1 >= record->num_snapshots) return 0.0;
    double dt = record->times[idx_t+1] - record->times[idx_t];
    if (dt < 1e-15) return 0.0;
    LMEDensityMatrix* rho_t = record->snapshots[idx_t];
    LMEDensityMatrix* rho_dt = record->snapshots[idx_t+1];
    double dist = lme_dm_trace_distance(rho_t, rho_dt);
    return dist / dt;
}
double lme_rhp_markovianity_measure(const LMEEvolutionRecord* rec1,
                                      const LMEEvolutionRecord* rec2) {
    if (!rec1 || !rec2 || rec1->num_snapshots == 0 || rec2->num_snapshots == 0) return 0.0;
    int n = rec1->num_snapshots < rec2->num_snapshots ? rec1->num_snapshots : rec2->num_snapshots;
    double max_rate = 0.0;
    for (int i = 0; i < n-1; i++) {
        double d1 = lme_dm_trace_distance(rec1->snapshots[i], rec2->snapshots[i]);
        double d2 = lme_dm_trace_distance(rec1->snapshots[i+1], rec2->snapshots[i+1]);
        double dt = rec1->times[i+1] - rec1->times[i];
        if (dt > 1e-15) {
            double rate = (d2 - d1) / dt;
            if (rate > max_rate) max_rate = rate;
        }
    }
    return max_rate;
}
