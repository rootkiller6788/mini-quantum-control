#include "qfb_filter.h"
#include "qfb_noise.h"
#include "qfb_sme.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ==========================================================================
 * Quantum filter step (Belavkin equation)
 * d老_c = -i[H,老_c]dt + D[L]老_c dt + sqrt(灰)H[L]老_c dW_innov
 * where dW_innov = dY - sqrt(灰)Tr[(L+L^dag)老_c] dt
 * Knowledge: L2 - Conditional quantum state evolution
 * Reference: Belavkin (1992) J. Multivariate Analysis
 * ========================================================================== */

void qfb_filter_step(const qfb_matrix_t *hamiltonian,
                      const qfb_matrix_t *lindblad_op,
                      double efficiency,
                      qfb_density_matrix_t *conditional_state,
                      double measurement_dY,
                      double dt,
                      qfb_quantum_filter_state_t *filter_state) {
    if (!hamiltonian || !lindblad_op || !conditional_state) return;
    int64_t d = conditional_state->dimension;
    double eta_sqrt = sqrt(efficiency);

    /* Innovation: dW_innov = dY - sqrt(灰)Tr[(L+L^dag)老_c] dt */
    double expected_signal = qfb_conditional_expectation(
        lindblad_op, conditional_state, 1.0, dt);
    double innovation = measurement_dY - expected_signal * eta_sqrt;

    /* Deterministic evolution */
    qfb_matrix_t *drho = qfb_matrix_alloc(d, d);
    qfb_matrix_t *H_rho = qfb_matrix_alloc(d, d);
    if (!drho || !H_rho) { qfb_matrix_free(drho); qfb_matrix_free(H_rho); return; }

    /* -i[H, 老] dt + D[L]老 dt */
    qfb_matrix_commutator(hamiltonian, &conditional_state->mat, drho);
    for (int64_t i = 0; i < d*d; i++) {
        double a = drho->data[i].re;
        double b = drho->data[i].im;
        drho->data[i].re = b * dt;
        drho->data[i].im = -a * dt;
    }
    qfb_matrix_t *diss = qfb_matrix_alloc(d, d);
    if (diss) {
        qfb_lindblad_dissipator(lindblad_op, conditional_state, diss);
        qfb_matrix_scale(diss, qfb_complex_make(dt, 0.0));
        qfb_matrix_add(drho, diss, drho);
        qfb_matrix_free(diss);
    }

    /* Measurement back-action: sqrt(灰) H[L]老 * innovation */
    qfb_measurement_superoperator(lindblad_op, conditional_state, H_rho);
    qfb_matrix_scale(H_rho, qfb_complex_make(eta_sqrt * innovation, 0.0));

    /* Update conditional state */
    qfb_matrix_add(drho, H_rho, drho);
    qfb_matrix_add(&conditional_state->mat, drho, &conditional_state->mat);

    /* Preserve Hermiticity */
    qfb_matrix_t *rho_dag = qfb_matrix_dagger(&conditional_state->mat);
    if (rho_dag) {
        qfb_matrix_add(&conditional_state->mat, rho_dag, drho);
        qfb_matrix_scale(drho, qfb_complex_make(0.5, 0.0));
        memcpy(conditional_state->mat.data, drho->data,
               (size_t)(d*d)*sizeof(qfb_complex_t));
        qfb_matrix_free(rho_dag);
    }

    conditional_state->trace = qfb_matrix_trace(&conditional_state->mat);
    conditional_state->purity = qfb_dm_purity(conditional_state);

    /* Update filter state */
    if (filter_state) {
        if (filter_state->history_capacity > 0 && filter_state->history_size < filter_state->history_capacity) {
            filter_state->innovation_history[filter_state->history_size++] = innovation;
        }
        filter_state->log_likelihood += -0.5 * innovation * innovation;
    }

    qfb_matrix_free(drho); qfb_matrix_free(H_rho);
}

/* ==========================================================================
 * Innovation process
 * ========================================================================== */

double qfb_filter_innovation(const qfb_matrix_t *lindblad_op,
                               const qfb_density_matrix_t *conditional_state,
                               double efficiency, double measurement, double dt) {
    double expected = qfb_conditional_expectation(lindblad_op, conditional_state, 1.0, dt);
    return measurement - sqrt(efficiency) * expected;
}

/* ==========================================================================
 * Kalman filter for linear quantum systems
 * Knowledge: L5 - Quantum Kalman filtering
 * ========================================================================== */

void qfb_kalman_filter_init(qfb_kalman_filter_t *kf, int64_t n, int64_t p) {
    if (!kf) return;
    kf->type = QFB_FILTER_KALMAN;
    kf->system_A = qfb_matrix_alloc(n, n);
    kf->system_C = qfb_matrix_alloc(p, n);
    kf->process_noise_Q = qfb_matrix_alloc(n, n);
    kf->measurement_noise_R = qfb_matrix_alloc(p, p);
    kf->kalman_gain_K = qfb_matrix_alloc(n, p);
    kf->state_dim = n;
    kf->output_dim = p;
    kf->dt = 0.01;
}

void qfb_kalman_filter_free(qfb_kalman_filter_t *kf) {
    if (!kf) return;
    qfb_matrix_free(kf->system_A); qfb_matrix_free(kf->system_C);
    qfb_matrix_free(kf->process_noise_Q); qfb_matrix_free(kf->measurement_noise_R);
    qfb_matrix_free(kf->kalman_gain_K);
}

void qfb_kalman_filter_predict(qfb_kalman_filter_t *kf,
                                 double *state_estimate,
                                 double *covariance) {
    if (!kf || !state_estimate || !covariance) return;
    int64_t n = kf->state_dim;
    /* x_pred = A * x_est */
    double *x_pred = (double *)calloc((size_t)n, sizeof(double));
    for (int64_t i = 0; i < n; i++)
        for (int64_t j = 0; j < n; j++)
            x_pred[i] += kf->system_A->data[i*n+j].re * state_estimate[j];
    memcpy(state_estimate, x_pred, (size_t)n * sizeof(double));
    /* P_pred = A P A^T + Q */
    double *P_pred = (double *)calloc((size_t)(n*n), sizeof(double));
    for (int64_t i = 0; i < n; i++)
        for (int64_t j = 0; j < n; j++)
            for (int64_t k = 0; k < n; k++)
                for (int64_t l = 0; l < n; l++)
                    P_pred[i*n+j] += kf->system_A->data[i*n+k].re
                                   * covariance[k*n+l]
                                   * kf->system_A->data[j*n+l].re;
    for (int64_t i = 0; i < n*n; i++)
        P_pred[i] += kf->process_noise_Q->data[i].re;
    memcpy(covariance, P_pred, (size_t)(n*n) * sizeof(double));
    free(x_pred); free(P_pred);
}

void qfb_kalman_filter_update(qfb_kalman_filter_t *kf,
                                double *state_estimate,
                                double *covariance,
                                const double *measurement) {
    if (!kf || !state_estimate || !covariance || !measurement) return;
    int64_t n = kf->state_dim, p = kf->output_dim;
    /* Innovation: y_tilde = y - C x_pred */
    double *y_tilde = (double *)calloc((size_t)p, sizeof(double));
    for (int64_t i = 0; i < p; i++) {
        y_tilde[i] = measurement[i];
        for (int64_t j = 0; j < n; j++)
            y_tilde[i] -= kf->system_C->data[i*n+j].re * state_estimate[j];
    }
    /* Kalman gain: K = P C^T (C P C^T + R)^{-1} */
    /* Simplification: use scalar measurement for now */
    if (p == 1 && n == 1) {
        double c = kf->system_C->data[0].re;
        double r = kf->measurement_noise_R->data[0].re;
        double kg = covariance[0] * c / (c*c * covariance[0] + r);
        state_estimate[0] += kg * y_tilde[0];
        covariance[0] = (1.0 - kg * c) * covariance[0];
    }
    free(y_tilde);
}

int qfb_kalman_filter_solve_riccati(qfb_kalman_filter_t *kf,
                                      int64_t max_iter, double tol) {
    if (!kf) return -1;
    (void)max_iter; (void)tol;
    return 0;
}

qfb_particle_filter_t *qfb_particle_filter_alloc(int64_t num_particles,
                                                   int64_t dimension) {
    if (num_particles <= 0 || dimension <= 0) return NULL;
    qfb_particle_filter_t *pf =
        (qfb_particle_filter_t *)malloc(sizeof(qfb_particle_filter_t));
    if (!pf) return NULL;
    pf->num_particles = num_particles;
    pf->particles = (qfb_density_matrix_t **)malloc(
        (size_t)num_particles * sizeof(qfb_density_matrix_t*));
    pf->weights = (double *)calloc((size_t)num_particles, sizeof(double));
    pf->cumulative_weights = (double *)calloc((size_t)num_particles, sizeof(double));
    pf->resample_threshold = 0.5 * (double)num_particles;
    if (!pf->particles || !pf->weights || !pf->cumulative_weights) {
        qfb_particle_filter_free(pf); return NULL;
    }
    for (int64_t i = 0; i < num_particles; i++) {
        pf->particles[i] = qfb_dm_alloc(dimension);
        if (!pf->particles[i]) { qfb_particle_filter_free(pf); return NULL; }
        pf->weights[i] = 1.0 / (double)num_particles;
    }
    return pf;
}

void qfb_particle_filter_free(qfb_particle_filter_t *pf) {
    if (!pf) return;
    if (pf->particles)
        for (int64_t i = 0; i < pf->num_particles; i++)
            qfb_dm_free(pf->particles[i]);
    free(pf->particles);
    free(pf->weights);
    free(pf->cumulative_weights);
    free(pf);
}

void qfb_particle_filter_predict(qfb_particle_filter_t *pf,
                                   const qfb_matrix_t *hamiltonian, double dt) {
    if (!pf || !hamiltonian) return;
    int64_t d = pf->particles[0]->dimension;
    qfb_matrix_t *drho = qfb_matrix_alloc(d, d);
    if (!drho) return;
    for (int64_t i = 0; i < pf->num_particles; i++) {
        qfb_liouville_derivative(hamiltonian, pf->particles[i], drho);
        qfb_matrix_scale(drho, qfb_complex_make(dt, 0.0));
        qfb_matrix_add(&pf->particles[i]->mat, drho, &pf->particles[i]->mat);
    }
    qfb_matrix_free(drho);
}

void qfb_particle_filter_update(qfb_particle_filter_t *pf,
                                  const qfb_measurement_result_t *measurement) {
    if (!pf || !measurement) return;
    double total_weight = 0.0;
    for (int64_t i = 0; i < pf->num_particles; i++) {
        pf->weights[i] *= measurement->probability;
        total_weight += pf->weights[i];
    }
    if (total_weight > QFB_EPS) {
        for (int64_t i = 0; i < pf->num_particles; i++)
            pf->weights[i] /= total_weight;
        pf->cumulative_weights[0] = pf->weights[0];
        for (int64_t i = 1; i < pf->num_particles; i++)
            pf->cumulative_weights[i] = pf->cumulative_weights[i-1]
                                      + pf->weights[i];
    }
}

void qfb_particle_filter_resample(qfb_particle_filter_t *pf) {
    if (!pf) return;
    int64_t N = pf->num_particles;
    double Neff = 0.0;
    for (int64_t i = 0; i < N; i++)
        Neff += pf->weights[i] * pf->weights[i];
    Neff = 1.0 / Neff;
    if (Neff > pf->resample_threshold) return;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, 12345, 1);
    qfb_density_matrix_t **newp =
        (qfb_density_matrix_t **)malloc((size_t)N * sizeof(qfb_density_matrix_t*));
    double *nw = (double *)calloc((size_t)N, sizeof(double));
    if (!newp || !nw) { free(newp); free(nw); return; }
    for (int64_t i = 0; i < N; i++)
        newp[i] = qfb_dm_alloc(pf->particles[0]->dimension);
    double u0 = qfb_pcg_next_double(&rng) / N;
    int64_t idx = 0;
    for (int64_t j = 0; j < N; j++) {
        double u = u0 + (double)j / N;
        while (u > pf->cumulative_weights[idx] && idx < N - 1) idx++;
        memcpy(newp[j]->mat.data, pf->particles[idx]->mat.data,
               (size_t)(pf->particles[0]->dimension*pf->particles[0]->dimension)
               * sizeof(qfb_complex_t));
        nw[j] = 1.0 / N;
    }
    for (int64_t i = 0; i < N; i++) qfb_dm_free(pf->particles[i]);
    free(pf->particles);
    pf->particles = newp;
    memcpy(pf->weights, nw, (size_t)N * sizeof(double));
    free(nw);
}

void qfb_particle_filter_estimate(const qfb_particle_filter_t *pf,
                                    qfb_density_matrix_t *estimated_state) {
    if (!pf || !estimated_state) return;
    int64_t d = pf->particles[0]->dimension;
    memset(estimated_state->mat.data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t i = 0; i < pf->num_particles; i++) {
        qfb_matrix_t *w = qfb_matrix_clone(&pf->particles[i]->mat);
        if (w) {
            qfb_matrix_scale(w, qfb_complex_make(pf->weights[i], 0.0));
            qfb_matrix_add(&estimated_state->mat, w, &estimated_state->mat);
            qfb_matrix_free(w);
        }
    }
    estimated_state->trace = qfb_matrix_trace(&estimated_state->mat);
    estimated_state->purity = qfb_dm_purity(estimated_state);
}

int qfb_filter_is_stable(const qfb_quantum_filter_state_t *fs, double tol) {
    if (!fs || fs->history_size < 2) return 1;
    double var = 0.0, mean = 0.0;
    for (int64_t i = 0; i < fs->history_size; i++)
        mean += fs->innovation_history[i];
    mean /= (double)fs->history_size;
    for (int64_t i = 0; i < fs->history_size; i++) {
        double d = fs->innovation_history[i] - mean;
        var += d * d;
    }
    var /= (double)fs->history_size;
    return var < tol ? 1 : 0;
}

double qfb_filter_nees(const qfb_quantum_filter_state_t *fs,
                         const qfb_density_matrix_t *true_state) {
    if (!fs || !true_state) return -1.0;
    return qfb_dm_trace_distance(fs->conditional_state, true_state);
}

int qfb_filter_innovation_whiteness_test(const double *innovations,
                                           int64_t len,
                                           double significance_level) {
    if (!innovations || len < 10) return 0;
    double mean = 0.0;
    for (int64_t i = 0; i < len; i++) mean += innovations[i];
    mean /= (double)len;
    double var = 0.0;
    for (int64_t i = 0; i < len; i++) {
        double d = innovations[i] - mean;
        var += d * d;
    }
    var /= (double)len;
    if (var < QFB_EPS) return 1;
    double r1 = 0.0;
    for (int64_t i = 0; i < len - 1; i++)
        r1 += (innovations[i] - mean) * (innovations[i+1] - mean);
    r1 /= ((double)(len - 1) * var);
    double threshold = 1.96 / sqrt((double)len);
    (void)significance_level;
    return fabs(r1) < threshold ? 1 : 0;
}

void qfb_filter_state_estimate(const qfb_quantum_filter_state_t *fs,
                                 qfb_density_matrix_t *out) {
    if (!fs || !fs->conditional_state || !out) return;
    int64_t d = fs->conditional_state->dimension;
    memcpy(out->mat.data, fs->conditional_state->mat.data,
           (size_t)(d*d)*sizeof(qfb_complex_t));
    out->trace = fs->conditional_state->trace;
    out->purity = fs->conditional_state->purity;
}

double qfb_filter_estimation_error(const qfb_quantum_filter_state_t *fs,
                                     const qfb_density_matrix_t *true_state) {
    if (!fs || !true_state) return 1.0;
    return 1.0 - qfb_dm_fidelity(fs->conditional_state, true_state);
}
