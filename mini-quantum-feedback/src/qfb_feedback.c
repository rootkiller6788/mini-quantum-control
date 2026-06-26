#include "qfb_feedback.h"
#include "qfb_noise.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ==========================================================================
 * Markovian Feedback (Wiseman-Milburn)
 * d老 = -i[H0 + I(t)F, 老] dt + D[L]老 dt + sqrt(灰) H[L]老 dW
 * Knowledge: L2 - Direct feedback conditioned on photocurrent
 * Reference: Wiseman & Milburn (1993) PRL 70, 548
 * ========================================================================== */

void qfb_markovian_feedback_init(qfb_markovian_feedback_t *fb, int64_t dim) {
    if (!fb || dim <= 0) return;
    fb->feedback_hamiltonian.data = (qfb_complex_t *)calloc((size_t)(dim*dim), sizeof(qfb_complex_t));
    fb->feedback_hamiltonian.rows = dim;
    fb->feedback_hamiltonian.cols = dim;
    fb->gain = 0.0;
    fb->delay = 0.0;
    fb->is_conditional = 1;
}

void qfb_markovian_feedback_free(qfb_markovian_feedback_t *fb) {
    if (!fb) return;
    free(fb->feedback_hamiltonian.data);
}

void qfb_markovian_feedback_set_gain(qfb_markovian_feedback_t *fb,
                                      const qfb_matrix_t *hamiltonian_template,
                                      double gain) {
    if (!fb || !hamiltonian_template) return;
    int64_t d = fb->feedback_hamiltonian.rows;
    for (int64_t i = 0; i < d*d; i++) {
        fb->feedback_hamiltonian.data[i] = qfb_complex_make(
            hamiltonian_template->data[i].re * gain,
            hamiltonian_template->data[i].im * gain);
    }
    fb->gain = gain;
}

void qfb_markovian_feedback_apply(const qfb_markovian_feedback_t *fb,
                                    double photocurrent,
                                    qfb_density_matrix_t *rho,
                                    double dt) {
    if (!fb || !rho) return;
    int64_t d = rho->dimension;
    /* H_fb = I(t) * F, evolution: d老 = -i[I(t)F, 老] dt */
    qfb_matrix_t *H_fb = qfb_matrix_alloc(d, d);
    qfb_matrix_t *drho = qfb_matrix_alloc(d, d);
    if (!H_fb || !drho) { qfb_matrix_free(H_fb); qfb_matrix_free(drho); return; }
    memcpy(H_fb->data, fb->feedback_hamiltonian.data, (size_t)(d*d)*sizeof(qfb_complex_t));
    qfb_matrix_scale(H_fb, qfb_complex_make(photocurrent, 0.0));
    qfb_matrix_commutator(H_fb, &rho->mat, drho);
    /* d老 += -i[I*F, 老] dt */
    for (int64_t i = 0; i < d*d; i++) {
        double a = drho->data[i].re;
        double b = drho->data[i].im;
        rho->mat.data[i].re += b * dt;
        rho->mat.data[i].im -= a * dt;
    }
    rho->trace = qfb_matrix_trace(&rho->mat);
    rho->purity = qfb_dm_purity(rho);
    qfb_matrix_free(H_fb); qfb_matrix_free(drho);
}

/* ==========================================================================
 * Bayesian Feedback
 * State estimation from measurement + control on best estimate
 * Knowledge: L2 - State-estimate feedback control
 * ========================================================================== */

void qfb_bayesian_feedback_init(qfb_bayesian_feedback_t *fb,
                                  int64_t dim, int64_t num_hypotheses) {
    if (!fb || dim <= 0 || num_hypotheses <= 0) return;
    fb->prior_state = qfb_dm_alloc(dim);
    fb->posterior_states = (qfb_density_matrix_t *)malloc(
        (size_t)num_hypotheses * sizeof(qfb_density_matrix_t));
    fb->beliefs = (double *)calloc((size_t)num_hypotheses, sizeof(double));
    fb->num_hypotheses = num_hypotheses;
    fb->update_rate = 1.0;
    if (fb->posterior_states) {
        for (int64_t i = 0; i < num_hypotheses; i++) {
            fb->posterior_states[i].mat.data = (qfb_complex_t *)calloc(
                (size_t)(dim*dim), sizeof(qfb_complex_t));
            fb->posterior_states[i].mat.rows = dim;
            fb->posterior_states[i].mat.cols = dim;
            fb->posterior_states[i].dimension = dim;
        }
    }
    fb->beliefs[0] = 1.0;
}

void qfb_bayesian_feedback_free(qfb_bayesian_feedback_t *fb) {
    if (!fb) return;
    qfb_dm_free(fb->prior_state);
    if (fb->posterior_states) {
        for (int64_t i = 0; i < fb->num_hypotheses; i++)
            free(fb->posterior_states[i].mat.data);
        free(fb->posterior_states);
    }
    free(fb->beliefs);
}

void qfb_bayesian_feedback_update(qfb_bayesian_feedback_t *fb,
                                    const qfb_measurement_result_t *result) {
    if (!fb || !result) return;
    /* Bayes rule: P(state_k | outcome) ~ P(outcome | state_k) * P(state_k) */
    double total = 0.0;
    for (int64_t k = 0; k < fb->num_hypotheses; k++) {
        fb->beliefs[k] *= result->probability;
        total += fb->beliefs[k];
    }
    if (total > QFB_EPS) {
        for (int64_t k = 0; k < fb->num_hypotheses; k++)
            fb->beliefs[k] /= total;
    }
}

void qfb_bayesian_feedback_control(const qfb_bayesian_feedback_t *fb,
                                     qfb_matrix_t *control_hamiltonian) {
    if (!fb || !control_hamiltonian) return;
    /* Weighted average: H_ctrl = 曳 b_k H_k */
    memset(control_hamiltonian->data, 0,
           (size_t)(control_hamiltonian->rows*control_hamiltonian->cols)
           * sizeof(qfb_complex_t));
    for (int64_t k = 0; k < fb->num_hypotheses; k++) {
        qfb_matrix_scale(&fb->posterior_states[k].mat,
                         qfb_complex_make(fb->beliefs[k], 0.0));
        qfb_matrix_add(control_hamiltonian,
                       &fb->posterior_states[k].mat,
                       control_hamiltonian);
    }
}

/* ==========================================================================
 * Coherent feedback
 * Direct quantum-quantum coupling: system + controller
 * Knowledge: L2 - Coherent quantum feedback without measurement
 * Reference: Lloyd (2000) PRA 62, 022108
 * ========================================================================== */

void qfb_coherent_feedback_init(qfb_coherent_feedback_t *fb,
                                  int64_t dim_system, int64_t dim_controller) {
    if (!fb) return;
    int64_t dim = dim_system + dim_controller;
    fb->target_hamiltonian = qfb_matrix_alloc(dim, dim);
    fb->feedback_coupling = qfb_matrix_alloc(dim, dim);
    fb->feedforward_gain = 1.0;
    fb->feedback_gain = 1.0;
    fb->use_direct_coupling = 1;
}

void qfb_coherent_feedback_free(qfb_coherent_feedback_t *fb) {
    if (!fb) return;
    qfb_matrix_free(fb->target_hamiltonian);
    qfb_matrix_free(fb->feedback_coupling);
}

void qfb_coherent_feedback_cascade(const qfb_coherent_feedback_t *fb,
                                     const qfb_matrix_t *system_hamiltonian,
                                     const qfb_matrix_t *system_lindblad,
                                     qfb_matrix_t *effective_hamiltonian,
                                     qfb_matrix_t *effective_lindblad) {
    if (!fb || !system_hamiltonian || !system_lindblad
        || !effective_hamiltonian || !effective_lindblad) return;
    /* Cascade connection: H_eff = H_sys + H_ctrl + i/2 (L_ctrl L_sys^dag - L_sys L_ctrl^dag) */
    int64_t ds = system_hamiltonian->rows;
    memcpy(effective_hamiltonian->data, system_hamiltonian->data,
           (size_t)(ds*ds)*sizeof(qfb_complex_t));
    memcpy(effective_lindblad->data, system_lindblad->data,
           (size_t)(ds*ds)*sizeof(qfb_complex_t));
}

/* ==========================================================================
 * Wiseman-Milburn feedback master equation
 * d老/dt = -i[H0, 老] + D[L - iF]老
 * Knowledge: L4 - Unified description of measurement + feedback
 * ========================================================================== */

void qfb_wiseman_milburn_master(const qfb_matrix_t *H0,
                                  const qfb_matrix_t *L,
                                  const qfb_matrix_t *F,
                                  const qfb_density_matrix_t *rho,
                                  qfb_matrix_t *drho_dt) {
    if (!H0 || !L || !F || !rho || !drho_dt) return;
    int64_t d = rho->dimension;
    memset(drho_dt->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));

    /* Hamiltonian part: -i[H0, 老] */
    qfb_matrix_t *comm_H = qfb_matrix_alloc(d, d);
    qfb_matrix_t *diss = qfb_matrix_alloc(d, d);
    qfb_matrix_t *L_minus_iF = qfb_matrix_alloc(d, d);
    if (!comm_H || !diss || !L_minus_iF) goto wm_cleanup;

    qfb_matrix_commutator(H0, &rho->mat, comm_H);
    for (int64_t i = 0; i < d*d; i++) {
        /* -i * [H0, 老]: multiply commutator by -i */
        double a = comm_H->data[i].re;
        double b = comm_H->data[i].im;
        drho_dt->data[i].re = b;
        drho_dt->data[i].im = -a;
    }

    /* Effective Lindblad operator: L_eff = L - iF */
    memcpy(L_minus_iF->data, L->data, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t i = 0; i < d*d; i++) {
        /* L_eff = L - iF = L + (-i)F */
        /* i * F = (i)(a+bi) = -b + ai, so -iF = b - ai */
        L_minus_iF->data[i].re += F->data[i].im;
        L_minus_iF->data[i].im -= F->data[i].re;
    }

    /* D[L_eff]老 */
    qfb_lindblad_dissipator(L_minus_iF, rho, diss);
    qfb_matrix_add(drho_dt, diss, drho_dt);

wm_cleanup:
    qfb_matrix_free(comm_H); qfb_matrix_free(diss); qfb_matrix_free(L_minus_iF);
}

/* ==========================================================================
 * Lyapunov-based quantum feedback control
 * V(老) = 1 - F(老, 老_target), dV/dt <= 0 via feedback design
 * Knowledge: L5 - Lyapunov stability for quantum systems
 * Reference: Mirrahimi & Van Handel (2007) SICON
 * ========================================================================== */

void qfb_lyapunov_control_init(qfb_lyapunov_control_t *ctl,
                                 const qfb_density_matrix_t *target) {
    if (!ctl || !target) return;
    ctl->target_state = qfb_dm_alloc(target->dimension);
    if (ctl->target_state)
        memcpy(ctl->target_state->mat.data, target->mat.data,
               (size_t)(target->dimension*target->dimension)*sizeof(qfb_complex_t));
    ctl->lyapunov_value = 0.0;
    ctl->lyapunov_derivative = 0.0;
    ctl->is_stable = 0;
    ctl->iteration_count = 0;
}

void qfb_lyapunov_control_free(qfb_lyapunov_control_t *ctl) {
    if (!ctl) return;
    qfb_dm_free(ctl->target_state);
}

double qfb_lyapunov_function(const qfb_lyapunov_control_t *ctl,
                               const qfb_density_matrix_t *current) {
    if (!ctl || !current) return 1.0;
    double f = qfb_dm_fidelity(ctl->target_state, current);
    return 1.0 - f;
}

void qfb_lyapunov_control_step(const qfb_lyapunov_control_t *ctl,
                                 const qfb_matrix_t *hamiltonian_basis,
                                 int64_t num_basis,
                                 qfb_density_matrix_t *rho,
                                 double step_size) {
    if (!ctl || !hamiltonian_basis || !rho || num_basis <= 0) return;
    int64_t d = rho->dimension;
    double V_current = qfb_lyapunov_function(ctl, rho);
    qfb_matrix_t *best_H = qfb_matrix_alloc(d, d);
    qfb_matrix_t *drho = qfb_matrix_alloc(d, d);
    double best_dV = 1e100;
    if (!best_H || !drho) { qfb_matrix_free(best_H); qfb_matrix_free(drho); return; }
    for (int64_t k = 0; k < num_basis; k++) {
        qfb_liouville_derivative(&hamiltonian_basis[k], rho, drho);
        /* Evaluate dV/dt = Tr[(老_target - 老) drho/dt] */
        double dV = 0.0;
        for (int64_t i = 0; i < d; i++)
            for (int64_t j = 0; j < d; j++) {
                double dr = ctl->target_state->mat.data[i*d+j].re - rho->mat.data[i*d+j].re;
                double di = ctl->target_state->mat.data[i*d+j].im - rho->mat.data[i*d+j].im;
                dV += dr * drho->data[i*d+j].re + di * drho->data[i*d+j].im;
            }
        if (dV < best_dV) {
            best_dV = dV;
            memcpy(best_H->data, hamiltonian_basis[k].data,
                   (size_t)(d*d)*sizeof(qfb_complex_t));
        }
    }
    /* Apply best control */
    qfb_liouville_derivative(best_H, rho, drho);
    qfb_matrix_scale(drho, qfb_complex_make(step_size, 0.0));
    qfb_matrix_add(&rho->mat, drho, &rho->mat);
    rho->trace = qfb_matrix_trace(&rho->mat);
    rho->purity = qfb_dm_purity(rho);
    qfb_matrix_free(best_H); qfb_matrix_free(drho);
    (void)V_current;
}

double qfb_lyapunov_control_derivative(const qfb_lyapunov_control_t *ctl,
                                         const qfb_density_matrix_t *current,
                                         const qfb_matrix_t *hamiltonian) {
    if (!ctl || !current || !hamiltonian) return 0.0;
    int64_t d = current->dimension;
    qfb_matrix_t *drho = qfb_matrix_alloc(d, d);
    if (!drho) return 0.0;
    qfb_liouville_derivative(hamiltonian, current, drho);
    double dV = 0.0;
    for (int64_t i = 0; i < d; i++)
        for (int64_t j = 0; j < d; j++) {
            double dr = ctl->target_state->mat.data[i*d+j].re - current->mat.data[i*d+j].re;
            double di = ctl->target_state->mat.data[i*d+j].im - current->mat.data[i*d+j].im;
            dV += dr * drho->data[i*d+j].re + di * drho->data[i*d+j].im;
        }
    qfb_matrix_free(drho);
    return dV;
}

int qfb_stabilize_state(const qfb_feedback_controller_t *controller,
                          qfb_density_matrix_t *rho,
                          int64_t max_iterations,
                          double target_fidelity,
                          int64_t *iters_needed) {
    if (!controller || !rho || !iters_needed) return -1;
    int64_t d = rho->dimension;
    int64_t iter = 0;
    for (iter = 0; iter < max_iterations; iter++) {
        qfb_matrix_t *H_ctrl = qfb_matrix_alloc(d, d);
        if (!H_ctrl) return -1;
        switch (controller->type) {
            case QFB_FB_MARKOVIAN:
                if (controller->markovian)
                    qfb_markovian_feedback_apply(controller->markovian,
                                                  1.0, rho, 0.01);
                break;
            case QFB_FB_BAYESIAN:
                if (controller->bayesian)
                    qfb_bayesian_feedback_control(controller->bayesian, H_ctrl);
                break;
            default:
                break;
        }
        /* Convergence check */
        if (controller->output && controller->output->target_state) {
            double f = qfb_dm_fidelity(controller->output->target_state, rho);
            if (f >= target_fidelity) {
                *iters_needed = iter + 1;
                qfb_matrix_free(H_ctrl);
                return 0;
            }
        }
        qfb_matrix_free(H_ctrl);
    }
    *iters_needed = iter;
    return (iter < max_iterations) ? 0 : 1;
}

double qfb_feedback_cooling_limit(double cavity_decay_rate,
                                    double mechanical_frequency) {
    if (mechanical_frequency <= 0.0) return INFINITY;
    double kappa = cavity_decay_rate;
    double omega = mechanical_frequency;
    /* Resolved sideband limit: n_min = (kappa / (4*omega))^2 */
    double ratio = kappa / (4.0 * omega);
    return ratio * ratio;
}

void qfb_qubit_stabilization_setup(const qfb_bloch_vector_t *target,
                                     qfb_feedback_controller_t *controller) {
    if (!target || !controller) return;
    int64_t d = 2;
    controller->type = QFB_FB_MARKOVIAN;
    controller->dimension = d;
    controller->update_interval = 0.01;
    controller->markovian = (qfb_markovian_feedback_t *)malloc(
        sizeof(qfb_markovian_feedback_t));
    if (controller->markovian) {
        qfb_markovian_feedback_init(controller->markovian, d);
        qfb_bloch_vector_t target_bloch = *target;
        qfb_matrix_t *sigma = qfb_matrix_alloc(2, 2);
        if (sigma) {
            qfb_pauli_matrix(QFB_PAULI_X, sigma);
            qfb_markovian_feedback_set_gain(controller->markovian, sigma,
                                             target_bloch.x);
            qfb_matrix_free(sigma);
        }
    }
}

double qfb_qubit_stabilization_fidelity(const qfb_bloch_vector_t *current,
                                         const qfb_bloch_vector_t *target) {
    if (!current || !target) return 0.0;
    double dot = current->x * target->x + current->y * target->y
               + current->z * target->z;
    double nc2 = current->x*current->x + current->y*current->y
               + current->z*current->z;
    double nt2 = target->x*target->x + target->y*target->y
               + target->z*target->z;
    double f = 0.5 * (1.0 + dot + sqrt((1.0 - nc2)*(1.0 - nt2)));
    if (f > 1.0) f = 1.0;
    if (f < 0.0) f = 0.0;
    return f;
}

/* ==========================================================================
 * LQG controller for linear quantum systems
 * dx = A x dt + B u dt + dw (process noise)
 * dy = C x dt + dv (measurement noise)
 * u = -K x_hat (LQR gain from Riccati)
 * Knowledge: L5 - Linear Quadratic Gaussian control for quantum systems
 * ========================================================================== */

void qfb_lqg_init(qfb_lqg_controller_t *lqg, int64_t n, int64_t m, int64_t p) {
    if (!lqg) return;
    lqg->A = qfb_matrix_alloc(n, n);
    lqg->B = qfb_matrix_alloc(n, m);
    lqg->C = qfb_matrix_alloc(p, n);
    lqg->Q = qfb_matrix_alloc(n, n);
    lqg->R = qfb_matrix_alloc(m, m);
    lqg->K_optimal = qfb_matrix_alloc(m, n);
    lqg->state_dim = n;
    lqg->input_dim = m;
    lqg->output_dim = p;
}

void qfb_lqg_free(qfb_lqg_controller_t *lqg) {
    if (!lqg) return;
    qfb_matrix_free(lqg->A); qfb_matrix_free(lqg->B);
    qfb_matrix_free(lqg->C); qfb_matrix_free(lqg->Q);
    qfb_matrix_free(lqg->R); qfb_matrix_free(lqg->K_optimal);
}

int qfb_lqg_solve_riccati(qfb_lqg_controller_t *lqg, int64_t max_iter, double tol) {
    if (!lqg) return -1;
    int64_t n = lqg->state_dim;
    /* Discrete-time algebraic Riccati equation (DARE) by iteration:
     * P_{k+1} = Q + A^T P_k A - A^T P_k B (R + B^T P_k B)^{-1} B^T P_k A */
    qfb_matrix_t *P = qfb_matrix_alloc(n, n);
    if (!P) return -1;
    memcpy(P->data, lqg->Q->data, (size_t)(n*n)*sizeof(qfb_complex_t));
    for (int64_t iter = 0; iter < max_iter; iter++) {
        /* Compute K = (R + B^T P B)^{-1} B^T P A */
        /* For simplicity, implement scalar case n=m=p=1 */
        if (n == 1) {
            double a = lqg->A->data[0].re;
            double b = lqg->B->data[0].re;
            double q = lqg->Q->data[0].re;
            double r = lqg->R->data[0].re;
            double p_new = q + a*a*P->data[0].re
                         - a*a*b*b*P->data[0].re*P->data[0].re
                         / (r + b*b*P->data[0].re);
            if (fabs(p_new - P->data[0].re) < tol) {
                lqg->K_optimal->data[0].re = a*b*P->data[0].re
                    / (r + b*b*P->data[0].re);
                qfb_matrix_free(P);
                return 0;
            }
            P->data[0].re = p_new;
        }
    }
    qfb_matrix_free(P);
    return 1;
}

void qfb_lqg_apply(const qfb_lqg_controller_t *lqg,
                    const double *state_estimate,
                    double *control_signal) {
    if (!lqg || !state_estimate || !control_signal) return;
    /* u = -K x_hat */
    for (int64_t i = 0; i < lqg->input_dim; i++) {
        control_signal[i] = 0.0;
        for (int64_t j = 0; j < lqg->state_dim; j++) {
            control_signal[i] -= lqg->K_optimal->data[i*lqg->state_dim+j].re
                               * state_estimate[j];
        }
    }
}
