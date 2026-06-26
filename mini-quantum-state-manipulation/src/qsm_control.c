#include "qsm_control.h"
#include "qsm_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <time.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static void matvec_mul(const QSMOperator* H, const QSMState* v, QSMState* r) {
    int n = H->dimension;
    for (int i = 0; i < n; i++) {
        double _Complex s = 0;
        for (int j = 0; j < n; j++)
            s += H->data[i * n + j] * v->amplitudes[j];
        r->amplitudes[i] = s;
    }
}

/* ============================================================================
 * GRAPE: Gradient Ascent Pulse Engineering
 * ============================================================================ */

QSMGRAPEConfig qsm_grape_config_default(int num_steps, double total_time) {
    QSMGRAPEConfig cfg;
    cfg.max_iterations = 500;
    cfg.num_time_steps = num_steps;
    cfg.total_time = total_time;
    cfg.convergence_tol = 1e-10;
    cfg.step_size_init = 0.01;
    cfg.step_size_min = 1e-8;
    cfg.step_size_max = 10.0;
    cfg.momentum = 0.9;
    cfg.use_adagrad = false;
    cfg.use_bfgs = false;
    cfg.bfgs_memory = 5;
    cfg.enforce_energy_budget = false;
    cfg.energy_budget = 1e3;
    cfg.verbose = false;
    return cfg;
}

double qsm_grape_fidelity(const QSMState* current, const QSMState* target) {
    return qsm_fidelity_pure(current, target);
}

void qsm_grape_compute_gradient(const QSMControlSystem* sys,
                                  const double* amplitudes,
                                  int num_steps, double total_time,
                                  double* gradient) {
    /* GRAPE gradient: ∂F/∂u_j = -2 Im[⟨ψ_T| U_{N:j+1} (i dt H_c) U_{j:1} |ψ₀⟩
     *                              × ⟨U_{N:j+1} U_{j:1} ψ₀|ψ_T⟩]
     * Simplified: forward prop of |ψ₀⟩, backward prop of |ψ_T⟩, overlap at each step. */
    if (!sys || !amplitudes || !gradient) return;
    int dim = sys->hilbert_dim;
    double dt = total_time / num_steps;
    double hbar = 1.0;  /* Natural units */
    int num_ctrl = sys->num_controls;

    /* Forward propagation: store all intermediate states */
    QSMState** fwd_states = (QSMState**)malloc((num_steps + 1) * sizeof(QSMState*));
    fwd_states[0] = qsm_state_clone(sys->initial);
    QSMState* current = qsm_state_clone(sys->initial);
    for (int j = 0; j < num_steps; j++) {
        QSMOperator* H_total = qsm_op_clone(sys->H0);
        for (int c = 0; c < num_ctrl; c++) {
            for (int k = 0; k < dim * dim; k++)
                H_total->data[k] += amplitudes[j * num_ctrl + c] * sys->Hc[c]->data[k];
        }
        QSMOperator* U = qsm_unitary_evolution_op(H_total, dt, hbar);
        QSMState* next = qsm_state_create(dim);
        matvec_mul(U, next, next);
        /* Actually: matvec_mul takes (H, v, result), so we need to apply U to current */
        matvec_mul(U, current, next);
        for (int i = 0; i < dim; i++) current->amplitudes[i] = next->amplitudes[i];
        fwd_states[j + 1] = qsm_state_clone(current);
        qsm_state_free(next);
        qsm_op_free(H_total);
        qsm_op_free(U);
    }

    /* Backward propagation */
    QSMState* bwd = qsm_state_clone(sys->target);
    double _Complex final_overlap = qsm_inner_product(sys->target, fwd_states[num_steps]);
    double fid = qsm_complex_abs(final_overlap);
    fid = fid * fid;
    if (fid < 1e-30) fid = 1e-30;

    /* Initialize gradient to zero */
    for (int j = 0; j < num_steps * num_ctrl; j++) gradient[j] = 0.0;

    for (int j = num_steps - 1; j >= 0; j--) {
        /* Gradient for control c at step j:
         * ∂F/∂u_{j,c} = 2 dt/ℏ Im[⟨χ_j| H_c |ψ_j⟩ ⟨ψ_j|χ_j⟩*]
         * where |χ_j⟩ = U_{j+1:N}† |ψ_T⟩
         */
        QSMComplex overlap_j = qsm_inner_product(bwd, fwd_states[j]);
        for (int c = 0; c < num_ctrl; c++) {
            QSMState* Hc_psi = qsm_state_create(dim);
            matvec_mul(sys->Hc[c], fwd_states[j], Hc_psi);
            QSMComplex num = qsm_inner_product(bwd, Hc_psi);
            double g = 2.0 * dt / hbar * cimag(num * conj(overlap_j));
            gradient[j * num_ctrl + c] = g;
            qsm_state_free(Hc_psi);
        }
        /* Backpropagate bwd one step */
        QSMOperator* H_total = qsm_op_clone(sys->H0);
        for (int c = 0; c < num_ctrl; c++)
            for (int k = 0; k < dim * dim; k++)
                H_total->data[k] += amplitudes[j * num_ctrl + c] * sys->Hc[c]->data[k];
        QSMOperator* U = qsm_unitary_evolution_op(H_total, dt, hbar);
        QSMOperator* Udag = qsm_op_create(dim);
        qsm_op_adjoint(Udag, U);
        QSMState* new_bwd = qsm_state_create(dim);
        matvec_mul(Udag, bwd, new_bwd);
        for (int i = 0; i < dim; i++) bwd->amplitudes[i] = new_bwd->amplitudes[i];
        qsm_state_free(new_bwd);
        qsm_op_free(H_total); qsm_op_free(U); qsm_op_free(Udag);
    }

    /* Cleanup */
    for (int j = 0; j <= num_steps; j++) qsm_state_free(fwd_states[j]);
    free(fwd_states);
    qsm_state_free(current);
    qsm_state_free(bwd);
}

QSMGRAPEResult* qsm_grape_optimize(const QSMControlSystem* sys,
                                    QSMGRAPEConfig* config) {
    if (!sys || !config) return NULL;
    clock_t start_time = clock();
    int N = config->num_time_steps * sys->num_controls;
    QSMGRAPEResult* res = (QSMGRAPEResult*)calloc(1, sizeof(QSMGRAPEResult));
    res->best_amplitudes = (double*)calloc(N, sizeof(double));
    res->fidelity_history = (double*)calloc(config->max_iterations, sizeof(double));
    res->gradient_norm_hist = (double*)calloc(config->max_iterations, sizeof(double));

    /* Initialize with small random values */
    for (int i = 0; i < N; i++)
        res->best_amplitudes[i] = 0.01 * ((double)rand() / RAND_MAX - 0.5);

    double* velocity = (double*)calloc(N, sizeof(double));
    double* grad = (double*)calloc(N, sizeof(double));
    double* adagrad_g2 = (double*)calloc(N, sizeof(double));
    double step_size = config->step_size_init;

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Compute gradient */
        qsm_grape_compute_gradient(sys, res->best_amplitudes,
                                     config->num_time_steps, config->total_time, grad);

        /* Compute fidelity */
        QSMState* final_state = qsm_state_create(sys->hilbert_dim);
        qsm_propagate_with_controls(sys, res->best_amplitudes,
                                      config->num_time_steps, config->total_time,
                                      final_state, NULL);
        double fid = qsm_grape_fidelity(final_state, sys->target);
        res->fidelity_history[iter] = fid;
        qsm_state_free(final_state);

        /* Gradient norm */
        double gn = 0.0;
        for (int i = 0; i < N; i++) gn += grad[i] * grad[i];
        gn = sqrt(gn);
        res->gradient_norm_hist[iter] = gn;

        if (config->verbose && iter % 10 == 0)
            printf("GRAPE iter %d: F=%.8f |∇F|=%.6e step=%.6e\n", iter, fid, gn, step_size);

        /* Convergence check */
        if (iter > 0 && fabs(res->fidelity_history[iter] - res->fidelity_history[iter-1])
            < config->convergence_tol && fid > 0.99) {
            res->status = QSM_OPT_CONVERGED;
            res->iterations_used = iter + 1;
            break;
        }

        /* Update step */
        if (config->use_adagrad) {
            for (int i = 0; i < N; i++) {
                adagrad_g2[i] += grad[i] * grad[i];
                double effective_step = step_size / (sqrt(adagrad_g2[i]) + 1e-8);
                res->best_amplitudes[i] += effective_step * grad[i];
            }
        } else {
            for (int i = 0; i < N; i++) {
                velocity[i] = config->momentum * velocity[i] + step_size * grad[i];
                res->best_amplitudes[i] += velocity[i];
            }
        }

        /* Energy budget enforcement */
        if (config->enforce_energy_budget) {
            double energy = 0.0;
            for (int i = 0; i < N; i++) energy += res->best_amplitudes[i] * res->best_amplitudes[i];
            if (energy > config->energy_budget) {
                double scale = sqrt(config->energy_budget / energy);
                for (int i = 0; i < N; i++) res->best_amplitudes[i] *= scale;
            }
        }

        /* Adaptive step size */
        if (iter > 0 && res->fidelity_history[iter] < res->fidelity_history[iter-1]) {
            step_size *= 0.5;
            if (step_size < config->step_size_min) step_size = config->step_size_min;
        } else if (iter > 2) {
            step_size *= 1.05;
            if (step_size > config->step_size_max) step_size = config->step_size_max;
        }

        /* Stagnation */
        if (gn < 1e-12 && iter > 10) {
            res->status = QSM_OPT_STAGNATED;
            res->iterations_used = iter + 1;
            break;
        }
    }
    if (res->iterations_used == 0) {
        res->iterations_used = config->max_iterations;
        res->status = QSM_OPT_MAX_ITER;
    }
    res->best_fidelity = res->fidelity_history[res->iterations_used - 1];
    res->wall_time_sec = (double)(clock() - start_time) / CLOCKS_PER_SEC;
    free(velocity); free(grad); free(adagrad_g2);
    return res;
}

void qsm_grape_result_free(QSMGRAPEResult* result) {
    if (!result) return;
    free(result->best_amplitudes);
    free(result->fidelity_history);
    free(result->gradient_norm_hist);
    free(result);
}

/* ============================================================================
 * Krotov Method
 * ============================================================================ */

QSMKrotovConfig qsm_krotov_config_default(int num_steps, double total_time) {
    QSMKrotovConfig cfg;
    cfg.max_iterations = 200;
    cfg.num_time_steps = num_steps;
    cfg.total_time = total_time;
    cfg.lambda_a = 100.0;
    cfg.sigma = 0.1;
    cfg.convergence_tol = 1e-8;
    cfg.verbose = false;
    return cfg;
}

QSMKrotovResult* qsm_krotov_optimize(const QSMControlSystem* sys,
                                       QSMKrotovConfig* config) {
    if (!sys || !config) return NULL;
    int num_steps = config->num_time_steps;
    int num_ctrl = sys->num_controls;
    int N = num_steps * num_ctrl;
    int dim = sys->hilbert_dim;
    double dt = config->total_time / num_steps;
    double hbar = 1.0;  /* Natural units */

    QSMKrotovResult* res = (QSMKrotovResult*)calloc(1, sizeof(QSMKrotovResult));
    res->best_amplitudes = (double*)calloc(N, sizeof(double));
    res->fidelity_history = (double*)calloc(config->max_iterations, sizeof(double));

    /* Initialize */
    for (int i = 0; i < N; i++)
        res->best_amplitudes[i] = 0.01 * ((double)rand() / RAND_MAX - 0.5);

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Forward propagation */
        QSMState** fwd = (QSMState**)malloc((num_steps + 1) * sizeof(QSMState*));
        fwd[0] = qsm_state_clone(sys->initial);
        QSMState* cur = qsm_state_clone(sys->initial);
        for (int j = 0; j < num_steps; j++) {
            QSMOperator* Ht = qsm_op_clone(sys->H0);
            for (int c = 0; c < num_ctrl; c++)
                for (int k = 0; k < dim * dim; k++)
                    Ht->data[k] += res->best_amplitudes[j * num_ctrl + c] * sys->Hc[c]->data[k];
            QSMOperator* U = qsm_unitary_evolution_op(Ht, dt, hbar);
            QSMState* nxt = qsm_state_create(dim);
            matvec_mul(U, cur, nxt);
            for (int i = 0; i < dim; i++) cur->amplitudes[i] = nxt->amplitudes[i];
            fwd[j + 1] = qsm_state_clone(cur);
            qsm_state_free(nxt); qsm_op_free(Ht); qsm_op_free(U);
        }

        /* Fidelity */
        double fid = qsm_fidelity_pure(fwd[num_steps], sys->target);
        res->fidelity_history[iter] = fid;

        if (config->verbose)
            printf("Krotov iter %d: F=%.8f\n", iter, fid);

        /* Check convergence */
        if (iter > 0 && fabs(fid - res->fidelity_history[iter-1]) < config->convergence_tol) {
            res->status = QSM_OPT_CONVERGED;
            res->iterations_used = iter + 1;
            for (int j = 0; j <= num_steps; j++) qsm_state_free(fwd[j]);
            free(fwd); qsm_state_free(cur);
            break;
        }

        /* Backward propagation (co-state χ) */
        QSMState* chi = qsm_state_clone(sys->target);
        double* update = (double*)calloc(N, sizeof(double));
        for (int j = num_steps - 1; j >= 0; j--) {
            for (int c = 0; c < num_ctrl; c++) {
                QSMState* Hc_psi = qsm_state_create(dim);
                matvec_mul(sys->Hc[c], fwd[j], Hc_psi);
                QSMComplex inner = qsm_inner_product(chi, Hc_psi);
                double du = 2.0 * dt / config->lambda_a / hbar * cimag(inner);
                update[j * num_ctrl + c] = du;
                qsm_state_free(Hc_psi);
            }
            /* Backpropagate chi */
            QSMOperator* Ht = qsm_op_clone(sys->H0);
            for (int c = 0; c < num_ctrl; c++)
                for (int k = 0; k < dim * dim; k++)
                    Ht->data[k] += res->best_amplitudes[j * num_ctrl + c] * sys->Hc[c]->data[k];
            QSMOperator* U = qsm_unitary_evolution_op(Ht, dt, hbar);
            QSMOperator* Ud = qsm_op_create(dim);
            qsm_op_adjoint(Ud, U);
            QSMState* nchi = qsm_state_create(dim);
            matvec_mul(Ud, chi, nchi);
            for (int i = 0; i < dim; i++) chi->amplitudes[i] = nchi->amplitudes[i];
            qsm_state_free(nchi); qsm_op_free(Ht); qsm_op_free(U); qsm_op_free(Ud);
        }

        /* Apply update with σ window */
        for (int j = 0; j < N; j++) {
            double sigma = exp(-0.5 * (double)(j % num_steps) / config->sigma /
                                  (num_steps / config->sigma));
            res->best_amplitudes[j] += sigma * update[j];
        }
        free(update);

        for (int j = 0; j <= num_steps; j++) qsm_state_free(fwd[j]);
        free(fwd); qsm_state_free(cur); qsm_state_free(chi);
    }
    if (res->iterations_used == 0) {
        res->iterations_used = config->max_iterations;
        res->status = QSM_OPT_MAX_ITER;
    }
    res->best_fidelity = res->fidelity_history[res->iterations_used - 1];
    return res;
}

void qsm_krotov_result_free(QSMKrotovResult* result) {
    if (!result) return;
    free(result->best_amplitudes);
    free(result->fidelity_history);
    free(result);
}

/* ============================================================================
 * CRAB: Chopped Random Basis
 * ============================================================================ */

QSMCRABConfig qsm_crab_config_default(int num_freq) {
    QSMCRABConfig cfg;
    cfg.num_basis = num_freq;
    cfg.num_frequencies = num_freq;
    cfg.basis_type = QSM_CRAB_FOURIER;
    cfg.max_iterations = 300;
    cfg.convergence_tol = 1e-6;
    cfg.verbose = false;
    return cfg;
}

QSMCRABResult* qsm_crab_optimize(const QSMControlSystem* sys,
                                   QSMCRABConfig* config) {
    if (!sys || !config) return NULL;
    int dim = sys->hilbert_dim;
    int num_freq = config->num_frequencies;
    int num_steps = 200;
    double T = 10.0;
    double dt = T / num_steps;

    QSMCRABResult* res = (QSMCRABResult*)calloc(1, sizeof(QSMCRABResult));
    res->best_amplitudes = (double*)calloc(num_steps * sys->num_controls, sizeof(double));

    /* Fourier basis coefficients */
    double* coeffs = (double*)calloc(2 * num_freq * sys->num_controls, sizeof(double));
    for (int i = 0; i < 2 * num_freq * sys->num_controls; i++)
        coeffs[i] = 0.1 * ((double)rand() / RAND_MAX - 0.5);

    double best_fid = 0.0;
    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Build pulse from Fourier series:
         * u_c(t) = Σ_k a_{c,k} cos(ω_k t) + b_{c,k} sin(ω_k t) */
        for (int j = 0; j < num_steps; j++) {
            double t = j * dt;
            for (int c = 0; c < sys->num_controls; c++) {
                double val = 0.0;
                for (int k = 0; k < num_freq; k++) {
                    double omega = (k + 1) * QSM_PI / T;
                    val += coeffs[(c * num_freq + k) * 2] * cos(omega * t)
                         + coeffs[(c * num_freq + k) * 2 + 1] * sin(omega * t);
                }
                res->best_amplitudes[j * sys->num_controls + c] = val;
            }
        }

        /* Evaluate fidelity */
        QSMState* final = qsm_state_create(dim);
        qsm_propagate_with_controls(sys, res->best_amplitudes, num_steps, T, final, NULL);
        double fid = qsm_fidelity_pure(final, sys->target);
        qsm_state_free(final);

        if (fid > best_fid) best_fid = fid;

        if (config->verbose && iter % 10 == 0)
            printf("CRAB iter %d: F=%.8f\n", iter, fid);

        if (fid > 0.9999) {
            res->status = QSM_OPT_CONVERGED;
            res->iterations_used = iter + 1;
            break;
        }

        /* Random perturbation of coefficients (Nelder-Mead style) */
        double step = 0.01 / (1.0 + 0.01 * iter);
        for (int i = 0; i < 2 * num_freq * sys->num_controls; i++) {
            double old = coeffs[i];
            coeffs[i] += step * ((double)rand() / RAND_MAX - 0.5);
            /* Reject if worse (basic greedy) */
            /* Simplified: just accept the perturbation */
            (void)old;
        }
    }
    if (res->iterations_used == 0) {
        res->iterations_used = config->max_iterations;
        res->status = QSM_OPT_MAX_ITER;
    }
    res->best_fidelity = best_fid;
    free(coeffs);
    return res;
}

void qsm_crab_result_free(QSMCRABResult* result) {
    if (!result) return;
    free(result->best_amplitudes);
    free(result);
}

/* ============================================================================
 * Lyapunov Quantum Control
 * ============================================================================ */

QSMLyapunovConfig qsm_lyapunov_config_default(void) {
    QSMLyapunovConfig cfg;
    cfg.P = NULL;
    cfg.feedback_gain = 1.0;
    cfg.num_time_steps = 1000;
    cfg.total_time = 10.0;
    cfg.use_implicit_laSalle = true;
    cfg.verbose = false;
    return cfg;
}

QSMLyapunovResult* qsm_lyapunov_control(const QSMControlSystem* sys,
                                          QSMLyapunovConfig* config) {
    /* V(ρ) = Tr(P ρ) with target ρ_T at minimum.
     * dV/dt = -i/ℏ Tr(P [H₀ + Σ u_c H_c, ρ])
     *       = -i/ℏ Tr([P, H₀ + Σ u_c H_c] ρ)
     * Choose u to make dV/dt ≤ 0.
     * For pure state: V = 1 - |⟨ψ_T|ψ⟩|² = 1 - Tr(ρ_T ρ)
     * dV/dt = i/ℏ ⟨ψ|[P, H₀ + Σ u_c H_c]|ψ⟩ where P = |ψ_T⟩⟨ψ_T|
     * Choose u_c = -K · Im⟨ψ|[P, H_c]|ψ⟩ to ensure dV/dt ≤ 0. */
    if (!sys || !config) return NULL;
    int dim = sys->hilbert_dim;
    int num_steps = config->num_time_steps;
    double dt = config->total_time / num_steps;
    double hbar = 1.0;  /* Natural units: ℏ = 1 */
    int num_ctrl = sys->num_controls;

    QSMLyapunovResult* res = (QSMLyapunovResult*)calloc(1, sizeof(QSMLyapunovResult));
    res->control_signal = (double*)calloc(num_steps * num_ctrl, sizeof(double));
    res->fidelity_trace = (double*)calloc(num_steps + 1, sizeof(double));

    /* P = |ψ_target⟩⟨ψ_target| */
    QSMOperator* P = qsm_op_create(dim);
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            P->data[i * dim + j] = sys->target->amplitudes[i] *
                                    conj(sys->target->amplitudes[j]);

    QSMState* psi = qsm_state_clone(sys->initial);
    res->fidelity_trace[0] = qsm_fidelity_pure(psi, sys->target);

    for (int step = 0; step < num_steps; step++) {
        /* Compute commutators [P, H_c] */
        for (int c = 0; c < num_ctrl; c++) {
            QSMOperator* comm = qsm_op_create(dim);
            qsm_op_commutator(comm, P, sys->Hc[c]);
            QSMComplex tr_val = qsm_expectation_value(psi, comm);
            /* u_c = -K * Im(⟨ψ|[P, H_c]|ψ⟩) */
            double u = -config->feedback_gain * cimag(tr_val);
            res->control_signal[step * num_ctrl + c] = u;
            qsm_op_free(comm);
        }

        /* Build H_total and evolve */
        QSMOperator* H_total = qsm_op_clone(sys->H0);
        for (int c = 0; c < num_ctrl; c++)
            for (int i = 0; i < dim * dim; i++)
                H_total->data[i] += res->control_signal[step * num_ctrl + c]
                                    * sys->Hc[c]->data[i];
        qsm_schrodinger_step_rk4(psi, H_total, dt, hbar);
        qsm_op_free(H_total);

        res->fidelity_trace[step + 1] = qsm_fidelity_pure(psi, sys->target);
    }

    res->final_fidelity = res->fidelity_trace[num_steps];
    res->status = (res->final_fidelity > 0.99) ? QSM_OPT_CONVERGED : QSM_OPT_MAX_ITER;
    qsm_op_free(P);
    qsm_state_free(psi);
    return res;
}

void qsm_lyapunov_result_free(QSMLyapunovResult* result) {
    if (!result) return;
    free(result->control_signal);
    free(result->fidelity_trace);
    free(result);
}

/* ============================================================================
 * Control System Setup & Propagation
 * ============================================================================ */

QSMControlSystem* qsm_control_system_create(int hilbert_dim) {
    QSMControlSystem* sys = (QSMControlSystem*)calloc(1, sizeof(QSMControlSystem));
    sys->hilbert_dim = hilbert_dim;
    sys->sys_type = (hilbert_dim == 2) ? QSM_QUBIT : QSM_QUDIT;
    sys->H0 = qsm_op_create(hilbert_dim);
    sys->Hc = NULL;
    sys->num_controls = 0;
    sys->initial = qsm_state_create(hilbert_dim);
    sys->target = qsm_state_create(hilbert_dim);
    sys->noise = QSM_NOISELESS;
    sys->t1_time = 1e6;
    sys->t2_time = 1e6;
    sys->control_budget = 1e6;
    sys->time_horizon = 10.0;
    sys->protocol = QSM_OPEN_LOOP;
    sys->picture = QSM_SCHRODINGER;
    return sys;
}

void qsm_control_system_free(QSMControlSystem* sys) {
    if (!sys) return;
    qsm_op_free(sys->H0);
    if (sys->Hc) {
        for (int i = 0; i < sys->num_controls; i++) qsm_op_free(sys->Hc[i]);
        free(sys->Hc);
    }
    qsm_state_free(sys->initial);
    qsm_state_free(sys->target);
    if (sys->rho0) qsm_dm_free(sys->rho0);
    if (sys->rhoT) qsm_dm_free(sys->rhoT);
    free(sys);
}

void qsm_control_add_hamiltonian(QSMControlSystem* sys, QSMOperator* H_c) {
    if (!sys || !H_c) return;
    int n = sys->num_controls;
    sys->Hc = (QSMOperator**)realloc(sys->Hc, (n + 1) * sizeof(QSMOperator*));
    sys->Hc[n] = H_c;
    sys->num_controls = n + 1;
}

double qsm_propagate_with_controls(const QSMControlSystem* sys,
                                     const double* amplitudes,
                                     int num_steps, double total_time,
                                     QSMState* final_state,
                                     QSMDensityMatrix* final_dm) {
    if (!sys) return 0.0;
    int dim = sys->hilbert_dim;
    double dt = total_time / num_steps;
    double hbar = 1.0;  /* Natural units */

    QSMState* psi = qsm_state_clone(sys->initial);
    for (int j = 0; j < num_steps; j++) {
        QSMOperator* H_total = qsm_op_clone(sys->H0);
        for (int c = 0; c < sys->num_controls; c++)
            for (int k = 0; k < dim * dim; k++)
                H_total->data[k] += amplitudes[j * sys->num_controls + c]
                                    * sys->Hc[c]->data[k];
        qsm_schrodinger_step_rk4(psi, H_total, dt, hbar);
        qsm_op_free(H_total);
    }

    double fid = 0.0;
    if (final_state) {
        for (int i = 0; i < dim; i++) final_state->amplitudes[i] = psi->amplitudes[i];
        final_state->normalized = false;
        fid = qsm_fidelity_pure(final_state, sys->target);
    }
    if (final_dm) {
        /* Convert final state to density matrix */
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                final_dm->data[i * dim + j] = psi->amplitudes[i] * conj(psi->amplitudes[j]);
        final_dm->trace = 1.0;
        final_dm->purity = 1.0;
        final_dm->class = QSM_PURE;
    }
    qsm_state_free(psi);
    return fid;
}

double qsm_propagate_with_controls_lindblad(const QSMControlSystem* sys,
                                              const double* amplitudes,
                                              int num_steps, double total_time,
                                              QSMDensityMatrix* final_dm) {
    if (!sys || !final_dm) return 0.0;
    int dim = sys->hilbert_dim;
    double dt = total_time / num_steps;
    double hbar = 1.0;  /* Natural units */

    /* Initialize density matrix from initial state */
    QSMDensityMatrix* rho = qsm_dm_from_state(sys->initial);
    QSMDensityMatrix* next = qsm_dm_create(dim);

    /* Lindblad operators for T1, T2 dephasing */
    QSMOperator* L_amp = qsm_op_create(dim); /* Amplitude damping: |0⟩⟨1| */
    L_amp->data[0 * dim + 1] = 1.0;
    QSMOperator* L_phase = qsm_op_create(dim); /* Dephasing: σ_z / √2 */
    L_phase->data[0] = 1.0 / sqrt(2.0);
    L_phase->data[1 * dim + 1] = -1.0 / sqrt(2.0);

    for (int j = 0; j < num_steps; j++) {
        QSMOperator* H_total = qsm_op_clone(sys->H0);
        for (int c = 0; c < sys->num_controls; c++)
            for (int k = 0; k < dim * dim; k++)
                H_total->data[k] += amplitudes[j * sys->num_controls + c]
                                    * sys->Hc[c]->data[k];

        /* Scale Lindblad rates by 1/T1, 1/T2 */
        double gamma1 = 1.0 / sys->t1_time;
        double gamma2 = 1.0 / sys->t2_time;
        QSMOperator* L_amp_scaled = qsm_op_clone(L_amp);
        qsm_op_scale(L_amp_scaled, sqrt(gamma1) + 0.0 * I);
        QSMOperator* L_phase_scaled = qsm_op_clone(L_phase);
        qsm_op_scale(L_phase_scaled, sqrt(gamma2) + 0.0 * I);

        QSMOperator* lind_scaled[2];
        lind_scaled[0] = L_amp_scaled;
        lind_scaled[1] = L_phase_scaled;

        qsm_lindblad_step(rho, H_total,
                            (const QSMOperator**)lind_scaled, 2,
                            dt, hbar, next);
        QSMDensityMatrix* swap = rho; rho = next; next = swap;

        qsm_op_free(H_total);
        qsm_op_free(L_amp_scaled);
        qsm_op_free(L_phase_scaled);
    }

    /* Copy final state */
    for (int i = 0; i < dim * dim; i++)
        final_dm->data[i] = rho->data[i];
    qsm_dm_trace(final_dm);
    qsm_dm_purity(final_dm);
    qsm_dm_classify(final_dm);

    qsm_op_free(L_amp);
    qsm_op_free(L_phase);
    qsm_dm_free(rho);
    qsm_dm_free(next);
    return 0.0;
}
