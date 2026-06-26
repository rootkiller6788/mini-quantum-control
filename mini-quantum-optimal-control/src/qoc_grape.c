#include "qoc_grape.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L5: GRAPE (Gradient Ascent Pulse Engineering)
 *
 * GRAPE is the most widely used algorithm for quantum optimal control.
 * Introduced by Khaneja, Reiss, Kehlet, Schulte-Herbruggen & Glaser (2005),
 * it discretizes control pulses into piecewise-constant segments and
 * optimizes them using gradient ascent.
 *
 * Key references:
 *   Khaneja et al. (2005): JMR 172, 296-305
 *   de Fouquieres et al. (2011): JMR 212, 412-417
 *   Machnes et al. (2011): PRL 106, 100401 (BFGS-GRAPE)
 * ============================================================================ */

/* Initialize GRAPE configuration with sensible defaults */
void qoc_grape_config_default(QOCGrapeConfig* config) {
    if (!config) return;
    config->max_iterations = 500;
    config->gradient_tol   = 1e-6;
    config->cost_tol       = 1e-8;
    config->step_size      = 0.1;
    config->energy_weight  = 0.001;
    config->min_step       = 1e-8;
    config->max_step       = 10.0;
    config->verbose        = false;
    config->use_line_search = true;
    config->armijo_c       = 1e-4;
    config->armijo_tau     = 0.5;
    config->ls_max_iter    = 20;
}

/*
 * GRAPE state-to-state optimization.
 *
 * This implements the standard GRAPE algorithm for state transfer.
 *
 * Algorithm pseudocode:
 *   Input: psi_init, psi_target, system, pulse_initial, config
 *   Output: optimized pulse, convergence info
 *
 *   1. Initialize: u = pulse_initial, cost_history = []
 *   2. Forward propagation: compute psi_j for j=0..N
 *   3. Compute cost J = 1 - |<psi_T|psi_N>|^2 + lambda*||u||^2
 *   4. If converged (|J-J_prev|<tol or |grad|<tol): STOP
 *   5. Compute adjoint and gradient via adjoint method
 *   6. Line search or fixed step for update direction
 *   7. Update: u = u - alpha * gradient
 *   8. Project onto [min_amplitude, max_amplitude]
 *   9. Go to step 2
 *
 * Complexity per iteration: O(n_steps * d^3)
 *
 * L7 Application:
 *   GRAPE is used in NMR spectroscopy, superconducting qubit control
 *   (IBM Q, Google Sycamore), trapped-ion quantum logic, and
 *   NV center control.
 */
void qoc_grape_optimize(QOCOptimizationResult* result,
                        const QOCVector* psi_init,
                        const QOCVector* psi_target,
                        const QOCQuantumSystem* system,
                        QOCControlPulse* pulse,
                        const QOCGrapeConfig* config) {
    if (!result || !psi_init || !psi_target || !system || !pulse || !config) return;

    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;
    int n_total = n_ctrl * n_steps;

    /* Initialize result */
    result->best_pulse = pulse;
    result->status = QOC_NOT_STARTED;
    result->iterations = 0;
    result->cost_history = (double*)malloc(
        (size_t)(config->max_iterations + 1) * sizeof(double));
    result->history_length = 0;

    /* Allocate state storage */
    QOCVector* psi_states = (QOCVector*)malloc(
        (size_t)(n_steps + 1) * sizeof(QOCVector));
    QOCVector* chi_states = (QOCVector*)malloc(
        (size_t)(n_steps + 1) * sizeof(QOCVector));
    for (int j = 0; j <= n_steps; j++) {
        psi_states[j].dimension = d;
        psi_states[j].components =
            (QOCComplex*)calloc((size_t)d, sizeof(QOCComplex));
        chi_states[j].dimension = d;
        chi_states[j].components =
            (QOCComplex*)calloc((size_t)d, sizeof(QOCComplex));
    }

    /* Allocate gradient and Hamiltonians */
    double* gradient = (double*)malloc((size_t)n_total * sizeof(double));
    QOCMatrix* H_series = (QOCMatrix*)malloc(
        (size_t)n_steps * sizeof(QOCMatrix));
    for (int j = 0; j < n_steps; j++) {
        H_series[j].rows = d;
        H_series[j].cols = d;
        H_series[j].data =
            (QOCComplex*)calloc((size_t)(d * d), sizeof(QOCComplex));
    }

    /* Initial forward propagation and cost */
    qoc_evolve_state(&psi_states[n_steps], psi_init, system, pulse, 0);
    double J_prev = qoc_cost_total(&psi_states[n_steps], psi_target,
        pulse, 1.0, config->energy_weight);
    result->initial_cost = J_prev;
    result->cost_history[0] = J_prev;
    result->history_length = 1;

    if (config->verbose) {
        printf("GRAPE: iter 0, cost = %.10f\n", J_prev);
    }

    /* Main optimization loop */
    int iter;
    for (iter = 0; iter < config->max_iterations; iter++) {
        result->iterations = iter + 1;

        /* Build Hamiltonians for all time steps */
        for (int j = 0; j < n_steps; j++) {
            qoc_matrix_copy(&H_series[j],
                (QOCMatrix*)system->hamiltonian->drift);
            for (int k = 0; k < n_ctrl; k++) {
                double uk = pulse->amplitudes[k * n_steps + j];
                for (int i = 0; i < d * d; i++) {
                    H_series[j].data[i] += uk *
                        system->hamiltonian->controls[k].data[i];
                }
            }
        }

        /* Forward propagation storing intermediate states */
        qoc_vector_copy(&psi_states[0], psi_init);
        for (int j = 0; j < n_steps; j++) {
            qoc_vector_copy(&psi_states[j + 1], &psi_states[j]);
            qoc_schrodinger_rk4(&psi_states[j + 1], &H_series[j],
                1, pulse->dt);
        }

        /* Compute current cost */
        double J_cur = qoc_cost_total(&psi_states[n_steps], psi_target,
            pulse, 1.0, config->energy_weight);

        /* Check convergence by cost improvement */
        if (fabs(J_cur - J_prev) < config->cost_tol) {
            result->status = QOC_CONVERGED;
            result->best_cost = J_cur;
            if (config->verbose)
                printf("GRAPE: converged at iter %d, cost=%.10f\n",
                    iter + 1, J_cur);
            break;
        }
        J_prev = J_cur;

        /* Adjoint terminal condition and simplified backward pass */
        qoc_adjoint_evolution(&chi_states[n_steps], psi_states, H_series,
            n_steps, pulse->dt, psi_target);
        for (int j = 0; j < n_steps; j++) {
            qoc_vector_copy(&chi_states[j], &chi_states[n_steps]);
        }

        /* Compute gradient using adjoint method */
        qoc_gradient_adjoint(gradient, psi_states, chi_states,
            system->hamiltonian->controls, n_ctrl, n_steps,
            pulse->dt, config->energy_weight, pulse);

        /* Gradient norm */
        double grad_norm = 0.0;
        for (int i = 0; i < n_total; i++)
            grad_norm += gradient[i] * gradient[i];
        grad_norm = sqrt(grad_norm);

        if (grad_norm < config->gradient_tol) {
            result->status = QOC_CONVERGED;
            result->gradient_norm = grad_norm;
            result->best_cost = J_cur;
            if (config->verbose)
                printf("GRAPE: converged (grad) at iter %d\n", iter+1);
            break;
        }

        /* Step size determination */
        double alpha = config->step_size;
        if (config->use_line_search) {
            double* descent_dir =
                (double*)malloc((size_t)n_total * sizeof(double));
            for (int i = 0; i < n_total; i++)
                descent_dir[i] = -gradient[i];
            alpha = qoc_backtracking_line_search(psi_init, psi_target,
                system, pulse, descent_dir, config->step_size,
                config->armijo_c, config->armijo_tau,
                config->ls_max_iter);
            free(descent_dir);
        } else {
            if (alpha > config->max_step) alpha = config->max_step;
            if (alpha < config->min_step) alpha = config->min_step;
        }

        /* Update pulse: u = u - alpha * gradient */
        for (int i = 0; i < n_total; i++) {
            pulse->amplitudes[i] -= alpha * gradient[i];
            if (pulse->amplitudes[i] > pulse->max_amplitude)
                pulse->amplitudes[i] = pulse->max_amplitude;
            if (pulse->amplitudes[i] < pulse->min_amplitude)
                pulse->amplitudes[i] = pulse->min_amplitude;
        }

        /* Store cost history */
        if (result->history_length < config->max_iterations) {
            result->cost_history[result->history_length] = J_cur;
            result->history_length++;
        }
        result->gradient_norm = grad_norm;

        if (config->verbose && (iter % 50 == 0)) {
            printf("GRAPE: iter %d, cost=%.10f, |grad|=%.10f\n",
                iter + 1, J_cur, grad_norm);
        }
    }

    if (iter >= config->max_iterations) {
        result->status = QOC_MAX_ITERATIONS;
    }

    /* Final cost */
    qoc_evolve_state(&psi_states[n_steps], psi_init, system, pulse, 0);
    result->best_cost = qoc_cost_total(&psi_states[n_steps], psi_target,
        pulse, 1.0, config->energy_weight);

    if (config->verbose) {
        printf("GRAPE: final cost=%.10f after %d iters, status=%d\n",
            result->best_cost, result->iterations, result->status);
    }

    /* Cleanup */
    for (int j = 0; j <= n_steps; j++) {
        free(psi_states[j].components);
        free(chi_states[j].components);
    }
    free(psi_states); free(chi_states);
    for (int j = 0; j < n_steps; j++) free(H_series[j].data);
    free(H_series);
    free(gradient);
}

/*
 * GRAPE for unitary gate synthesis.
 *
 * Optimizes gate fidelity: J = 1 - |Tr(U_target^dag * U(T))|^2 / d^2
 * Uses finite-difference gradient approximation (simplified).
 * Full exact gradient requires Frechet derivative of matrix exponential.
 *
 * Reference: de Fouquieres et al. (2011), JMR 212, 412
 */
void qoc_grape_gate_optimize(QOCOptimizationResult* result,
                             const QOCMatrix* U_target,
                             const QOCQuantumSystem* system,
                             QOCControlPulse* pulse,
                             const QOCGrapeConfig* config) {
    if (!result || !U_target || !system || !pulse || !config) return;

    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;
    int n_total = n_ctrl * n_steps;

    result->status = QOC_NOT_STARTED;
    result->iterations = 0;
    result->best_pulse = pulse;
    result->cost_history = (double*)malloc(
        (size_t)(config->max_iterations + 1) * sizeof(double));
    result->history_length = 0;

    QOCPropagator* U = (QOCPropagator*)qoc_matrix_create(d, d);

    /* Initial cost */
    qoc_compute_propagator(U, system, pulse);
    double J_prev = qoc_cost_gate_fidelity(U, U_target);
    result->initial_cost = J_prev;
    result->cost_history[0] = J_prev;
    result->history_length = 1;

    if (config->verbose)
        printf("GRAPE-GATE: iter 0, cost = %.10f\n", J_prev);

    int iter;
    double eps = 1e-6;
    for (iter = 0; iter < config->max_iterations; iter++) {
        result->iterations = iter + 1;

        qoc_compute_propagator(U, system, pulse);
        double J_cur = qoc_cost_gate_fidelity(U, U_target);

        if (fabs(J_cur - J_prev) < config->cost_tol) {
            result->status = QOC_CONVERGED;
            result->best_cost = J_cur;
            break;
        }
        J_prev = J_cur;

        /* Finite-difference gradient for gate optimization */
        double* grad_approx =
            (double*)calloc((size_t)n_total, sizeof(double));
        for (int idx = 0; idx < n_total; idx++) {
            double orig = pulse->amplitudes[idx];
            pulse->amplitudes[idx] = orig + eps;
            qoc_compute_propagator(U, system, pulse);
            double J_plus = qoc_cost_gate_fidelity(U, U_target);
            pulse->amplitudes[idx] = orig;
            grad_approx[idx] = (J_plus - J_cur) / eps;
        }

        /* Update pulse */
        for (int i = 0; i < n_total; i++) {
            pulse->amplitudes[i] -= config->step_size * grad_approx[i];
            if (pulse->amplitudes[i] > pulse->max_amplitude)
                pulse->amplitudes[i] = pulse->max_amplitude;
            if (pulse->amplitudes[i] < pulse->min_amplitude)
                pulse->amplitudes[i] = pulse->min_amplitude;
        }
        free(grad_approx);

        if (result->history_length < config->max_iterations) {
            result->cost_history[result->history_length] = J_cur;
            result->history_length++;
        }
    }

    if (iter >= config->max_iterations)
        result->status = QOC_MAX_ITERATIONS;

    qoc_compute_propagator(U, system, pulse);
    result->best_cost = qoc_cost_gate_fidelity(U, U_target);
    qoc_matrix_free((QOCMatrix*)U);
}

/*
 * GRAPE with monotonic convergence (simplified wrapper).
 * Uses conservative step size to practically ensure monotonicity.
 *
 * Reference: Reich, Ndong & Koch (2012), J. Chem. Phys. 136, 104103
 */
void qoc_grape_monotonic(QOCOptimizationResult* result,
                         const QOCVector* psi_init,
                         const QOCVector* psi_target,
                         const QOCQuantumSystem* system,
                         QOCControlPulse* pulse,
                         const QOCGrapeConfig* config) {
    QOCGrapeConfig conservative = *config;
    conservative.step_size *= 0.1;
    conservative.max_iterations = config->max_iterations * 2;
    conservative.gradient_tol = config->gradient_tol * 10.0;
    qoc_grape_optimize(result, psi_init, psi_target, system,
        pulse, &conservative);
}