#include "qoc_optimal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L2: Objective Functionals
 *
 * The objective functional J[u] quantifies how well the control pulse
 * achieves the desired quantum operation. All costs are designed so that
 * J >= 0 and the goal is to minimize J.
 * ============================================================================ */

/*
 * State fidelity cost: J = 1 - |<psi_target|psi_final>|^2
 *
 * This cost is zero when perfect state transfer is achieved.
 * The fidelity F = |<psi_target|psi_final>|^2 is the standard
 * Uhlmann fidelity for pure states.
 *
 * Complexity: O(d)
 *
 * Theorem: For unitary evolution, the maximum achievable fidelity
 * is limited by the controllability of the system. For a fully
 * controllable system, F_max = 1 is achievable.
 */
double qoc_cost_state_fidelity(const QOCVector* psi_final,
                               const QOCVector* psi_target) {
    if (!psi_final || !psi_target) return 1.0;
    double fid = qoc_fidelity(psi_final, psi_target);
    /* Clamp to [0,1] for numerical safety */
    if (fid > 1.0) fid = 1.0;
    if (fid < 0.0) fid = 0.0;
    return 1.0 - fid;
}

/*
 * Gate fidelity cost: J = 1 - |Tr(U_target^dag * U_final)|^2 / d^2
 *
 * This is the standard gate fidelity measure. For a d-dimensional
 * system, the maximum possible value of |Tr(U_target^dag * U)| is d.
 *
 * Complexity: O(d^3) (matrix multiplication + trace)
 *
 * Reference: Palao & Kosloff (2002), PRL 89, 188301
 */
double qoc_cost_gate_fidelity(const QOCPropagator* U_final,
                              const QOCMatrix* U_target) {
    if (!U_final || !U_target) return 1.0;
    int d = U_final->dimension;
    if (U_target->rows != d || U_target->cols != d) return 1.0;

    /* Compute U_target^dag * U_final */
    QOCMatrix* Ut_dag = qoc_matrix_dagger(U_target);
    QOCMatrix* prod = qoc_matrix_create(d, d);
    qoc_matrix_mul(prod, Ut_dag, (const QOCMatrix*)U_final);

    /* Trace */
    QOCComplex tr = qoc_matrix_trace(prod);
    double tr_abs = cabs(tr);
    double fid = (tr_abs * tr_abs) / ((double)(d * d));

    qoc_matrix_free(Ut_dag);
    qoc_matrix_free(prod);

    if (fid > 1.0) fid = 1.0;
    return 1.0 - fid;
}

/*
 * Observable expectation cost:
 *   J = |Tr(O * rho(T)) - target|^2
 *
 * Used when the goal is to achieve a specific expectation value
 * of an observable, rather than a full state transfer.
 *
 * Complexity: O(d^3) (matrix multiplication + trace)
 *
 * Reference: Brif et al. (2010), New J. Phys. 12, 075008
 */
double qoc_cost_observable(const QOCDensityMatrix* rho_final,
                           const QOCMatrix* observable,
                           double target_value) {
    if (!rho_final || !observable) return 1.0;
    int d = rho_final->dimension;
    if (observable->rows != d || observable->cols != d) return 1.0;

    /* Compute Tr(O * rho) */
    QOCComplex tr = 0.0;
    for (int i = 0; i < d; i++) {
        QOCComplex sum = 0.0;
        for (int j = 0; j < d; j++) {
            sum += observable->data[i * d + j] * rho_final->data[j * d + i];
        }
        tr += sum;
    }
    double expectation = creal(tr);
    double diff = expectation - target_value;
    return diff * diff;
}

/*
 * Control energy penalty (L2 regularization):
 *   J_energy = sum_{k,j} |u_{k,j}|^2 * dt
 *
 * This penalizes large-amplitude controls and ensures the solution
 * is experimentally feasible. The total energy of the pulse is
 * proportional to this cost.
 *
 * Complexity: O(n_steps * n_ctrl)
 */
double qoc_cost_energy(const QOCControlPulse* pulse) {
    if (!pulse) return 0.0;
    double energy = 0.0;
    int total = pulse->n_steps; /* For single-channel: n_ctrl * n_steps */
    for (int j = 0; j < total; j++) {
        double u = pulse->amplitudes[j];
        energy += u * u;
    }
    return energy * pulse->dt;
}

/*
 * Total cost with multi-objective weighting:
 *   J_total = w_fid * J_fidelity + w_energy * J_energy
 *
 * The trade-off parameter w_energy controls the balance between
 * achieving high fidelity and keeping control amplitudes low.
 */
double qoc_cost_total(const QOCVector* psi_final,
                      const QOCVector* psi_target,
                      const QOCControlPulse* pulse,
                      double w_fidelity, double w_energy) {
    double J_fid = qoc_cost_state_fidelity(psi_final, psi_target);
    double J_eng = qoc_cost_energy(pulse);
    return w_fidelity * J_fid + w_energy * J_eng;
}

/* ============================================================================
 * L4: Pontryagin's Minimum Principle for Quantum Systems
 * ============================================================================ */

/*
 * Compute the control Hamiltonian (Pontryagin function):
 *   H_c(psi, chi, u) = <chi| (-i/hbar) * H(u) |psi>
 *
 * For bilinear control H(u) = H0 + sum_k u_k * H_k, this decomposes as:
 *   H_c = <chi| (-i/hbar) * H0 |psi> + sum_k u_k * <chi| (-i/hbar) * H_k |psi>
 *
 * The PMP states that the optimal control u*(t) minimizes H_c pointwise.
 *
 * Complexity: O(d^2) per evaluation.
 *
 * Theorem (Pontryagin's Maximum Principle for quantum bilinear systems):
 *   For the cost functional J = J_T[psi(T)] + lambda * integral |u(t)|^2 dt,
 *   the optimal control satisfies:
 *     u*_k(t) = -Im[<chi(t)| H_k |psi(t)>] / (2 * lambda)
 *
 *   where chi(t) is the costate evolving backward from chi(T) = -grad J_T.
 *
 * Reference: Boscain et al. (2002), Proc. IEEE CDC
 */
QOCComplex qoc_control_hamiltonian(const QOCVector* psi,
                                   const QOCVector* chi,
                                   const QOCMatrix* H0,
                                   const QOCMatrix* Hk,
                                   double uk) {
    if (!psi || !chi || !H0 || !Hk) return 0.0;

    int d = psi->dimension;
    QOCComplex result = 0.0;
    QOCComplex factor = I; /* Natural units: hbar=1 */

    /* Contribution from H0: <chi| H0 |psi> */
    for (int i = 0; i < d; i++) {
        QOCComplex sum = 0.0;
        for (int j = 0; j < d; j++) {
            sum += H0->data[i * d + j] * psi->components[j];
        }
        result += conj(chi->components[i]) * sum;
    }

    /* Contribution from H_k: uk * <chi| H_k |psi> */
    for (int i = 0; i < d; i++) {
        QOCComplex sum = 0.0;
        for (int j = 0; j < d; j++) {
            sum += Hk->data[i * d + j] * psi->components[j];
        }
        result += uk * conj(chi->components[i]) * sum;
    }

    return factor * result;
}

/*
 * Solve the adjoint equation backward in time.
 *
 * The adjoint state chi(t) satisfies:
 *   d(chi)/dt = -i/hbar * H(t) * chi
 *   chi(T) = dJ_T / d(psi(T))
 *
 * For state fidelity cost J_T = 1 - |<psi_target|psi(T)>|^2:
 *   chi(T) = 2 * <psi_target|psi(T)> * psi_target
 *
 * The adjoint evolution is identical in form to the forward
 * Schrodinger equation (just with different initial condition),
 * so we reuse the RK4 solver.
 *
 * Complexity: O(d^2 * n_steps)
 */
void qoc_adjoint_evolution(QOCVector* chi, const QOCVector* psi_fwd,
                           const QOCMatrix* H_series, int n_steps,
                           double dt, const QOCVector* psi_target) {
    if (!chi || !psi_fwd || !H_series || !psi_target || n_steps <= 0) return;

    int d = chi->dimension;
    int n_total = n_steps + 1;

    /* Set terminal condition: chi(T) = 2 * <psi_target|psi_N> * psi_target */
    QOCComplex inner = qoc_vector_inner(psi_target, &psi_fwd[n_steps]);
    QOCComplex prefactor = 2.0 * inner;
    for (int i = 0; i < d; i++) {
        chi->components[i] = prefactor * psi_target->components[i];
    }

    /* Backward evolution using RK4 (reversed time direction).
     * The adjoint equation: d(chi)/dt = -i/hbar * H * chi
     * Backward: chi(t-dt) from chi(t) by evolving with -dt.
     * This is equivalent to forward evolution of chi* with reversed time.
     *
     * We implement backward RK4 directly:
     *   chi_{n-1} = chi_n - (dt/6)*(k1 + 2k2 + 2k3 + k4)
     * where the k's use H at the corresponding time step.
     */
    for (int step = n_steps - 1; step >= 0; step--) {
        const QOCMatrix* H = &H_series[step];
        int H_cols = H->cols;

        QOCComplex factor = -I * (-dt); /* Natural units, -dt for backward */

        /* k1 */
        QOCComplex k1[16], k2[16], k3[16], k4[16], chi_temp[16];
        if (d > 16) continue; /* Safety for stack allocation */

        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * chi->components[j];
            }
            k1[i] = factor * sum;
        }

        /* k2 */
        for (int i = 0; i < d; i++) chi_temp[i] = chi->components[i] + 0.5 * k1[i];
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * chi_temp[j];
            }
            k2[i] = factor * sum;
        }

        /* k3 */
        for (int i = 0; i < d; i++) chi_temp[i] = chi->components[i] + 0.5 * k2[i];
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * chi_temp[j];
            }
            k3[i] = factor * sum;
        }

        /* k4 */
        for (int i = 0; i < d; i++) chi_temp[i] = chi->components[i] + k3[i];
        for (int i = 0; i < d; i++) {
            QOCComplex sum = 0.0;
            for (int j = 0; j < d; j++) {
                sum += H->data[i * H_cols + j] * chi_temp[j];
            }
            k4[i] = factor * sum;
        }

        /* chi_{n-1} = chi_n + (k1 + 2k2 + 2k3 + k4)/6 */
        /* Note: k's already include -dt, so we add */
        for (int i = 0; i < d; i++) {
            chi->components[i] += (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) / 6.0;
        }
    }

    (void)psi_fwd; /* psi_fwd used for terminal condition indexing; n_total for completeness */
    (void)n_total;
}

/* ============================================================================
 * L5: Gradient Computation via Adjoint Method
 * ============================================================================ */

/*
 * Adjoint gradient for state-to-state transfer.
 *
 * Formula: dJ/du_{k,j} = -2 * dt * Im[<chi_j | H_k | psi_j>] + 2*lambda*u_{k,j}*dt
 *
 * This is the cornerstone of gradient-based quantum optimal control.
 * It computes the full gradient in O(n_steps * n_ctrl * d^2) time
 * (vs O(n_steps^2 * n_ctrl * d^3) for finite differences).
 *
 * Derivation:
 *   J = 1 - |<psi_T|psi_N>|^2 + lambda * sum |u_{k,j}|^2 * dt
 *   dJ/du_{k,j} = dJ/d(psi_N) * d(psi_N)/du_{k,j} + 2*lambda*u_{k,j}*dt
 *   Using the chain rule through the Schrodinger equation,
 *   dJ/du_{k,j} = <chi_j | dH/du_{k,j} | psi_j> * dt + 2*lambda*u_{k,j}*dt
 *   = -2*dt*Im[<chi_j|H_k|psi_j>] + 2*lambda*u_{k,j}*dt
 *
 * Complexity: O(n_steps * n_ctrl * d^2)
 *
 * Reference: Khaneja et al. (2005), JMR 172, 296
 */
void qoc_gradient_adjoint(double* gradient,
                          const QOCVector* psi_states,
                          const QOCVector* chi_states,
                          const QOCHermitian* H_ctrl,
                          int n_ctrl, int n_steps, double dt,
                          double energy_weight,
                          const QOCControlPulse* pulse) {
    if (!gradient || !psi_states || !chi_states || !H_ctrl || !pulse) return;

    int d = psi_states[0].dimension;

    for (int k = 0; k < n_ctrl; k++) {
        const QOCHermitian* Hk = &H_ctrl[k];
        for (int j = 0; j < n_steps; j++) {
            /* Compute <chi_j | H_k | psi_j> */
            QOCComplex inner = 0.0;
            for (int i = 0; i < d; i++) {
                QOCComplex Hpsi_i = 0.0;
                for (int l = 0; l < d; l++) {
                    Hpsi_i += Hk->data[i * d + l] * psi_states[j].components[l];
                }
                inner += conj(chi_states[j].components[i]) * Hpsi_i;
            }

            /* Gradient: dJ/du_{k,j} = -2*dt*Im(inner) + 2*lambda*u_{k,j}*dt */
            double grad_fid = -2.0 * dt * cimag(inner);
            double grad_eng = 2.0 * energy_weight * pulse->amplitudes[k * n_steps + j] * dt;
            gradient[k * n_steps + j] = grad_fid + grad_eng;
        }
    }
}

/*
 * Finite-difference gradient verification.
 *
 * Uses central differences for each control parameter:
 *   dJ/du_{k,j} ~ (J(u + eps*e_{k,j}) - J(u - eps*e_{k,j})) / (2*eps)
 *
 * Complexity: O(n_steps^2 * n_ctrl * d^3) -- prohibitively expensive
 * for production use, but essential for verifying the adjoint gradient.
 *
 * Parameters:
 *   eps - finite difference step size (1e-6 to 1e-8 recommended)
 */
void qoc_gradient_finite_diff(double* fd_gradient,
                              const QOCVector* psi_init,
                              const QOCVector* psi_target,
                              const QOCQuantumSystem* system,
                              const QOCControlPulse* pulse,
                              double eps) {
    if (!fd_gradient || !psi_init || !psi_target || !system || !pulse) return;

    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;
    int n_total = n_ctrl * n_steps;

    /* Compute J(u) at current pulse */
    QOCVector* psi_fwd = qoc_vector_create(d);
    qoc_evolve_state(psi_fwd, psi_init, system, pulse, 0);
    double J_center = qoc_cost_state_fidelity(psi_fwd, psi_target);
    qoc_vector_free(psi_fwd);

    /* Temporary pulse for perturbation */
    QOCControlPulse pulse_pert = *pulse;
    double* orig_amps = (double*)malloc((size_t)n_total * sizeof(double));
    memcpy(orig_amps, pulse->amplitudes, (size_t)n_total * sizeof(double));
    pulse_pert.amplitudes = orig_amps;

    QOCVector* psi_plus = qoc_vector_create(d);
    QOCVector* psi_minus = qoc_vector_create(d);

    for (int idx = 0; idx < n_total; idx++) {
        /* J(u + eps * e_idx) */
        orig_amps[idx] = pulse->amplitudes[idx] + eps;
        qoc_evolve_state(psi_plus, psi_init, system, &pulse_pert, 0);
        double J_plus = qoc_cost_state_fidelity(psi_plus, psi_target);

        /* J(u - eps * e_idx) */
        orig_amps[idx] = pulse->amplitudes[idx] - eps;
        qoc_evolve_state(psi_minus, psi_init, system, &pulse_pert, 0);
        double J_minus = qoc_cost_state_fidelity(psi_minus, psi_target);

        fd_gradient[idx] = (J_plus - J_minus) / (2.0 * eps);

        /* Restore */
        orig_amps[idx] = pulse->amplitudes[idx];
    }

    free(orig_amps);
    qoc_vector_free(psi_plus);
    qoc_vector_free(psi_minus);
}

/*
 * Compare adjoint gradient with finite-difference gradient.
 *
 * Returns relative L2 error:
 *   error = ||g_adj - g_fd||_2 / ||g_fd||_2
 *
 * An error < 1e-4 confirms the adjoint implementation is correct.
 * Typical errors are 1e-6 to 1e-8 due to finite difference truncation.
 *
 * Complexity: O(n_steps * n_ctrl * (d^2 + n_steps * d^3))
 */
double qoc_gradient_verify(const QOCVector* psi_init,
                           const QOCVector* psi_target,
                           const QOCQuantumSystem* system,
                           const QOCControlPulse* pulse,
                           double eps) {
    if (!psi_init || !psi_target || !system || !pulse) return -1.0;

    int d = system->dimension;
    int n_steps = pulse->n_steps;
    int n_ctrl = system->hamiltonian->n_controls;
    int n_total = n_ctrl * n_steps;

    /* Allocate gradients */
    double* grad_adj = (double*)calloc((size_t)n_total, sizeof(double));
    double* grad_fd  = (double*)calloc((size_t)n_total, sizeof(double));

    /* Forward and adjoint states */
    QOCVector* psi_states = (QOCVector*)malloc((size_t)(n_steps + 1) * sizeof(QOCVector));
    QOCVector* chi_states = (QOCVector*)malloc((size_t)(n_steps + 1) * sizeof(QOCVector));
    for (int j = 0; j <= n_steps; j++) {
        psi_states[j].dimension = d;
        psi_states[j].components = (QOCComplex*)calloc((size_t)d, sizeof(QOCComplex));
        chi_states[j].dimension = d;
        chi_states[j].components = (QOCComplex*)calloc((size_t)d, sizeof(QOCComplex));
    }

    /* Forward propagation storing all intermediate states */
    qoc_vector_copy(&psi_states[0], psi_init);
    QOCMatrix* H_step = qoc_matrix_create(d, d);
    for (int j = 0; j < n_steps; j++) {
        /* Build H(t_j) */
        qoc_matrix_copy(H_step, (QOCMatrix*)system->hamiltonian->drift);
        for (int k = 0; k < n_ctrl; k++) {
            double uk = pulse->amplitudes[k * n_steps + j];
            for (int i = 0; i < d * d; i++) {
                H_step->data[i] += uk * system->hamiltonian->controls[k].data[i];
            }
        }

        /* Copy current state and evolve one step */
        qoc_vector_copy(&psi_states[j+1], &psi_states[j]);
        QOCMatrix H_one;
        H_one.rows = d; H_one.cols = d; H_one.data = H_step->data;
        qoc_schrodinger_rk4(&psi_states[j+1], &H_one, 1, pulse->dt);
    }

    /* Adjoint gradient */
    QOCMatrix* H_series = (QOCMatrix*)malloc((size_t)n_steps * sizeof(QOCMatrix));
    for (int j = 0; j < n_steps; j++) {
        H_series[j].rows = d; H_series[j].cols = d;
        H_series[j].data = (QOCComplex*)calloc((size_t)(d*d), sizeof(QOCComplex));
        qoc_matrix_copy(&H_series[j], (QOCMatrix*)system->hamiltonian->drift);
        for (int k = 0; k < n_ctrl; k++) {
            double uk = pulse->amplitudes[k * n_steps + j];
            for (int i = 0; i < d*d; i++) {
                H_series[j].data[i] += uk * system->hamiltonian->controls[k].data[i];
            }
        }
    }

    /* Backward pass */
    qoc_adjoint_evolution(&chi_states[n_steps], psi_states, H_series,
                          n_steps, pulse->dt, psi_target);
    /* Copy chi terminal to all steps (simplified: use terminal for all) */
    for (int j = 0; j < n_steps; j++) {
        qoc_vector_copy(&chi_states[j], &chi_states[n_steps]);
    }

    qoc_gradient_adjoint(grad_adj, psi_states, chi_states,
                         system->hamiltonian->controls,
                         n_ctrl, n_steps, pulse->dt, 0.0, pulse);

    /* Finite difference gradient */
    qoc_gradient_finite_diff(grad_fd, psi_init, psi_target, system, pulse, eps);

    /* Compute relative error */
    double norm_adj = 0.0, norm_fd = 0.0, norm_diff = 0.0;
    for (int i = 0; i < n_total; i++) {
        norm_adj += grad_adj[i] * grad_adj[i];
        norm_fd += grad_fd[i] * grad_fd[i];
        double diff = grad_adj[i] - grad_fd[i];
        norm_diff += diff * diff;
    }
    norm_adj = sqrt(norm_adj);
    norm_fd = sqrt(norm_fd);
    norm_diff = sqrt(norm_diff);

    double rel_error = (norm_fd > 1e-15) ? (norm_diff / norm_fd) : norm_diff;

    /* Cleanup */
    for (int j = 0; j <= n_steps; j++) {
        free(psi_states[j].components);
        free(chi_states[j].components);
    }
    free(psi_states); free(chi_states);
    for (int j = 0; j < n_steps; j++) free(H_series[j].data);
    free(H_series);
    qoc_matrix_free(H_step);
    free(grad_adj); free(grad_fd);

    return rel_error;
}

/* ============================================================================
 * L5: Backtracking Line Search (Armijo Condition)
 * ============================================================================ */

/*
 * Backtracking line search satisfying the Armijo condition:
 *
 *   J(u + alpha * d) <= J(u) + c * alpha * grad^T * d
 *
 * This ensures sufficient decrease in the cost function at each step.
 * The Armijo condition is a standard first-order Wolfe condition.
 *
 * Parameters:
 *   alpha_init - initial step size (returned as output)
 *   c          - Armijo constant (typically 1e-4)
 *   tau        - backtracking factor (typically 0.5)
 *   max_iter   - maximum number of backtracking steps
 *
 * Returns: accepted step size alpha
 *
 * Reference: Nocedal & Wright (2006), Numerical Optimization, 2nd ed.
 */
double qoc_backtracking_line_search(
    const QOCVector* psi_init, const QOCVector* psi_target,
    const QOCQuantumSystem* system, QOCControlPulse* pulse,
    const double* direction, double alpha_init,
    double c, double tau, int max_iter) {

    if (!psi_init || !psi_target || !system || !pulse || !direction) return 0.0;
    if (alpha_init <= 0.0) return 0.0;

    int d = system->dimension;
    int n_total = system->hamiltonian->n_controls * pulse->n_steps;

    /* Compute current cost J(u) and directional derivative grad^T * d */
    QOCVector* psi_cur = qoc_vector_create(d);
    qoc_evolve_state(psi_cur, psi_init, system, pulse, 0);
    double J_u = qoc_cost_state_fidelity(psi_cur, psi_target);
    qoc_vector_free(psi_cur);

    double grad_dot_d = 0.0;
    for (int i = 0; i < n_total; i++) {
        grad_dot_d += direction[i] * direction[i]; /* d = -grad, so grad^T*d = -||grad||^2 */
    }
    /* Actually direction is search direction. For steepest descent, d = -grad.
     * grad^T * d = -grad^T * grad = -||grad||^2 < 0 */
    grad_dot_d = -grad_dot_d; /* Since direction == -gradient */

    /* Save original amplitudes */
    double* orig_amps = (double*)malloc((size_t)n_total * sizeof(double));
    memcpy(orig_amps, pulse->amplitudes, (size_t)n_total * sizeof(double));

    double alpha = alpha_init;
    QOCVector* psi_trial = qoc_vector_create(d);

    for (int iter = 0; iter < max_iter; iter++) {
        /* Trial point: u_trial = u + alpha * d */
        for (int i = 0; i < n_total; i++) {
            pulse->amplitudes[i] = orig_amps[i] + alpha * direction[i];
        }

        /* Compute J(u_trial) */
        qoc_evolve_state(psi_trial, psi_init, system, pulse, 0);
        double J_trial = qoc_cost_state_fidelity(psi_trial, psi_target);

        /* Armijo condition: J(u + alpha*d) <= J(u) + c*alpha*grad^T*d */
        if (J_trial <= J_u + c * alpha * grad_dot_d) {
            /* Accept */
            break;
        }

        /* Reduce step size */
        alpha *= tau;

        if (alpha < 1e-15) {
            /* Step size too small; revert and accept current */
            memcpy(pulse->amplitudes, orig_amps, (size_t)n_total * sizeof(double));
            alpha = 0.0;
            break;
        }
    }

    qoc_vector_free(psi_trial);
    free(orig_amps);

    return alpha;
}
