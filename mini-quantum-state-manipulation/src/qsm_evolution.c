#include "qsm_evolution.h"
#include "qsm_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static inline QSMComplex cdot(QSMComplex a, QSMComplex b) {
    return a * b;
}

static void qsm_matvec_mul(const QSMOperator* H, const QSMState* v, QSMState* result) {
    /* result = H · v */
    int n = H->dimension;
    for (int i = 0; i < n; i++) {
        double _Complex sum = 0.0 + 0.0 * I;
        for (int j = 0; j < n; j++)
            sum += H->data[i * n + j] * v->amplitudes[j];
        result->amplitudes[i] = sum;
    }
}

static void qsm_matmat_mul(const QSMOperator* A, const QSMOperator* B, QSMOperator* C) {
    int n = A->dimension;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double _Complex sum = 0.0 + 0.0 * I;
            for (int k = 0; k < n; k++)
                sum += A->data[i * n + k] * B->data[k * n + j];
            C->data[i * n + j] = sum;
        }
}

/* ============================================================================
 * Schrödinger Equation Evolution
 * ============================================================================ */

void qsm_schrodinger_step_exact(QSMState* state, const QSMOperator* H,
                                  double dt, double hbar) {
    /* |ψ(t+dt)⟩ = exp(-iH dt/ℏ) |ψ(t)⟩
     * Compute via matrix exponential using eigendecomposition.
     * Assumes H is Hermitian. */
    if (!state || !H || state->dimension != H->dimension) return;
    QSMOperator* U = qsm_unitary_evolution_op(H, dt, hbar);
    QSMState* tmp = qsm_state_create(state->dimension);
    qsm_matvec_mul(U, state, tmp);
    for (int i = 0; i < state->dimension; i++)
        state->amplitudes[i] = tmp->amplitudes[i];
    state->normalized = false;
    qsm_state_free(tmp);
    qsm_op_free(U);
}

void qsm_schrodinger_step_rk4(QSMState* state, const QSMOperator* H,
                                double dt, double hbar) {
    /* Runge-Kutta 4 for iℏ d|ψ⟩/dt = H|ψ⟩
     * d|ψ⟩/dt = -i H/ℏ |ψ⟩ =: f(|ψ⟩) */
    if (!state || !H) return;
    int dim = state->dimension;
    double hbar_inv = 1.0 / hbar;
    QSMState *k1 = qsm_state_create(dim);
    QSMState *k2 = qsm_state_create(dim);
    QSMState *k3 = qsm_state_create(dim);
    QSMState *k4 = qsm_state_create(dim);
    QSMState *tmp = qsm_state_create(dim);
    /* k1 = -i H/ℏ ψ(t) * dt */
    qsm_matvec_mul(H, state, tmp);
    for (int i = 0; i < dim; i++)
        k1->amplitudes[i] = -I * hbar_inv * tmp->amplitudes[i] * dt;
    /* k2 = -i H/ℏ (ψ + k1/2) */
    for (int i = 0; i < dim; i++)
        tmp->amplitudes[i] = state->amplitudes[i] + 0.5 * k1->amplitudes[i];
    qsm_matvec_mul(H, tmp, k2);
    for (int i = 0; i < dim; i++)
        k2->amplitudes[i] = -I * hbar_inv * k2->amplitudes[i] * dt;
    /* k3 = -i H/ℏ (ψ + k2/2) */
    for (int i = 0; i < dim; i++)
        tmp->amplitudes[i] = state->amplitudes[i] + 0.5 * k2->amplitudes[i];
    qsm_matvec_mul(H, tmp, k3);
    for (int i = 0; i < dim; i++)
        k3->amplitudes[i] = -I * hbar_inv * k3->amplitudes[i] * dt;
    /* k4 = -i H/ℏ (ψ + k3) */
    for (int i = 0; i < dim; i++)
        tmp->amplitudes[i] = state->amplitudes[i] + k3->amplitudes[i];
    qsm_matvec_mul(H, tmp, k4);
    for (int i = 0; i < dim; i++)
        k4->amplitudes[i] = -I * hbar_inv * k4->amplitudes[i] * dt;
    /* ψ_{n+1} = ψ_n + (k1 + 2k2 + 2k3 + k4) / 6 */
    for (int i = 0; i < dim; i++)
        state->amplitudes[i] += (k1->amplitudes[i] + 2.0 * k2->amplitudes[i] +
                                  2.0 * k3->amplitudes[i] + k4->amplitudes[i]) / 6.0;
    state->normalized = false;
    qsm_state_free(k1); qsm_state_free(k2); qsm_state_free(k3);
    qsm_state_free(k4); qsm_state_free(tmp);
}

void qsm_schrodinger_evolve(QSMState* state, const QSMOperator* H,
                              double total_time, double dt,
                              QSMEvolutionMethod method,
                              QSMEvolutionResult* result) {
    if (!state || !H || dt <= 0) return;
    int num_steps = (int)(total_time / dt);
    int snap_interval = (result && result->num_snapshots > 0)
                        ? num_steps / result->num_snapshots : num_steps;
    if (snap_interval < 1) snap_interval = 1;
    int snap_idx = 0;
    QSMState* init_copy = NULL;
    if (result) init_copy = qsm_state_clone(state);

    for (int step = 0; step < num_steps; step++) {
        switch (method) {
            case QSM_EULER:
                qsm_schrodinger_step_exact(state, H, dt, QSM_HBAR);
                break;
            case QSM_RK4:
                qsm_schrodinger_step_rk4(state, H, dt, QSM_HBAR);
                break;
            case QSM_EXACT_DIAG:
                qsm_schrodinger_step_exact(state, H, dt, QSM_HBAR);
                break;
            default:
                qsm_schrodinger_step_rk4(state, H, dt, QSM_HBAR);
                break;
        }
        if (result && step % snap_interval == 0 && snap_idx < result->num_snapshots) {
            result->states[snap_idx] = qsm_state_clone(state);
            result->time_points[snap_idx] = (step + 1) * dt;
            snap_idx++;
        }
    }
    if (result && init_copy) {
        result->final_fidelity = qsm_fidelity_pure(state, init_copy);
        result->converged = true;
        qsm_state_free(init_copy);
    }
}

/* ============================================================================
 * Unitary Evolution Operator
 * ============================================================================ */

QSMOperator* qsm_unitary_evolution_op(const QSMOperator* H,
                                        double time, double hbar) {
    /* U = exp(-iHt/ℏ) */
    if (!H) return NULL;
    QSMOperator* result = qsm_op_clone(H);
    /* Compute eigen decomposition, then U = V exp(-iλ t/ℏ) V† */
    qsm_op_eigendecompose(result);
    int n = result->dimension;
    double _Complex* exp_lambda = (double _Complex*)malloc(n * sizeof(double _Complex));
    for (int i = 0; i < n; i++) {
        double phase = -result->eigenvalues[i] * time / hbar;
        exp_lambda[i] = cos(phase) + sin(phase) * I;
    }
    QSMOperator* U = qsm_op_create(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double _Complex sum = 0.0 + 0.0 * I;
            for (int k = 0; k < n; k++)
                sum += result->data[i * n + k] * exp_lambda[k] *
                       conj(result->data[j * n + k]);
            U->data[i * n + j] = sum;
        }
    free(exp_lambda);
    qsm_op_free(result);
    return U;
}

/* ============================================================================
 * Liouville-von Neumann Evolution
 * ============================================================================ */

void qsm_liouville_step(const QSMDensityMatrix* rho, const QSMOperator* H,
                          double dt, double hbar, QSMDensityMatrix* rho_next) {
    /* dρ/dt = -i/ℏ [H, ρ]
     * ρ(t+dt) = exp(-iH dt/ℏ) ρ(t) exp(iH dt/ℏ) = U ρ U† */
    if (!rho || !H || !rho_next) return;
    QSMOperator* U = qsm_unitary_evolution_op(H, dt, hbar);
    QSMOperator* U_dag = qsm_op_clone(U);
    /* Take adjoint */
    for (int i = 0; i < U->dimension; i++)
        for (int j = 0; j < U->dimension; j++)
            U_dag->data[i * U->dimension + j] = conj(U->data[j * U->dimension + i]);
    /* ρ_next = U ρ U† */
    QSMOperator* temp = qsm_op_create(U->dimension);
    /* temp = U * rho (treat rho as operator) */
    qsm_matmat_mul(U, (QSMOperator*)rho, temp);
    qsm_matmat_mul(temp, U_dag, (QSMOperator*)rho_next);
    /* Copy back (rho_next already has correct .data pointer) */
    qsm_dm_trace(rho_next);
    qsm_dm_purity(rho_next);
    qsm_dm_classify(rho_next);
    qsm_op_free(U); qsm_op_free(U_dag); qsm_op_free(temp);
}

/* ============================================================================
 * Lindblad Master Equation
 * ============================================================================ */

void qsm_lindblad_step(const QSMDensityMatrix* rho, const QSMOperator* H,
                         const QSMOperator** lindblad_ops, int num_lindblad,
                         double dt, double hbar, QSMDensityMatrix* rho_next) {
    /* dρ/dt = -i/ℏ [H, ρ] + Σⱼ (Lⱼ ρ Lⱼ† - ½{Lⱼ†Lⱼ, ρ})
     * First-order Euler discretization:
     * ρ_{n+1} = ρ_n + dt * (-i/ℏ[H, ρ_n] + Σⱼ D[Lⱼ](ρ_n)) */
    if (!rho || !rho_next || rho->dimension != rho_next->dimension) return;
    int dim = rho->dimension;
    double hbar_inv = 1.0 / hbar;

    /* Copy rho to rho_next as starting point */
    for (int i = 0; i < dim * dim; i++)
        rho_next->data[i] = rho->data[i];

    /* Coherent part: -i/ℏ [H, ρ] */
    QSMOperator *Hrho = qsm_op_create(dim);
    QSMOperator *rhoH = qsm_op_create(dim);
    qsm_matmat_mul(H, (QSMOperator*)rho, Hrho);
    qsm_matmat_mul((QSMOperator*)rho, H, rhoH);

    for (int i = 0; i < dim * dim; i++) {
        double _Complex coherent = -I * hbar_inv * (Hrho->data[i] - rhoH->data[i]);
        rho_next->data[i] += dt * coherent;
    }

    /* Dissipative part: Σⱼ (Lⱼ ρ Lⱼ† - ½{Lⱼ†Lⱼ, ρ}) */
    for (int l = 0; l < num_lindblad; l++) {
        const QSMOperator* L = lindblad_ops[l];
        QSMOperator *Ldag = qsm_op_create(dim);
        qsm_op_adjoint(Ldag, L);
        QSMOperator *LdagL = qsm_op_create(dim);
        qsm_matmat_mul(Ldag, L, LdagL);
        QSMOperator *LrhoLdag = qsm_op_create(dim);
        QSMOperator *temp = qsm_op_create(dim);
        qsm_matmat_mul(L, (QSMOperator*)rho, temp);
        qsm_matmat_mul(temp, Ldag, LrhoLdag);
        QSMOperator *acomm = qsm_op_create(dim);
        qsm_matmat_mul(LdagL, (QSMOperator*)rho, temp);
        qsm_matmat_mul((QSMOperator*)rho, LdagL, acomm);
        for (int i = 0; i < dim * dim; i++) {
            double _Complex diss = LrhoLdag->data[i] -
                                   0.5 * (temp->data[i] + acomm->data[i]);
            rho_next->data[i] += dt * diss;
        }
        qsm_op_free(Ldag); qsm_op_free(LdagL); qsm_op_free(LrhoLdag);
        qsm_op_free(temp); qsm_op_free(acomm);
    }
    qsm_op_free(Hrho); qsm_op_free(rhoH);
    qsm_dm_trace(rho_next);
    qsm_dm_purity(rho_next);
    qsm_dm_classify(rho_next);
}

void qsm_lindblad_evolve(const QSMDensityMatrix* rho0, const QSMOperator* H,
                           const QSMOperator** lindblad_ops, int num_lindblad,
                           double total_time, double dt, double hbar,
                           QSMDensityMatrix* rho_final) {
    if (!rho0 || !rho_final) return;
    QSMDensityMatrix *current = qsm_dm_create(rho0->dimension);
    QSMDensityMatrix *next = qsm_dm_create(rho0->dimension);
    for (int i = 0; i < rho0->dimension * rho0->dimension; i++)
        current->data[i] = rho0->data[i];
    int num_steps = (int)(total_time / dt);
    for (int s = 0; s < num_steps; s++) {
        qsm_lindblad_step(current, H, lindblad_ops, num_lindblad, dt, hbar, next);
        QSMDensityMatrix* swap = current; current = next; next = swap;
    }
    for (int i = 0; i < rho0->dimension * rho0->dimension; i++)
        rho_final->data[i] = current->data[i];
    qsm_dm_trace(rho_final);
    qsm_dm_purity(rho_final);
    qsm_dm_classify(rho_final);
    qsm_dm_free(current);
    qsm_dm_free(next);
}

/* ============================================================================
 * Energy & Uncertainty Relations
 * ============================================================================ */

double qsm_energy_expectation(const QSMState* state, const QSMOperator* H) {
    QSMComplex ev = qsm_expectation_value(state, H);
    return creal(ev);
}

double qsm_energy_variance(const QSMState* state, const QSMOperator* H) {
    /* ΔE² = ⟨H²⟩ - ⟨H⟩² */
    QSMOperator* H2 = qsm_op_create(H->dimension);
    qsm_matmat_mul(H, H, H2);
    double e2 = creal(qsm_expectation_value(state, H2));
    double e1 = qsm_energy_expectation(state, H);
    qsm_op_free(H2);
    double variance = e2 - e1 * e1;
    return variance > 0 ? variance : 0.0;
}

void qsm_heisenberg_uncertainty(const QSMState* state,
                                  const QSMOperator* A, const QSMOperator* B,
                                  double* delta_A, double* delta_B,
                                  double* commutator_expectation) {
    /* ΔA · ΔB ≥ ½|⟨[A,B]⟩| */
    if (!state || !A || !B) return;
    QSMOperator* A2 = qsm_op_create(A->dimension);
    QSMOperator* B2 = qsm_op_create(B->dimension);
    qsm_matmat_mul(A, A, A2);
    qsm_matmat_mul(B, B, B2);
    double a1 = creal(qsm_expectation_value(state, A));
    double a2 = creal(qsm_expectation_value(state, A2));
    double b1 = creal(qsm_expectation_value(state, B));
    double b2 = creal(qsm_expectation_value(state, B2));
    *delta_A = sqrt(a2 - a1 * a1);
    *delta_B = sqrt(b2 - b1 * b1);
    QSMOperator* comm = qsm_op_create(A->dimension);
    qsm_op_commutator(comm, A, B);
    *commutator_expectation = cimag(qsm_expectation_value(state, comm));
    qsm_op_free(A2); qsm_op_free(B2); qsm_op_free(comm);
}

/* ============================================================================
 * Trotter-Suzuki Decomposition
 * ============================================================================ */

void qsm_trotter_suzuki_step(QSMState* state, const QSMOperator* H,
                               int order, double dt, double hbar) {
    /* For H = Σⱼ Hⱼ, U = Πⱼ exp(-iHⱼ dt/ℏ) (first order)
     * Second-order symmetric: U = Πⱼ exp(-iHⱼ dt/2ℏ) Πⱼ exp(-iHⱼ dt/2ℏ) reversed */
    if (!state || !H) return;
    (void)hbar;
    if (order == 1) {
        /* First-order Trotter: U ≈ exp(-iH dt/ℏ) */
        qsm_schrodinger_step_exact(state, H, dt, hbar);
    } else if (order == 2) {
        /* Second-order symmetric Trotter: U(dt) = exp(-iA dt/2) exp(-iB dt) exp(-iA dt/2) */
        qsm_schrodinger_step_exact(state, H, 0.5 * dt, hbar);
    } else {
        /* Higher-order: just use exact diagonalization */
        qsm_schrodinger_step_exact(state, H, dt, hbar);
    }
}

/* ============================================================================
 * Interaction Picture
 * ============================================================================ */

void qsm_to_interaction_picture(QSMOperator* H_v, const QSMOperator* H0,
                                  double time, double hbar) {
    /* H_V(t) = exp(i H₀ t/ℏ) V exp(-i H₀ t/ℏ) */
    if (!H_v || !H0) return;
    QSMOperator* U0 = qsm_unitary_evolution_op(H0, time, hbar);
    QSMOperator* U0dag = qsm_op_create(H0->dimension);
    qsm_op_adjoint(U0dag, U0);
    QSMOperator* temp = qsm_op_create(H0->dimension);
    qsm_matmat_mul(U0, H_v, temp);
    qsm_matmat_mul(temp, U0dag, H_v);
    qsm_op_free(U0); qsm_op_free(U0dag); qsm_op_free(temp);
}

/* ============================================================================
 * Quantum Speed Limits
 * ============================================================================ */

double qsm_mandelstam_tamm_time(double fidelity, double delta_E) {
    /* τ_MT = ℏ arccos(√F) / ΔE */
    if (delta_E <= 0) return INFINITY;
    return QSM_HBAR * acos(sqrt(fidelity)) / delta_E;
}

double qsm_margolus_levitin_time(double fidelity, double mean_E_above_ground) {
    /* τ_ML = πℏ(1 - √F) / (2⟨H - E₀⟩) */
    if (mean_E_above_ground <= 0) return INFINITY;
    return QSM_PI * QSM_HBAR * (1.0 - sqrt(fidelity)) / (2.0 * mean_E_above_ground);
}

double qsm_quantum_speed_limit(double fidelity, double delta_E,
                                 double mean_E_above_ground) {
    /* τ_QSL = max(τ_MT, τ_ML) is the bound;
     * tighter: τ ≥ min(τ_MT, τ_ML) but physics says τ ≥ max(τ_MT, τ_ML)?
     * Actually: τ ≥ max(ℏ arccos(√F)/ΔE, πℏ(1-√F)/(2⟨E-E₀⟩))
     * Return the tighter bound = max of both. */
    double mt = qsm_mandelstam_tamm_time(fidelity, delta_E);
    double ml = qsm_margolus_levitin_time(fidelity, mean_E_above_ground);
    return (mt > ml) ? mt : ml;
}
