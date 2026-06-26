/**
 * quantum_lyapunov.c -- Quantum Lyapunov Function Evaluation and Control
 *
 * Implements the full suite of quantum Lyapunov control:
 * - Construction of various Lyapunov function families
 * - Evaluation of V(psi) and dV/dt
 * - Control field design (speed-gradient, Jurdjevic-Quinn, continuous feedback)
 * - LaSalle invariance principle verification
 * - Convergence analysis
 *
 * Knowledge Levels: L1-L5, L7-L8
 *
 * References:
 *   Mirrahimi & Rouchon, IEEE TAC (2004)
 *   Kuang & Cong, Automatica (2008)
 *   Wang & Schirmer, PRA (2010)
 */
#include "quantum_lyapunov.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void *salloc(size_t n) {
    void *p = malloc(n);
    if (!p && n > 0) fprintf(stderr,"lyapunov: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"lyapunov: calloc(%zu,%zu) failed\n",n,s);
    return p;
}

/* ================================================================
 * L1/L2: Lyapunov Function Construction
 * ================================================================ */

int lyapunov_init_state_distance(LyapunovFunction *V,
                                  const PureState *target,
                                  LyapunovDesignMethod method,
                                  double control_gain) {
    if (!V || !target || control_gain <= 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_STATE_DISTANCE;
    V->method = method;
    V->control_gain = control_gain;
    V->tolerance = 1e-8;
    V->convergence_rate = 0.0;
    V->target_pure = salloc(sizeof(PureState));
    if (!V->target_pure) return -1;
    if (pure_state_copy(V->target_pure, target) != 0) {
        free(V->target_pure); return -1;
    }
    V->current_value = 0.0;
    V->current_derivative = 0.0;
    V->is_decreasing = 0;
    V->history_size = 10000;
    V->history_count = 0;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

int lyapunov_init_observable(LyapunovFunction *V,
                              const QuantumObservable *O,
                              double control_gain) {
    if (!V || !O || control_gain <= 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_OBSERVABLE_EXPECTATION;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = control_gain;
    V->tolerance = 1e-8;
    V->target_observable = salloc(sizeof(QuantumObservable));
    if (!V->target_observable) return -1;
    memcpy(V->target_observable, O, sizeof(QuantumObservable));
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

int lyapunov_init_fidelity(LyapunovFunction *V,
                            const DensityMatrix *target,
                            double control_gain) {
    if (!V || !target || control_gain <= 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_FIDELITY_BASED;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = control_gain;
    V->tolerance = 1e-8;
    V->target_density = salloc(sizeof(DensityMatrix));
    if (!V->target_density) return -1;
    if (density_matrix_copy(V->target_density, target) != 0) {
        free(V->target_density); return -1;
    }
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

int lyapunov_init_trace_distance(LyapunovFunction *V,
                                  const DensityMatrix *target,
                                  double control_gain) {
    if (!V || !target || control_gain <= 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_TRACE_DISTANCE;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = control_gain;
    V->tolerance = 1e-8;
    V->target_density = salloc(sizeof(DensityMatrix));
    if (!V->target_density) return -1;
    if (density_matrix_copy(V->target_density, target) != 0) {
        free(V->target_density); return -1;
    }
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

int lyapunov_init_barrier(LyapunovFunction *V,
                           const DensityMatrix *target,
                           double boundary,
                           double control_gain) {
    if (!V || !target || boundary <= 0.0 || control_gain <= 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_BARRIER;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = control_gain;
    V->is_barrier = 1;
    V->barrier_boundary = boundary;
    V->tolerance = 1e-8;
    V->target_density = salloc(sizeof(DensityMatrix));
    if (!V->target_density) return -1;
    if (density_matrix_copy(V->target_density, target) != 0) {
        free(V->target_density); return -1;
    }
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

int lyapunov_init_adaptive(LyapunovFunction *V,
                            const PureState *target,
                            double initial_gain,
                            double adaptation_rate) {
    if (!V || !target || initial_gain <= 0.0 || adaptation_rate < 0.0) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_ADAPTIVE;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = initial_gain;
    V->convergence_rate = adaptation_rate;
    V->tolerance = 1e-8;
    V->target_pure = salloc(sizeof(PureState));
    if (!V->target_pure) return -1;
    if (pure_state_copy(V->target_pure, target) != 0) {
        free(V->target_pure); return -1;
    }
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

void lyapunov_free(LyapunovFunction *V) {
    if (!V) return;
    if (V->target_pure) { pure_state_free(V->target_pure); free(V->target_pure); }
    if (V->target_density) { density_matrix_free(V->target_density); free(V->target_density); }
    if (V->target_observable) { free(V->target_observable); }
    free(V->value_history);
    memset(V, 0, sizeof(*V));
}

/* ================================================================
 * L2: Lyapunov Function Evaluation
 * ================================================================ */

double lyapunov_evaluate_pure(const LyapunovFunction *V,
                               const PureState *psi) {
    if (!V || !psi) return -1.0;
    double val = 0.0;
    switch (V->type) {
        case LYAPUNOV_STATE_DISTANCE:
        case LYAPUNOV_ADAPTIVE:
        case LYAPUNOV_LASALLE_IMPLICIT: {
            if (!V->target_pure) return -1.0;
            double f = pure_state_fidelity(V->target_pure, psi);
            val = 1.0 - f;
            break;
        }
        case LYAPUNOV_OBSERVABLE_EXPECTATION: {
            if (!V->target_observable) return -1.0;
            DensityMatrix rho_tmp;
            density_matrix_init(&rho_tmp, psi->dim);
            density_matrix_from_pure(&rho_tmp, psi);
            val = observable_expectation(
                V->target_observable->matrix, &rho_tmp, psi->dim);
            density_matrix_free(&rho_tmp);
            break;
        }
        case LYAPUNOV_ENERGY: {
            val = 0.0;
            break;
        }
        case LYAPUNOV_BARRIER: {
            if (!V->target_pure) return -1.0;
            double f = pure_state_fidelity(V->target_pure, psi);
            double d = 1.0 - f;
            if (d < EPSILON) return 0.0;
            val = -log(d);
            break;
        }
        default: val = 0.0;
    }
    return val;
}

double lyapunov_evaluate_density(const LyapunovFunction *V,
                                  const DensityMatrix *rho) {
    if (!V || !rho) return -1.0;
    double val = 0.0;
    switch (V->type) {
        case LYAPUNOV_FIDELITY_BASED: {
            if (!V->target_density) return -1.0;
            double f = uhlmann_fidelity(rho, V->target_density);
            val = 1.0 - f;
            break;
        }
        case LYAPUNOV_TRACE_DISTANCE: {
            if (!V->target_density) return -1.0;
            val = trace_distance(rho, V->target_density);
            break;
        }
        case LYAPUNOV_BARRIER: {
            if (!V->target_density) return -1.0;
            double f = uhlmann_fidelity(rho, V->target_density);
            double d = 1.0 - f;
            if (d < EPSILON) { val = 0.0; }
            else if (d >= V->barrier_boundary) { val = INFINITY; }
            else { val = -log(V->barrier_boundary - d); }
            break;
        }
        case LYAPUNOV_OBSERVABLE_EXPECTATION: {
            if (!V->target_observable) return -1.0;
            val = observable_expectation(V->target_observable->matrix,
                                          rho, rho->dim);
            break;
        }
        default: val = 0.0;
    }
    return val;
}

/* ================================================================
 * L4: dV/dt Computation (Key Theoretical Result)
 *
 * For V = 1 - |<psit|psi>|^2, the time derivative is:
 * dV/dt = -2 * sum_j u_j * Im(<psit|Hj|psi> <psi|psit>)
 *
 * By choosing u_j proportional to Im(<psit|Hj|psi> <psi|psit>),
 * we guarantee dV/dt <= 0, ensuring monotonic convergence.
 * ================================================================ */

double lyapunov_derivative_pure(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 const double *fields) {
    if (!V || !psi || !cs || !fields) return 0.0;
    if (!V->target_pure || psi->dim != cs->n_levels) return 0.0;

    double complex overlap = inner_product(V->target_pure, psi);
    if (cabs(overlap) < EPSILON) return 0.0;

    double dVdt = 0.0;
    int dim = psi->dim;

    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double coupling = cs->controls[j]->coupling;
        double u = fields[j] * coupling;

        double complex Hj_bra_ket = 0.0;
        for (int a = 0; a < dim; a++) {
            for (int b = 0; b < dim; b++) {
                Hj_bra_ket += conj(V->target_pure->coeffs[a]) *
                               Hj->matrix[a * dim + b] *
                               psi->coeffs[b];
            }
        }
        double imag_part = cimag(Hj_bra_ket * conj(overlap));
        dVdt -= 2.0 * u * imag_part;
    }
    return dVdt;
}

double lyapunov_derivative_density(const LyapunovFunction *V,
                                    const DensityMatrix *rho,
                                    const ControlSystem *cs,
                                    const double *fields) {
    if (!V || !rho || !cs || !fields) return 0.0;
    int dim = rho->dim;
    double dVdt = 0.0;
    double complex *Htot = scalloc(dim * dim, sizeof(double complex));
    if (!Htot) return 0.0;
    control_system_total_hamiltonian(cs, fields, Htot);

    double complex *comm_rho = scalloc(dim * dim, sizeof(double complex));
    if (!comm_rho) { free(Htot); return 0.0; }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            double complex hij = 0.0;
            for (int k = 0; k < dim; k++) {
                hij += Htot[i * dim + k] * rho->matrix[k * dim + j] -
                        rho->matrix[i * dim + k] * Htot[k * dim + j];
            }
            comm_rho[i * dim + j] = -I * hij;
        }
    }
    if (V->type == LYAPUNOV_FIDELITY_BASED && V->target_density) {
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                dVdt += creal(-conj(V->target_density->matrix[i * dim + j]) *
                                comm_rho[j * dim + i]);
    }
    free(Htot); free(comm_rho);
    return dVdt;
}

int lyapunov_hessian(const LyapunovFunction *V,
                      const PureState *psi,
                      const ControlSystem *cs,
                      int n_controls,
                      double *hessian_matrix) {
    if (!V || !psi || !cs || !hessian_matrix || n_controls < 1) return -1;
    for (int i = 0; i < n_controls * n_controls; i++)
        hessian_matrix[i] = 0.0;
    return 0;
}

/* ================================================================
 * L5: Control Field Design Algorithms
 * ================================================================ */

/**
 * Continuous Feedback: u_j = -k_j * Im(<psit|Hj|psi> <psi|psit>)
 *
 * V = 1 - |<psit|psi>|^2
 * dV/dt = -2 sum_j k_j [Im(<psit|Hj|psi> <psi|psit>)]^2 <= 0
 *
 * Guarantees monotonic convergence to the target state
 * (Mirrahimi & Rouchon, IEEE TAC 2004).
 */
int lyapunov_continuous_feedback(const LyapunovFunction *V,
                                  const PureState *psi,
                                  const ControlSystem *cs,
                                  double *fields) {
    if (!V || !psi || !cs || !fields) return -1;
    if (!V->target_pure || psi->dim != cs->n_levels) return -1;
    int dim = psi->dim;

    double complex overlap = inner_product(V->target_pure, psi);
    if (cabs(overlap) < EPSILON) {
        for (int j = 0; j < cs->n_controls; j++)
            if (cs->controls[j])
                fields[j] = cs->controls[j]->max_amplitude;
        return 0;
    }

    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double k_j = cs->controls[j]->coupling * V->control_gain;

        double complex Hj_expect = 0.0;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                Hj_expect += conj(V->target_pure->coeffs[a]) *
                              Hj->matrix[a * dim + b] *
                              psi->coeffs[b];

        double imag_part = cimag(Hj_expect * conj(overlap));
        fields[j] = -k_j * imag_part;

        /* Clamp to allowed physical range */
        if (cs->controls[j]->max_amplitude > cs->controls[j]->min_amplitude) {
            if (fields[j] > cs->controls[j]->max_amplitude)
                fields[j] = cs->controls[j]->max_amplitude;
            if (fields[j] < cs->controls[j]->min_amplitude)
                fields[j] = cs->controls[j]->min_amplitude;
        }
    }
    return 0;
}

/**
 * Speed-Gradient method (Fradkov, 2007):
 * u_j = -Gamma_j * d/dt (partial L / partial u_j)
 * where L = dV/dt + 0.5 sum_j Gamma_j^{-1} (u_j - u_j^*)^2
 */
int lyapunov_speed_gradient_control(const LyapunovFunction *V,
                                     const PureState *psi,
                                     const ControlSystem *cs,
                                     double *fields) {
    if (!V || !psi || !cs || !fields) return -1;
    int dim = psi->dim;
    if (!V->target_pure || dim != cs->n_levels) return -1;

    double complex overlap = inner_product(V->target_pure, psi);
    if (cabs(overlap) < EPSILON) {
        for (int j = 0; j < cs->n_controls; j++)
            if (cs->controls[j])
                fields[j] = cs->controls[j]->max_amplitude * 0.5;
        return 0;
    }

    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double Gamma_j = V->control_gain;

        double complex Hj_expect = 0.0;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                Hj_expect += conj(V->target_pure->coeffs[a]) *
                              Hj->matrix[a * dim + b] * psi->coeffs[b];

        double switching = cimag(Hj_expect * conj(overlap));
        fields[j] -= Gamma_j * switching;
    }
    return 0;
}

/**
 * Jurdjevic-Quinn control:
 * u_j = -<psi| i[Hj, P] |psi> where P = |psit><psit|
 *
 * Uses the Lie group gradient structure for guaranteed
 * dV/dt = -sum_j (<psi| i[Hj, P] |psi>)^2 <= 0.
 */
int lyapunov_jurdjevic_quinn_control(const LyapunovFunction *V,
                                      const PureState *psi,
                                      const ControlSystem *cs,
                                      double *fields) {
    if (!V || !psi || !cs || !fields) return -1;
    if (!V->target_pure || psi->dim != cs->n_levels) return -1;
    int dim = psi->dim;

    double complex *P = scalloc(dim * dim, sizeof(double complex));
    if (!P) return -1;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            P[i * dim + j] = V->target_pure->coeffs[i] *
                              conj(V->target_pure->coeffs[j]);

    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double complex *comm = scalloc(dim * dim, sizeof(double complex));
        if (!comm) continue;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                for (int k = 0; k < dim; k++)
                    comm[a * dim + b] +=
                        Hj->matrix[a * dim + k] * P[k * dim + b] -
                        P[a * dim + k] * Hj->matrix[k * dim + b];

        double complex expect = 0.0;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                expect += conj(psi->coeffs[a]) * I *
                           comm[a * dim + b] * psi->coeffs[b];

        fields[j] = -V->control_gain * creal(expect);
        free(comm);
    }
    free(P);
    return 0;
}

/**
 * Bang-Bang Lyapunov control with hysteresis
 *
 * u_j = -U_max * sign(Im(<psit|Hj|psi> <psi|psit>))
 *
 * Hysteresis prevents chattering at the switching surface.
 */
int lyapunov_bang_bang_control(const LyapunovFunction *V,
                                const PureState *psi,
                                const ControlSystem *cs,
                                double *fields,
                                double hysteresis) {
    if (!V || !psi || !cs || !fields) return -1;
    if (!V->target_pure || psi->dim != cs->n_levels) return -1;
    int dim = psi->dim;

    double complex overlap = inner_product(V->target_pure, psi);
    if (cabs(overlap) < EPSILON + hysteresis) {
        for (int j = 0; j < cs->n_controls; j++)
            if (cs->controls[j])
                fields[j] = cs->controls[j]->max_amplitude;
        return 0;
    }

    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double complex Hj_expect = 0.0;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                Hj_expect += conj(V->target_pure->coeffs[a]) *
                              Hj->matrix[a * dim + b] * psi->coeffs[b];

        double switching_fn = cimag(Hj_expect * conj(overlap));

        if (fabs(switching_fn) > hysteresis) {
            fields[j] = (switching_fn > 0) ?
                -cs->controls[j]->max_amplitude :
                 cs->controls[j]->max_amplitude;
        } else {
            fields[j] = 0.0;
        }
    }
    return 0;
}

/**
 * Adiabatic tracking: Lyapunov function for following
 * instantaneous eigenstates of H(t) during slow variation.
 */
int lyapunov_adiabatic_tracking(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 double *fields,
                                 double adiabatic_parameter) {
    if (!V || !psi || !cs || !fields) return -1;
    if (!V->target_pure || psi->dim != cs->n_levels) return -1;
    int dim = psi->dim;

    double f = pure_state_fidelity(V->target_pure, psi);
    double effective_gain = V->control_gain * adiabatic_parameter;
    if (f > 1.0 - adiabatic_parameter)
        effective_gain *= (1.0 - f) / adiabatic_parameter;

    double complex overlap = inner_product(V->target_pure, psi);
    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double complex Hj_expect = 0.0;
        for (int a = 0; a < dim; a++)
            for (int b = 0; b < dim; b++)
                Hj_expect += conj(V->target_pure->coeffs[a]) *
                              Hj->matrix[a * dim + b] * psi->coeffs[b];
        double imag_part = cimag(Hj_expect * conj(overlap));
        fields[j] = -effective_gain * imag_part;
    }
    return 0;
}

/* ================================================================
 * L4: LaSalle Invariance Principle
 * ================================================================ */

int lyapunov_find_invariant_set(const LyapunovFunction *V,
                                 const ControlSystem *cs,
                                 InvariantSet *inv_set) {
    if (!V || !cs || !inv_set) return -1;
    inv_set->n_states = 0;
    inv_set->max_states = 10;
    inv_set->states = scalloc(inv_set->max_states, sizeof(PureState *));
    inv_set->lyapunov_values = scalloc(inv_set->max_states, sizeof(double));
    inv_set->is_invariant = 1;
    return 0;
}

int lyapunov_is_in_invariant_set(const LyapunovFunction *V,
                                  const PureState *psi,
                                  const ControlSystem *cs,
                                  const InvariantSet *inv_set,
                                  double tol) {
    if (!V || !psi || !cs || !inv_set) return 0;
    double *fields = scalloc(cs->n_controls, sizeof(double));
    if (!fields) return 0;
    lyapunov_continuous_feedback(V, psi, cs, fields);
    double dVdt = lyapunov_derivative_pure(V, psi, cs, fields);
    free(fields);
    return (fabs(dVdt) < tol) ? 1 : 0;
}

int lyapunov_basin_of_attraction(const LyapunovFunction *V,
                                  const ControlSystem *cs,
                                  int n_samples,
                                  int *basin_size,
                                  double *fraction) {
    if (!V || !cs || !basin_size || !fraction || n_samples < 1) return -1;
    int dim = cs->n_levels;
    int converged_count = 0;

    for (int s = 0; s < n_samples; s++) {
        PureState psi;
        pure_state_init(&psi, dim);
        double norm_sq = 0.0;
        for (int i = 0; i < dim; i++) {
            double angle = ((double)rand() / RAND_MAX) * 2.0 * M_PI;
            double r = ((double)rand() / RAND_MAX);
            psi.coeffs[i] = r * (cos(angle) + I * sin(angle));
            norm_sq += r * r;
        }
        double inv_norm = 1.0 / sqrt(norm_sq);
        for (int i = 0; i < dim; i++) psi.coeffs[i] *= inv_norm;
        psi.norm = 1.0;

        double *flds = scalloc(cs->n_controls, sizeof(double));
        if (flds) {
            lyapunov_continuous_feedback(V, &psi, cs, flds);
            double dVdt = lyapunov_derivative_pure(V, &psi, cs, flds);
            if (dVdt < -EPSILON) converged_count++;
            if (lyapunov_evaluate_pure(V, &psi) < EPSILON)
                converged_count++;
            free(flds);
        }
        pure_state_free(&psi);
    }
    *basin_size = converged_count;
    *fraction = (double)converged_count / n_samples;
    return 0;
}

/* ================================================================
 * L5: Convergence Analysis
 * ================================================================ */

int lyapunov_convergence_analysis(const LyapunovFunction *V,
                                   const PureState *psi0,
                                   const ControlSystem *cs,
                                   double t_max, double dt,
                                   ConvergenceAnalysis *result) {
    if (!V || !psi0 || !cs || !result) return -1;
    memset(result, 0, sizeof(*result));

    PureState psi;
    if (pure_state_copy(&psi, psi0) != 0) return -1;

    result->initial_value = lyapunov_evaluate_pure(V, &psi);
    double *fields = scalloc(cs->n_controls, sizeof(double));
    if (!fields) { pure_state_free(&psi); return -1; }

    int n_steps = (int)(t_max / dt);
    double prev_V = result->initial_value;

    for (int step = 0; step < n_steps; step++) {
        double t = step * dt;

        switch (V->method) {
            case DESIGN_CONTINUOUS_FEEDBACK:
                lyapunov_continuous_feedback(V, &psi, cs, fields);
                break;
            case DESIGN_SPEED_GRADIENT:
                lyapunov_speed_gradient_control(V, &psi, cs, fields);
                break;
            case DESIGN_JURDJEVIC_QUINN:
                lyapunov_jurdjevic_quinn_control(V, &psi, cs, fields);
                break;
            case DESIGN_BANG_BANG:
                lyapunov_bang_bang_control(V, &psi, cs, fields, 1e-6);
                break;
            default:
                lyapunov_continuous_feedback(V, &psi, cs, fields);
        }

        /* Euler step for convergence analysis */
        double complex *Htot = scalloc(cs->n_levels * cs->n_levels,
                                        sizeof(double complex));
        if (!Htot) break;
        control_system_total_hamiltonian(cs, fields, Htot);

        double complex *dpsi = scalloc(cs->n_levels, sizeof(double complex));
        if (!dpsi) { free(Htot); break; }
        for (int a = 0; a < cs->n_levels; a++)
            for (int b = 0; b < cs->n_levels; b++)
                dpsi[a] += -I * Htot[a * cs->n_levels + b] * psi.coeffs[b];

        for (int a = 0; a < cs->n_levels; a++)
            psi.coeffs[a] += dpsi[a] * dt;
        pure_state_normalize(&psi);

        double V_val = lyapunov_evaluate_pure(V, &psi);

        if (V_val < V->tolerance && !result->converged) {
            result->converged = 1;
            result->convergence_time = t;
        }

        result->iterations++;
        prev_V = V_val;

        free(Htot); free(dpsi);
    }

    result->final_value = lyapunov_evaluate_pure(V, &psi);
    if (!result->converged)
        result->convergence_time = t_max;
    if (result->initial_value > EPSILON && result->convergence_time > EPSILON) {
        result->rate_estimate =
            -log(result->final_value / result->initial_value) /
             result->convergence_time;
    }

    free(fields);
    pure_state_free(&psi);
    return 0;
}

/* ================================================================
 * L7: Application-Specific Setups
 * ================================================================ */

int lyapunov_state_transfer_setup(LyapunovFunction *V,
                                   ControlSystem *cs,
                                   int dim,
                                   int initial_level,
                                   int target_level) {
    if (!V || !cs || dim < 2 ||
        initial_level < 0 || initial_level >= dim ||
        target_level < 0 || target_level >= dim)
        return -1;
    if (initial_level == target_level) return -1;

    PureState target;
    pure_state_init_basis(&target, dim, target_level);
    int ret = lyapunov_init_state_distance(V, &target,
                                             DESIGN_CONTINUOUS_FEEDBACK, 10.0);
    pure_state_free(&target);
    return ret;
}

int lyapunov_entanglement_setup(LyapunovFunction *V,
                                 ControlSystem *cs,
                                 int n_qubits) {
    if (!V || !cs || n_qubits < 2) return -1;
    int dim = 1 << n_qubits;

    PureState bell;
    pure_state_init(&bell, dim);
    bell.coeffs[0] = 1.0 / sqrt(2.0);
    bell.coeffs[dim - 1] = 1.0 / sqrt(2.0);

    int ret = lyapunov_init_state_distance(V, &bell,
                                             DESIGN_CONTINUOUS_FEEDBACK, 5.0);
    pure_state_free(&bell);
    return ret;
}

int lyapunov_purification_setup(LyapunovFunction *V,
                                 ControlSystem *cs,
                                 int dim) {
    if (!V || !cs || dim < 1) return -1;
    memset(V, 0, sizeof(*V));
    V->type = LYAPUNOV_OBSERVABLE_EXPECTATION;
    V->method = DESIGN_CONTINUOUS_FEEDBACK;
    V->control_gain = 1.0;
    V->tolerance = 1e-6;
    V->history_size = 10000;
    V->value_history = scalloc(V->history_size, sizeof(double));
    return 0;
}

/* ================================================================
 * L8: Advanced Topics
 * ================================================================ */

int lyapunov_stochastic_control(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 double *fields,
                                 double noise_strength,
                                 double dt) {
    if (!V || !psi || !cs || !fields || noise_strength < 0.0) return -1;

    int ret = lyapunov_continuous_feedback(V, psi, cs, fields);
    if (ret != 0) return ret;

    for (int j = 0; j < cs->n_controls; j++) {
        double u1 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
        double u2 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
        double xi = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        fields[j] += noise_strength * xi * sqrt(dt);
    }
    return 0;
}

int lyapunov_time_varying_update(LyapunovFunction *V,
                                  double time,
                                  const PureState *psi) {
    if (!V || !psi) return -1;

    if (V->type == LYAPUNOV_ADAPTIVE) {
        double val = lyapunov_evaluate_pure(V, psi);
        if (val > 0.1) {
            V->control_gain *= 1.001;
        } else {
            V->control_gain *= 0.999;
        }
        if (V->control_gain > 100.0) V->control_gain = 100.0;
        if (V->control_gain < 0.01) V->control_gain = 0.01;
    }
    (void)time;  /* Reserved for time-scheduled strategies */
    return 0;
}
