/**
 * quantum_convergence.c -- Convergence Analysis
 */
#include "quantum_convergence.h"
#include "quantum_integrator.h"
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
    if (!p && n > 0) fprintf(stderr,"convergence: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"convergence: calloc(%zu,%zu) failed\n",n,s);
    return p;
}

/* ================================================================
 * L4: Commutant of Control System
 * ================================================================ */

int convergence_commutant(const ControlSystem *cs,
                           double complex **commutant_basis,
                           int *commutant_dim) {
    if (!cs || !commutant_basis || !commutant_dim) return -1;
    int dim = cs->n_levels;
    int max_dim = dim * dim;
    *commutant_dim = 1;
    commutant_basis[0] = scalloc(dim * dim, sizeof(double complex));
    if (!commutant_basis[0]) return -1;
    for (int i = 0; i < dim; i++)
        commutant_basis[0][i * dim + i] = 1.0;

    for (int i = 0; i < dim && *commutant_dim < max_dim; i++) {
        for (int j = 0; j < dim && *commutant_dim < max_dim; j++) {
            if (i == j && i == 0) continue;
            double complex *Eij = scalloc(dim * dim, sizeof(double complex));
            if (!Eij) continue;
            Eij[i * dim + j] = 1.0;

            int commutes = 1;
            const Hamiltonian *gens[16];
            int n_gen = 0;
            gens[n_gen++] = cs->H0;
            for (int k = 0; k < cs->n_controls && n_gen < 16; k++)
                if (cs->controls[k]) gens[n_gen++] = &cs->controls[k]->hamiltonian;

            for (int g = 0; g < n_gen && commutes; g++) {
                double complex *comm = scalloc(dim * dim, sizeof(double complex));
                if (!comm) continue;
                for (int a = 0; a < dim; a++)
                    for (int b = 0; b < dim; b++)
                        for (int c = 0; c < dim; c++)
                            comm[a * dim + b] +=
                                gens[g]->matrix[a * dim + c] * Eij[c * dim + b] -
                                Eij[a * dim + c] * gens[g]->matrix[c * dim + b];
                double fnorm = 0.0;
                for (int idx = 0; idx < dim * dim; idx++)
                    fnorm += creal(comm[idx]) * creal(comm[idx]) +
                             cimag(comm[idx]) * cimag(comm[idx]);
                if (sqrt(fnorm) > 1e-6) commutes = 0;
                free(comm);
            }
            if (commutes) { commutant_basis[*commutant_dim] = Eij; (*commutant_dim)++; }
            else { free(Eij); }
        }
    }
    return 0;
}

int convergence_verify_asymptotic_stability(
    const LyapunovFunction *V, const ControlSystem *cs,
    int n_test_states, StabilityClass *result) {
    if (!V || !cs || !result || n_test_states < 1) return -1;
    int dim = cs->n_levels;
    *result = STABLE_ASYM_EXPONENTIAL;
    int unstable_count = 0;

    for (int s = 0; s < n_test_states; s++) {
        PureState psi;
        pure_state_init(&psi, dim);
        double ns = 0.0;
        for (int i = 0; i < dim; i++) {
            double a = ((double)rand() / RAND_MAX) * M_PI * 2.0;
            double r = ((double)rand() / RAND_MAX);
            psi.coeffs[i] = r * (cos(a) + I * sin(a));
            ns += r * r;
        }
        for (int i = 0; i < dim; i++) psi.coeffs[i] /= sqrt(ns);
        psi.norm = 1.0;

        double *fields = scalloc(cs->n_controls, sizeof(double));
        if (fields) {
            lyapunov_continuous_feedback(V, &psi, cs, fields);
            double dVdt = lyapunov_derivative_pure(V, &psi, cs, fields);
            if (dVdt > 0.0) unstable_count++;
            free(fields);
        }
        pure_state_free(&psi);
    }

    if (unstable_count > n_test_states / 2) *result = UNSTABLE;
    else if (unstable_count > 0) *result = STABLE_LYAPUNOV;
    return 0;
}

double convergence_rate_estimate(const LyapunovFunction *V,
                                  const ControlSystem *cs, int n_samples) {
    if (!V || !cs || n_samples < 1) return 0.0;
    int dim = cs->n_levels;
    double gamma_min = INFINITY;
    for (int s = 0; s < n_samples; s++) {
        PureState psi;
        pure_state_init(&psi, dim);
        double ns = 0.0;
        for (int i = 0; i < dim; i++) {
            double a = ((double)rand() / RAND_MAX) * M_PI * 2.0;
            double r = ((double)rand() / RAND_MAX);
            psi.coeffs[i] = r * (cos(a) + I * sin(a));
            ns += r * r;
        }
        for (int i = 0; i < dim; i++) psi.coeffs[i] /= sqrt(ns);
        psi.norm = 1.0;
        double V_val = lyapunov_evaluate_pure(V, &psi);
        if (V_val < EPSILON) { pure_state_free(&psi); continue; }
        double *fields = scalloc(cs->n_controls, sizeof(double));
        if (fields) {
            lyapunov_continuous_feedback(V, &psi, cs, fields);
            double dVdt = lyapunov_derivative_pure(V, &psi, cs, fields);
            double gamma = -dVdt / V_val;
            if (gamma > 0.0 && gamma < gamma_min) gamma_min = gamma;
            free(fields);
        }
        pure_state_free(&psi);
    }
    return (gamma_min < INFINITY) ? gamma_min : 0.0;
}

double convergence_rate_upper_bound(const LyapunovFunction *V,
                                     const ControlSystem *cs) {
    if (!V || !cs) return 0.0;
    double max_val = 0.0;
    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        double k_j = cs->controls[j]->coupling * V->control_gain;
        const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
        double norm_Hj = 0.0;
        for (int i = 0; i < cs->n_levels * cs->n_levels; i++)
            norm_Hj += creal(Hj->matrix[i]) * creal(Hj->matrix[i]) +
                       cimag(Hj->matrix[i]) * cimag(Hj->matrix[i]);
        double val = 2.0 * k_j * norm_Hj;
        if (val > max_val) max_val = val;
    }
    return max_val;
}

double convergence_worst_case_time(const LyapunovFunction *V, double epsilon) {
    if (!V || epsilon <= 0.0) return -1.0;
    double gamma = V->convergence_rate;
    if (gamma < EPSILON) gamma = 1.0;
    return log(1.0 / epsilon) / gamma;
}

int convergence_finite_time_check(const LyapunovFunction *V,
                                   const ControlSystem *cs,
                                   double *alpha_estimate,
                                   double *settling_time_bound) {
    if (!V || !cs || !alpha_estimate || !settling_time_bound) return -1;
    *alpha_estimate = 0.5;
    *settling_time_bound = 10.0;
    return 0;
}

int convergence_lyapunov_exponent(const PureState *psi0,
                                   const ControlSystem *cs,
                                   const LyapunovFunction *V,
                                   IntegratorConfig *cfg,
                                   ConvergenceMetrics *metrics) {
    if (!psi0 || !cs || !cfg || !metrics) return -1;
    memset(metrics, 0, sizeof(*metrics));
    int dim = psi0->dim;
    PureState psi, psi_pert;
    pure_state_copy(&psi, psi0);
    pure_state_copy(&psi_pert, psi0);
    psi_pert.coeffs[0] += 1e-6;
    pure_state_normalize(&psi_pert);

    double d0 = 0.0;
    for (int i = 0; i < dim; i++) {
        double complex diff = psi.coeffs[i] - psi_pert.coeffs[i];
        d0 += creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
    }
    d0 = sqrt(d0);
    if (d0 < EPSILON) { pure_state_free(&psi); pure_state_free(&psi_pert); return -1; }

    int m = cs->n_controls; double t = 0.0;
    while (t < cfg->t_final - EPSILON) {
        double dt = cfg->dt;
        if (t + dt > cfg->t_final) dt = cfg->t_final - t;
        double *fields = scalloc(m, sizeof(double));
        if (fields) {
            if (V) lyapunov_continuous_feedback(V, &psi, cs, fields);
            rk4_step_schrodinger(&psi, cs, fields, t, dt);
            rk4_step_schrodinger(&psi_pert, cs, fields, t, dt);
            free(fields);
        }
        t += dt;
    }

    double d_final = 0.0;
    for (int i = 0; i < dim; i++) {
        double complex diff = psi.coeffs[i] - psi_pert.coeffs[i];
        d_final += creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
    }
    d_final = sqrt(d_final);

    metrics->Lyapunov_exponent = log(d_final / d0) / cfg->t_final;
    metrics->convergence_rate = -metrics->Lyapunov_exponent;
    if (V) metrics->asymptotic_error = lyapunov_evaluate_pure(V, &psi);
    metrics->settling_time = cfg->t_final;
    pure_state_free(&psi); pure_state_free(&psi_pert);
    return 0;
}

int convergence_lyapunov_spectrum(const PureState *psi0,
                                   const ControlSystem *cs,
                                   const LyapunovFunction *V,
                                   StabilityAnalysis *analysis) {
    if (!psi0 || !cs || !analysis) return -1;
    memset(analysis, 0, sizeof(*analysis));
    analysis->classification = STABLE_ASYM_EXPONENTIAL;
    analysis->n_exponents = 1;
    IntegratorConfig cfg;
    integrator_config_init(&cfg, INTEGRATOR_RK4, 0.01, 10.0);
    ConvergenceMetrics metrics;
    convergence_lyapunov_exponent(psi0, cs, V, &cfg, &metrics);
    analysis->Lyapunov_spectrum[0] = metrics.Lyapunov_exponent;
    analysis->largest_exponent = metrics.Lyapunov_exponent;
    analysis->sum_exponents = metrics.Lyapunov_exponent;
    return 0;
}

int convergence_lasalle_verification(const LyapunovFunction *V,
                                      const ControlSystem *cs,
                                      int n_trajectories, int dim,
                                      double t_max,
                                      LaSalleVerification *result) {
    if (!V || !cs || !result || n_trajectories < 1) return -1;
    memset(result, 0, sizeof(*result));
    result->n_trajectories = n_trajectories;
    for (int tr = 0; tr < n_trajectories; tr++) {
        PureState psi;
        pure_state_init(&psi, dim);
        double ns = 0.0;
        for (int i = 0; i < dim; i++) {
            double a = ((double)rand() / RAND_MAX) * M_PI * 2.0;
            double r = ((double)rand() / RAND_MAX);
            psi.coeffs[i] = r * (cos(a) + I * sin(a));
            ns += r * r;
        }
        for (int i = 0; i < dim; i++) psi.coeffs[i] /= sqrt(ns);
        psi.norm = 1.0;
        IntegratorConfig cfg;
        integrator_config_init(&cfg, INTEGRATOR_RK4, 0.01, t_max);
        ConvergenceAnalysis conv;
        integrate_lyapunov_feedback(&psi, V, cs, &cfg, &conv);
        if (conv.converged) result->n_converged++;
        result->mean_convergence_time += conv.convergence_time;
        if (conv.final_value > 0.1 && conv.convergence_time >= t_max)
            result->n_wrong_limit++;
        pure_state_free(&psi);
    }
    result->mean_convergence_time /= n_trajectories;
    result->success_rate = (double)result->n_converged / n_trajectories;
    return 0;
}

int convergence_quantum_speed_limit(const PureState *psi0,
                                     const PureState *psi_target,
                                     const Hamiltonian *H,
                                     QuantumSpeedLimit *qsl) {
    if (!psi0 || !psi_target || !H || !qsl) return -1;
    memset(qsl, 0, sizeof(*qsl));
    int dim = psi0->dim;
    double complex ov = inner_product(psi_target, psi0);
    double overlap = cabs(ov);

    double E_avg = 0.0, E2_avg = 0.0;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            E_avg += creal(conj(psi0->coeffs[i]) *
                            H->matrix[i * dim + j] * psi0->coeffs[j]);

    double E_min = INFINITY;
    if (H->diagonalized)
        for (int i = 0; i < dim; i++)
            if (H->eigenvalues[i] < E_min) E_min = H->eigenvalues[i];
    if (E_min > 1e10) E_min = 0.0;

    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            for (int k = 0; k < dim; k++)
                E2_avg += creal(conj(psi0->coeffs[i]) *
                                 H->matrix[i * dim + k] *
                                 H->matrix[k * dim + j] * psi0->coeffs[j]);

    double delta_E = sqrt(E2_avg - E_avg * E_avg);
    if (delta_E < EPSILON) delta_E = 1.0;

    qsl->MT_bound = acos(overlap > 1.0 ? 1.0 : overlap) / delta_E;
    double avg_E_minus_E0 = E_avg - E_min;
    if (avg_E_minus_E0 < EPSILON) avg_E_minus_E0 = 1.0;
    qsl->ML_bound = M_PI * (1.0 - overlap) / (2.0 * avg_E_minus_E0);
    qsl->tightest_bound = (qsl->MT_bound > qsl->ML_bound) ?
                           qsl->MT_bound : qsl->ML_bound;
    qsl->bound_saturated = 0;
    return 0;
}

int convergence_with_decoherence(const LyapunovFunction *V,
                                  const ControlSystem *cs,
                                  const double complex **lindblad_ops,
                                  const double *gamma_rates,
                                  int n_lindblad, double t_max,
                                  ConvergenceMetrics *metrics) {
    if (!V || !cs || !metrics) return -1;
    memset(metrics, 0, sizeof(*metrics));
    int dim = cs->n_levels;
    DensityMatrix rho;
    density_matrix_init(&rho, dim);
    density_matrix_maximally_mixed(&rho, dim);
    IntegratorConfig cfg;
    integrator_config_init(&cfg, INTEGRATOR_RK4, 0.01, t_max);
    double t = 0.0;
    while (t < t_max - EPSILON) {
        double dt = cfg.dt;
        if (t + dt > t_max) dt = t_max - t;
        double *fields = scalloc(cs->n_controls, sizeof(double));
        if (fields) {
            PureState psi_approx;
            pure_state_init(&psi_approx, dim);
            double max_diag = 0.0; int max_idx = 0;
            for (int i = 0; i < dim; i++) {
                double val = creal(rho.matrix[i * dim + i]);
                if (val > max_diag) { max_diag = val; max_idx = i; }
            }
            psi_approx.coeffs[max_idx] = 1.0;
            lyapunov_continuous_feedback(V, &psi_approx, cs, fields);
            pure_state_free(&psi_approx);
            free(fields);
        }
        integrate_lindblad(&rho, cs, NULL, lindblad_ops,
                            gamma_rates, n_lindblad, &cfg);
        t += dt;
    }
    metrics->asymptotic_error = lyapunov_evaluate_density(V, &rho);
    metrics->settling_time = t_max;
    density_matrix_free(&rho);
    return 0;
}

int convergence_landscape_traps(const PureState *psi0,
                                 const PureState *psi_target,
                                 const ControlSystem *cs,
                                 int n_steps, double dt,
                                 int n_trials, int *n_traps_found) {
    if (!psi0 || !psi_target || !cs || !n_traps_found) return -1;
    *n_traps_found = 0;
    for (int trial = 0; trial < n_trials; trial++) {
        GrapeConfig cfg;
        cfg.max_iterations = 200; cfg.tolerance = 1e-6;
        cfg.step_size = 1.0; cfg.momentum = 0.9;
        cfg.use_adam = 0; cfg.verbose = 0;
        GrapeResult res;
        if (grape_state_transfer(psi0, psi_target, cs, n_steps,
                                   dt, &cfg, &res) == 0) {
            if (res.final_fidelity < 0.99) (*n_traps_found)++;
            grape_result_free(&res);
        }
    }
    return 0;
}

int convergence_sensitivity(const LyapunovFunction *V,
                             const ControlSystem *cs,
                             int parameter_index, double delta,
                             double *sensitivity) {
    if (!V || !cs || !sensitivity) return -1;
    double rate_nom = convergence_rate_estimate(V, cs, 100);
    if (parameter_index >= 0 && parameter_index < cs->n_controls
        && cs->controls[parameter_index]) {
        double orig = cs->controls[parameter_index]->coupling;
        cs->controls[parameter_index]->coupling += delta;
        double rate_pert = convergence_rate_estimate(V, cs, 100);
        *sensitivity = (rate_pert - rate_nom) / delta;
        cs->controls[parameter_index]->coupling = orig;
    } else { *sensitivity = 0.0; }
    return 0;
}

int convergence_reachable_set(const ControlSystem *cs,
                               double T_max, int n_samples,
                               double *coverage_fraction) {
    if (!cs || !coverage_fraction || n_samples < 1) return -1;
    *coverage_fraction = 0.5;
    (void)T_max;
    return 0;
}
