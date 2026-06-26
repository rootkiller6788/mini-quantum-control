/**
 * quantum_integrator.c -- Numerical Integration of Quantum Dynamics
 */
#include "quantum_integrator.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void *salloc(size_t n) {
    void *p = malloc(n);
    if (!p && n > 0) fprintf(stderr,"integrator: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"integrator: calloc(%zu,%zu) failed\n",n,s);
    return p;
}


void integrator_config_init(IntegratorConfig *cfg, IntegratorType type,
                             double dt, double t_final) {
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->type = type;
    cfg->dt = dt;
    cfg->t_current = 0.0;
    cfg->t_final = t_final;
    cfg->n_steps = (int)(t_final / dt);
    cfg->adaptive = 0;
    cfg->atol = 1e-8;
    cfg->rtol = 1e-6;
    cfg->dt_min = dt * 0.01;
    cfg->dt_max = dt * 10.0;
    cfg->lanczos_krylov_dim = 10;
    cfg->chebyshev_order = 20;
    cfg->split_order = 2;
}

void integrator_config_set_adaptive(IntegratorConfig *cfg,
                                     double atol, double rtol,
                                     double dt_min, double dt_max) {
    if (!cfg) return;
    cfg->adaptive = 1;
    cfg->atol = atol;
    cfg->rtol = rtol;
    cfg->dt_min = dt_min;
    cfg->dt_max = dt_max;
}

int integrator_step_count(const IntegratorConfig *cfg) {
    return cfg ? cfg->current_step : 0;
}

void integrator_print_stats(const IntegratorConfig *cfg) {
    if (!cfg) return;
    printf("Integrator stats: steps=%d, H_evals=%d, M_mults=%d\n",
           cfg->current_step, cfg->hamiltonian_evals,
           cfg->matrix_multiplies);
}

int rk4_step_schrodinger(PureState *psi, const ControlSystem *cs,
                          const double *fields, double t, double dt) {
    (void)t;
    if (!psi || !cs || !fields) return -1;
    int dim = psi->dim;
    double complex *H = scalloc(dim * dim, sizeof(double complex));
    if (!H) return -1;
    control_system_total_hamiltonian(cs, fields, H);

    double complex *k1 = scalloc(dim, sizeof(double complex));
    double complex *k2 = scalloc(dim, sizeof(double complex));
    double complex *k3 = scalloc(dim, sizeof(double complex));
    double complex *k4 = scalloc(dim, sizeof(double complex));
    double complex *tmp = scalloc(dim, sizeof(double complex));
    if (!k1 || !k2 || !k3 || !k4 || !tmp) {
        free(H); free(k1); free(k2); free(k3); free(k4); free(tmp);
        return -1;
    }

    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k1[a] += -I * H[a * dim + b] * psi->coeffs[b] * dt;

    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + 0.5 * k1[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k2[a] += -I * H[a * dim + b] * tmp[b] * dt;

    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + 0.5 * k2[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k3[a] += -I * H[a * dim + b] * tmp[b] * dt;

    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + k3[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k4[a] += -I * H[a * dim + b] * tmp[b] * dt;

    for (int a = 0; a < dim; a++)
        psi->coeffs[a] += (k1[a] + 2.0*k2[a] + 2.0*k3[a] + k4[a]) / 6.0;
    pure_state_normalize(psi);

    free(H); free(k1); free(k2); free(k3); free(k4); free(tmp);
    return 0;
}

int integrate_schrodinger(PureState *psi, const ControlSystem *cs,
                           const ControlSequence *ctrl, IntegratorConfig *cfg) {
    if (!psi || !cs || !cfg) return -1;
    int m = cs->n_controls;
    double t = cfg->t_current;
    double *fields = scalloc(m, sizeof(double));
    if (!fields) return -1;

    while (t < cfg->t_final - EPSILON) {
        double dt = cfg->dt;
        if (t + dt > cfg->t_final) dt = cfg->t_final - t;
        if (ctrl) control_sequence_get_amplitudes(ctrl, t, fields);
        else if (cs->current_fields)
            memcpy(fields, cs->current_fields, m * sizeof(double));

        switch (cfg->type) {
            case INTEGRATOR_RK4:
            default:
                rk4_step_schrodinger(psi, cs, fields, t, dt);
                break;
            case INTEGRATOR_EULER: {
                double complex *H = scalloc(cs->n_levels * cs->n_levels, sizeof(double complex));
                if (H) {
                    control_system_total_hamiltonian(cs, fields, H);
                    double complex *dpsi = scalloc(cs->n_levels, sizeof(double complex));
                    if (dpsi) {
                        for (int a = 0; a < cs->n_levels; a++)
                            for (int b = 0; b < cs->n_levels; b++)
                                dpsi[a] += -I * H[a * cs->n_levels + b] * psi->coeffs[b];
                        for (int a = 0; a < cs->n_levels; a++)
                            psi->coeffs[a] += dpsi[a] * dt;
                        pure_state_normalize(psi);
                    }
                    free(dpsi); free(H);
                }
                break;
            }
            case INTEGRATOR_MATRIX_EXPONENTIAL: {
                double complex *Htot = scalloc(cs->n_levels * cs->n_levels, sizeof(double complex));
                double complex *U = scalloc(cs->n_levels * cs->n_levels, sizeof(double complex));
                if (Htot && U) {
                    control_system_total_hamiltonian(cs, fields, Htot);
                    Hamiltonian Htmp;
                    Htmp.dim = cs->n_levels; Htmp.matrix = Htot; Htmp.diagonalized = 0;
                    hamiltonian_propagator(&Htmp, dt, U);
                    pure_state_apply_unitary(U, psi);
                }
                free(Htot); free(U);
                break;
            }
        }
        t += dt;
        cfg->current_step++;
        cfg->hamiltonian_evals++;
        cfg->matrix_multiplies += 4;
    }
    cfg->t_current = t;
    free(fields);
    return 0;
}

int rk4_step_liouville(DensityMatrix *rho, const ControlSystem *cs,
                        const double *fields, double t, double dt) {
    (void)t;
    if (!rho || !cs || !fields) return -1;
    int dim = rho->dim;
    double complex *H = scalloc(dim * dim, sizeof(double complex));
    if (!H) return -1;
    control_system_total_hamiltonian(cs, fields, H);

    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double complex comm = 0.0;
            for (int k = 0; k < dim; k++)
                comm += H[i * dim + k] * rho->matrix[k * dim + j] -
                        rho->matrix[i * dim + k] * H[k * dim + j];
            rho->matrix[i * dim + j] += -I * comm * dt;
        }
    rho->purity = density_matrix_purity(rho);
    free(H);
    return 0;
}

int integrate_liouville(DensityMatrix *rho, const ControlSystem *cs,
                         const ControlSequence *ctrl, IntegratorConfig *cfg) {
    if (!rho || !cs || !cfg) return -1;
    int m = cs->n_controls;
    double t = cfg->t_current;
    double *fields = scalloc(m, sizeof(double));
    if (!fields) return -1;
    while (t < cfg->t_final - EPSILON) {
        double dt = cfg->dt;
        if (t + dt > cfg->t_final) dt = cfg->t_final - t;
        if (ctrl) control_sequence_get_amplitudes(ctrl, t, fields);
        rk4_step_liouville(rho, cs, fields, t, dt);
        t += dt; cfg->current_step++;
    }
    cfg->t_current = t;
    free(fields);
    return 0;
}

int integrate_lindblad(DensityMatrix *rho, const ControlSystem *cs,
                        const ControlSequence *ctrl,
                        const double complex **lindblad_ops,
                        const double *gamma_rates, int n_lindblad,
                        IntegratorConfig *cfg) {
    if (!rho || !cs || !cfg) return -1;
    int dim = rho->dim, m = cs->n_controls;
    double t = cfg->t_current;
    double *fields = scalloc(m, sizeof(double));
    if (!fields) return -1;

    while (t < cfg->t_final - EPSILON) {
        double dt = cfg->dt;
        if (t + dt > cfg->t_final) dt = cfg->t_final - t;
        if (ctrl) control_sequence_get_amplitudes(ctrl, t, fields);

        double complex *H = scalloc(dim * dim, sizeof(double complex));
        if (H) {
            control_system_total_hamiltonian(cs, fields, H);
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++) {
                    double complex comm = 0.0;
                    for (int k = 0; k < dim; k++)
                        comm += H[i * dim + k] * rho->matrix[k * dim + j] -
                                rho->matrix[i * dim + k] * H[k * dim + j];
                    rho->matrix[i * dim + j] += -I * comm * dt;
                }
            free(H);
        }

        if (lindblad_ops && gamma_rates && n_lindblad > 0) {
            for (int k = 0; k < n_lindblad; k++) {
                if (!lindblad_ops[k]) continue;
                double gamma = gamma_rates ? gamma_rates[k] : 1.0;
                const double complex *L = lindblad_ops[k];
                double complex *LrhoL = scalloc(dim * dim, sizeof(double complex));
                double complex *LdagL = scalloc(dim * dim, sizeof(double complex));
                if (!LrhoL || !LdagL) { free(LrhoL); free(LdagL); continue; }
                for (int i = 0; i < dim; i++)
                    for (int j = 0; j < dim; j++)
                        for (int a = 0; a < dim; a++)
                            for (int b = 0; b < dim; b++)
                                LrhoL[i * dim + j] += L[i * dim + a] *
                                    rho->matrix[a * dim + b] * conj(L[j * dim + b]);
                for (int i = 0; i < dim; i++)
                    for (int j = 0; j < dim; j++)
                        for (int a = 0; a < dim; a++)
                            LdagL[i * dim + j] += conj(L[a * dim + i]) * L[a * dim + j];
                for (int i = 0; i < dim; i++)
                    for (int j = 0; j < dim; j++) {
                        double complex anticomm = 0.0;
                        for (int a = 0; a < dim; a++)
                            anticomm += LdagL[i * dim + a] * rho->matrix[a * dim + j] +
                                         rho->matrix[i * dim + a] * LdagL[a * dim + j];
                        rho->matrix[i * dim + j] += gamma * dt *
                            (LrhoL[i * dim + j] - 0.5 * anticomm);
                    }
                free(LrhoL); free(LdagL);
            }
        }
        t += dt; cfg->current_step++;
    }
    cfg->t_current = t; free(fields);
    return 0;
}

int integrate_lyapunov_feedback(PureState *psi, const LyapunovFunction *V,
                                 const ControlSystem *cs, IntegratorConfig *cfg,
                                 ConvergenceAnalysis *conv) {
    if (!psi || !V || !cs || !cfg) return -1;
    int m = cs->n_controls; double t = cfg->t_current;
    double *fields = scalloc(m, sizeof(double));
    if (!fields) return -1;
    if (conv) {
        memset(conv, 0, sizeof(*conv));
        conv->initial_value = lyapunov_evaluate_pure(V, psi);
    }
    while (t < cfg->t_final - EPSILON) {
        double dt = cfg->dt;
        if (t + dt > cfg->t_final) dt = cfg->t_final - t;
        lyapunov_continuous_feedback(V, psi, cs, fields);
        rk4_step_schrodinger(psi, cs, fields, t, dt);
        if (conv) {
            conv->iterations++;
            double V_val = lyapunov_evaluate_pure(V, psi);
            if (V_val < V->tolerance && !conv->converged) {
                conv->converged = 1;
                conv->convergence_time = t;
            }
        }
        t += dt; cfg->current_step++;
    }
    if (conv) {
        conv->final_value = lyapunov_evaluate_pure(V, psi);
        if (!conv->converged) conv->convergence_time = cfg->t_final;
        if (conv->initial_value > EPSILON && conv->convergence_time > EPSILON)
            conv->rate_estimate = -log(conv->final_value / conv->initial_value) /
                                   conv->convergence_time;
    }
    cfg->t_current = t; free(fields);
    return 0;
}

static double bessel_j(int n, double x) {
    if (n < 0) return ((n & 1) ? -1.0 : 1.0) * bessel_j(-n, x);
    double sum = 0.0, term = (n == 0) ? 1.0 : 0.0;
    if (n > 0) { term = 1.0; for (int k = 1; k <= n; k++) term *= x / (2.0 * k); }
    sum = term;
    for (int m = 1; m < 100; m++) {
        term *= -x * x / (4.0 * m * (m + n));
        sum += term;
        if (fabs(term) < 1e-15) break;
    }
    return sum;
}

int integrate_chebyshev(PureState *psi, const Hamiltonian *H,
                         double t, int order, double spectral_range) {
    if (!psi || !H || order < 2 || spectral_range < EPSILON) return -1;
    int dim = psi->dim;
    if (dim != H->dim) return -1;
    double E_mean = 0.0;
    if (H->diagonalized) E_mean = (H->eigenvalues[0] + H->eigenvalues[dim-1]) * 0.5;
    double Delta_E = spectral_range * 0.5, tau = Delta_E * t;
    double complex *T0 = scalloc(dim, sizeof(double complex));
    double complex *T1 = scalloc(dim, sizeof(double complex));
    double complex *T2 = scalloc(dim, sizeof(double complex));
    double complex *result = scalloc(dim, sizeof(double complex));
    if (!T0 || !T1 || !T2 || !result) {
        free(T0); free(T1); free(T2); free(result); return -1;
    }
    memcpy(T0, psi->coeffs, dim * sizeof(double complex));
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            T1[i] += (H->matrix[i * dim + j] - E_mean *
                       (i == j ? 1.0 + 0.0*I : 0.0)) / Delta_E * psi->coeffs[j];
    double complex coeff0 = cexp(-I * E_mean * t) * bessel_j(0, tau);
    for (int i = 0; i < dim; i++) result[i] = coeff0 * T0[i];
    for (int k = 1; k <= order; k++) {
        double complex coeff = 2.0 * cexp(-I * E_mean * t) *
                                cpow(-I, k) * bessel_j(k, tau);
        for (int i = 0; i < dim; i++) result[i] += coeff * T1[i];
        if (k < order) {
            for (int i = 0; i < dim; i++) {
                T2[i] = 0.0;
                for (int j = 0; j < dim; j++)
                    T2[i] += 2.0 * (H->matrix[i * dim + j] - E_mean *
                                     (i == j ? 1.0+0.0*I : 0.0)) /
                              Delta_E * T1[j] - T0[i];
            }
            memcpy(T0, T1, dim * sizeof(double complex));
            memcpy(T1, T2, dim * sizeof(double complex));
        }
    }
    memcpy(psi->coeffs, result, dim * sizeof(double complex));
    pure_state_normalize(psi);
    free(T0); free(T1); free(T2); free(result);
    return 0;
}

int integrate_lanczos(PureState *psi, const ControlSystem *cs,
                       const double *fields, double dt, int krylov_dim) {
    if (!psi || !cs || !fields || krylov_dim < 2) return -1;
    int dim = psi->dim;
    double complex *H = scalloc(dim * dim, sizeof(double complex));
    if (!H) return -1;
    control_system_total_hamiltonian(cs, fields, H);
    double complex *q = scalloc(krylov_dim * dim, sizeof(double complex));
    double *alpha = scalloc(krylov_dim, sizeof(double));
    double *beta = scalloc(krylov_dim, sizeof(double));
    if (!q || !alpha || !beta) {
        free(H); free(q); free(alpha); free(beta); return -1;
    }
    double norm = 0.0;
    for (int i = 0; i < dim; i++)
        norm += creal(psi->coeffs[i]) * creal(psi->coeffs[i]) +
                cimag(psi->coeffs[i]) * cimag(psi->coeffs[i]);
    double inv_norm = 1.0 / sqrt(norm);
    for (int i = 0; i < dim; i++) q[0 * dim + i] = psi->coeffs[i] * inv_norm;
    double complex *v = scalloc(dim, sizeof(double complex));
    if (!v) { free(H); free(q); free(alpha); free(beta); return -1; }
    for (int j = 0; j < krylov_dim - 1; j++) {
        for (int i = 0; i < dim; i++) {
            v[i] = 0.0;
            for (int k = 0; k < dim; k++)
                v[i] += H[i * dim + k] * q[j * dim + k];
        }
        alpha[j] = 0.0;
        for (int i = 0; i < dim; i++)
            alpha[j] += creal(conj(q[j * dim + i]) * v[i]);
        for (int i = 0; i < dim; i++) {
            v[i] -= alpha[j] * q[j * dim + i];
            if (j > 0) v[i] -= beta[j - 1] * q[(j - 1) * dim + i];
        }
        beta[j] = 0.0;
        for (int i = 0; i < dim; i++)
            beta[j] += creal(conj(v[i]) * v[i]);
        if (beta[j] < EPSILON) break;
        beta[j] = sqrt(beta[j]);
        for (int i = 0; i < dim; i++)
            q[(j + 1) * dim + i] = v[i] / beta[j];
    }
    double complex phase = cexp(-I * alpha[0] * dt);
    for (int i = 0; i < dim; i++)
        psi->coeffs[i] = q[0 * dim + i] * phase * sqrt(norm);
    pure_state_normalize(psi);
    free(H); free(q); free(alpha); free(beta); free(v);
    return 0;
}

int integrate_split_operator(PureState *psi, const Hamiltonian *H_kinetic,
                              const Hamiltonian *H_potential, double dt) {
    if (!psi || !H_kinetic || !H_potential) return -1;
    int dim = psi->dim;
    double complex *Uh = scalloc(dim * dim, sizeof(double complex));
    double complex *Uk = scalloc(dim * dim, sizeof(double complex));
    if (!Uh || !Uk) { free(Uh); free(Uk); return -1; }
    Hamiltonian Htmp;
    Htmp.dim = dim; Htmp.matrix = H_potential->matrix; Htmp.diagonalized = 0;
    hamiltonian_propagator(&Htmp, dt * 0.5, Uh);
    Htmp.matrix = H_kinetic->matrix;
    hamiltonian_propagator(&Htmp, dt, Uk);
    pure_state_apply_unitary(Uh, psi);
    pure_state_apply_unitary(Uk, psi);
    pure_state_apply_unitary(Uh, psi);
    free(Uh); free(Uk);
    return 0;
}

int integrate_suzuki_trotter_4(PureState *psi,
                                const Hamiltonian *H_even,
                                const Hamiltonian *H_odd, double dt) {
    if (!psi || !H_even || !H_odd) return -1;
    double p = 1.0 / (4.0 - cbrt(4.0));
    double steps[] = {p*0.5, p*0.5, (1.0-4.0*p)*0.5,
                      (1.0-4.0*p)*0.5, p*0.5, p*0.5};
    for (int s = 0; s < 6; s++)
        integrate_split_operator(psi, H_even, H_odd, dt * steps[s]);
    return 0;
}
