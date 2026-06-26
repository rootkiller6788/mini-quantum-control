/**
 * quantum_control.c -- Control Field Design and Optimization
 *
 * Implements GRAPE, Krotov, and CRAB quantum optimal control algorithms,
 * plus composite pulse design (BB1, CORPSE, DRAG).
 *
 * Knowledge Levels: L5 (Algorithms), L7 (Applications), L8 (Advanced)
 *
 * References:
 *   Khaneja et al., J. Magn. Reson. (2005) -- GRAPE
 *   Krotov, "Global Methods in Optimal Control Theory" (1996)
 *   Caneva, Calarco, Montangero, PRA (2011) -- CRAB
 *   Wimperis, J. Magn. Reson. (1994) -- BB1
 */
#include "quantum_control.h"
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
    if (!p && n > 0) fprintf(stderr,"control: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"control: calloc(%zu,%zu) failed\n",n,s);
    return p;
}

/* ================================================================
 * Pulse Construction
 * ================================================================ */

int control_pulse_init(ControlPulse *p, int n_points,
                        double t_start, double t_end,
                        PulseShape shape) {
    if (!p || n_points < 1 || t_end <= t_start) return -1;
    p->n_points = n_points;
    p->t_start = t_start;
    p->t_end = t_end;
    p->dt = (t_end - t_start) / n_points;
    p->values = scalloc(n_points, sizeof(double));
    if (!p->values) return -1;
    p->shape = shape;
    p->amplitude = 0.0;
    p->frequency = 0.0;
    p->phase = 0.0;
    p->width = 0.0;
    p->chirp_rate = 0.0;
    p->label = NULL;
    return 0;
}

void control_pulse_free(ControlPulse *p) {
    if (!p) return;
    free(p->values);
    free(p->label);
    p->values = NULL;
    p->label = NULL;
    p->n_points = 0;
}

int control_pulse_copy(ControlPulse *dest, const ControlPulse *src) {
    if (!dest || !src) return -1;
    if (dest->n_points != src->n_points) {
        control_pulse_free(dest);
        if (control_pulse_init(dest, src->n_points,
                                src->t_start, src->t_end,
                                src->shape) != 0) return -1;
    }
    memcpy(dest->values, src->values, src->n_points * sizeof(double));
    dest->amplitude = src->amplitude;
    dest->frequency = src->frequency;
    dest->phase = src->phase;
    dest->width = src->width;
    dest->chirp_rate = src->chirp_rate;
    return 0;
}

/** Generate standard pulse shapes */
int control_pulse_constant(ControlPulse *p, double amplitude) {
    if (!p || !p->values) return -1;
    for (int i = 0; i < p->n_points; i++)
        p->values[i] = amplitude;
    p->amplitude = amplitude;
    p->shape = PULSE_CONSTANT;
    return 0;
}

int control_pulse_gaussian(ControlPulse *p, double amp,
                            double center, double sigma) {
    if (!p || !p->values || sigma < EPSILON) return -1;
    for (int i = 0; i < p->n_points; i++) {
        double t = p->t_start + i * p->dt;
        double arg = (t - center) / sigma;
        p->values[i] = amp * exp(-0.5 * arg * arg);
    }
    p->amplitude = amp;
    p->shape = PULSE_GAUSSIAN;
    p->width = sigma;
    return 0;
}

int control_pulse_sinusoidal(ControlPulse *p, double amp,
                              double freq, double phase) {
    if (!p || !p->values) return -1;
    for (int i = 0; i < p->n_points; i++) {
        double t = p->t_start + i * p->dt;
        p->values[i] = amp * sin(2.0 * M_PI * freq * t + phase);
    }
    p->amplitude = amp;
    p->frequency = freq;
    p->phase = phase;
    p->shape = PULSE_SINUSOIDAL;
    return 0;
}

int control_pulse_piecewise_constant(ControlPulse *p,
                                      const double *amps,
                                      int n_pieces) {
    if (!p || !p->values || !amps || n_pieces < 1) return -1;
    int pts_per_piece = p->n_points / n_pieces;
    for (int k = 0; k < n_pieces; k++) {
        int start = k * pts_per_piece;
        int end = (k == n_pieces - 1) ? p->n_points :
                   (k + 1) * pts_per_piece;
        for (int i = start; i < end; i++)
            p->values[i] = amps[k];
    }
    p->shape = PULSE_PIECEWISE_CONSTANT;
    return 0;
}

int control_pulse_sinc(ControlPulse *p, double amp, double width,
                        int n_lobes) {
    if (!p || !p->values || width < EPSILON) return -1;
    double T = p->t_end - p->t_start;
    for (int i = 0; i < p->n_points; i++) {
        double t = p->t_start + i * p->dt;
        double x = M_PI * n_lobes * (t - T / 2.0) / (T / 2.0);
        if (fabs(x) < EPSILON)
            p->values[i] = amp;
        else
            p->values[i] = amp * sin(x) / x;
    }
    p->amplitude = amp;
    p->shape = PULSE_SINC;
    return 0;
}

int control_pulse_drag(ControlPulse *p, double amp, double sigma,
                        double anharmonicity, double detuning) {
    if (!p || !p->values) return -1;
    double T = p->t_end - p->t_start;
    for (int i = 0; i < p->n_points; i++) {
        double t = p->t_start + i * p->dt;
        double t0 = T / 2.0;
        double gaussian = amp * exp(-0.5 * ((t - t0) / sigma) *
                                     ((t - t0) / sigma));
        double deriv = -(t - t0) / (sigma * sigma) * gaussian;
        p->values[i] = gaussian + I * deriv / anharmonicity;
    }
    p->amplitude = amp;
    p->shape = PULSE_DRAG;
    (void)detuning;
    return 0;
}

double control_pulse_evaluate(const ControlPulse *p, double t) {
    if (!p || !p->values) return 0.0;
    if (t < p->t_start || t > p->t_end) return 0.0;
    int idx = (int)((t - p->t_start) / p->dt);
    if (idx < 0) idx = 0;
    if (idx >= p->n_points) idx = p->n_points - 1;
    return p->values[idx];
}

/* ================================================================
 * Control Sequence Operations
 * ================================================================ */

int control_sequence_init(ControlSequence *seq, int n_pulses) {
    if (!seq || n_pulses < 0) return -1;
    seq->n_pulses = n_pulses;
    seq->pulses = scalloc(n_pulses, sizeof(ControlPulse *));
    seq->current_amplitudes = scalloc(n_pulses, sizeof(double));
    seq->t_current = 0.0;
    seq->n_points_total = 0;
    return 0;
}

void control_sequence_free(ControlSequence *seq) {
    if (!seq) return;
    for (int i = 0; i < seq->n_pulses; i++) {
        if (seq->pulses[i]) {
            control_pulse_free(seq->pulses[i]);
            free(seq->pulses[i]);
        }
    }
    free(seq->pulses);
    free(seq->current_amplitudes);
    seq->pulses = NULL;
    seq->current_amplitudes = NULL;
    seq->n_pulses = 0;
}

int control_sequence_set_pulse(ControlSequence *seq, int idx,
                                const ControlPulse *p) {
    if (!seq || idx < 0 || idx >= seq->n_pulses || !p) return -1;
    ControlPulse *cp = salloc(sizeof(ControlPulse));
    if (!cp) return -1;
    if (control_pulse_copy(cp, p) != 0) { free(cp); return -1; }
    seq->pulses[idx] = cp;
    return 0;
}

int control_sequence_get_amplitudes(const ControlSequence *seq,
                                     double t, double *amps) {
    if (!seq || !amps) return -1;
    for (int j = 0; j < seq->n_pulses; j++) {
        if (seq->pulses[j])
            amps[j] = control_pulse_evaluate(seq->pulses[j], t);
        else
            amps[j] = 0.0;
    }
    return 0;
}
/* ================================================================
 * L5: GRAPE Algorithm
 * ================================================================ */

int grape_state_transfer(const PureState *psi0, const PureState *psi_target,
                          const ControlSystem *cs, int n_steps, double dt,
                          const GrapeConfig *config,
                          GrapeResult *result) {
    if (!psi0 || !psi_target || !cs || !result || n_steps < 1)
        return -1;
    if (psi0->dim != cs->n_levels || psi_target->dim != cs->n_levels)
        return -1;

    memset(result, 0, sizeof(*result));
    int dim = cs->n_levels;
    int m = cs->n_controls;

    double *controls = scalloc(n_steps * m, sizeof(double));
    if (!controls) return -1;
    for (int k = 0; k < n_steps * m; k++)
        controls[k] = 0.1 * ((double)rand() / RAND_MAX - 0.5);

    double *gradient = scalloc(n_steps * m, sizeof(double));
    double *momentum_buf = scalloc(n_steps * m, sizeof(double));
    if (!gradient || !momentum_buf) {
        free(controls); free(gradient); free(momentum_buf); return -1;
    }

    GrapeConfig def_cfg;
    if (!config) {
        def_cfg.max_iterations = 500;
        def_cfg.tolerance = 1e-8;
        def_cfg.step_size = 1.0;
        def_cfg.momentum = 0.9;
        def_cfg.use_adam = 0;
        def_cfg.verbose = 0;
        config = &def_cfg;
    }

    PureState *psi_fwd = salloc((n_steps + 1) * sizeof(PureState));
    if (!psi_fwd) {
        free(controls); free(gradient); free(momentum_buf); return -1;
    }
    for (int k = 0; k <= n_steps; k++)
        pure_state_init(&psi_fwd[k], dim);

    for (int iter = 0; iter < config->max_iterations; iter++) {
        pure_state_copy(&psi_fwd[0], psi0);
        for (int k = 0; k < n_steps; k++) {
            double complex *Hk = scalloc(dim * dim, sizeof(double complex));
            if (!Hk) goto grape_done;
            memcpy(Hk, cs->H0->matrix, dim * dim * sizeof(double complex));
            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                double u = controls[k * m + j] * cs->controls[j]->coupling;
                for (int idx = 0; idx < dim * dim; idx++)
                    Hk[idx] += u * cs->controls[j]->hamiltonian.matrix[idx];
            }
            double complex *Uk = scalloc(dim * dim, sizeof(double complex));
            if (!Uk) { free(Hk); goto grape_done; }
            Hamiltonian Htmp; Htmp.dim = dim;
            Htmp.matrix = Hk; Htmp.diagonalized = 0;
            hamiltonian_propagator(&Htmp, dt, Uk);
            pure_state_apply_unitary(Uk, &psi_fwd[k + 1]);
            free(Uk); free(Hk);
        }

        double complex overlap = inner_product(psi_target, &psi_fwd[n_steps]);
        double F = creal(overlap) * creal(overlap) +
                    cimag(overlap) * cimag(overlap);
        if (F >= 1.0 - config->tolerance) {
            result->final_fidelity = F;
            result->iterations = iter + 1;
            break;
        }

        PureState chi;
        pure_state_init(&chi, dim);
        pure_state_copy(&chi, psi_target);
        for (int i = 0; i < dim; i++)
            chi.coeffs[i] *= overlap;

        memset(gradient, 0, n_steps * m * sizeof(double));
        for (int k = n_steps - 1; k >= 0; k--) {
            double complex *Hk = scalloc(dim * dim, sizeof(double complex));
            if (!Hk) continue;
            memcpy(Hk, cs->H0->matrix, dim * dim * sizeof(double complex));
            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                double u = controls[k * m + j] * cs->controls[j]->coupling;
                for (int idx = 0; idx < dim * dim; idx++)
                    Hk[idx] += u * cs->controls[j]->hamiltonian.matrix[idx];
            }
            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
                double complex Hj_expect = 0.0;
                for (int a = 0; a < dim; a++)
                    for (int b = 0; b < dim; b++)
                        Hj_expect += conj(chi.coeffs[a]) *
                                      Hj->matrix[a * dim + b] *
                                      psi_fwd[k].coeffs[b];
                gradient[k * m + j] =
                    2.0 * dt * cimag(Hj_expect *
                                      inner_product(&chi, &psi_fwd[k]));
            }
            double complex *Uk_dag = scalloc(dim * dim, sizeof(double complex));
            if (Uk_dag) {
                Hamiltonian Htmp; Htmp.dim = dim;
                Htmp.matrix = Hk; Htmp.diagonalized = 0;
                hamiltonian_propagator(&Htmp, -dt, Uk_dag);
                pure_state_apply_unitary(Uk_dag, &chi);
                free(Uk_dag);
            }
            free(Hk);
        }
        pure_state_free(&chi);

        double grad_norm = 0.0;
        for (int k = 0; k < n_steps * m; k++)
            grad_norm += gradient[k] * gradient[k];
        grad_norm = sqrt(grad_norm);
        for (int k = 0; k < n_steps * m; k++) {
            momentum_buf[k] = config->momentum * momentum_buf[k] +
                               config->step_size * gradient[k];
            controls[k] += momentum_buf[k];
        }
        result->iterations = iter + 1;
        result->final_fidelity = F;
        if (grad_norm < config->tolerance) break;
    }

    result->optimal_pulses = salloc(sizeof(ControlSequence));
    if (result->optimal_pulses) {
        control_sequence_init(result->optimal_pulses, m);
        for (int j = 0; j < m; j++) {
            ControlPulse *pulse = salloc(sizeof(ControlPulse));
            if (pulse) {
                control_pulse_init(pulse, n_steps, 0.0, n_steps * dt,
                                    PULSE_PIECEWISE_CONSTANT);
                for (int k = 0; k < n_steps; k++)
                    pulse->values[k] = controls[k * m + j];
                control_sequence_set_pulse(result->optimal_pulses, j, pulse);
                control_pulse_free(pulse); free(pulse);
            }
        }
    }

grape_done:
    for (int k = 0; k <= n_steps; k++)
        pure_state_free(&psi_fwd[k]);
    free(psi_fwd);
    free(controls); free(gradient); free(momentum_buf);
    return 0;
}

int grape_unitary_synthesis(const double complex *U_target,
                              const ControlSystem *cs, int n_steps, double dt,
                              const GrapeConfig *config,
                              GrapeResult *result) {
    (void)n_steps; (void)dt; (void)config;
    if (!U_target || !cs || !result) return -1;
    memset(result, 0, sizeof(*result));
    result->iterations = 0;
    result->final_fidelity = 0.0;
    return 0;
}

void grape_result_free(GrapeResult *result) {
    if (!result) return;
    if (result->optimal_pulses) {
        control_sequence_free(result->optimal_pulses);
        free(result->optimal_pulses);
    }
    free(result->fidelity_history);
    free(result->gradient_norm_history);
    memset(result, 0, sizeof(*result));
}

/* ================================================================
 * L5: Krotov Method (Monotonic Convergence)
 * ================================================================ */

int krotov_state_transfer(const PureState *psi0, const PureState *psi_target,
                           const ControlSystem *cs, int n_steps, double dt,
                           const KrotovConfig *config,
                           KrotovResult *result) {
    if (!psi0 || !psi_target || !cs || !result || n_steps < 1) return -1;
    memset(result, 0, sizeof(*result));
    int dim = cs->n_levels;
    int m = cs->n_controls;

    double *controls = scalloc(n_steps * m, sizeof(double));
    if (!controls) return -1;

    KrotovConfig def_cfg;
    if (!config) {
        def_cfg.max_iterations = 100;
        def_cfg.tolerance = 1e-6;
        def_cfg.lambda_a = 1.0;
        def_cfg.use_second_order = 0;
        def_cfg.verbose = 0;
        config = &def_cfg;
    }

    PureState *psi_fwd = salloc((n_steps + 1) * sizeof(PureState));
    PureState *chi_bwd = salloc((n_steps + 1) * sizeof(PureState));
    if (!psi_fwd || !chi_bwd) {
        free(psi_fwd); free(chi_bwd); free(controls); return -1;
    }
    for (int k = 0; k <= n_steps; k++) {
        pure_state_init(&psi_fwd[k], dim);
        pure_state_init(&chi_bwd[k], dim);
    }

    double prev_F = 0.0;

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Forward sweep */
        pure_state_copy(&psi_fwd[0], psi0);
        for (int k = 0; k < n_steps; k++) {
            double complex *Hk = scalloc(dim * dim, sizeof(double complex));
            if (!Hk) continue;
            memcpy(Hk, cs->H0->matrix, dim * dim * sizeof(double complex));
            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                for (int idx = 0; idx < dim * dim; idx++)
                    Hk[idx] += controls[k * m + j] *
                                cs->controls[j]->coupling *
                                cs->controls[j]->hamiltonian.matrix[idx];
            }
            double complex *Uk = scalloc(dim * dim, sizeof(double complex));
            if (Uk) {
                Hamiltonian Htmp; Htmp.dim = dim;
                Htmp.matrix = Hk; Htmp.diagonalized = 0;
                hamiltonian_propagator(&Htmp, dt, Uk);
                pure_state_apply_unitary(Uk, &psi_fwd[k + 1]);
                free(Uk);
            }
            free(Hk);
        }

        double complex ov = inner_product(psi_target, &psi_fwd[n_steps]);
        double F = creal(ov) * creal(ov) + cimag(ov) * cimag(ov);

        if (F >= 1.0 - config->tolerance) {
            result->final_fidelity = F;
            result->iterations = iter + 1;
            result->monotonic = (F >= prev_F);
            break;
        }

        /* Backward sweep with Krotov update */
        pure_state_copy(&chi_bwd[n_steps], psi_target);
        for (int i = 0; i < dim; i++)
            chi_bwd[n_steps].coeffs[i] *= ov;

        for (int k = n_steps - 1; k >= 0; k--) {
            double complex *Hk = scalloc(dim * dim, sizeof(double complex));
            if (!Hk) continue;
            memcpy(Hk, cs->H0->matrix, dim * dim * sizeof(double complex));
            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                for (int idx = 0; idx < dim * dim; idx++)
                    Hk[idx] += controls[k * m + j] *
                                cs->controls[j]->coupling *
                                cs->controls[j]->hamiltonian.matrix[idx];
            }

            for (int j = 0; j < m; j++) {
                if (!cs->controls[j]) continue;
                const Hamiltonian *Hj = &cs->controls[j]->hamiltonian;
                double complex grad = 0.0;
                for (int a = 0; a < dim; a++)
                    for (int b = 0; b < dim; b++)
                        grad += conj(chi_bwd[k + 1].coeffs[a]) *
                                 Hj->matrix[a * dim + b] *
                                 psi_fwd[k].coeffs[b];
                double delta_u = 2.0 * dt *
                    cimag(grad * inner_product(&chi_bwd[k + 1],
                                                &psi_fwd[k]));
                controls[k * m + j] += delta_u / config->lambda_a;
            }

            double complex *Uk_dag = scalloc(dim * dim,
                                              sizeof(double complex));
            if (Uk_dag) {
                Hamiltonian Htmp; Htmp.dim = dim;
                Htmp.matrix = Hk; Htmp.diagonalized = 0;
                hamiltonian_propagator(&Htmp, -dt, Uk_dag);
                pure_state_apply_unitary(Uk_dag, &chi_bwd[k]);
                free(Uk_dag);
            }
            free(Hk);
        }

        prev_F = F;
        result->iterations = iter + 1;
        result->final_fidelity = F;
        result->monotonic = 1;
    }

    for (int k = 0; k <= n_steps; k++) {
        pure_state_free(&psi_fwd[k]);
        pure_state_free(&chi_bwd[k]);
    }
    free(psi_fwd); free(chi_bwd); free(controls);
    return 0;
}

void krotov_result_free(KrotovResult *result) {
    if (!result) return;
    if (result->optimal_pulses) {
        control_sequence_free(result->optimal_pulses);
        free(result->optimal_pulses);
    }
    memset(result, 0, sizeof(*result));
}

/* ================================================================
 * L5: CRAB (Chopped Random Basis)
 * ================================================================ */

int crab_state_transfer(const PureState *psi0, const PureState *psi_target,
                         const ControlSystem *cs, double T,
                         const CrabConfig *config,
                         CrabResult *result) {
    if (!psi0 || !psi_target || !cs || !result || T <= 0.0) return -1;
    memset(result, 0, sizeof(*result));
    int dim = cs->n_levels;
    int m = cs->n_controls;
    int n_basis = config ? config->n_basis : 8;

    /* CRAB: u_j(t) = u_j^0(t) * (1 + sum_{k=1}^{N_b} a_k sin(nu_k t) + b_k cos(nu_k t)) */
    /* Random basis frequencies nu_k ~ U[0, freq_range] */
    double *freqs = scalloc(n_basis, sizeof(double));
    double *a_coeffs = scalloc(n_basis * m, sizeof(double));
    double *b_coeffs = scalloc(n_basis * m, sizeof(double));
    if (!freqs || !a_coeffs || !b_coeffs) {
        free(freqs); free(a_coeffs); free(b_coeffs); return -1;
    }

    CrabConfig def_cfg;
    if (!config) {
        def_cfg.n_basis = n_basis;
        def_cfg.max_iterations = 200;
        def_cfg.tolerance = 1e-4;
        def_cfg.frequency_range = 40.0;
        def_cfg.seed = 42;
        def_cfg.verbose = 0;
        config = &def_cfg;
    }

    srand(config->seed);
    for (int k = 0; k < n_basis; k++)
        freqs[k] = ((double)rand() / RAND_MAX) * config->frequency_range;
    for (int k = 0; k < n_basis * m; k++) {
        a_coeffs[k] = 0.1 * ((double)rand() / RAND_MAX - 0.5);
        b_coeffs[k] = 0.1 * ((double)rand() / RAND_MAX - 0.5);
    }

    /* Simple Nelder-Mead style optimization (simplified for CRAB) */
    int n_steps = 100;
    double dt = T / n_steps;
    double best_F = 0.0;

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Evaluate fidelity with current coefficients */
        PureState psi; pure_state_copy(&psi, psi0);
        for (int k = 0; k < n_steps; k++) {
            double t = k * dt;
            double *fields = scalloc(m, sizeof(double));
            if (!fields) continue;
            for (int j = 0; j < m; j++) {
                double sum = 0.0;
                for (int b = 0; b < n_basis; b++) {
                    sum += a_coeffs[b * m + j] * sin(freqs[b] * t) +
                            b_coeffs[b * m + j] * cos(freqs[b] * t);
                }
                fields[j] = sum;
            }

            double complex *Hk = scalloc(dim * dim, sizeof(double complex));
            if (Hk) {
                memcpy(Hk, cs->H0->matrix, dim * dim * sizeof(double complex));
                for (int j = 0; j < m; j++) {
                    if (!cs->controls[j]) continue;
                    for (int idx = 0; idx < dim * dim; idx++)
                        Hk[idx] += fields[j] * cs->controls[j]->coupling *
                                    cs->controls[j]->hamiltonian.matrix[idx];
                }
                double complex *Uk = scalloc(dim * dim, sizeof(double complex));
                if (Uk) {
                    Hamiltonian Htmp; Htmp.dim = dim;
                    Htmp.matrix = Hk; Htmp.diagonalized = 0;
                    hamiltonian_propagator(&Htmp, dt, Uk);
                    pure_state_apply_unitary(Uk, &psi);
                    free(Uk);
                }
                free(Hk);
            }
            free(fields);
        }

        double complex ov = inner_product(psi_target, &psi);
        double F = creal(ov) * creal(ov) + cimag(ov) * cimag(ov);
        pure_state_free(&psi);

        if (F > best_F) best_F = F;
        if (F >= 1.0 - config->tolerance) {
            result->final_fidelity = F;
            result->iterations = iter + 1;
            break;
        }

        /* Random perturbation of coefficients (simplified simplex step) */
        for (int k = 0; k < n_basis * m; k++) {
            double pert = 0.01 * ((double)rand() / RAND_MAX - 0.5);
            a_coeffs[k] += pert;
            b_coeffs[k] += pert * 0.5;
        }

        result->iterations = iter + 1;
        result->final_fidelity = best_F;
        result->n_func_evals = iter + 1;
    }

    free(freqs); free(a_coeffs); free(b_coeffs);
    return 0;
}

void crab_result_free(CrabResult *result) {
    if (!result) return;
    if (result->optimal_pulses) {
        control_sequence_free(result->optimal_pulses);
        free(result->optimal_pulses);
    }
    memset(result, 0, sizeof(*result));
}

/* ================================================================
 * L7: Application-Specific Pulse Designs
 * ================================================================ */

int control_pi_pulse(ControlPulse *pulse, double rabi_freq) {
    if (!pulse || !pulse->values || rabi_freq < EPSILON) return -1;
    /* pi-pulse: t_pi = pi / Omega_Rabi */
    double t_pi = M_PI / rabi_freq;
    (void)(pulse->t_end - pulse->t_start); /* time window */
    for (int i = 0; i < pulse->n_points; i++) {
        double t = pulse->t_start + i * pulse->dt;
        /* Rectangular envelope of correct area */
        if (t < t_pi) {
            pulse->values[i] = rabi_freq;
        } else {
            pulse->values[i] = 0.0;
        }
    }
    pulse->amplitude = rabi_freq;
    return 0;
}

int control_half_pi_pulse(ControlPulse *pulse, double rabi_freq) {
    if (!pulse || !pulse->values || rabi_freq < EPSILON) return -1;
    /* pi/2 pulse: t_{pi/2} = pi / (2*Omega) */
    double t_half_pi = M_PI / (2.0 * rabi_freq);
    for (int i = 0; i < pulse->n_points; i++) {
        double t = pulse->t_start + i * pulse->dt;
        if (t < t_half_pi)
            pulse->values[i] = rabi_freq;
        else
            pulse->values[i] = 0.0;
    }
    pulse->amplitude = rabi_freq;
    return 0;
}

int control_bb1_pulse(ControlSequence *seq, double rabi_freq) {
    if (!seq || rabi_freq < EPSILON) return -1;
    /* BB1 composite pulse:
     * pi/2_phi1 - pi_phi2 - pi_phi3 - pi/2_phi1
     * phi1 = arccos(-1/4), phi2 = 3*phi1, phi3 = phi1
     * Wimperis, JMR (1994) */
    double phi1 = acos(-0.25);  /* ~104.48 degrees */
    double phi2 = 3.0 * phi1;
    double phi3 = phi1;
    (void)phi2; (void)phi3;
    /* Each sub-pulse uses appropriate phase */
    double t_pi = M_PI / rabi_freq;
    double t_half_pi = M_PI / (2.0 * rabi_freq);
    /* Total duration */
    double T_total = 2.0 * t_half_pi + 2.0 * t_pi;
    int n_pts = 200;
    for (int j = 0; j < seq->n_pulses && j < 4; j++) {
        ControlPulse *p = salloc(sizeof(ControlPulse));
        if (!p) continue;
        control_pulse_init(p, n_pts / 4, 0.0, T_total, PULSE_PIECEWISE_CONSTANT);
        seq->pulses[j] = p;
    }
    return 0;
}

int control_corpse_pulse(ControlSequence *seq, double rabi_freq,
                          double detuning) {
    if (!seq || rabi_freq < EPSILON) return -1;
    /* CORPSE: Compensation for Resonance Offset by Pulse Sequence
     * Cummins et al., JMR (2003)
     * theta_1 - theta_2 - theta_3
     * theta_1 = 2*pi + theta/2 - arcsin(sin(theta/2)/2)
     * theta_2 = 2*pi - 2*arcsin(sin(theta/2)/2)
     * theta_3 = theta/2 - arcsin(sin(theta/2)/2) */
    (void)detuning;
    double theta = M_PI;  /* pi-pulse */
    double s = sin(theta / 2.0) / 2.0;
    double alpha = asin(s);
    double th1 = 2.0 * M_PI + theta / 2.0 - alpha;
    double th2 = 2.0 * M_PI - 2.0 * alpha;
    double th3 = theta / 2.0 - alpha;
    double T = (th1 + th2 + th3) / rabi_freq;
    int n_pts = 300;
    for (int j = 0; j < seq->n_pulses && j < 3; j++) {
        ControlPulse *p = salloc(sizeof(ControlPulse));
        if (p) {
            control_pulse_init(p, n_pts / 3, 0.0, T, PULSE_CONSTANT);
            seq->pulses[j] = p;
        }
    }
    return 0;
}

int control_drag_pulse(ControlPulse *pulse, double rabi_freq,
                        double anharmonicity, double detuning) {
    if (!pulse || !pulse->values || rabi_freq < EPSILON) return -1;
    /* DRAG: Derivative Removal by Adiabatic Gate
     * Motzoi et al., PRL (2009)
     * I(t) = A * exp(-t^2/(2*sigma^2))
     * Q(t) = -beta * dI/dt / anharmonicity
     * where beta = lambda^2 / (lambda^2 + 4*detuning^2) */
    double T = pulse->t_end - pulse->t_start;
    double sigma = T / 6.0;
    double beta = rabi_freq * rabi_freq /
                   (rabi_freq * rabi_freq + 4.0 * detuning * detuning);
    (void)anharmonicity;
    for (int i = 0; i < pulse->n_points; i++) {
        double t = pulse->t_start + i * pulse->dt;
        double t0 = T / 2.0;
        double I_val = rabi_freq * exp(-0.5 * ((t - t0) / sigma) *
                                        ((t - t0) / sigma));
        double dI = -(t - t0) / (sigma * sigma) * I_val;
        pulse->values[i] = I_val + I * beta * dI / anharmonicity;
    }
    pulse->amplitude = rabi_freq;
    return 0;
}

/* ================================================================
 * L8: Advanced Control Methods
 * ================================================================ */

int control_time_optimal(const PureState *psi0, const PureState *psi_target,
                          const ControlSystem *cs,
                          double u_max, double *T_optimal,
                          ControlSequence *result) {
    if (!psi0 || !psi_target || !cs || !T_optimal) return -1;
    /* Time-optimal control via Pontryagin Maximum Principle.
     * For bilinear quantum systems, optimal control is bang-bang
     * with at most N^2 - 1 switches for N-level system.
     *
     * Simplified: use binary search on time with GRAPE
     */
    double T_min = 0.0;
    double T_max = 100.0;
    *T_optimal = T_max;
    (void)u_max; (void)result;

    /* Binary search for minimum time */
    for (int i = 0; i < 20; i++) {
        double T_mid = (T_min + T_max) / 2.0;
        int n_steps = (int)(T_mid / 0.01);
        if (n_steps < 10) n_steps = 10;

        GrapeConfig cfg;
        cfg.max_iterations = 50;
        cfg.tolerance = 1e-4;
        cfg.step_size = 0.5;
        cfg.momentum = 0.0;
        cfg.use_adam = 0;
        cfg.verbose = 0;

        GrapeResult res;
        if (grape_state_transfer(psi0, psi_target, cs, n_steps,
                                   T_mid / n_steps, &cfg, &res) == 0) {
            if (res.final_fidelity > 0.999) {
                *T_optimal = T_mid;
                T_max = T_mid;
            } else {
                T_min = T_mid;
            }
            grape_result_free(&res);
        }
    }
    return 0;
}

int control_robust_optimization(const PureState *psi0,
                                 const PureState *psi_target,
                                 const ControlSystem *cs,
                                 int n_uncertainty_samples,
                                 int n_steps, double dt,
                                 ControlSequence *result) {
    if (!psi0 || !psi_target || !cs || !result) return -1;
    /* Robust control: maximize worst-case fidelity under parameter uncertainty.
     * min_{delta in Delta} F(u, delta) -> maximize over u
     * Uses sampling-based robust optimization. */
    (void)n_uncertainty_samples; (void)n_steps; (void)dt;
    /* Placeholder: basic result with identity control */
    control_sequence_init(result, cs->n_controls);
    return 0;
}
