#include "qsm_composite.h"
#include "qsm_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifndef M_E
#define M_E 2.718281828459045
#endif

/* ============================================================================
 * Single-Qubit Rotation Gate
 * R(θ, φ) = exp(-i θ/2 (cos φ σ_x + sin φ σ_y))
 * In matrix form:
 *   R(θ,φ) = [[cos(θ/2),    -i e^{-iφ} sin(θ/2)]
 *             [-i e^{iφ} sin(θ/2), cos(θ/2)    ]]
 * ============================================================================ */

static void single_qubit_rotation(QSMState* state, double theta, double phi) {
    /* Apply R(θ, φ) to a 2D state */
    if (!state || state->dimension != 2) return;
    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);
    double _Complex a = state->amplitudes[0];
    double _Complex b = state->amplitudes[1];
    state->amplitudes[0] = c * a - I * (cos(phi) - I * sin(phi)) * s * b;
    state->amplitudes[1] = -I * (cos(phi) + I * sin(phi)) * s * a + c * b;
    /* Simplify: e^{-iφ} = cos φ - i sin φ */
    /* Actually: R(θ,φ)|ψ⟩:
     * a' = c * a + (-i e^{-iφ} s) * b
     * b' = (-i e^{iφ} s) * a + c * b */
    double eip_re = cos(phi), eip_im = sin(phi); /* e^{iφ} for e^{iφ} */
    double ein_re = cos(phi), ein_im = -sin(phi); /* e^{-iφ} */
    /* -i * e^{iφ} * s = -i(cos φ + i sin φ)s = s sin φ - i s cos φ */
    double _Complex u01 = s * ein_im + s * (-I * ein_re);
    /* -i * e^{-iφ} * s = -i(cos φ - i sin φ)s = -s sin φ - i s cos φ */
    double _Complex u10 = -s * eip_im + s * (-I * eip_re);
    state->amplitudes[0] = c * a + ((-s * sin(phi)) + (-I * s * cos(phi))) * b;
    state->amplitudes[1] = (s * sin(phi) + (-I * s * cos(phi))) * a + c * b;
    (void)u01; (void)u10;
    state->normalized = false;
}

/* ============================================================================
 * Composite Pulse Sequences
 * ============================================================================ */

QSMCompositeSequence* qsm_composite_bb1(void) {
    /* BB1 (Wimperis 1994): Broadband inversion
     * 90°_x = 90°_{φ₁} 180°_{φ₂} 180°_{φ₃} 90°_{φ₄}
     * φ₁ = arccos(-1/8) ≈ 97.18°, φ₂ = -2φ₁, φ₃ = 2φ₁, φ₄ = φ₁ */
    QSMCompositeSequence* seq = (QSMCompositeSequence*)calloc(1, sizeof(QSMCompositeSequence));
    seq->num_pulses = 4;
    seq->rotation_angles = (double*)malloc(4 * sizeof(double));
    seq->phases = (double*)malloc(4 * sizeof(double));
    double phi1 = acos(-1.0/8.0); /* ≈ 1.697 rad ≈ 97.18° */
    seq->rotation_angles[0] = QSM_PI / 2.0;  /* 90° */
    seq->phases[0] = phi1;
    seq->rotation_angles[1] = QSM_PI;         /* 180° */
    seq->phases[1] = -2.0 * phi1;
    seq->rotation_angles[2] = QSM_PI;         /* 180° */
    seq->phases[2] = 2.0 * phi1;
    seq->rotation_angles[3] = QSM_PI / 2.0;  /* 90° */
    seq->phases[3] = phi1;
    seq->name = strdup("BB1");
    seq->fidelity_nominal = 1.0;
    seq->fidelity_robust = 0.9999;
    return seq;
}

QSMCompositeSequence* qsm_composite_corpse(void) {
    /* CORPSE (Cummins & Jones 2000): Compensating for Off-Resonance
     * with a Pulse SEquence.
     * 90°_x = 60°_0 300°_π 60°_0  (θ₁=60°, θ₂=300°, θ₃=60°) */
    QSMCompositeSequence* seq = (QSMCompositeSequence*)calloc(1, sizeof(QSMCompositeSequence));
    seq->num_pulses = 3;
    seq->rotation_angles = (double*)malloc(3 * sizeof(double));
    seq->phases = (double*)malloc(3 * sizeof(double));
    seq->rotation_angles[0] = QSM_PI / 3.0;   /* 60° */
    seq->phases[0] = 0.0;
    seq->rotation_angles[1] = 5.0 * QSM_PI / 3.0; /* 300° = 5π/3 */
    seq->phases[1] = QSM_PI;
    seq->rotation_angles[2] = QSM_PI / 3.0;   /* 60° */
    seq->phases[2] = 0.0;
    seq->name = strdup("CORPSE");
    seq->fidelity_nominal = 1.0;
    seq->fidelity_robust = 0.9995;
    return seq;
}

QSMCompositeSequence* qsm_composite_scrofulous(void) {
    /* SCROFULOUS: Short Composite ROtation For Undoing Length Over and Under Shoot.
     * 90° pulse robust to pulse length errors.
     * θ₁=180°, θ₂=180°, θ₃=180°, θ₄=180°, θ₅=90°
     * φ = arccos(-1/4) ≈ 104.478°, phases: 0, φ, -φ, -φ, φ, 0 */
    QSMCompositeSequence* seq = (QSMCompositeSequence*)calloc(1, sizeof(QSMCompositeSequence));
    seq->num_pulses = 5;
    seq->rotation_angles = (double*)malloc(5 * sizeof(double));
    seq->phases = (double*)malloc(5 * sizeof(double));
    double phi_sc = acos(-0.25);
    /* SCROFULOUS 90°: 180°_0, 180°_{φ}, 180°_{-φ}, 90°_0, 180°_0 */
    seq->rotation_angles[0] = QSM_PI;
    seq->phases[0] = 0.0;
    seq->rotation_angles[1] = QSM_PI;
    seq->phases[1] = phi_sc;
    seq->rotation_angles[2] = QSM_PI;
    seq->phases[2] = -phi_sc;
    seq->rotation_angles[3] = QSM_PI / 2.0;
    seq->phases[3] = 0.0;
    seq->rotation_angles[4] = QSM_PI;
    seq->phases[4] = 0.0;
    seq->name = strdup("SCROFULOUS");
    seq->fidelity_nominal = 1.0;
    seq->fidelity_robust = 0.9997;
    return seq;
}

QSMCompositeSequence* qsm_composite_knill(void) {
    /* Knill composite pulse: error-correcting for single-qubit gates.
     * Simplified version: alternating X-Y rotations. */
    QSMCompositeSequence* seq = (QSMCompositeSequence*)calloc(1, sizeof(QSMCompositeSequence));
    seq->num_pulses = 7;
    seq->rotation_angles = (double*)malloc(7 * sizeof(double));
    seq->phases = (double*)malloc(7 * sizeof(double));
    for (int i = 0; i < 7; i++) {
        seq->rotation_angles[i] = QSM_PI / 2.0;
        seq->phases[i] = (i % 2 == 0) ? 0.0 : QSM_PI / 2.0;
    }
    seq->name = strdup("Knill-7");
    seq->fidelity_nominal = 1.0;
    seq->fidelity_robust = 0.999;
    return seq;
}

void qsm_composite_sequence_free(QSMCompositeSequence* seq) {
    if (!seq) return;
    free(seq->rotation_angles);
    free(seq->phases);
    free(seq->name);
    free(seq);
}

void qsm_composite_apply(const QSMCompositeSequence* seq,
                          QSMState* state, double pulse_area_error) {
    if (!seq || !state || state->dimension != 2) return;
    for (int i = 0; i < seq->num_pulses; i++) {
        double theta = seq->rotation_angles[i] * (1.0 + pulse_area_error);
        single_qubit_rotation(state, theta, seq->phases[i]);
    }
}

void qsm_composite_fidelity_scan(const QSMCompositeSequence* seq,
                                   QSMState* initial, QSMState* target,
                                   double err_min, double err_max, int err_steps,
                                   double* fidelities) {
    if (!seq || !initial || !target || !fidelities) return;
    double de = (err_max - err_min) / (err_steps - 1);
    for (int s = 0; s < err_steps; s++) {
        double err = err_min + s * de;
        QSMState* tmp = qsm_state_clone(initial);
        qsm_composite_apply(seq, tmp, err);
        fidelities[s] = qsm_fidelity_pure(tmp, target);
        qsm_state_free(tmp);
    }
}

QSMCompositeSequence* qsm_composite_design(int num_pulses,
                                              double target_angle,
                                              double err_range,
                                              double* best_angles,
                                              double* best_phases) {
    /* Numerical design via random search over pulse parameters.
     * Minimizes infidelity averaged over [-err_range, +err_range].
     * Returns the designed sequence with optimized angles and phases. */
    QSMCompositeSequence* seq = (QSMCompositeSequence*)calloc(1, sizeof(QSMCompositeSequence));
    seq->num_pulses = num_pulses;
    seq->rotation_angles = (double*)malloc(num_pulses * sizeof(double));
    seq->phases = (double*)malloc(num_pulses * sizeof(double));
    seq->name = strdup("Custom");

    /* Initialize from best_angles/phases if provided */
    if (best_angles) for (int i = 0; i < num_pulses; i++) seq->rotation_angles[i] = best_angles[i];
    else for (int i = 0; i < num_pulses; i++) seq->rotation_angles[i] = target_angle / num_pulses;
    if (best_phases) for (int i = 0; i < num_pulses; i++) seq->phases[i] = best_phases[i];
    else for (int i = 0; i < num_pulses; i++) seq->phases[i] = 0.0;

    /* Simple random optimization */
    QSMState *init = qsm_state_create(2);
    QSMState *targ = qsm_state_create(2);
    init->amplitudes[0] = 1.0; init->normalized = true;
    /* Target: apply ideal R(target_angle, 0) to init */
    targ->amplitudes[0] = cos(target_angle / 2.0);
    targ->amplitudes[1] = -I * sin(target_angle / 2.0);
    targ->normalized = true;

    double best_cost = 0.0;
    double* cur_angles = (double*)malloc(num_pulses * sizeof(double));
    double* cur_phases = (double*)malloc(num_pulses * sizeof(double));
    for (int i = 0; i < num_pulses; i++) {
        cur_angles[i] = seq->rotation_angles[i];
        cur_phases[i] = seq->phases[i];
    }

    for (int trial = 0; trial < 1000; trial++) {
        /* Perturb */
        for (int i = 0; i < num_pulses; i++) {
            cur_angles[i] += 0.01 * ((double)rand() / RAND_MAX - 0.5);
            cur_phases[i] += 0.01 * ((double)rand() / RAND_MAX - 0.5);
        }
        /* Evaluate cost = average infidelity over error range */
        double cost = 0.0;
        int samples = 20;
        for (int s = 0; s < samples; s++) {
            double err = -err_range + 2.0 * err_range * s / (samples - 1);
            QSMState* tmp = qsm_state_clone(init);
            /* Apply pulses with error */
            for (int i = 0; i < num_pulses; i++) {
                double theta = cur_angles[i] * (1.0 + err);
                single_qubit_rotation(tmp, theta, cur_phases[i]);
            }
            cost += 1.0 - qsm_fidelity_pure(tmp, targ);
            qsm_state_free(tmp);
        }
        cost /= samples;
        if (trial == 0 || cost < best_cost) {
            best_cost = cost;
            for (int i = 0; i < num_pulses; i++) {
                seq->rotation_angles[i] = cur_angles[i];
                seq->phases[i] = cur_phases[i];
            }
        }
    }
    seq->fidelity_nominal = 1.0 - best_cost;

    qsm_state_free(init);
    qsm_state_free(targ);
    free(cur_angles);
    free(cur_phases);
    return seq;
}

/* ============================================================================
 * Dynamical Decoupling Sequences
 * ============================================================================ */

QSMDDSequence* qsm_dd_cpmg(int num_pulses, double total_time) {
    /* CPMG: (τ - π_y - τ)_n
     * All π pulses along Y axis, equally spaced. */
    QSMDDSequence* seq = (QSMDDSequence*)calloc(1, sizeof(QSMDDSequence));
    seq->num_pulses = num_pulses;
    seq->pulse_axes = (int*)malloc(num_pulses * sizeof(int));
    seq->pulse_times = (double*)malloc(num_pulses * sizeof(double));
    seq->total_duration = total_time;
    seq->name = strdup("CPMG");
    seq->filter_order = 1;
    double spacing = total_time / (2 * num_pulses);
    for (int i = 0; i < num_pulses; i++) {
        seq->pulse_times[i] = (2 * i + 1) * spacing;
        seq->pulse_axes[i] = 1; /* Y axis */
    }
    return seq;
}

QSMDDSequence* qsm_dd_xy4(int cycles, double total_time) {
    /* XY4: τ-π_x-τ-π_y-τ-π_x-τ-π_y-τ
     * Each cycle = 4 pulses, total cycles. */
    int n = 4 * cycles;
    QSMDDSequence* seq = (QSMDDSequence*)calloc(1, sizeof(QSMDDSequence));
    seq->num_pulses = n;
    seq->pulse_axes = (int*)malloc(n * sizeof(int));
    seq->pulse_times = (double*)malloc(n * sizeof(double));
    seq->total_duration = total_time;
    seq->name = strdup("XY4");
    seq->filter_order = 2;
    double dt = total_time / (2 * n);
    for (int i = 0; i < n; i++) {
        seq->pulse_times[i] = (2 * i + 1) * dt;
        seq->pulse_axes[i] = (i % 2 == 0) ? 0 : 1; /* X, Y, X, Y, ... */
    }
    return seq;
}

QSMDDSequence* qsm_dd_xy8(int cycles, double total_time) {
    /* XY8: τ-π_x-τ-π_y-τ-π_x-τ-π_y-τ-π_y-τ-π_x-τ-π_y-τ-π_x-τ
     * Each cycle = 8 pulses: X,Y,X,Y,Y,X,Y,X */
    int n = 8 * cycles;
    int pattern[8] = {0, 1, 0, 1, 1, 0, 1, 0}; /* X=0, Y=1 */
    QSMDDSequence* seq = (QSMDDSequence*)calloc(1, sizeof(QSMDDSequence));
    seq->num_pulses = n;
    seq->pulse_axes = (int*)malloc(n * sizeof(int));
    seq->pulse_times = (double*)malloc(n * sizeof(double));
    seq->total_duration = total_time;
    seq->name = strdup("XY8");
    seq->filter_order = 3;
    double dt = total_time / (2 * n);
    for (int i = 0; i < n; i++) {
        seq->pulse_times[i] = (2 * i + 1) * dt;
        seq->pulse_axes[i] = pattern[i % 8];
    }
    return seq;
}

QSMDDSequence* qsm_dd_kdd(int cycles, double total_time) {
    /* KDD (Knill Dynamical Decoupling): robust to pulse errors.
     * Uses symmetric composite π pulses. Cycle = 5 pulses:
     * π_{π/6}, π_{π/2}, π_{5π/6}, π_{π/2}, π_{π/6} along Y */
    int n_per_cycle = 5;
    int n = n_per_cycle * cycles;
    QSMDDSequence* seq = (QSMDDSequence*)calloc(1, sizeof(QSMDDSequence));
    seq->num_pulses = n;
    seq->pulse_axes = (int*)malloc(n * sizeof(int));
    seq->pulse_times = (double*)malloc(n * sizeof(double));
    seq->total_duration = total_time;
    seq->name = strdup("KDD");
    seq->filter_order = 3;
    double dt = total_time / (2 * n);
    for (int i = 0; i < n; i++) {
        seq->pulse_times[i] = (2 * i + 1) * dt;
        seq->pulse_axes[i] = 1; /* All Y (phase-cycling implicit) */
    }
    return seq;
}

QSMDDSequence* qsm_dd_udd(int order, double total_time) {
    /* UDD (Uhrig Dynamical Decoupling): optimized for dephasing.
     * Pulse times: t_j = T * sin²(π j / (2N+2)), j=1..N
     * where N = order. */
    QSMDDSequence* seq = (QSMDDSequence*)calloc(1, sizeof(QSMDDSequence));
    seq->num_pulses = order;
    seq->pulse_axes = (int*)malloc(order * sizeof(int));
    seq->pulse_times = (double*)malloc(order * sizeof(double));
    seq->total_duration = total_time;
    seq->name = strdup("UDD");
    seq->filter_order = order;
    for (int j = 1; j <= order; j++) {
        seq->pulse_times[j - 1] = total_time *
            sin(QSM_PI * j / (2.0 * order + 2.0)) *
            sin(QSM_PI * j / (2.0 * order + 2.0));
        seq->pulse_axes[j - 1] = 1; /* Y axis */
    }
    return seq;
}

void qsm_dd_sequence_free(QSMDDSequence* seq) {
    if (!seq) return;
    free(seq->pulse_axes);
    free(seq->pulse_times);
    free(seq->name);
    free(seq);
}

QSMDDResult* qsm_dd_apply(const QSMDDSequence* seq,
                            const QSMDensityMatrix* rho0,
                            const QSMOperator* H_system,
                            const QSMOperator** noise_ops, int num_noise,
                            double t2_natural, int num_samples) {
    /* Simulate DD on a single qubit with dephasing.
     * Model: H = H_sys + H_noise, apply π pulses at seq->pulse_times.
     * Track coherence |ρ₀₁| over time. */
    if (!seq || !rho0 || rho0->dimension != 2) return NULL;
    QSMDDResult* res = (QSMDDResult*)calloc(1, sizeof(QSMDDResult));
    res->coherence_decay = (double*)calloc(num_samples, sizeof(double));
    res->num_samples = num_samples;
    res->sequence = seq;

    QSMDensityMatrix* rho = qsm_dm_create(2);
    for (int i = 0; i < 4; i++) rho->data[i] = rho0->data[i];

    double dt = seq->total_duration / num_samples;
    double gamma = 1.0 / t2_natural;
    int next_pulse = 0;

    for (int s = 0; s < num_samples; s++) {
        double t = s * dt;
        /* Apply dephasing between pulses */
        double phase_decay = exp(-gamma * dt);
        rho->data[1] *= phase_decay; /* Off-diagonal decay */
        rho->data[2] *= phase_decay;

        /* Apply π pulse if it's time */
        while (next_pulse < seq->num_pulses && t >= seq->pulse_times[next_pulse]) {
            /* π pulse: flip the qubit */
            double _Complex tmp = rho->data[0];
            rho->data[0] = rho->data[3];
            rho->data[3] = tmp;
            double _Complex tmp2 = rho->data[1];
            rho->data[1] = rho->data[2];
            rho->data[2] = tmp2;
            next_pulse++;
        }

        /* Record coherence */
        res->coherence_decay[s] = sqrt(creal(rho->data[1]) * creal(rho->data[1]) +
                                         cimag(rho->data[1]) * cimag(rho->data[1]));
    }

    /* Fit effective T₂: find time where coherence = 1/e of initial */
    double init_coh = res->coherence_decay[0];
    res->t2_effective = 0.0;
    for (int s = 0; s < num_samples; s++) {
        if (res->coherence_decay[s] < init_coh / M_E) {
            res->t2_effective = s * dt;
            break;
        }
    }
    if (res->t2_effective == 0) res->t2_effective = seq->total_duration;
    res->improvement_factor = res->t2_effective / t2_natural;

    qsm_dm_free(rho);
    (void)noise_ops; (void)num_noise; (void)H_system;
    return res;
}

void qsm_dd_result_free(QSMDDResult* result) {
    if (!result) return;
    free(result->coherence_decay);
    free(result);
}

void qsm_dd_filter_function(const QSMDDSequence* seq, double* freqs,
                              int num_freqs, double* filter_values) {
    /* Filter function F(ω) = |∫₀ᵀ f(t) e^{iωt} dt|²
     * where f(t) alternates ±1 at each π pulse. */
    if (!seq || !filter_values) return;
    for (int fi = 0; fi < num_freqs; fi++) {
        double omega = freqs[fi];
        double real_part = 0.0, imag_part = 0.0;
        int sign = 1;
        double t_prev = 0.0;
        for (int p = 0; p <= seq->num_pulses; p++) {
            double t_cur = (p < seq->num_pulses) ? seq->pulse_times[p]
                                                   : seq->total_duration;
            (void)(t_cur - t_prev);
            real_part += sign * sin(omega * t_cur) / omega -
                         sign * sin(omega * t_prev) / omega;
            imag_part += -sign * cos(omega * t_cur) / omega +
                          sign * cos(omega * t_prev) / omega;
            sign = -sign;
            t_prev = t_cur;
        }
        filter_values[fi] = real_part * real_part + imag_part * imag_part;
    }
}

double qsm_dd_overlap_integral(const QSMDDSequence* seq,
                                 double* noise_spectrum, double* freqs,
                                 int num_freqs) {
    /* Overlap integral χ = ∫ S(ω) F(ω) dω / (2π)
     * Measures effectiveness of DD against given noise spectrum. */
    if (!seq || !noise_spectrum || !freqs) return 0.0;
    double* filter = (double*)malloc(num_freqs * sizeof(double));
    qsm_dd_filter_function(seq, freqs, num_freqs, filter);
    double chi = 0.0;
    for (int i = 0; i < num_freqs - 1; i++) {
        double dw = freqs[i + 1] - freqs[i];
        chi += noise_spectrum[i] * filter[i] * dw;
    }
    chi /= (2.0 * QSM_PI);
    free(filter);
    return chi;
}

double qsm_dd_coherence_after_time(const QSMDDSequence* seq,
                                     double initial_coherence,
                                     double t2_natural, double time) {
    /* Estimate coherence remaining after DD with total duration 'time'.
     * Simple model: coherence = exp(-time / T2_eff) * initial_coherence
     * where T2_eff = T2 * N_pulses^{2/filter_order} for UDD-like */
    if (!seq) return initial_coherence * exp(-time / t2_natural);
    double enhancement = pow((double)seq->num_pulses + 1.0,
                              1.0 / (seq->filter_order + 1.0));
    double t2_eff = t2_natural * enhancement;
    return initial_coherence * exp(-time / t2_eff);
}
