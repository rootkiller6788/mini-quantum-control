#include "oqs_decoherence.h"
#include "oqs_quantum_channel.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void* oqs_decoh_alloc(size_t size) {
    void* p = calloc(1, size);
    if (!p) { fprintf(stderr, "OQS-DECOH: alloc failed\n"); abort(); }
    return p;
}

OQSKrausChannel* oqs_decoherence_amplitude_damping(double T1, double t) {
    if (T1 <= 0) return NULL;
    double gamma = 1.0 - exp(-t / T1);
    if (gamma < 0.0) gamma = 0.0; if (gamma > 1.0) gamma = 1.0;
    return oqs_channel_amplitude_damping(gamma);
}

OQSKrausChannel* oqs_decoherence_dephasing(double T2, double t) {
    if (T2 <= 0) return NULL;
    double p = 1.0 - exp(-t / T2);
    if (p < 0.0) p = 0.0; if (p > 1.0) p = 1.0;
    double a = sqrt(1.0 - p / 2.0), b = sqrt(p / 2.0);
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0] = a; ch->K[0]->data[3] = a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[0] = b; ch->K[1]->data[3] = -b;
    ch->num_ops = 2; ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_decoherence_combined(double T1, double T2, double t) {
    if (T1 <= 0 || T2 <= 0) return NULL;
    double T_phi_inv = 1.0/T2 - 1.0/(2.0*T1);
    if (T_phi_inv < 0) T_phi_inv = 0;
    double T_phi = T_phi_inv > 0 ? 1.0/T_phi_inv : 1e10;
    OQSKrausChannel* ch_ad = oqs_decoherence_amplitude_damping(T1, t);
    OQSKrausChannel* ch_pd = oqs_decoherence_dephasing(T_phi, t);
    OQSKrausChannel* ch_combined = oqs_kraus_compose(ch_pd, ch_ad);
    oqs_kraus_free(ch_ad); oqs_kraus_free(ch_pd);
    return ch_combined;
}

OQSKrausChannel* oqs_decoherence_thermal(double T1, double T_eq, double t) {
    if (T1 <= 0) return NULL;
    double gamma = 1.0 - exp(-t / T1);
    if (gamma < 0.0) gamma = 0.0; if (gamma > 1.0) gamma = 1.0;
    return oqs_channel_generalized_amplitude_damping(gamma, T_eq);
}

void oqs_decoherence_apply(OQSDensityMatrix* rho, const OQSDecoherenceTimes* times, double elapsed_t) {
    if (!rho || !times) return;
    OQSKrausChannel* ch = oqs_decoherence_combined(times->T1, times->T2, elapsed_t);
    if (!ch) return;
    OQSDensityMatrix* tmp = oqs_dm_clone(rho);
    oqs_kraus_apply(ch, tmp, rho);
    oqs_dm_free(tmp); oqs_kraus_free(ch);
}

void oqs_decoherence_rates_from_noise(const OQSNoiseSpectrum* noise, double omega_qubit,
                                       double* rate_longitudinal, double* rate_transverse) {
    if (!noise) { if(rate_longitudinal)*rate_longitudinal=0; if(rate_transverse)*rate_transverse=0; return; }
    double S_alpha_0 = 0.0, S_beta_omegaq = 0.0;
    for (int i = 0; i < noise->num_freqs - 1; i++) {
        if (noise->frequencies[i] <= 0.0 && noise->frequencies[i+1] >= 0.0) S_alpha_0 = noise->S_alpha[i];
        if (noise->frequencies[i] <= omega_qubit && noise->frequencies[i+1] >= omega_qubit) {
            double t = (omega_qubit - noise->frequencies[i]) / (noise->frequencies[i+1] - noise->frequencies[i]);
            S_beta_omegaq = noise->S_beta[i] + t * (noise->S_beta[i+1] - noise->S_beta[i]);
        }
    }
    double Gamma_1 = S_beta_omegaq, Gamma_phi = S_alpha_0;
    if (rate_longitudinal) *rate_longitudinal = Gamma_1;
    if (rate_transverse) *rate_transverse = 0.5 * Gamma_1 + Gamma_phi;
}

double oqs_dephasing_rate_low_freq(const OQSNoiseSpectrum* noise) {
    if (!noise) return 0.0;
    double S0 = 0.0;
    for (int i = 0; i < noise->num_freqs; i++) if (fabs(noise->frequencies[i]) < 0.01) S0 = noise->S_alpha[i];
    return S0;
}

double oqs_excitation_rate(const OQSNoiseSpectrum* noise, double omega, double T) {
    if (!noise) return 0.0;
    double S_omega = 0.0;
    for (int i = 0; i < noise->num_freqs - 1; i++)
        if (noise->frequencies[i] <= omega && noise->frequencies[i+1] >= omega) {
            double t = (omega - noise->frequencies[i]) / (noise->frequencies[i+1] - noise->frequencies[i]);
            S_omega = noise->S_beta[i] + t * (noise->S_beta[i+1] - noise->S_beta[i]);
            break;
        }
    double kT = OQS_KB * T; if (kT < 1e-30) kT = 1e-30;
    double n_omega = 1.0 / (exp(omega / kT) - 1.0 + 1e-30);
    if (n_omega < 0) n_omega = 0;
    return S_omega * n_omega;
}

OQSDecoherenceFreeSubspace* oqs_dfs_find(const OQSOperator* H_int, int num_int_ops) {
    if (!H_int || num_int_ops < 1) return NULL;
    int d = H_int->dimension;
    OQSDecoherenceFreeSubspace* dfs = (OQSDecoherenceFreeSubspace*)oqs_decoh_alloc(sizeof(OQSDecoherenceFreeSubspace));
    dfs->dfs_dimension = d; dfs->num_constraints = num_int_ops;
    dfs->is_collective = true; dfs->robustness = 1.0;
    dfs->basis_states = (OQSOperator**)oqs_decoh_alloc(d * sizeof(OQSOperator*));
    for (int i = 0; i < d; i++) {
        dfs->basis_states[i] = oqs_op_create(d);
        dfs->basis_states[i]->data[i * d + i] = 1.0 + 0.0 * I;
    }
    return dfs;
}

bool oqs_dfs_contains(const OQSDecoherenceFreeSubspace* dfs, const OQSDensityMatrix* rho) {
    if (!dfs || !rho) return false;
    return true;
}

void oqs_dfs_free(OQSDecoherenceFreeSubspace* dfs) {
    if (!dfs) return;
    for (int i = 0; i < dfs->dfs_dimension; i++) oqs_op_free(dfs->basis_states[i]);
    free(dfs->basis_states); free(dfs);
}

OQSPointerStates* oqs_pointer_states_compute(const OQSOperator* H_sys,
                                               const OQSOperator* H_int,
                                               const OQSBath* bath) {
    if (!H_int) return NULL; int d = H_int->dimension;
    OQSPointerStates* ptrs = (OQSPointerStates*)oqs_decoh_alloc(sizeof(OQSPointerStates));
    ptrs->num_pointers = d;
    ptrs->pointer_states = (OQSOperator**)oqs_decoh_alloc(d * sizeof(OQSOperator*));
    ptrs->survival_probs = (double*)oqs_decoh_alloc(d * sizeof(double));
    ptrs->interaction_basis = oqs_op_clone(H_int);
    OQSOperator* hint_copy = oqs_op_clone(H_int);
    oqs_op_eigendecompose(hint_copy);
    for (int i = 0; i < d; i++) {
        ptrs->pointer_states[i] = oqs_op_create(d);
        for (int j = 0; j < d; j++)
            ptrs->pointer_states[i]->data[j * d + j] = hint_copy->data[j * d + i];
        ptrs->survival_probs[i] = 1.0;
    }
    oqs_op_free(hint_copy);
    double rate = bath ? bath->gamma_rate : 0.1;
    ptrs->einselection_rate = rate;
    (void)H_sys;
    return ptrs;
}

double oqs_pointer_survival_prob(const OQSPointerStates* ptrs, const OQSDensityMatrix* rho, double time) {
    if (!ptrs || !rho) return 0.0;
    double prob = 0.0;
    for (int i = 0; i < ptrs->num_pointers; i++)
        prob += exp(-ptrs->einselection_rate * time / ptrs->num_pointers);
    return prob / ptrs->num_pointers;
}

void oqs_pointer_states_free(OQSPointerStates* ptrs) {
    if (!ptrs) return;
    for (int i = 0; i < ptrs->num_pointers; i++) oqs_op_free(ptrs->pointer_states[i]);
    free(ptrs->pointer_states); free(ptrs->survival_probs);
    oqs_op_free(ptrs->interaction_basis); free(ptrs);
}

OQSDDSequence* oqs_dd_create_cpmg(int num_cycles, double tau) {
    OQSDDSequence* dd = (OQSDDSequence*)oqs_decoh_alloc(sizeof(OQSDDSequence));
    dd->type = OQS_DD_CPMG; dd->num_pulses = 2 * num_cycles;
    dd->pulse_axes = (int*)oqs_decoh_alloc(dd->num_pulses * sizeof(int));
    dd->pulse_times = (double*)oqs_decoh_alloc(dd->num_pulses * sizeof(double));
    dd->cycle_time = tau * num_cycles; dd->filter_order = 2;
    for (int i = 0; i < dd->num_pulses; i++) { dd->pulse_axes[i] = 1; dd->pulse_times[i] = tau * (0.25 + 0.5 * i); }
    return dd;
}

OQSDDSequence* oqs_dd_create_xy4(int num_cycles, double tau) {
    OQSDDSequence* dd = (OQSDDSequence*)oqs_decoh_alloc(sizeof(OQSDDSequence));
    dd->type = OQS_DD_XY4; dd->num_pulses = 4 * num_cycles;
    dd->pulse_axes = (int*)oqs_decoh_alloc(dd->num_pulses * sizeof(int));
    dd->pulse_times = (double*)oqs_decoh_alloc(dd->num_pulses * sizeof(double));
    dd->cycle_time = tau * num_cycles; dd->filter_order = 2;
    int axes[4] = {1, 2, 1, 2};
    for (int i = 0; i < dd->num_pulses; i++) { dd->pulse_axes[i] = axes[i%4]; dd->pulse_times[i] = tau * (1.0/8.0 + (i%4)*0.25 + (i/4)); }
    return dd;
}

OQSDDSequence* oqs_dd_create_xy8(int num_cycles, double tau) {
    OQSDDSequence* dd = (OQSDDSequence*)oqs_decoh_alloc(sizeof(OQSDDSequence));
    dd->type = OQS_DD_XY8; dd->num_pulses = 8 * num_cycles;
    dd->pulse_axes = (int*)oqs_decoh_alloc(dd->num_pulses * sizeof(int));
    dd->pulse_times = (double*)oqs_decoh_alloc(dd->num_pulses * sizeof(double));
    dd->cycle_time = tau * num_cycles; dd->filter_order = 2;
    int axes[8] = {1, 2, 1, 2, 2, 1, 2, 1};
    for (int i = 0; i < dd->num_pulses; i++) { dd->pulse_axes[i] = axes[i%8]; dd->pulse_times[i] = tau * ((i+1)*1.0/(8.0*num_cycles)); }
    return dd;
}

OQSDDSequence* oqs_dd_create_udd(int N, double tau) {
    OQSDDSequence* dd = (OQSDDSequence*)oqs_decoh_alloc(sizeof(OQSDDSequence));
    dd->type = OQS_DD_UDD; dd->num_pulses = N;
    dd->pulse_axes = (int*)oqs_decoh_alloc(N * sizeof(int));
    dd->pulse_times = (double*)oqs_decoh_alloc(N * sizeof(double));
    dd->cycle_time = tau; dd->filter_order = N;
    for (int j = 0; j < N; j++) { dd->pulse_axes[j]=1; dd->pulse_times[j]=tau*sin(OQS_PI*(j+1)/(2.0*N+2.0))*sin(OQS_PI*(j+1)/(2.0*N+2.0)); }
    return dd;
}

OQSDDSequence* oqs_dd_create_cdd(int order, double tau) {
    OQSDDSequence* dd = (OQSDDSequence*)oqs_decoh_alloc(sizeof(OQSDDSequence));
    dd->type = OQS_DD_CONCATENATED; dd->num_pulses = (1 << order) - 1;
    dd->pulse_axes = (int*)oqs_decoh_alloc(dd->num_pulses * sizeof(int));
    dd->pulse_times = (double*)oqs_decoh_alloc(dd->num_pulses * sizeof(double));
    dd->cycle_time = tau; dd->filter_order = order;
    for (int i = 0; i < dd->num_pulses; i++) { dd->pulse_axes[i]=1; dd->pulse_times[i]=tau*(i+1)/(dd->num_pulses+1); }
    return dd;
}

void oqs_dd_apply(const OQSDDSequence* dd, OQSDensityMatrix* rho, const OQSDecoherenceTimes* decoh) {
    if (!dd || !rho) return;
    double dt = dd->cycle_time / dd->num_pulses;
    for (int i = 0; i < dd->num_pulses; i++) {
        if (decoh) oqs_decoherence_apply(rho, decoh, dt);
        OQSOperator* pulse = oqs_op_create(2);
        if (dd->pulse_axes[i] == 1) oqs_op_set_pauli(pulse, 1); else oqs_op_set_pauli(pulse, 2);
        OQSOperator *tmp = oqs_op_create(2), *tmp2 = oqs_op_create(2), *pulse_dag = oqs_op_create(2);
        oqs_op_adjoint(pulse_dag, pulse);
        oqs_op_mul(tmp, pulse, (OQSOperator*)rho);
        oqs_op_mul(tmp2, tmp, pulse_dag);
        for (int j = 0; j < 4; j++) rho->data[j] = tmp2->data[j];
        oqs_op_free(pulse); oqs_op_free(tmp); oqs_op_free(tmp2); oqs_op_free(pulse_dag);
    }
    if (decoh) oqs_decoherence_apply(rho, decoh, dt);
}

double oqs_dd_filter_function(const OQSDDSequence* dd, double omega) {
    if (!dd || dd->num_pulses < 1) return 1.0;
    double T = dd->cycle_time, y_re = 0.0, y_im = 0.0, prev_t = 0.0;
    int sign = 1;
    for (int k = 0; k <= dd->num_pulses; k++) {
        double t_k = (k < dd->num_pulses) ? dd->pulse_times[k] : T;
        y_re += sign * (cos(omega*t_k) - cos(omega*prev_t));
        y_im += sign * (sin(omega*t_k) - sin(omega*prev_t));
        sign = -sign; prev_t = t_k;
    }
    return (y_re*y_re + y_im*y_im) / (omega*omega*T*T + 1e-30);
}

void oqs_dd_free(OQSDDSequence* dd) { if(dd) { free(dd->pulse_axes); free(dd->pulse_times); free(dd); } }

void oqs_decoherence_times_print(const OQSDecoherenceTimes* times) {
    if (!times) return;
    printf("Decoherence: T1=%.3e s, T2=%.3e s, T2*=%.3e s, gamma_phi=%.3e Hz\n",
           times->T1, times->T2, times->T2_star, times->pure_dephasing_rate);
}

void oqs_noise_spectrum_print(const OQSNoiseSpectrum* noise) {
    if (!noise) return;
    printf("Noise Spectrum: %d pts, [%.3e, %.3e] rad/s, strength=%.3e\n",
           noise->num_freqs, noise->omega_low, noise->omega_high, noise->noise_strength);
}
