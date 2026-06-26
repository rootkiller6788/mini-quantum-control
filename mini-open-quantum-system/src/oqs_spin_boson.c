#include "oqs_spin_boson.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Open Quantum Systems - Spin-Boson Model Implementation
 * Spectral densities, bath correlations, Caldeira-Leggett model,
 * polaron transformation, and reaction coordinate mapping.
 * Refs: Leggett et al. (1987), Weiss (2012), Caldeira & Leggett (1983)
 */

static void* oqs_sb_alloc(size_t size) {
    void* p = calloc(1, size);
    if (!p) { fprintf(stderr, "OQS-SB: alloc failed\n"); abort(); }
    return p;
}

OQSSpectralDensity* oqs_spectral_density_create(OQSBathType type, double s, double omega_c,
                                                   double eta, double T, int n_points) {
    OQSSpectralDensity* J = (OQSSpectralDensity*)oqs_sb_alloc(sizeof(OQSSpectralDensity));
    J->type = type; J->s = s; J->omega_c = omega_c; J->eta = eta; J->temperature = T;
    J->num_points = n_points;
    J->frequencies = (double*)oqs_sb_alloc(n_points * sizeof(double));
    J->values = (double*)oqs_sb_alloc(n_points * sizeof(double));
    J->omega_min = 0.001 * omega_c; J->omega_max = 10.0 * omega_c;
    oqs_spectral_density_discretize(J, J->omega_min, J->omega_max, n_points);
    return J;
}

void oqs_spectral_density_free(OQSSpectralDensity* J) {
    if (!J) return; free(J->frequencies); free(J->values); free(J);
}

void oqs_spectral_density_discretize(OQSSpectralDensity* J, double omega_min, double omega_max, int n) {
    if (!J || n < 2) return;
    J->num_points = n; J->omega_min = omega_min; J->omega_max = omega_max;
    J->frequencies = (double*)realloc(J->frequencies, n * sizeof(double));
    J->values = (double*)realloc(J->values, n * sizeof(double));
    double d_omega = (omega_max - omega_min) / (n - 1);
    for (int i = 0; i < n; i++) {
        J->frequencies[i] = omega_min + i * d_omega;
        J->values[i] = oqs_spectral_density_eval(J, J->frequencies[i]);
    }
}

double oqs_spectral_density_eval(const OQSSpectralDensity* J, double omega) {
    if (!J || omega <= 0) return 0.0;
    switch (J->type) {
        case OQS_BATH_OHMIC: case OQS_BATH_STRICTLY_OHMIC:
            return oqs_J_ohmic_exp(omega, J->eta, J->omega_c, J->s);
        case OQS_BATH_LORENTZIAN: return oqs_J_drude(omega, J->eta, J->omega_c);
        default: return oqs_J_ohmic_exp(omega, J->eta, J->omega_c, 1.0);
    }
}

double oqs_J_ohmic_exp(double omega, double eta, double omega_c, double s) {
    if (omega <= 0) return 0.0;
    return eta * pow(omega, s) * pow(omega_c, 1.0 - s) * exp(-omega / omega_c);
}

double oqs_J_drude(double omega, double eta, double omega_c) {
    if (omega <= 0) return 0.0;
    return eta * omega * omega_c * omega_c / (omega * omega + omega_c * omega_c);
}

double oqs_J_structured(double omega, double eta, double omega_c,
                          double omega_peak, double peak_width, double peak_strength) {
    double J_ohmic = oqs_J_ohmic_exp(omega, eta, omega_c, 1.0);
    double J_peak = peak_strength * eta * omega * peak_width * peak_width
                    / ((omega - omega_peak) * (omega - omega_peak) + peak_width * peak_width);
    return J_ohmic + J_peak;
}

OQSBathCorrelation* oqs_bath_correlation_from_J(const OQSSpectralDensity* J, double T,
                                                  double t_max, int n_points) {
    if (!J || n_points < 2) return NULL;
    OQSBathCorrelation* corr = (OQSBathCorrelation*)oqs_sb_alloc(sizeof(OQSBathCorrelation));
    corr->num_points = n_points;
    corr->times = (double*)oqs_sb_alloc(n_points * sizeof(double));
    corr->values = (double _Complex*)oqs_sb_alloc(n_points * sizeof(double _Complex));
    corr->dt = t_max / (n_points - 1); corr->computed = true;
    double dt = corr->dt, kT = OQS_KB * T;
    if (kT < 1e-30) kT = 1e-30;
    for (int i = 0; i < n_points; i++) {
        double t = i * dt; corr->times[i] = t;
        double _Complex C = 0;
        for (int j = 0; j < J->num_points - 1; j++) {
            double w = J->frequencies[j], dw = J->frequencies[j+1] - J->frequencies[j];
            double Jw = J->values[j];
            double coth = 1.0 / tanh(w / (2.0 * kT));
            if (coth > 1e10) coth = 1e10;
            C += Jw * (coth * cos(w * t) - I * sin(w * t)) * dw;
        }
        corr->values[i] = C;
    }
    double C0_abs = sqrt(creal(corr->values[0])*creal(corr->values[0]) + cimag(corr->values[0])*cimag(corr->values[0]));
    double tau_int = 0.0;
    if (C0_abs > 1e-30)
        for (int i = 1; i < n_points; i++) {
            double Ct_abs = sqrt(creal(corr->values[i])*creal(corr->values[i]) + cimag(corr->values[i])*cimag(corr->values[i]));
            tau_int += (Ct_abs / C0_abs) * dt;
        }
    corr->correlation_time = tau_int;
    return corr;
}

void oqs_bath_correlation_free(OQSBathCorrelation* corr) {
    if (!corr) return; free(corr->times); free(corr->values); free(corr);
}

double _Complex oqs_bath_correlation_eval(const OQSBathCorrelation* corr, double t) {
    if (!corr || corr->num_points < 2) return 0;
    if (t <= corr->times[0]) return corr->values[0];
    if (t >= corr->times[corr->num_points - 1]) return corr->values[corr->num_points - 1];
    for (int i = 0; i < corr->num_points - 1; i++)
        if (t >= corr->times[i] && t <= corr->times[i + 1]) {
            double frac = (t - corr->times[i]) / (corr->times[i + 1] - corr->times[i]);
            return corr->values[i] + frac * (corr->values[i + 1] - corr->values[i]);
        }
    return corr->values[corr->num_points - 1];
}

void oqs_spin_boson_hamiltonian(const OQSSpinBosonParams* params, OQSOperator* H_sys) {
    if (!params || !H_sys || H_sys->dimension != 2) return;
    oqs_op_set_zero(H_sys);
    double eps = params->epsilon, del = params->Delta;
    H_sys->data[0] = 0.5 * eps + 0.0 * I; H_sys->data[1] = 0.5 * del + 0.0 * I;
    H_sys->data[2] = 0.5 * del + 0.0 * I; H_sys->data[3] = -0.5 * eps + 0.0 * I;
}

void oqs_spin_boson_coupling_op(const OQSSpinBosonParams* params, OQSOperator* S_coupling) {
    if (!params || !S_coupling || S_coupling->dimension != 2) return;
    oqs_op_set_pauli(S_coupling, 3); (void)params;
}

int oqs_spin_boson_lindblad_rates(const OQSSpectralDensity* J, double omega_0, double T,
                                    double* gamma_up, double* gamma_down, double* gamma_dephasing) {
    if (!J) { if(gamma_up)*gamma_up=0; if(gamma_down)*gamma_down=0; if(gamma_dephasing)*gamma_dephasing=0; return 0; }
    double kT = OQS_KB * T; if (kT < 1e-30) kT = 1e-30;
    double J_omega0 = oqs_spectral_density_eval(J, omega_0);
    double n_omega0 = 1.0 / (exp(omega_0 / kT) - 1.0 + 1e-30);
    if (n_omega0 < 0) n_omega0 = 0;
    double g_down = J_omega0 * (n_omega0 + 1.0), g_up = J_omega0 * n_omega0;
    double g_phi = 0.0;
    if (J->type == OQS_BATH_OHMIC || J->type == OQS_BATH_STRICTLY_OHMIC)
        g_phi = J->eta * 2.0 * kT;
    if (gamma_up) *gamma_up = g_up; if (gamma_down) *gamma_down = g_down;
    if (gamma_dephasing) *gamma_dephasing = g_phi;
    return 3;
}

OQSCaldeiraLeggett* oqs_caldeira_leggett_create(double mass, double gamma, double omega_0, double T) {
    OQSCaldeiraLeggett* cl = (OQSCaldeiraLeggett*)oqs_sb_alloc(sizeof(OQSCaldeiraLeggett));
    cl->mass = mass; cl->gamma = gamma; cl->omega_0 = omega_0; cl->temperature = T;
    cl->J = oqs_spectral_density_create(OQS_BATH_OHMIC, 1.0, omega_0 * 10.0, gamma * mass, T, 100);
    return cl;
}

void oqs_caldeira_leggett_free(OQSCaldeiraLeggett* cl) {
    if (!cl) return; oqs_spectral_density_free(cl->J); free(cl);
}

void oqs_caldeira_leggett_master_equation(const OQSCaldeiraLeggett* cl,
                                            OQSOperator* H_sys, OQSCollapseOp* ops_out, int* n_ops) {
    if (!cl || !H_sys || !ops_out) { if (n_ops) *n_ops = 0; return; }
    double kT = OQS_KB * cl->temperature; if (kT < 1e-30) kT = 1e-30;
    double m = cl->mass, g = cl->gamma, omega_0 = cl->omega_0;
    int d = H_sys->dimension; oqs_op_set_zero(H_sys);
    for (int i = 0; i < d; i++) {
        double x = (i - (d - 1) / 2.0);
        H_sys->data[i * d + i] = 0.5 * m * omega_0 * omega_0 * x * x + 0.0 * I;
    }
    int n = 0;
    if (ops_out && n_ops && n < *n_ops) {
        ops_out[n].L = oqs_op_create(d);
        for (int i = 0; i < d; i++)
            ops_out[n].L->data[i * d + i] = (i - (d - 1) / 2.0) * sqrt(2.0 * m * g * kT) + 0.0 * I;
        ops_out[n].gamma = 1.0; ops_out[n].is_hermitian = true; n++;
    }
    if (n_ops) *n_ops = n;
}

OQSPolaronParams* oqs_polaron_transform(const OQSSpinBosonParams* params,
                                          const OQSSpectralDensity* J) {
    if (!params || !J) return NULL;
    OQSPolaronParams* pp = (OQSPolaronParams*)oqs_sb_alloc(sizeof(OQSPolaronParams));
    pp->reorg_energy = oqs_polaron_reorg_energy(J);
    pp->tunneling_reduced = oqs_polaron_tunneling_reduction(J, params->Delta, J->temperature);
    pp->coherent_incoherent_crossover = pp->reorg_energy / fabs(params->Delta + 1e-30);
    pp->variational = false; return pp;
}

double oqs_polaron_reorg_energy(const OQSSpectralDensity* J) {
    if (!J) return 0.0;
    double lam = 0.0;
    for (int i = 0; i < J->num_points - 1; i++) {
        double w = J->frequencies[i], dw = J->frequencies[i+1] - J->frequencies[i];
        if (w > 1e-30) lam += (J->values[i] / w) * dw;
    }
    return lam;
}

double oqs_polaron_tunneling_reduction(const OQSSpectralDensity* J, double Delta, double T) {
    if (!J) return Delta;
    double kT = OQS_KB * T; if (kT < 1e-30) kT = 0.0;
    double integral = 0.0;
    for (int i = 0; i < J->num_points - 1; i++) {
        double w = J->frequencies[i], dw = J->frequencies[i+1] - J->frequencies[i];
        if (w > 1e-30) {
            double coth = kT > 1e-30 ? 1.0 / tanh(w / (2.0 * kT)) : 1.0;
            integral += (J->values[i] / (w * w)) * coth * dw;
        }
    }
    return Delta * exp(-integral);
}

void oqs_polaron_params_free(OQSPolaronParams* pp) { free(pp); }

void oqs_reaction_coordinate_map(const OQSSpinBosonParams* params, const OQSSpectralDensity* J,
                                   OQSOperator* H_extended, OQSSpectralDensity* J_residual) {
    if (!params || !J || !H_extended) return;
    double omega_rc = J->omega_c;
    int d = H_extended->dimension; oqs_op_set_zero(H_extended);
    if (d >= 4)
        for (int n = 0; n < d / 2; n++)
            H_extended->data[(n * 2) * d + (n * 2)] = omega_rc * (n + 0.5) + 0.0 * I;
    if (J_residual) { J_residual->eta *= 0.5; J_residual->omega_c = omega_rc * 2.0; }
    (void)params;
}

void oqs_spectral_density_print(const OQSSpectralDensity* J) {
    if (!J) return;
    printf("Spectral Density J(w): type=%d, s=%.3f, wc=%.3e, eta=%.3e\n",
           J->type, J->s, J->omega_c, J->eta);
    printf("  T=%.3f K, %d pts, [%.3e, %.3e]\n",
           J->temperature, J->num_points, J->omega_min, J->omega_max);
}

