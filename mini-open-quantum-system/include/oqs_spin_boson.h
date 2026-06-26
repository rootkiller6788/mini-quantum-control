#ifndef OQS_SPIN_BOSON_H
#define OQS_SPIN_BOSON_H

#include "oqs_core.h"

/*
 * Open Quantum Systems ¡ª Spin-Boson Model
 *
 * The spin-boson model is the paradigmatic model of open quantum systems:
 *
 *   H = (epsilon/2) sigma_z + (Delta/2) sigma_x + sum_k omega_k b_k^dag b_k
 *       + sigma_z otimes sum_k g_k (b_k + b_k^dag)
 *
 * where a two-level system (spin) couples linearly to a bath of harmonic
 * oscillators. The bath is completely characterized by its spectral density.
 *
 * Key References:
 *   Leggett, Chakravarty, Dorsey, Fisher, Garg, Zwerger (1987): Dynamics of
 *     the dissipative two-state system, Rev. Mod. Phys. 59, 1
 *   Weiss (2012): Quantum Dissipative Systems (4th ed.)
 *   Caldeira & Leggett (1983): Path integral approach to quantum Brownian motion
 *   Nitzan (2006): Chemical Dynamics in Condensed Phases
 *   Thorwart et al. (2009): Non-Markovian dynamics (numerical)
 */

/* Spin-boson Hamiltonian parameters */
typedef struct {
    double epsilon;
    double Delta;
    double omega_0;
    double bias;
    double tunneling;
} OQSSpinBosonParams;

/* Spectral density parametrization */
typedef enum {
    OQS_SD_OHMIC_EXP       = 0,
    OQS_SD_OHMIC_DRUDE     = 1,
    OQS_SD_OHMIC_GAUSSIAN  = 2,
    OQS_SD_STRICT_OHMIC    = 3,
    OQS_SD_SUBOHMIC_POWER  = 4,
    OQS_SD_SUPEROHMIC_POWER = 5,
    OQS_SD_BROWNIAN_OSC    = 6,
    OQS_SD_LORENTZ_PEAK    = 7,
    OQS_SD_MULTIMODE       = 8
} OQSSpecDensityParam;

/* Bath correlation function C(t) = <X(t)X(0)>_bath */
typedef struct {
    double _Complex* values;
    double* times;
    int num_points;
    double dt;
    double correlation_time;
    bool computed;
} OQSBathCorrelation;

/* Caldeira-Leggett model (quantum Brownian motion) */
typedef struct {
    double mass;
    double gamma;
    double omega_0;
    double temperature;
    OQSSpectralDensity* J;
} OQSCaldeiraLeggett;

/* Polaron transformation parameters */
typedef struct {
    double reorg_energy;
    double tunneling_reduced;
    double coherent_incoherent_crossover;
    bool variational;
} OQSPolaronParams;

/* ============================================================================
 * Spin-Boson API
 * ============================================================================ */

/* Spectral density construction */
OQSSpectralDensity* oqs_spectral_density_create(OQSBathType type,
                                                   double s, double omega_c,
                                                   double eta, double T,
                                                   int n_points);
void oqs_spectral_density_free(OQSSpectralDensity* J);
void oqs_spectral_density_discretize(OQSSpectralDensity* J,
                                       double omega_min, double omega_max, int n);
double oqs_spectral_density_eval(const OQSSpectralDensity* J, double omega);
void oqs_spectral_density_print(const OQSSpectralDensity* J);

/* Ohmic spectral density with exponential cutoff */
double oqs_J_ohmic_exp(double omega, double eta, double omega_c, double s);

/* Drude-Lorentz spectral density */
double oqs_J_drude(double omega, double eta, double omega_c);

/* Structured spectral density (Lorentzian peak on Ohmic background) */
double oqs_J_structured(double omega, double eta, double omega_c,
                          double omega_peak, double peak_width, double peak_strength);

/* Bath correlation function from spectral density */
OQSBathCorrelation* oqs_bath_correlation_from_J(const OQSSpectralDensity* J,
                                                  double T, double t_max, int n_points);
void oqs_bath_correlation_free(OQSBathCorrelation* corr);
double _Complex oqs_bath_correlation_eval(const OQSBathCorrelation* corr, double t);

/* Spin-boson model construction */
void oqs_spin_boson_hamiltonian(const OQSSpinBosonParams* params,
                                 OQSOperator* H_sys);
void oqs_spin_boson_coupling_op(const OQSSpinBosonParams* params,
                                  OQSOperator* S_coupling);

/* Derive Lindblad rates from spectral density (secular approx) */
int oqs_spin_boson_lindblad_rates(const OQSSpectralDensity* J,
                                    double omega_0, double T,
                                    double* gamma_up, double* gamma_down,
                                    double* gamma_dephasing);

/* Caldeira-Leggett: quantum Brownian motion */
OQSCaldeiraLeggett* oqs_caldeira_leggett_create(double mass, double gamma,
                                                   double omega_0, double T);
void oqs_caldeira_leggett_free(OQSCaldeiraLeggett* cl);
void oqs_caldeira_leggett_master_equation(const OQSCaldeiraLeggett* cl,
                                            OQSOperator* H_sys,
                                            OQSCollapseOp* ops_out, int* n_ops);

/* Polaron transformation for strong coupling */
OQSPolaronParams* oqs_polaron_transform(const OQSSpinBosonParams* params,
                                          const OQSSpectralDensity* J);
double oqs_polaron_reorg_energy(const OQSSpectralDensity* J);
double oqs_polaron_tunneling_reduction(const OQSSpectralDensity* J,
                                         double Delta, double T);
void oqs_polaron_params_free(OQSPolaronParams* pp);

/* Reaction coordinate mapping */
void oqs_reaction_coordinate_map(const OQSSpinBosonParams* params,
                                   const OQSSpectralDensity* J,
                                   OQSOperator* H_extended,
                                   OQSSpectralDensity* J_residual);

#endif /* OQS_SPIN_BOSON_H */
