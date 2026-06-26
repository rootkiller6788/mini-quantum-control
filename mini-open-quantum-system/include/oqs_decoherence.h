#ifndef OQS_DECOHERENCE_H
#define OQS_DECOHERENCE_H

#include "oqs_core.h"
#include "oqs_quantum_channel.h"

/*
 * Open Quantum Systems �� Decoherence Framework
 *
 * Decoherence is the process by which quantum systems lose coherence
 * through interaction with the environment.
 *
 * Key References:
 *   Zurek (2003): Decoherence, einselection, and the quantum origins of classical
 *   Schlosshauer (2007): Decoherence and the Quantum-to-Classical Transition
 *   Zanardi & Rasetti (1997): Noiseless quantum codes
 *   Lidar & Whaley (2003): Decoherence-free subspaces
 */

typedef enum {
    OQS_DECOH_DEPHASING              = 0,
    OQS_DECOH_AMPLITUDE_DAMPING      = 1,
    OQS_DECOH_GENERALIZED_AMP_DAMPING = 2,
    OQS_DECOH_DEPOLARIZING           = 3,
    OQS_DECOH_PAULI_ERROR            = 4,
    OQS_DECOH_COLLECTIVE_DEPHASING   = 5,
    OQS_DECOH_INHOMOGENEOUS_BROADEN  = 6,
    OQS_DECOH_1OVERF_NOISE           = 7,
    OQS_DECOH_TELEGRAPH_NOISE        = 8
} OQSDecoherenceType;

typedef struct {
    double T1;
    double T2;
    double T2_star;
    double pure_dephasing_rate;
    double omega_qubit;
    double temperature;
} OQSDecoherenceTimes;

typedef struct {
    OQSOperator** basis_states;
    int dfs_dimension;
    int num_constraints;
    bool is_collective;
    double robustness;
} OQSDecoherenceFreeSubspace;

typedef struct {
    OQSOperator** pointer_states;
    int num_pointers;
    double* survival_probs;
    double einselection_rate;
    OQSOperator* interaction_basis;
} OQSPointerStates;

typedef struct {
    double* frequencies;
    double* S_alpha;
    double* S_beta;
    int num_freqs;
    double omega_low;
    double omega_high;
    double noise_strength;
} OQSNoiseSpectrum;

typedef enum {
    OQS_DD_CPMG          = 0,
    OQS_DD_XY4           = 1,
    OQS_DD_XY8           = 2,
    OQS_DD_UDD           = 3,
    OQS_DD_PERIODIC      = 4,
    OQS_DD_CONCATENATED  = 5,
    OQS_DD_URDD          = 6
} OQSDDSequenceType;

typedef struct {
    OQSDDSequenceType type;
    int* pulse_axes;
    double* pulse_times;
    int num_pulses;
    double cycle_time;
    int filter_order;
} OQSDDSequence;

OQSKrausChannel* oqs_decoherence_amplitude_damping(double T1, double t);
OQSKrausChannel* oqs_decoherence_dephasing(double T2, double t);
OQSKrausChannel* oqs_decoherence_combined(double T1, double T2, double t);
OQSKrausChannel* oqs_decoherence_thermal(double T1, double T_eq, double t);
void oqs_decoherence_apply(OQSDensityMatrix* rho,
                            const OQSDecoherenceTimes* times, double elapsed_t);
void oqs_decoherence_rates_from_noise(const OQSNoiseSpectrum* noise,
                                       double omega_qubit,
                                       double* rate_longitudinal,
                                       double* rate_transverse);
double oqs_dephasing_rate_low_freq(const OQSNoiseSpectrum* noise);
double oqs_excitation_rate(const OQSNoiseSpectrum* noise, double omega, double T);
OQSDecoherenceFreeSubspace* oqs_dfs_find(const OQSOperator* H_int,
                                           int num_int_ops);
bool oqs_dfs_contains(const OQSDecoherenceFreeSubspace* dfs,
                       const OQSDensityMatrix* rho);
void oqs_dfs_free(OQSDecoherenceFreeSubspace* dfs);
OQSPointerStates* oqs_pointer_states_compute(const OQSOperator* H_sys,
                                               const OQSOperator* H_int,
                                               const OQSBath* bath);
double oqs_pointer_survival_prob(const OQSPointerStates* ptrs,
                                  const OQSDensityMatrix* rho, double time);
void oqs_pointer_states_free(OQSPointerStates* ptrs);
OQSDDSequence* oqs_dd_create_cpmg(int num_cycles, double tau);
OQSDDSequence* oqs_dd_create_xy4(int num_cycles, double tau);
OQSDDSequence* oqs_dd_create_xy8(int num_cycles, double tau);
OQSDDSequence* oqs_dd_create_udd(int N, double tau);
OQSDDSequence* oqs_dd_create_cdd(int order, double tau);
void oqs_dd_apply(const OQSDDSequence* dd, OQSDensityMatrix* rho,
                   const OQSDecoherenceTimes* decoh);
double oqs_dd_filter_function(const OQSDDSequence* dd, double omega);
void oqs_dd_free(OQSDDSequence* dd);
void oqs_decoherence_times_print(const OQSDecoherenceTimes* times);
void oqs_noise_spectrum_print(const OQSNoiseSpectrum* noise);

#endif /* OQS_DECOHERENCE_H */
