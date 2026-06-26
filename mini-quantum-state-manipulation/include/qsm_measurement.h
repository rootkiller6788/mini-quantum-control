#ifndef QSM_MEASUREMENT_H
#define QSM_MEASUREMENT_H

#include "qsm_core.h"

/* ============================================================================
 * Quantum State Manipulation — Measurement, Tomography & Verification
 *
 * Measurement is both a tool for state verification and a mechanism
 * for state manipulation (measurement-based steering).
 *
 * Key Concepts:
 *   - Projective (von Neumann) measurement: {Π_k}, Π_k† = Π_k, ΣΠ_k = I
 *   - POVM (Positive Operator-Valued Measure): {E_k}, E_k ≥ 0, ΣE_k = I
 *   - Quantum state tomography: Reconstruct ρ from measurement statistics
 *   - Quantum process tomography: Characterize a quantum channel E(ρ)
 *   - Randomized benchmarking: Average gate fidelity estimation
 *
 * References:
 *   von Neumann (1932): Mathematische Grundlagen der Quantenmechanik
 *   Nielsen & Chuang (2010, Ch.8): Quantum noise and quantum operations
 *   James et al. (2001): Measurement of qubits (QST)
 *   Chuang & Nielsen (1997): Prescription for experimental determination (QPT)
 *   Knill et al. (2008): Randomized benchmarking of quantum gates
 *   Cramer et al. (2010): Efficient quantum state tomography
 * ============================================================================ */

/* --- Measurement Outcome --- */
typedef struct {
    int outcome_index;          /* Which outcome occurred */
    double probability;         /* Born probability p_k = Tr(Π_k ρ) */
    QSMComplex expectation;     /* Expectation value for this outcome */
} QSMMeasurementOutcome;

/* --- Projective Measurement Set --- */
typedef struct {
    QSMOperator** projectors;   /* {Π₀, Π₁, ..., Πₘ₋₁} */
    int num_outcomes;           /* Number of measurement outcomes m */
    int dimension;              /* Hilbert space dimension */
    bool complete;              /* ΣΠ_k = I verified? */
} QSMProjectiveMeasurement;

/* --- POVM --- */
typedef struct {
    QSMOperator** effects;      /* {E₀, E₁, ..., Eₘ₋₁} */
    int num_outcomes;
    int dimension;
} QSMPOVM;

/* --- Tomography Data --- */
typedef struct {
    int num_measurements;       /* Number of measurement settings */
    int* shots_per_setting;     /* Number of repetitions per setting */
    double* observed_freqs;     /* Observed outcome frequencies */
    QSMOperator** measurement_basis; /* Measurement operators {M_i} */
    int dimension;
} QSMTomographyData;

/* --- Tomography Result (Maximum Likelihood) --- */
typedef struct {
    QSMDensityMatrix* rho_ml;   /* Maximum-likelihood reconstructed state */
    QSMDensityMatrix* rho_true; /* True state (if known, for comparison) */
    double fidelity_to_true;    /* F(ρ_ml, ρ_true) */
    double log_likelihood;      /* Final log-likelihood value */
    double trace_distance;      /* D(ρ_ml, ρ_true) */
    int iterations;             /* MLE iterations used */
    bool converged;             /* Did MLE converge? */
} QSMTomographyResult;

/* --- Process Tomography Result --- */
typedef struct {
    QSMOperator* chi_matrix;    /* Process matrix χ in χ-representation */
    double process_fidelity;    /* F_process = Tr(χ_ideal χ_exp) */
    double average_gate_fidelity; /* F_avg = (d·F_process + 1)/(d+1) */
    int dimension;
} QSMProcessTomographyResult;

/* --- State Discrimination --- */
typedef enum {
    QSM_DISCRIM_OPTIMAL    = 0,  /* Helstrom optimal discrimination */
    QSM_DISCRIM_MMSE       = 1,  /* Minimum mean square error */
    QSM_DISCRIM_UNAMBIG    = 2,  /* Unambiguous state discrimination */
    QSM_DISCRIM_MAXLIK     = 3   /* Maximum likelihood */
} QSMDiscriminationMethod;

/* ============================================================================
 * Measurement API
 * ============================================================================ */

/* Projective Measurement */
QSMProjectiveMeasurement* qsm_measurement_create_zbasis(int dimension);
QSMProjectiveMeasurement* qsm_measurement_create_xbasis(int dimension);
QSMProjectiveMeasurement* qsm_measurement_create_ybasis(int dimension);
QSMProjectiveMeasurement* qsm_measurement_create_from_projectors(
    QSMOperator** projectors, int num_outcomes, int dimension);
void qsm_measurement_free(QSMProjectiveMeasurement* meas);

int qsm_measure_simulate(const QSMDensityMatrix* rho,
                          const QSMProjectiveMeasurement* meas,
                          QSMMeasurementOutcome* outcome);
QSMDensityMatrix* qsm_measure_post_state(const QSMDensityMatrix* rho,
                                            const QSMProjectiveMeasurement* meas,
                                            int outcome_index);

/* POVM */
QSMPOVM* qsm_povm_create(int num_outcomes, int dimension);
void qsm_povm_free(QSMPOVM* povm);
void qsm_povm_add_effect(QSMPOVM* povm, const QSMOperator* effect, int index);
double qsm_povm_born_prob(const QSMPOVM* povm, const QSMDensityMatrix* rho,
                            int outcome_index);
bool qsm_povm_is_complete(const QSMPOVM* povm);

/* Quantum State Tomography (MLE) */
QSMTomographyResult* qsm_tomography_mle(const QSMTomographyData* data);
QSMTomographyResult* qsm_tomography_linear_inversion(const QSMTomographyData* data);
void qsm_tomography_result_free(QSMTomographyResult* result);
QSMTomographyData* qsm_tomography_generate_data(const QSMDensityMatrix* rho_true,
                                                   int shots_per_setting);
void qsm_tomography_data_free(QSMTomographyData* data);

/* Process Tomography */
QSMProcessTomographyResult* qsm_process_tomography(
    const QSMOperator** input_states, int num_states,
    const QSMDensityMatrix** output_states, int dimension);
void qsm_process_tomography_result_free(QSMProcessTomographyResult* result);

/* State Discrimination */
int qsm_discriminate_helstrom(const QSMDensityMatrix* rho0,
                                const QSMDensityMatrix* rho1,
                                double prior0, double* success_prob);
int qsm_discriminate_mmse(const QSMDensityMatrix** states,
                            double* priors, int num_states,
                            int dimension);

/* Randomized Benchmarking */
double qsm_randomized_benchmarking_fidelity(int num_qubits,
                                              int sequence_length,
                                              int num_sequences);

#endif /* QSM_MEASUREMENT_H */
