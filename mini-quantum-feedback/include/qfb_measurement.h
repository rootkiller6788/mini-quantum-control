#ifndef QFB_MEASUREMENT_H
#define QFB_MEASUREMENT_H
#include "qfb_core.h"

typedef enum {
    QFB_MEAS_PROJECTIVE = 0,
    QFB_MEAS_POVM = 1,
    QFB_MEAS_HOMODYNE = 2,
    QFB_MEAS_HETERODYNE = 3,
    QFB_MEAS_PHOTON_COUNTING = 4,
    QFB_MEAS_QND = 5,
    QFB_MEAS_WEAK = 6,
    QFB_MEAS_BELL = 7
} qfb_measurement_type_t;

typedef struct {
    qfb_matrix_t *projectors;
    int64_t num_outcomes;
    int64_t dimension;
} qfb_projective_measurement_t;

typedef struct {
    qfb_matrix_t *elements;
    int64_t num_outcomes;
    int64_t dimension;
} qfb_povm_t;

typedef struct {
    int64_t outcome_index;
    double probability;
    qfb_complex_t *raw_signal;
    int64_t signal_len;
} qfb_measurement_result_t;

typedef struct {
    double local_oscillator_phase;
    double efficiency;
    double dark_current_rate;
} qfb_homodyne_config_t;

typedef struct {
    double efficiency;
    double dark_count_rate;
    double dead_time;
} qfb_photon_count_config_t;

typedef struct {
    qfb_matrix_t observable;
    int is_qnd;
} qfb_qnd_measurement_t;

double qfb_born_probability_povm(const qfb_density_matrix_t *rho, const qfb_povm_t *povm, int64_t outcome);
double qfb_born_probability_projective_pure(const qfb_pure_state_t *psi, const qfb_projective_measurement_t *proj, int64_t outcome);
double qfb_born_probability_projective_mixed(const qfb_density_matrix_t *rho, const qfb_projective_measurement_t *proj, int64_t outcome);

void qfb_state_update_projective_pure(qfb_pure_state_t *psi, const qfb_projective_measurement_t *proj, int64_t outcome);
void qfb_state_update_projective_mixed(qfb_density_matrix_t *rho, const qfb_projective_measurement_t *proj, int64_t outcome);
void qfb_state_update_kraus(qfb_density_matrix_t *rho, const qfb_kraus_op_t *kraus_op, double probability);

qfb_povm_t *qfb_povm_alloc(int64_t num_outcomes, int64_t dimension);
void qfb_povm_free(qfb_povm_t *povm);
int qfb_povm_validate(const qfb_povm_t *povm, double tol);
int qfb_povm_is_rank1(const qfb_povm_t *povm, double tol);

qfb_projective_measurement_t *qfb_proj_meas_alloc(int64_t num_outcomes, int64_t dimension);
void qfb_proj_meas_free(qfb_projective_measurement_t *proj);
int qfb_proj_meas_validate(const qfb_projective_measurement_t *proj, double tol);

void qfb_meas_computational_basis(int64_t dim, qfb_projective_measurement_t *out);
void qfb_meas_pauli_basis(qfb_pauli_t basis, qfb_projective_measurement_t *out);
void qfb_meas_bell_basis(qfb_projective_measurement_t *out);
void qfb_meas_sic_povm(int64_t dim, qfb_povm_t *out);
void qfb_meas_mub_povm(int64_t dim, int64_t num_bases, qfb_povm_t *out);

void qfb_homodyne_measurement(const qfb_density_matrix_t *rho, const qfb_homodyne_config_t *config, double dt, double *photocurrent, qfb_density_matrix_t *post_state);
void qfb_heterodyne_measurement(const qfb_density_matrix_t *rho, double efficiency, double dt, qfb_complex_t *complex_signal, qfb_density_matrix_t *post_state);
int qfb_photon_count_measurement(const qfb_density_matrix_t *rho, const qfb_photon_count_config_t *config, double dt, int64_t *num_clicks, qfb_density_matrix_t *post_state);

void qfb_weak_measurement_kraus(const qfb_matrix_t *lindblad_op, double dt, double dW, double efficiency, qfb_kraus_op_t *kraus_out, double *expected_signal);

typedef struct {
    int64_t max_rounds;
    double target_fidelity;
    double confidence_threshold;
    int use_bayesian_update;
} qfb_adaptive_measurement_t;

int qfb_adaptive_measurement_round(const qfb_density_matrix_t *current_state, const qfb_adaptive_measurement_t *config, const qfb_povm_t *candidate_povms, int64_t num_candidates, int64_t *chosen_povm, qfb_measurement_result_t *result);

int qfb_qnd_verify(const qfb_qnd_measurement_t *qnd, const qfb_matrix_t *hamiltonian, double tol);
void qfb_qnd_measure(const qfb_qnd_measurement_t *qnd, const qfb_density_matrix_t *rho, qfb_measurement_result_t *result, qfb_density_matrix_t *post_state);

double qfb_measurement_snr(const qfb_measurement_result_t *results, int64_t num_results);
void qfb_measurement_tomography(const qfb_measurement_result_t *results, int64_t num_results, int64_t dimension, qfb_density_matrix_t *estimated_rho);

#endif
