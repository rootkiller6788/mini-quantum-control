#ifndef QFB_FILTER_H
#define QFB_FILTER_H
#include "qfb_core.h"
#include "qfb_measurement.h"

/* ==========================================================================
 * L1: Quantum filter types
 *     Quantum filter = real-time state estimator from continuous measurement
 * ========================================================================== */

typedef enum {
    QFB_FILTER_STOCHASTIC = 0,
    QFB_FILTER_KALMAN = 1,
    QFB_FILTER_PARTICLE = 2,
    QFB_FILTER_LINEAR = 3,
    QFB_FILTER_UNSCENTED = 4
} qfb_filter_type_t;

typedef struct {
    qfb_density_matrix_t *conditional_state;
    qfb_matrix_t *innovation_covariance;
    double *innovation_history;
    int64_t history_size;
    int64_t history_capacity;
    double log_likelihood;
    double filter_gain;
} qfb_quantum_filter_state_t;

typedef struct {
    qfb_filter_type_t type;
    qfb_matrix_t *system_A;
    qfb_matrix_t *system_C;
    qfb_matrix_t *process_noise_Q;
    qfb_matrix_t *measurement_noise_R;
    qfb_matrix_t *kalman_gain_K;
    int64_t state_dim;
    int64_t output_dim;
    double dt;
} qfb_kalman_filter_t;

typedef struct {
    int64_t num_particles;
    qfb_density_matrix_t **particles;
    double *weights;
    double *cumulative_weights;
    double resample_threshold;
} qfb_particle_filter_t;

/* ==========================================================================
 * L2: Quantum filter equation (Belavkin / quantum trajectories)
 *     dρ_c(t) = -i[H, ρ_c] dt + D[L]ρ_c dt + √η H[L]ρ_c (dY - √η Tr[(L+L†)ρ_c] dt)
 *     This is the stochastic differential equation for the conditional state
 * ========================================================================== */

void qfb_filter_step(const qfb_matrix_t *hamiltonian, const qfb_matrix_t *lindblad_op, double efficiency, qfb_density_matrix_t *conditional_state, double measurement_dY, double dt, qfb_quantum_filter_state_t *filter_state);

/* ==========================================================================
 * L2: Innovation process
 *     dW_innov = dY_t - √η Tr[(L+L†)ρ_c(t)] dt
 *     Innovation should be a Wiener process if filter is correct
 * ========================================================================== */

double qfb_filter_innovation(const qfb_matrix_t *lindblad_op, const qfb_density_matrix_t *conditional_state, double efficiency, double measurement, double dt);

/* ==========================================================================
 * L5: Kalman filter for linear quantum systems
 *     Linear quantum system: dx = Ax dt + B dw,  dy = Cx dt + dv
 *     Kalman: d x̂ = A x̂ dt + K (dy - C x̂ dt)
 *     Riccati: dP/dt = AP + PA^T + Q - PC^T R^{-1} CP
 * ========================================================================== */

void qfb_kalman_filter_init(qfb_kalman_filter_t *kf, int64_t n, int64_t p);
void qfb_kalman_filter_free(qfb_kalman_filter_t *kf);
void qfb_kalman_filter_predict(qfb_kalman_filter_t *kf, double *state_estimate, double *covariance);
void qfb_kalman_filter_update(qfb_kalman_filter_t *kf, double *state_estimate, double *covariance, const double *measurement);
int qfb_kalman_filter_solve_riccati(qfb_kalman_filter_t *kf, int64_t max_iter, double tol);

/* ==========================================================================
 * L5: Particle filter for nonlinear quantum filtering
 *     Sequential Monte Carlo for quantum state estimation
 * ========================================================================== */

qfb_particle_filter_t *qfb_particle_filter_alloc(int64_t num_particles, int64_t dimension);
void qfb_particle_filter_free(qfb_particle_filter_t *pf);
void qfb_particle_filter_predict(qfb_particle_filter_t *pf, const qfb_matrix_t *hamiltonian, double dt);
void qfb_particle_filter_update(qfb_particle_filter_t *pf, const qfb_measurement_result_t *measurement);
void qfb_particle_filter_resample(qfb_particle_filter_t *pf);
void qfb_particle_filter_estimate(const qfb_particle_filter_t *pf, qfb_density_matrix_t *estimated_state);

/* ==========================================================================
 * L4: Filter stability — detect divergence
 *     Covariance boundedness, innovation whiteness test
 * ========================================================================== */

int qfb_filter_is_stable(const qfb_quantum_filter_state_t *filter_state, double tol);
double qfb_filter_nees(const qfb_quantum_filter_state_t *filter_state, const qfb_density_matrix_t *true_state);
int qfb_filter_innovation_whiteness_test(const double *innovations, int64_t len, double significance_level);

/* ==========================================================================
 * L7: Quantum state estimation from finite measurement records
 *     Tomography from filter output
 * ========================================================================== */

void qfb_filter_state_estimate(const qfb_quantum_filter_state_t *filter_state, qfb_density_matrix_t *out);
double qfb_filter_estimation_error(const qfb_quantum_filter_state_t *filter_state, const qfb_density_matrix_t *true_state);

#endif
