#ifndef QFB_FEEDBACK_H
#define QFB_FEEDBACK_H
#include "qfb_core.h"
#include "qfb_measurement.h"

/* ==========================================================================
 * L1: Feedback control types
 * ========================================================================== */

typedef enum {
    QFB_FB_MARKOVIAN = 0,
    QFB_FB_BAYESIAN = 1,
    QFB_FB_COHERENT = 2,
    QFB_FB_OUTPUT_FEEDBACK = 3,
    QFB_FB_STATE_FEEDBACK = 4,
    QFB_FB_ADAPTIVE = 5
} qfb_feedback_type_t;

typedef struct {
    qfb_matrix_t feedback_hamiltonian;
    double gain;
    double delay;
    int is_conditional;
} qfb_markovian_feedback_t;

typedef struct {
    qfb_density_matrix_t *prior_state;
    qfb_density_matrix_t *posterior_states;
    double *beliefs;
    int64_t num_hypotheses;
    double update_rate;
} qfb_bayesian_feedback_t;

typedef struct {
    qfb_matrix_t *target_hamiltonian;
    qfb_matrix_t *feedback_coupling;
    double feedforward_gain;
    double feedback_gain;
    int use_direct_coupling;
} qfb_coherent_feedback_t;

typedef struct {
    qfb_density_matrix_t *target_state;
    qfb_density_matrix_t *current_best_estimate;
    qfb_matrix_t *control_hamiltonian;
    double *gain_matrix;
    int64_t gain_rows;
    int64_t gain_cols;
    double dt;
    double lyapunov_value;
} qfb_output_feedback_t;

typedef struct {
    qfb_feedback_type_t type;
    qfb_markovian_feedback_t *markovian;
    qfb_bayesian_feedback_t *bayesian;
    qfb_coherent_feedback_t *coherent;
    qfb_output_feedback_t *output;
    int64_t dimension;
    double update_interval;
} qfb_feedback_controller_t;

/* ==========================================================================
 * L2: Markovian feedback (Wiseman-Milburn)
 *     dρ = -i[H_0 + H_fb, ρ] dt + D[L]ρ dt + H[L]ρ dW
 *     where H_fb is conditioned on measurement current I(t)
 * ========================================================================== */

void qfb_markovian_feedback_init(qfb_markovian_feedback_t *fb, int64_t dim);
void qfb_markovian_feedback_free(qfb_markovian_feedback_t *fb);
void qfb_markovian_feedback_set_gain(qfb_markovian_feedback_t *fb, const qfb_matrix_t *hamiltonian_template, double gain);
void qfb_markovian_feedback_apply(const qfb_markovian_feedback_t *fb, double photocurrent, qfb_density_matrix_t *rho, double dt);

/* ==========================================================================
 * L2: Bayesian feedback
 *     Estimate state from measurement record via Bayesian update
 *     Then apply control based on best estimate
 * ========================================================================== */

void qfb_bayesian_feedback_init(qfb_bayesian_feedback_t *fb, int64_t dim, int64_t num_hypotheses);
void qfb_bayesian_feedback_free(qfb_bayesian_feedback_t *fb);
void qfb_bayesian_feedback_update(qfb_bayesian_feedback_t *fb, const qfb_measurement_result_t *result);
void qfb_bayesian_feedback_control(const qfb_bayesian_feedback_t *fb, qfb_matrix_t *control_hamiltonian);

/* ==========================================================================
 * L2: Coherent feedback
 *     Direct quantum-quantum coupling without measurement
 *     System coupled to auxiliary quantum system (controller)
 * ========================================================================== */

void qfb_coherent_feedback_init(qfb_coherent_feedback_t *fb, int64_t dim_system, int64_t dim_controller);
void qfb_coherent_feedback_free(qfb_coherent_feedback_t *fb);
void qfb_coherent_feedback_cascade(const qfb_coherent_feedback_t *fb, const qfb_matrix_t *system_hamiltonian, const qfb_matrix_t *system_lindblad, qfb_matrix_t *effective_hamiltonian, qfb_matrix_t *effective_lindblad);

/* ==========================================================================
 * L4: Wiseman-Milburn feedback master equation
 *     dρ = -i[H_0, ρ] dt + D[L-iF]ρ dt
 *     where F is the feedback Hamiltonian operator proportional to I(t)
 * ========================================================================== */

void qfb_wiseman_milburn_master(const qfb_matrix_t *H0, const qfb_matrix_t *L, const qfb_matrix_t *F, const qfb_density_matrix_t *rho, qfb_matrix_t *drho_dt);

/* ==========================================================================
 * L5: Lyapunov-based quantum feedback
 *     V(ρ) = 1 - F(ρ, ρ_target)  (fidelity-based Lyapunov function)
 *     dV/dt ≤ 0 guaranteed by feedback design
 * ========================================================================== */

typedef struct {
    qfb_density_matrix_t *target_state;
    double lyapunov_value;
    double lyapunov_derivative;
    int is_stable;
    int iteration_count;
} qfb_lyapunov_control_t;

void qfb_lyapunov_control_init(qfb_lyapunov_control_t *ctl, const qfb_density_matrix_t *target);
void qfb_lyapunov_control_free(qfb_lyapunov_control_t *ctl);
double qfb_lyapunov_function(const qfb_lyapunov_control_t *ctl, const qfb_density_matrix_t *current);
void qfb_lyapunov_control_step(const qfb_lyapunov_control_t *ctl, const qfb_matrix_t *hamiltonian_basis, int64_t num_basis, qfb_density_matrix_t *rho, double step_size);
double qfb_lyapunov_control_derivative(const qfb_lyapunov_control_t *ctl, const qfb_density_matrix_t *current, const qfb_matrix_t *hamiltonian);

/* ==========================================================================
 * L5: Feedback stabilization of a target state
 * ========================================================================== */

int qfb_stabilize_state(const qfb_feedback_controller_t *controller, qfb_density_matrix_t *rho, int64_t max_iterations, double target_fidelity, int64_t *iters_needed);

/* ==========================================================================
 * L5: Optimal feedback via Riccati (linear quantum systems LQG)
 * ========================================================================== */

typedef struct {
    qfb_matrix_t *A;
    qfb_matrix_t *B;
    qfb_matrix_t *C;
    qfb_matrix_t *Q;
    qfb_matrix_t *R;
    qfb_matrix_t *K_optimal;
    int64_t state_dim;
    int64_t input_dim;
    int64_t output_dim;
} qfb_lqg_controller_t;

void qfb_lqg_init(qfb_lqg_controller_t *lqg, int64_t n, int64_t m, int64_t p);
void qfb_lqg_free(qfb_lqg_controller_t *lqg);
int qfb_lqg_solve_riccati(qfb_lqg_controller_t *lqg, int64_t max_iter, double tol);
void qfb_lqg_apply(const qfb_lqg_controller_t *lqg, const double *state_estimate, double *control_signal);

/* ==========================================================================
 * L4: Feedback cooling — sideband cooling limit
 *     n_min = (κ/4ω)²  (resolved sideband limit)
 * ========================================================================== */

double qfb_feedback_cooling_limit(double cavity_decay_rate, double mechanical_frequency);

/* ==========================================================================
 * L6: Qubit stabilization via feedback — target |0⟩ or |1⟩
 * ========================================================================== */

void qfb_qubit_stabilization_setup(const qfb_bloch_vector_t *target, qfb_feedback_controller_t *controller);
double qfb_qubit_stabilization_fidelity(const qfb_bloch_vector_t *current, const qfb_bloch_vector_t *target);

#endif
