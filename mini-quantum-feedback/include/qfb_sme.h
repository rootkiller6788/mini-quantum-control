#ifndef QFB_SME_H
#define QFB_SME_H
#include "qfb_core.h"

/* ==========================================================================
 * L1: Stochastic Master Equation (SME) types
 *     dρ = -i[H, ρ] dt + Σ_j D[L_j]ρ dt + Σ_j √η_j H[L_j]ρ dW_j
 *     where D[L]ρ = LρL† - ½{L†L, ρ}  (Lindblad dissipator)
 *     and   H[L]ρ = Lρ + ρL† - Tr[(L+L†)ρ]ρ  (measurement superoperator)
 * ========================================================================== */

typedef struct {
    qfb_matrix_t *hamiltonian;
    qfb_matrix_t *lindblad_ops;
    double *efficiencies;
    int64_t num_channels;
    int64_t dimension;
    double dt;
    double current_time;
    int use_ito;
} qfb_sme_config_t;

typedef struct {
    double *wiener_increments;
    double *measurement_records;
    double *filtered_signals;
    int64_t num_records;
    int64_t capacity;
} qfb_sme_trajectory_t;

typedef struct {
    int64_t trajectory_index;
    qfb_density_matrix_t *states;
    qfb_sme_trajectory_t *records;
    int64_t num_steps;
    double total_time;
    int converged;
} qfb_quantum_trajectory_t;

typedef struct {
    uint64_t seed;
    int use_milstein;
    double dt_min;
    double dt_max;
    double error_tol;
} qfb_sme_sim_config_t;

/* ==========================================================================
 * L4: SME right-hand side evaluation
 *     Compute drho for given ρ, time t
 * ========================================================================== */

void qfb_sme_drift(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho, qfb_matrix_t *drho_dt);

void qfb_sme_diffusion(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho, int channel, qfb_matrix_t *diffusion_out);

void qfb_sme_rhs(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho, const double *dW, qfb_matrix_t *drho);

/* ==========================================================================
 * L5: SME integration algorithms
 * ========================================================================== */

void qfb_sme_euler_maruyama_step(const qfb_sme_config_t *config, qfb_density_matrix_t *rho, const double *dW, qfb_matrix_t *scratch);

void qfb_sme_milstein_step(const qfb_sme_config_t *config, qfb_density_matrix_t *rho, const double *dW, qfb_matrix_t *scratch1, qfb_matrix_t *scratch2);

int qfb_sme_adaptive_step(const qfb_sme_config_t *config, qfb_density_matrix_t *rho, const qfb_sme_sim_config_t *sim, qfb_matrix_t *scratch1, qfb_matrix_t *scratch2, qfb_matrix_t *scratch3);

/* ==========================================================================
 * L5: Full trajectory simulation
 * ========================================================================== */

qfb_quantum_trajectory_t *qfb_sme_simulate_trajectory(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho0, const qfb_sme_sim_config_t *sim, int64_t num_steps);

void qfb_sme_trajectory_free(qfb_quantum_trajectory_t *traj);

void qfb_sme_simulate_ensemble(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho0, const qfb_sme_sim_config_t *sim, int64_t num_steps, int64_t num_trajectories, qfb_density_matrix_t *average_rho);

/* ==========================================================================
 * L4: Measurement superoperator H[L]
 *     H[L]ρ = Lρ + ρL† - Tr[(L+L†)ρ]ρ
 * ========================================================================== */

void qfb_measurement_superoperator(const qfb_matrix_t *lindblad_op, const qfb_density_matrix_t *rho, qfb_matrix_t *out);

/* ==========================================================================
 * L4: Conditional expectation of measurement record
 *     E[dY_t] = √η Tr[(L+L†)ρ_t] dt
 * ========================================================================== */

double qfb_conditional_expectation(const qfb_matrix_t *lindblad_op, const qfb_density_matrix_t *rho, double efficiency, double dt);

/* ==========================================================================
 * L5: Quantum trajectory unravelling
 *     Different unravelings of the same Lindblad master equation
 * ========================================================================== */

typedef enum {
    QFB_UNRAVEL_QUANTUM_JUMPS = 0,
    QFB_UNRAVEL_HOMODYNE = 1,
    QFB_UNRAVEL_HETERODYNE = 2
} qfb_unravelling_type_t;

void qfb_unravel_master_equation(const qfb_matrix_t *hamiltonian, const qfb_matrix_t *lindblad_ops, int64_t num_ops, const qfb_density_matrix_t *rho0, qfb_unravelling_type_t type, double T, double dt, qfb_quantum_trajectory_t *trajectory_out);

/* ==========================================================================
 * L7: Measurement record storage and analysis
 * ========================================================================== */

qfb_sme_trajectory_t *qfb_sme_trajectory_alloc(int64_t capacity);
void qfb_sme_trajectory_record_free(qfb_sme_trajectory_t *t);
void qfb_sme_record_add(qfb_sme_trajectory_t *t, double wiener_inc, double measurement, double filtered);
double qfb_sme_record_average(const qfb_sme_trajectory_t *t);
double qfb_sme_record_variance(const qfb_sme_trajectory_t *t);

#endif
