#ifndef OQS_MASTER_EQUATION_H
#define OQS_MASTER_EQUATION_H

#include "oqs_core.h"

/*
 * Open Quantum Systems ！ Master Equation Framework
 *
 * The master equation describes the time evolution of a reduced density matrix
 * after tracing out the environment. The most general Markovian form is the
 * Lindblad (GKLS) equation:
 *
 *   d_t rho = -i[H, rho] + sum_j gamma_j (L_j rho L_j^dag - 1/2{L_j^dag L_j, rho})
 *
 * For non-Markovian dynamics, memory kernel formulations are required:
 *   d_t rho(t) = int_0^t K(t-s) rho(s) ds   (Nakajima-Zwanzig)
 *   d_t rho(t) = K(t) rho(t)                (Time-Convolutionless)
 *
 * Key References:
 *   Breuer & Petruccione (2002) Ch.3 ！ Quantum Markov processes
 *   Lindblad (1976) ！ Generators of quantum dynamical semigroups
 *   Redfield (1957) ！ Relaxation in NMR
 *   Nakajima (1958) / Zwanzig (1960) ！ Projection operator method
 *   Tanimura & Kubo (1989) ！ Hierarchical equations of motion
 */

typedef enum {
    OQS_SOLVER_RK4              = 0,
    OQS_SOLVER_RK45_ADAPTIVE    = 1,
    OQS_SOLVER_MATRIX_EXP       = 2,
    OQS_SOLVER_STRANG_SPLIT     = 3,
    OQS_SOLVER_MAGNUS           = 4,
    OQS_SOLVER_EULER            = 5
} OQSSolverMethod;

typedef struct {
    OQSDensityMatrix** states;
    double* times;
    int num_steps;
    bool converged;
    double final_trace;
    double final_purity;
    double runtime_sec;
} OQSEvolutionResult;

typedef struct {
    OQSDensityMatrix* rho_ss;
    OQSOperator* L_nullspace;
    int nullspace_dim;
    double* eigenvalues;
    int num_eigenvalues;
    double spectral_gap;
    bool is_unique;
    int iterations_used;
    double residual;
} OQSSteadyState;

typedef struct {
    double _Complex* tensor;
    int dimension;
    double* bath_corr_real;
    double* bath_corr_imag;
    int n_corr_points;
    double dt_corr;
} OQSRedfieldTensor;

typedef struct {
    int max_tier;
    int max_K;
    bool use_matsubara;
    double tolerance;
} OQSHEOMConfig;

/* Master equation configuration */
OQSMasterEqConfig* oqs_me_config_create_lindblad(int num_lindblad);
OQSMasterEqConfig* oqs_me_config_from_bath(OQSOperator* H_sys, OQSBath* bath,
                                             int num_collapse_ops);
void oqs_me_config_free(OQSMasterEqConfig* cfg);
void oqs_me_add_lindblad(OQSMasterEqConfig* cfg,
                          const OQSOperator* L_op, double gamma, bool hermitian);
void oqs_me_set_time_grid(OQSMasterEqConfig* cfg, double t_start, double t_end, int num_steps);

/* Lindblad master equation evolution */
OQSEvolutionResult* oqs_me_evolve(const OQSDensityMatrix* rho0,
                                    const OQSMasterEqConfig* cfg,
                                    OQSSolverMethod method);
void oqs_me_step_rk4(const OQSDensityMatrix* rho_in,
                      const OQSMasterEqConfig* cfg,
                      double dt, OQSDensityMatrix* rho_out);
void oqs_me_step_matrix_exp(const OQSDensityMatrix* rho_in,
                              const OQSLiouvillian* L,
                              double dt, OQSDensityMatrix* rho_out);
void oqs_me_evolution_free(OQSEvolutionResult* result);

/* Steady state computation */
OQSSteadyState* oqs_me_steady_state(const OQSLiouvillian* L,
                                      const OQSSteadyStateConfig* sscfg);
bool oqs_me_is_steady_state(const OQSLiouvillian* L,
                              const OQSDensityMatrix* rho, double tolerance);
void oqs_me_steady_state_free(OQSSteadyState* ss);

/* Redfield / TCL master equation */
OQSRedfieldTensor* oqs_redfield_construct(OQSOperator* H_sys,
                                            OQSOperator* S_coupling,
                                            OQSBath* bath);
void oqs_redfield_apply(const OQSRedfieldTensor* R,
                         const OQSDensityMatrix* rho, OQSDensityMatrix* result);
int oqs_redfield_to_lindblad(const OQSRedfieldTensor* R,
                              OQSCollapseOp* ops_out, int max_ops);
void oqs_redfield_free(OQSRedfieldTensor* R);

/* HEOM */
void oqs_heom_init(int system_dim, const OQSBath* bath,
                    const OQSHEOMConfig* cfg, void** heom_handle);
void oqs_heom_step(void* heom_handle, double dt,
                    OQSDensityMatrix* rho_out);
void oqs_heom_free(void* heom_handle);

/* Lamb shift and dissipator */
void oqs_lamb_shift_from_bath(OQSOperator* H_lamb,
                               const OQSOperator* S_coupling,
                               const OQSBath* bath);
int oqs_dissipator_from_bath(OQSCollapseOp* ops_out, int max_ops,
                              const OQSOperator* S_coupling,
                              const OQSOperator* H_sys,
                              const OQSBath* bath);

/* Utility */
void oqs_me_evolution_print_summary(const OQSEvolutionResult* res);
void oqs_me_steady_state_print(const OQSSteadyState* ss);

#endif /* OQS_MASTER_EQUATION_H */
