#ifndef OQS_TRAJECTORIES_H
#define OQS_TRAJECTORIES_H

#include "oqs_core.h"

/*
 * Open Quantum Systems ¡ª Quantum Trajectories Framework
 *
 * The Lindblad master equation describes the ensemble-averaged evolution.
 * Quantum trajectory methods (Monte Carlo Wave Function, quantum jumps)
 * provide an unravelling into individual stochastic realizations:
 *
 *   d|psi> = -i H_eff |psi> dt + sum_k (L_k|psi> / ||L_k|psi>|| - |psi>) dN_k
 *
 * where H_eff = H - i/2 sum_k L_k^dag L_k (non-Hermitian effective Hamiltonian)
 * and dN_k are Poisson increments with mean <psi|L_k^dag L_k|psi> dt.
 *
 * Key References:
 *   Dalibard, Castin, Molmer (1992): Wave-function approach to dissipative processes
 *   Dum, Zoller, Ritsch (1992): Monte Carlo simulation of master equations
 *   Carmichael (1993): An Open Systems Approach to Quantum Optics
 *   Plenio & Knight (1998): The quantum-jump approach to dissipative dynamics
 *   Wiseman & Milburn (2010): Quantum Measurement and Control, Ch.6-7
 */

/* Quantum state vector for pure state trajectories */
typedef struct {
    double _Complex* amplitudes;
    int dimension;
    double norm;
    bool normalized;
} OQSStateVector;

/* Effective non-Hermitian Hamiltonian */
typedef struct {
    OQSOperator* H_sys;
    OQSOperator* H_eff;
    OQSCollapseOp* collapse_ops;
    int num_collapse;
    bool is_constructed;
} OQSEffectiveHamiltonian;

/* Single quantum trajectory */
typedef struct {
    OQSStateVector** states;
    double* times;
    int* jump_indices;
    int num_steps;
    int num_jumps;
    double total_time;
    bool terminated;
} OQSTrajectory;

/* Quantum jump method configuration */
typedef struct {
    int max_trajectories;
    int max_time_steps;
    double dt;
    double total_time;
    bool record_jump_times;
    bool record_states;
    int record_stride;
    unsigned int random_seed;
} OQSMCWFConfig;

/* MCWF ensemble result */
typedef struct {
    OQSDensityMatrix* rho_avg;
    OQSDensityMatrix** sample_states;
    double* jump_counts;
    double* jump_rate_estimates;
    int num_trajectories;
    int total_jumps;
    double rho_trace;
    double rho_purity;
    double ensemble_variance;
} OQSMCWFEnsemble;

/* Diffusive unraveling (quantum state diffusion) */
typedef struct {
    double epsilon;
    OQSOperator* measurement_op;
    bool heterodyne;
} OQSDiffusiveConfig;

/* Waiting time distribution */
typedef struct {
    double* times;
    double* pdf;
    int num_points;
    double mean_wait;
    double jump_rate;
} OQSWaitingTimeDist;

/* ============================================================================
 * Quantum Trajectory API
 * ============================================================================ */

/* State vector operations */
OQSStateVector* oqs_sv_create(int dimension);
void oqs_sv_free(OQSStateVector* sv);
OQSStateVector* oqs_sv_clone(const OQSStateVector* sv);
void oqs_sv_set_basis(OQSStateVector* sv, int index);
void oqs_sv_normalize(OQSStateVector* sv);
double oqs_sv_norm(const OQSStateVector* sv);
OQSComplex oqs_sv_inner(const OQSStateVector* a, const OQSStateVector* b);
void oqs_sv_to_dm(const OQSStateVector* sv, OQSDensityMatrix* dm);

/* Effective Hamiltonian */
OQSEffectiveHamiltonian* oqs_eff_hamiltonian_create(OQSOperator* H_sys,
                                                      OQSCollapseOp* ops, int n_ops);
void oqs_eff_hamiltonian_free(OQSEffectiveHamiltonian* heff);
void oqs_eff_hamiltonian_apply(const OQSEffectiveHamiltonian* heff,
                                const OQSStateVector* psi, OQSStateVector* result);

/* Monte Carlo Wave Function */
OQSMCWFConfig oqs_mcwf_config_default(void);
OQSMCWFEnsemble* oqs_mcwf_evolve(const OQSStateVector* psi0,
                                   const OQSEffectiveHamiltonian* heff,
                                   const OQSMCWFConfig* cfg);
void oqs_mcwf_ensemble_free(OQSMCWFEnsemble* ens);
void oqs_mcwf_single_trajectory(const OQSStateVector* psi0,
                                  const OQSEffectiveHamiltonian* heff,
                                  const OQSMCWFConfig* cfg,
                                  OQSTrajectory* traj);

/* Quantum jump probabilities */
double oqs_jump_probability(const OQSStateVector* psi,
                              const OQSCollapseOp* op, double dt);
int oqs_select_jump_channel(const OQSStateVector* psi,
                              OQSCollapseOp* ops, int n_ops, double uniform_rand);

/* Diffusive unraveling */
void oqs_diffusive_step(OQSStateVector* psi,
                         const OQSEffectiveHamiltonian* heff,
                         const OQSDiffusiveConfig* cfg,
                         double dt, double dW);
void oqs_diffusive_evolve(const OQSStateVector* psi0,
                           const OQSEffectiveHamiltonian* heff,
                           const OQSDiffusiveConfig* cfg,
                           int num_steps, double dt,
                           OQSTrajectory* result);

/* Waiting time distribution */
OQSWaitingTimeDist* oqs_waiting_time_distribution(
    const OQSStateVector* psi0, const OQSEffectiveHamiltonian* heff,
    double max_time, int num_bins);
void oqs_waiting_time_free(OQSWaitingTimeDist* wtd);

/* Trajectory utilities */
void oqs_trajectory_free(OQSTrajectory* traj);
void oqs_trajectory_print_summary(const OQSTrajectory* traj);

#endif /* OQS_TRAJECTORIES_H */
