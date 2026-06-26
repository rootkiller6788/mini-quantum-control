#ifndef QSM_CONTROL_H
#define QSM_CONTROL_H

#include "qsm_core.h"

/* ============================================================================
 * Quantum State Manipulation — Optimal Control Algorithms
 *
 * Methods for designing control pulses to transfer quantum states:
 *
 * 1. GRAPE (Gradient Ascent Pulse Engineering):
 *    Maximizes fidelity F = |⟨ψ_target|U(T)|ψ₀⟩|² via gradient ascent
 *    on piecewise-constant control amplitudes {u_k(t_j)}.
 *
 * 2. Krotov Method:
 *    Monotonic convergence guaranteed; backward propagation of the
 *    co-state to compute improved control fields.
 *
 * 3. CRAB (Chopped Random Basis):
 *    Parameterizes controls in a truncated Fourier/spline basis,
 *    reducing optimization dimension.
 *
 * 4. Lyapunov Quantum Control:
 *    Design V(ρ) s.t. dV/dt ≤ 0, steering system to target manifold.
 *
 * Key References:
 *   Khaneja et al. (2005): Optimal control of coupled spin dynamics (GRAPE)
 *   Krotov (1996): Global Methods in Optimal Control Theory
 *   Caneva et al. (2011): Chopped random-basis quantum optimization (CRAB)
 *   Mirrahimi et al. (2005): Lyapunov control of bilinear Schrödinger eq.
 *   Glaser et al. (2015): Training Schrödinger's cat
 * ============================================================================ */

/* --- Optimization Status --- */
typedef enum {
    QSM_OPT_RUNNING      = 0,  /* Optimization in progress */
    QSM_OPT_CONVERGED    = 1,  /* Met convergence criterion */
    QSM_OPT_MAX_ITER     = 2,  /* Reached maximum iterations */
    QSM_OPT_STAGNATED    = 3,  /* Improvement stalled */
    QSM_OPT_DIVERGED     = 4,  /* Objective worsening */
    QSM_OPT_CONSTRAINT   = 5   /* Hit constraint boundary */
} QSMOptimizationStatus;

/* --- GRAPE Configuration --- */
typedef struct {
    int max_iterations;           /* Maximum gradient ascent steps */
    int num_time_steps;           /* Number of piecewise-constant intervals */
    double total_time;            /* Total evolution time T */
    double convergence_tol;       /* |F_new - F_old| < tol → converged */
    double step_size_init;        /* Initial gradient step size */
    double step_size_min;         /* Minimum allowed step size */
    double step_size_max;         /* Maximum allowed step size */
    double momentum;              /* Momentum for accelerated gradient (0=off) */
    bool use_adagrad;             /* Use AdaGrad adaptive step sizes */
    bool use_bfgs;                /* Use L-BFGS quasi-Newton updates */
    int bfgs_memory;              /* L-BFGS history length */
    bool enforce_energy_budget;   /* Constrain total pulse energy */
    double energy_budget;         /* Maximum Σⱼ|u_j|² */
    bool verbose;                 /* Print convergence progress */
} QSMGRAPEConfig;

/* --- GRAPE Result --- */
typedef struct {
    double* best_amplitudes;      /* Optimized control amplitudes */
    double best_fidelity;         /* Achieved fidelity F */
    double* fidelity_history;     /* Fidelity at each iteration */
    double* gradient_norm_hist;   /* ||∇F|| at each iteration */
    int iterations_used;          /* Actual iterations run */
    QSMOptimizationStatus status; /* Final status */
    double wall_time_sec;         /* Computation time */
} QSMGRAPEResult;

/* --- Krotov Configuration --- */
typedef struct {
    int max_iterations;
    int num_time_steps;
    double total_time;
    double lambda_a;              /* Update shape parameter */
    double sigma;                 /* Update step width */
    double convergence_tol;
    bool verbose;
} QSMKrotovConfig;

/* --- Krotov Result --- */
typedef struct {
    double* best_amplitudes;
    double best_fidelity;
    double* fidelity_history;
    int iterations_used;
    QSMOptimizationStatus status;
} QSMKrotovResult;

/* --- CRAB Basis --- */
typedef enum {
    QSM_CRAB_FOURIER  = 0,  /* Truncated Fourier series */
    QSM_CRAB_SPLINE   = 1,  /* B-spline basis */
    QSM_CRAB_LEGENDRE = 2   /* Legendre polynomial basis */
} QSMCRABBasis;

/* --- CRAB Configuration --- */
typedef struct {
    int num_basis;               /* Number of basis functions */
    int num_frequencies;         /* Fourier: number of frequencies */
    QSMCRABBasis basis_type;
    double* frequencies;         /* Frequencies for Fourier basis */
    int max_iterations;
    double convergence_tol;
    bool verbose;
} QSMCRABConfig;

/* --- CRAB Result --- */
typedef struct {
    double* best_amplitudes;
    double best_fidelity;
    int iterations_used;
    QSMOptimizationStatus status;
} QSMCRABResult;

/* --- Lyapunov Control Configuration --- */
typedef struct {
    QSMOperator* P;              /* Lyapunov operator V = Tr(P ρ) */
    double feedback_gain;        /* Gain K in u = -K * dV/dt */
    int num_time_steps;
    double total_time;
    bool use_implicit_laSalle;   /* Enforce LaSalle invariance principle */
    bool verbose;
} QSMLyapunovConfig;

/* --- Lyapunov Control Result --- */
typedef struct {
    double* control_signal;      /* Computed feedback control u(t) */
    double* fidelity_trace;      /* Fidelity at each time step */
    double final_fidelity;
    QSMOptimizationStatus status;
} QSMLyapunovResult;

/* ============================================================================
 * Core Control API
 * ============================================================================ */

/* GRAPE: Gradient Ascent Pulse Engineering */
QSMGRAPEConfig qsm_grape_config_default(int num_steps, double total_time);
QSMGRAPEResult* qsm_grape_optimize(const QSMControlSystem* sys,
                                    QSMGRAPEConfig* config);
void qsm_grape_result_free(QSMGRAPEResult* result);
double qsm_grape_fidelity(const QSMState* current, const QSMState* target);
void qsm_grape_compute_gradient(const QSMControlSystem* sys,
                                  const double* amplitudes,
                                  int num_steps, double total_time,
                                  double* gradient);

/* Krotov: Monotonic Convergence Method */
QSMKrotovConfig qsm_krotov_config_default(int num_steps, double total_time);
QSMKrotovResult* qsm_krotov_optimize(const QSMControlSystem* sys,
                                       QSMKrotovConfig* config);
void qsm_krotov_result_free(QSMKrotovResult* result);

/* CRAB: Chopped Random Basis */
QSMCRABConfig qsm_crab_config_default(int num_freq);
QSMCRABResult* qsm_crab_optimize(const QSMControlSystem* sys,
                                   QSMCRABConfig* config);
void qsm_crab_result_free(QSMCRABResult* result);

/* Lyapunov-based Quantum Control */
QSMLyapunovConfig qsm_lyapunov_config_default(void);
QSMLyapunovResult* qsm_lyapunov_control(const QSMControlSystem* sys,
                                          QSMLyapunovConfig* config);
void qsm_lyapunov_result_free(QSMLyapunovResult* result);

/* Control System Setup */
QSMControlSystem* qsm_control_system_create(int hilbert_dim);
void qsm_control_system_free(QSMControlSystem* sys);
void qsm_control_add_hamiltonian(QSMControlSystem* sys, QSMOperator* H_c);
double qsm_propagate_with_controls(const QSMControlSystem* sys,
                                     const double* amplitudes,
                                     int num_steps, double total_time,
                                     QSMState* final_state,
                                     QSMDensityMatrix* final_dm);
double qsm_propagate_with_controls_lindblad(const QSMControlSystem* sys,
                                              const double* amplitudes,
                                              int num_steps, double total_time,
                                              QSMDensityMatrix* final_dm);

#endif /* QSM_CONTROL_H */
