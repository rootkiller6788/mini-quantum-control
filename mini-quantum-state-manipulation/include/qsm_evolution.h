#ifndef QSM_EVOLUTION_H
#define QSM_EVOLUTION_H

#include "qsm_core.h"

/* ============================================================================
 * Quantum State Evolution — Schrödinger & Liouville-von Neumann
 *
 * Core dynamical laws governing quantum state evolution:
 *
 * Schrödinger picture:
 *   iℏ d|ψ⟩/dt = H|ψ⟩  →  |ψ(t)⟩ = U(t)|ψ(0)⟩
 *
 * Liouville-von Neumann:
 *   dρ/dt = -i/ℏ [H, ρ]  →  ρ(t) = U(t)ρ(0)U†(t)
 *
 * Lindblad master equation (open systems):
 *   dρ/dt = -i/ℏ [H, ρ] + Σⱼ (LⱼρLⱼ† - ½{Lⱼ†Lⱼ, ρ})
 *
 * Key References:
 *   Schrödinger (1926): Quantisierung als Eigenwertproblem
 *   von Neumann (1927): Wahrscheinlichkeitstheoretischer Aufbau
 *   Lindblad (1976): Generators of quantum dynamical semigroups
 *   Gorini, Kossakowski, Sudarshan (1976): CP semigroups
 * ============================================================================ */

/* --- Evolution Method (numerical integrator type) --- */
typedef enum {
    QSM_EULER          = 0,   /* First-order explicit Euler */
    QSM_RK2            = 1,   /* Midpoint method (Heun) */
    QSM_RK4            = 2,   /* Classical Runge-Kutta 4 */
    QSM_CHEBYSHEV      = 3,   /* Chebyshev polynomial expansion */
    QSM_EXACT_DIAG     = 4,   /* Exact via eigendecomposition */
    QSM_TROTTER_SUZUKI = 5    /* Trotter-Suzuki decomposition */
} QSMEvolutionMethod;

/* --- Evolution Result (trajectory) --- */
typedef struct {
    QSMState** states;        /* State snapshots at each time step */
    int num_snapshots;        /* Number of saved snapshots */
    double* time_points;      /* Time values for snapshots */
    double final_fidelity;    /* Fidelity at final time */
    bool converged;           /* Did integration converge? */
} QSMEvolutionResult;

/* --- Schrödinger Equation Evolution --- */
void qsm_schrodinger_step_exact(QSMState* state, const QSMOperator* H,
                                  double dt, double hbar);
void qsm_schrodinger_step_rk4(QSMState* state, const QSMOperator* H,
                                double dt, double hbar);
void qsm_schrodinger_evolve(QSMState* state, const QSMOperator* H,
                              double total_time, double dt,
                              QSMEvolutionMethod method,
                              QSMEvolutionResult* result);

/* --- Unitary operator U = exp(-iHt/ℏ) --- */
QSMOperator* qsm_unitary_evolution_op(const QSMOperator* H,
                                        double time, double hbar);

/* --- Liouville-von Neumann Evolution (closed system) --- */
void qsm_liouville_step(const QSMDensityMatrix* rho, const QSMOperator* H,
                          double dt, double hbar, QSMDensityMatrix* rho_next);

/* --- Lindblad Master Equation (open system) --- */
void qsm_lindblad_step(const QSMDensityMatrix* rho, const QSMOperator* H,
                         const QSMOperator** lindblad_ops, int num_lindblad,
                         double dt, double hbar, QSMDensityMatrix* rho_next);

void qsm_lindblad_evolve(const QSMDensityMatrix* rho0, const QSMOperator* H,
                           const QSMOperator** lindblad_ops, int num_lindblad,
                           double total_time, double dt, double hbar,
                           QSMDensityMatrix* rho_final);

/* --- Energy & Expectation Evolution --- */
double qsm_energy_expectation(const QSMState* state, const QSMOperator* H);
double qsm_energy_variance(const QSMState* state, const QSMOperator* H);
void qsm_heisenberg_uncertainty(const QSMState* state,
                                  const QSMOperator* A, const QSMOperator* B,
                                  double* delta_A, double* delta_B,
                                  double* commutator_expectation);

/* --- Trotter-Suzuki Decomposition --- */
void qsm_trotter_suzuki_step(QSMState* state, const QSMOperator* H,
                               int order, double dt, double hbar);

/* --- Interaction Picture Transformation --- */
void qsm_to_interaction_picture(QSMOperator* H_v, const QSMOperator* H0,
                                  double time, double hbar);

/* --- Quantum Speed Limit (Mandelstam-Tamm, Margolus-Levitin) --- */
double qsm_mandelstam_tamm_time(double fidelity, double delta_E);
double qsm_margolus_levitin_time(double fidelity, double mean_E_above_ground);
double qsm_quantum_speed_limit(double fidelity, double delta_E,
                                 double mean_E_above_ground);

#endif /* QSM_EVOLUTION_H */
