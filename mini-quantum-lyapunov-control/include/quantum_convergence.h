/**
 * quantum_convergence.h -- Convergence Analysis for Quantum Lyapunov Control
 *
 * Analyzes convergence properties of Lyapunov-based quantum control:
 * rate estimates, invariance verification, asymptotic stability proofs,
 * and Lyapunov exponent computation for quantum trajectories.
 *
 * Course Mapping:
 *   - MIT 6.841: Lyapunov stability, asymptotic analysis
 *   - Stanford CS254: Convergence in quantum systems
 *   - Princeton COS 522: Control-theoretic convergence
 */

#ifndef QUANTUM_CONVERGENCE_H
#define QUANTUM_CONVERGENCE_H

#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_integrator.h"
#include <complex.h>

/* === Convergence Metrics === */

typedef struct {
    double Lyapunov_exponent;
    double convergence_rate;
    double asymptotic_error;
    double settling_time;
    double overshoot;
    double steady_state_error;
} ConvergenceMetrics;

/* === L4: Stability Classification === */

typedef enum {
    STABLE_ASYM_EXPONENTIAL,
    STABLE_ASYM_NON_EXPONENTIAL,
    STABLE_LYAPUNOV,
    STABLE_MARGINAL,
    UNSTABLE,
    UNKNOWN_STABILITY
} StabilityClass;

typedef struct {
    StabilityClass classification;
    double Lyapunov_spectrum[16];
    int    n_exponents;
    double largest_exponent;
    double sum_exponents;
} StabilityAnalysis;

/* === L4: Invariant Set Analysis === */

/**
 * Compute the commutant of the control system
 *
 * The commutant C = {A : [A, Hj] = 0 for all j} determines
 * conserved quantities under the control dynamics.
 *
 * States in the commutant cannot be reached by any control:
 * they form invariant subspaces that limit controllability.
 */
int convergence_commutant(const ControlSystem *cs,
                           double complex **commutant_basis,
                           int *commutant_dim);

/**
 * Compute the reachable set cover
 *
 * Estimates the fraction of state space that can be reached
 * with given control resources and time constraints.
 */
int convergence_reachable_set(const ControlSystem *cs,
                               double T_max,
                               int n_samples,
                               double *coverage_fraction);

/**
 * Verify asymptotic stability of the target state
 *
 * Checks:
 *   1. V(target) = 0
 *   2. V(state) > 0 for state != target in neighborhood
 *   3. dV/dt < 0 for state != target in neighborhood
 *   4. LaSalle invariance: only target in {dV/dt = 0}
 */
int convergence_verify_asymptotic_stability(
    const LyapunovFunction *V,
    const ControlSystem *cs,
    int n_test_states,
    StabilityClass *result);

/* === L4: Exponential Convergence Rate Bounds === */

/**
 * Estimate the exponential convergence rate gamma
 *
 * V(t) <= V(0) * exp(-gamma * t)
 *
 * gamma = min_{psi != psi_t} (-dV/dt) / V
 *
 * The rate is estimated by sampling the state space and computing
 * the minimum ratio.
 */
double convergence_rate_estimate(const LyapunovFunction *V,
                                  const ControlSystem *cs,
                                  int n_samples);

/**
 * Compute the theoretical upper bound on convergence rate
 *
 * gamma_max = min_{psi} || [Hc, P] psi ||^2 / V(psi)
 *
 * where P is the projector onto the target state.
 */
double convergence_rate_upper_bound(const LyapunovFunction *V,
                                     const ControlSystem *cs);

/**
 * Compute worst-case convergence time
 *
 * T_max = (1/gamma) * ln(V(0)/epsilon)
 *
 * Conservative estimate for the time to reach tolerance epsilon.
 */
double convergence_worst_case_time(const LyapunovFunction *V,
                                    double epsilon);

/* === L4: Finite-Time Convergence === */

/**
 * Check if finite-time convergence is possible
 *
 * Finite-time convergence requires:
 *   dV/dt <= -c * V^alpha  with alpha in (0,1)
 *
 * The settling time is then: T_settle <= V(0)^{1-alpha} / (c*(1-alpha))
 */
int convergence_finite_time_check(const LyapunovFunction *V,
                                   const ControlSystem *cs,
                                   double *alpha_estimate,
                                   double *settling_time_bound);

/* === L5: Lyapunov Exponent Computation === */

/**
 * Compute the Lyapunov exponent for a quantum trajectory
 *
 * lambda = lim_{t->inf} (1/t) ln(||delta_psi(t)|| / ||delta_psi(0)||)
 *
 * Positive exponent: chaos / instability
 * Zero exponent: marginal stability
 * Negative exponent: exponential convergence (as desired)
 *
 * Reference: Benettin et al. (1980), Meccanica
 */
int convergence_Lyapunov_exponent(const PureState *psi0,
                                   const ControlSystem *cs,
                                   const LyapunovFunction *V,
                                   IntegratorConfig *cfg,
                                   ConvergenceMetrics *metrics);

/**
 * Compute the full Lyapunov spectrum
 *
 * For an N-dimensional quantum system, there are 2N-2
 * non-trivial Lyapunov exponents (2 from normalization + global phase).
 */
int convergence_Lyapunov_spectrum(const PureState *psi0,
                                   const ControlSystem *cs,
                                   const LyapunovFunction *V,
                                   StabilityAnalysis *analysis);

/* === L5: Numerical Verification of LaSalle Invariance === */

/**
 * Perform the LaSalle invariance test numerically
 *
 * Generate trajectories from random initial conditions and verify:
 *   1. All trajectories converge
 *   2. No trajectory converges to a non-target invariant set
 *   3. Convergence is monotonic (V never increases)
 */
typedef struct {
    int    n_trajectories;
    int    n_converged;
    int    n_non_monotonic;
    int    n_wrong_limit;
    double mean_convergence_time;
    double success_rate;
} LaSalleVerification;

int convergence_lasalle_verification(const LyapunovFunction *V,
                                      const ControlSystem *cs,
                                      int n_trajectories,
                                      int dim,
                                      double t_max,
                                      LaSalleVerification *result);

/* === L7: Control Performance Metrics === */

/**
 * Compute the quantum speed limit (QSL) for the control task
 *
 * Mandelstam-Tamm:   tau >= (hbar/Delta E) * arccos(|<psi|psi_t>|)
 * Margolus-Levitin:  tau >= (pi*hbar)/(2*<E-E0>) * (1 - |<psi|psi_t>|)
 *
 * The actual control time cannot be less than the QSL.
 */
typedef struct {
    double MT_bound;
    double ML_bound;
    double tightest_bound;
    int    bound_saturated;
} QuantumSpeedLimit;

int convergence_quantum_speed_limit(const PureState *psi0,
                                     const PureState *psi_target,
                                     const Hamiltonian *H,
                                     QuantumSpeedLimit *qsl);

/* === L8: Advanced Convergence === */

/**
 * Compute convergence under decoherence
 *
 * Lindblad dynamics with Lyapunov control.
 * Analyzes whether convergence is preserved when decoherence is present.
 */
int convergence_with_decoherence(const LyapunovFunction *V,
                                  const ControlSystem *cs,
                                  const double complex **lindblad_ops,
                                  const double *gamma_rates,
                                  int n_lindblad,
                                  double t_max,
                                  ConvergenceMetrics *metrics);

/**
 * Compute the control landscape critical points
 *
 * The fidelity landscape J[u] = F(U[u]|psi0>, |psi_target>)
 * may have local traps (suboptimal critical points).
 *
 * This function searches for traps by random sampling
 * and local optimization.
 */
int convergence_landscape_traps(const PureState *psi0,
                                 const PureState *psi_target,
                                 const ControlSystem *cs,
                                 int n_steps, double dt,
                                 int n_trials,
                                 int *n_traps_found);

/**
 * Sensitivity analysis: d(convergence)/d(parameter)
 *
 * Computes how convergence properties depend on system parameters
 * (coupling strengths, energy gaps, control amplitudes).
 */
int convergence_sensitivity(const LyapunovFunction *V,
                             const ControlSystem *cs,
                             int parameter_index,
                             double delta,
                             double *sensitivity);

#endif /* QUANTUM_CONVERGENCE_H */
