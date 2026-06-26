/**
 * quantum_lyapunov.h -- Quantum Lyapunov Functions for Control Design
 *
 * Defines Lyapunov functions for quantum systems that guarantee
 * monotonic convergence to a target state under designed control laws.
 *
 * Core principle: Design V(psi) >= 0 such that dV/dt <= 0 along
 * trajectories, with V=0 only at the target state.
 *
 * Course Mapping:
 *   - MIT 6.841: Lyapunov stability, LaSalle invariance
 *   - Stanford CS254: Complexity of quantum control
 *   - Caltech CS 154: Control-theoretic methods
 *
 * Knowledge Levels: L1 (Definitions), L2 (Core Concepts), L4 (Theorems)
 *
 * References:
 *   - Mirrahimi & Rouchon, "Lyapunov Control of Quantum Systems" (2004)
 *   - Kuang & Cong, "Lyapunov Control Methods of Closed Quantum Systems" (2008)
 *   - Altafini et al., "Modeling and Control of Quantum Systems" (2012)
 */

#ifndef QUANTUM_LYAPUNOV_H
#define QUANTUM_LYAPUNOV_H

#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include <complex.h>

/* ================================================================
 * L1: Lyapunov Function Types
 * ================================================================ */

/**
 * LyapunovType -- Classification of quantum Lyapunov functions
 *
 * Each type defines a different generalized "distance" or "potential"
 * function whose monotonic decrease guarantees convergence.
 */
typedef enum {
    LYAPUNOV_STATE_DISTANCE,
    LYAPUNOV_OBSERVABLE_EXPECTATION,
    LYAPUNOV_ENERGY,
    LYAPUNOV_FIDELITY_BASED,
    LYAPUNOV_TRACE_DISTANCE,
    LYAPUNOV_BARRIER,
    LYAPUNOV_ADAPTIVE,
    LYAPUNOV_MULTI_TARGET,
    LYAPUNOV_LASALLE_IMPLICIT,
    LYAPUNOV_KROTOV_TYPE
} LyapunovType;

/**
 * LyapunovDesignMethod -- How the control field is derived from V
 */
typedef enum {
    DESIGN_GRADIENT_DESCENT,
    DESIGN_SPEED_GRADIENT,
    DESIGN_JURDJEVIC_QUINN,
    DESIGN_BANG_BANG,
    DESIGN_CONTINUOUS_FEEDBACK,
    DESIGN_ADIABATIC_TRACKING
} LyapunovDesignMethod;

/**
 * LyapunovFunction -- Core Lyapunov function structure
 *
 * V: H -> R+ (state space to non-negative reals)
 * V(target) = 0, V(state) > 0 for state != target
 * dV/dt = -k * W(state) <= 0
 */
typedef struct {
    LyapunovType type;
    LyapunovDesignMethod method;
    int    is_barrier;          /**< Barrier Lyapunov: constraints state within region */
    double barrier_boundary;    /**< V_max for barrier constraint */
    double convergence_rate;    /**< Exponential convergence rate gamma > 0 */
    double control_gain;        /**< Feedback gain kappa > 0 */
    double tolerance;           /**< Convergence tolerance epsilon > 0 */

    /* Target state specification */
    PureState     *target_pure;
    DensityMatrix *target_density;
    QuantumObservable *target_observable;

    /* State-dependent parameters */
    double current_value;       /**< V(psi(t)) evaluated */
    double current_derivative;  /**< dV/dt evaluated */
    int    is_decreasing;       /**< Flag: dV/dt <= -epsilon */

    /* History for convergence analysis */
    double *value_history;
    int    history_size;
    int    history_count;
} LyapunovFunction;

/* ================================================================
 * L2: LaSalle Invariance Principle Structures
 * ================================================================ */

/**
 * InvariantSet -- Set of states where dV/dt = 0
 *
 * LaSalle's principle: trajectories converge to the largest
 * invariant set contained in {x : dV/dt = 0}.
 */
typedef struct {
    int      max_states;
    int      n_states;
    PureState **states;
    double   *lyapunov_values;
    int      is_invariant;
} InvariantSet;

/**
 * ConvergenceAnalysis -- Full convergence analysis results
 */
typedef struct {
    double   final_value;        /**< V(t_final) */
    double   initial_value;      /**< V(0) */
    int      iterations;         /**< Steps to convergence */
    double   convergence_time;   /**< Physical time to converge */
    double   rate_estimate;      /**< Estimated convergence rate */
    int      converged;          /**< Whether tolerance was met */
    InvariantSet *limit_set;     /**< Limiting invariant set */
} ConvergenceAnalysis;

/* ================================================================
 * L1/L2: Lyapunov Function Construction
 * ================================================================ */

/**
 * Initialize a state-distance Lyapunov function
 *
 * V(psi) = 1 - |<psi_target|psi>|^2
 *
 * Properties:
 *   - V >= 0 with V = 0 iff psi = e^{i phi} psi_target
 *   - V <= 1 for normalized states
 *   - V is invariant under global phase changes
 *
 * This is the most commonly used Lyapunov function for pure-state
 * control tasks (state transfer / state preparation).
 */
int lyapunov_init_state_distance(LyapunovFunction *V,
                                  const PureState *target,
                                  LyapunovDesignMethod method,
                                  double control_gain);

/**
 * Initialize an observable-based Lyapunov function
 *
 * V(psi) = <psi|O|psi>  (or V(rho) = Tr(O rho))
 *
 * The observable O should have target state as its ground state
 * (minimum eigenvalue). Then minimizing V drives the system to the target.
 *
 * Common choices:
 *   - O = -|target><target|  (projective V = -|<psi|target>|^2)
 *   - O = H0  (energy minimization)
 *   - O = N  (particle number operator)
 */
int lyapunov_init_observable(LyapunovFunction *V,
                              const QuantumObservable *O,
                              double control_gain);

/**
 * Initialize a fidelity-based Lyapunov function (density matrix version)
 *
 * V(rho) = 1 - F(rho, rho_target)
 *
 * Where F is the Uhlmann fidelity. Works for mixed states and
 * open quantum systems.
 */
int lyapunov_init_fidelity(LyapunovFunction *V,
                            const DensityMatrix *target,
                            double control_gain);

/**
 * Initialize a trace-distance Lyapunov function
 *
 * V(rho) = 1/2 ||rho - rho_target||_1
 *
 * Operationally significant: directly related to distinguishability.
 */
int lyapunov_init_trace_distance(LyapunovFunction *V,
                                  const DensityMatrix *target,
                                  double control_gain);

/**
 * Initialize a barrier Lyapunov function
 *
 * V(rho) = -ln(det(rho)) or V(psi) = -ln(|<psi|psi_lower>|^2)
 *
 * Prevents the state from entering forbidden regions of state space.
 * Used when physical constraints must be respected.
 *
 * Reference: Ngo et al. (2005), "Barrier Lyapunov Functions"
 */
int lyapunov_init_barrier(LyapunovFunction *V,
                           const DensityMatrix *target,
                           double boundary,
                           double control_gain);

/**
 * Initialize an adaptive Lyapunov function
 *
 * The Lyapunov function parameters adapt based on the current state.
 * V_adaptive(psi, t) = V_base(psi) + alpha(t) * V_aux(psi)
 *
 * alpha(t) is updated based on convergence speed.
 */
int lyapunov_init_adaptive(LyapunovFunction *V,
                            const PureState *target,
                            double initial_gain,
                            double adaptation_rate);

/**
 * Free a Lyapunov function
 */
void lyapunov_free(LyapunovFunction *V);

/* ================================================================
 * L4: Core Theorems -- Lyapunov Evaluation
 * ================================================================ */

/**
 * Evaluate V(psi) for a pure state
 *
 * Returns the current value of the Lyapunov function.
 *
 * Theorem (Lyapunov Stability): If V(psi_target)=0, V(psi)>0 for
 * psi != psi_target, and dV/dt <= 0 along trajectories, then
 * psi_target is stable in the sense of Lyapunov.
 */
double lyapunov_evaluate_pure(const LyapunovFunction *V,
                               const PureState *psi);

/**
 * Evaluate V(rho) for a density matrix
 */
double lyapunov_evaluate_density(const LyapunovFunction *V,
                                  const DensityMatrix *rho);

/**
 * Compute dV/dt for a pure state under given control fields
 *
 * dV/dt = <psi| i[H(t), P] |psi>
 *
 * where P is the projector associated with V and
 * H(t) = H0 + sum_j u_j Hj is the total Hamiltonian.
 *
 * Physical interpretation: dV/dt measures how fast the system
 * moves towards (or away from) the target.
 *
 * @param V         Lyapunov function
 * @param psi       Current state
 * @param cs        Control system
 * @param fields    Control amplitudes u_j
 * @return          dV/dt (should be <= 0 for valid control design)
 */
double lyapunov_derivative_pure(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 const double *fields);

/**
 * Compute dV/dt for density matrix evolution
 *
 * For Lindblad dynamics: includes both Hamiltonian and dissipative terms.
 *
 * dV/dt = Tr( dV/drho * L(rho) )
 *
 * where L is the Lindblad superoperator.
 */
double lyapunov_derivative_density(const LyapunovFunction *V,
                                    const DensityMatrix *rho,
                                    const ControlSystem *cs,
                                    const double *fields);

/**
 * Compute the Hessian of the Lyapunov function (second variation)
 *
 * H_ij = d^2V / (du_i du_j)  evaluated at current state
 *
 * Useful for Newton-type optimization of control fields.
 */
int lyapunov_hessian(const LyapunovFunction *V,
                      const PureState *psi,
                      const ControlSystem *cs,
                      int n_controls,
                      double *hessian_matrix);

/* ================================================================
 * L5: Control Field Design Algorithms
 * ================================================================ */

/**
 * Design control fields using the Speed-Gradient method
 *
 * u_j = -k * d/dt (dV/du_j)  (for each control channel j)
 *
 * This ensures dV/dt <= 0 at each instant.
 * The speed-gradient method extends gradient descent to dynamical systems.
 *
 * Reference: Fradkov (2007), "Cybernetical Physics", Ch. 2
 */
int lyapunov_speed_gradient_control(const LyapunovFunction *V,
                                     const PureState *psi,
                                     const ControlSystem *cs,
                                     double *fields);

/**
 * Design control fields using Jurdjevic-Quinn method
 *
 * u_j = -<psi| i[Hj, P] |psi>  (proportional to the Lie derivative)
 *
 * This method uses the natural gradient on the Lie group structure.
 * Guarantees dV/dt = -sum_j (<psi| i[Hj, P] |psi>)^2 <= 0.
 *
 * Reference: Jurdjevic & Quinn (1978); adapted to quantum systems
 */
int lyapunov_jurdjevic_quinn_control(const LyapunovFunction *V,
                                      const PureState *psi,
                                      const ControlSystem *cs,
                                      double *fields);

/**
 * Design control fields using continuous feedback
 *
 * u_j = -k_j * <psi| i[Hj, P] |psi>
 *
 * The simplest and most widely used Lyapunov-based feedback.
 * For the state-distance Lyapunov V = 1 - |<psit|psi>|^2:
 *   u_j = -k_j * Im(<psit|Hj|psi> <psi|psit>)
 *
 * Reference: Mirrahimi & Rouchon (2004), eq. (18)
 */
int lyapunov_continuous_feedback(const LyapunovFunction *V,
                                  const PureState *psi,
                                  const ControlSystem *cs,
                                  double *fields);

/**
 * Design bang-bang control fields (sign-based switching)
 *
 * u_j = -U_max * sign(<psi| i[Hj, P] |psi>)  (if |switching_fn| > delta)
 * u_j = 0                                    (otherwise)
 *
 * Uses maximum available control amplitude for fastest convergence.
 * Includes hysteresis to prevent chattering.
 *
 * Reference: Grivopoulos & Bamieh (2003)
 */
int lyapunov_bang_bang_control(const LyapunovFunction *V,
                                const PureState *psi,
                                const ControlSystem *cs,
                                double *fields,
                                double hysteresis);

/**
 * Design adiabatic tracking control
 *
 * Uses Lyapunov method to track instantaneous eigenstates of
 * a slowly-varying Hamiltonian. Ensures the system remains in
 * the ground state as H(t) changes.
 *
 * Reference: Beauchard et al. (2007)
 */
int lyapunov_adiabatic_tracking(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 double *fields,
                                 double adiabatic_parameter);

/* ================================================================
 * L4: LaSalle Invariance Principle
 * ================================================================ */

/**
 * Identify the invariant set where dV/dt = 0
 *
 * For state-distance Lyapunov V = 1 - |<psit|psi>|^2:
 *   dV/dt = -2 * sum_j u_j * Im(<psit|Hj|psi> <psi|psit>)
 *
 * dV/dt = 0 when:
 *   (a) psi = e^{i phi} psi_t  (target reached)
 *   (b) All Lie derivatives vanish simultaneously (invariant submanifold)
 *
 * LaSalle's principle: if we can show that case (a) is the only
 * invariant subset of case (b), then global convergence is guaranteed.
 */
int lyapunov_find_invariant_set(const LyapunovFunction *V,
                                 const ControlSystem *cs,
                                 InvariantSet *inv_set);

/**
 * Check if a state belongs to the invariant set
 */
int lyapunov_is_in_invariant_set(const LyapunovFunction *V,
                                  const PureState *psi,
                                  const ControlSystem *cs,
                                  const InvariantSet *inv_set,
                                  double tol);

/**
 * Compute the basin of attraction
 *
 * Estimates the set of initial states from which the Lyapunov
 * control law drives the system to the target.
 *
 * @param V          Lyapunov function
 * @param cs         Control system
 * @param basin_size Output: number of sampled states in basin
 * @param fraction   Output: estimated basin fraction [0,1]
 */
int lyapunov_basin_of_attraction(const LyapunovFunction *V,
                                  const ControlSystem *cs,
                                  int n_samples,
                                  int *basin_size,
                                  double *fraction);

/**
 * Perform full convergence analysis
 *
 * Integrates the controlled dynamics from an initial state and
 * analyzes convergence properties: rate, limit set, basin verification.
 */
int lyapunov_convergence_analysis(const LyapunovFunction *V,
                                   const PureState *psi0,
                                   const ControlSystem *cs,
                                   double t_max, double dt,
                                   ConvergenceAnalysis *result);

/* ================================================================
 * L7: Applications -- Specialized Lyapunov Functions
 * ================================================================ */

/**
 * State transfer between orthogonal states
 *
 * V = 1 - |<1|psi>|^2 for target |1>, initial |0>
 * Control Hamiltonian: Hc proportional to sigma_x or sigma_y
 *
 * This is the canonical example of quantum Lyapunov control.
 * Achieves complete population transfer asymptotically.
 */
int lyapunov_state_transfer_setup(LyapunovFunction *V,
                                   ControlSystem *cs,
                                   int dim,
                                   int initial_level,
                                   int target_level);

/**
 * Maximally entangled state preparation
 *
 * V = 1 - F(rho, |Phi+><Phi+|) where |Phi+> = (|00>+|11>)/sqrt(2)
 *
 * For two-qubit entanglement generation via local controls.
 */
int lyapunov_entanglement_setup(LyapunovFunction *V,
                                 ControlSystem *cs,
                                 int n_qubits);

/**
 * Density matrix purification
 *
 * V = 1 - Tr(rho^2)  (maximize purity)
 *
 * Drives a mixed state towards the nearest pure state.
 * Used in error mitigation and state preparation from noisy inputs.
 */
int lyapunov_purification_setup(LyapunovFunction *V,
                                 ControlSystem *cs,
                                 int dim);

/* ================================================================
 * L8: Advanced Topics
 * ================================================================ */

/**
 * Stochastic Lyapunov control
 *
 * Handles Wiener process noise in control fields:
 *   u_j(t) = u_j^det(t) + sigma * dW_j(t)
 *
 * Uses stochastic Lyapunov analysis (Ito calculus).
 */
int lyapunov_stochastic_control(const LyapunovFunction *V,
                                 const PureState *psi,
                                 const ControlSystem *cs,
                                 double *fields,
                                 double noise_strength,
                                 double dt);

/**
 * Time-varying Lyapunov function
 *
 * V(t, psi) = V_0(psi) + f(t) * V_1(psi)
 *
 * Allows scheduled changes in the Lyapunov function during
 * the control process for improved convergence.
 */
int lyapunov_time_varying_update(LyapunovFunction *V,
                                  double time,
                                  const PureState *psi);

#endif /* QUANTUM_LYAPUNOV_H */
