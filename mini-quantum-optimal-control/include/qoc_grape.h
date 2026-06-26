#ifndef QOC_GRAPE_H
#define QOC_GRAPE_H

#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_optimal.h"

/*
 * Quantum Optimal Control -- GRAPE Algorithm
 *
 * GRAPE = GRadient Ascent Pulse Engineering
 *
 * Introduced by Khaneja, Reiss, Kehlet, Schulte-Herbruggen & Glaser (2005)
 * in Journal of Magnetic Resonance 172, 296-305.
 *
 * L5 Algorithm:
 *   GRAPE is a first-order gradient-based optimization method for
 *   quantum optimal control. It discretizes the control pulse into
 *   piecewise-constant segments and computes the gradient of the
 *   objective functional with respect to each segment's amplitude
 *   using the adjoint method.
 *
 * Core idea:
 *   1. Forward propagation: compute psi(t_j) for j = 0..N
 *   2. Backward propagation: compute chi(t_j) for j = N..0
 *   3. Gradient: dJ/du_{k,j} = -2*dt*Im[<chi_j|H_k|psi_j>]
 *   4. Update: u_{k,j} <- u_{k,j} + alpha * dJ/du_{k,j}
 *
 * Convergence properties:
 *   - For sufficiently small step sizes, GRAPE converges monotonically
 *   - Convergence rate is linear (first-order method)
 *   - Can be accelerated by conjugate gradient or quasi-Newton methods
 *
 * L7 Application:
 *   GRAPE is widely used in NMR spectroscopy, MRI pulse design,
 *   superconducting qubit control (IBM Q, Google Sycamore),
 *   trapped-ion quantum computing, and NV center control.
 */

/* ============================================================================
 * L5: GRAPE Algorithm Configuration and Execution
 * ============================================================================ */

/* GRAPE optimization hyperparameters */
typedef struct {
    int max_iterations;         /* Maximum number of gradient ascent steps */
    double gradient_tol;        /* Convergence threshold: ||grad|| < tol */
    double cost_tol;            /* Cost improvement threshold: |delta J| < tol */
    double step_size;           /* Initial gradient step size (learning rate) */
    double energy_weight;       /* Regularization: penalty weight on ||u||^2 */
    double min_step;            /* Minimum allowed step size */
    double max_step;            /* Maximum allowed step size */
    bool verbose;               /* Print iteration diagnostics */
    bool use_line_search;       /* Use backtracking line search */
    double armijo_c;            /* Armijo constant for line search */
    double armijo_tau;          /* Backtracking factor */
    int ls_max_iter;            /* Max line search iterations */
} QOCGrapeConfig;

/*
 * Initialize default GRAPE configuration.
 *
 * Sensible defaults:
 *   max_iterations = 500
 *   gradient_tol   = 1e-6
 *   cost_tol       = 1e-8
 *   step_size      = 0.1
 *   energy_weight  = 0.001
 *   use_line_search = true
 */
void qoc_grape_config_default(QOCGrapeConfig* config);

/*
 * Run the GRAPE optimization for state-to-state transfer.
 *
 * This is the main entry point for GRAPE-based quantum optimal control.
 *
 * Algorithm:
 *   while not converged:
 *     1. Forward propagate to get psi_j for all j
 *     2. Compute cost J = 1 - |<psi_target|psi_N>|^2 + lambda*||u||^2
 *     3. If J converged, break
 *     4. Backward propagate adjoint to get chi_j for all j
 *     5. Compute gradient via adjoint method
 *     6. Line search or fixed step for update direction
 *     7. Update pulse: u <- u + alpha * gradient
 *     8. Apply amplitude constraints (clip to [min, max])
 *     9. Check convergence criteria
 *
 * Parameters:
 *   result     - optimization result (allocated, filled by this function)
 *   psi_init   - initial quantum state |psi(0)>
 *   psi_target - target quantum state |psi_target>
 *   system     - quantum system specification
 *   pulse      - initial guess for control pulse (modified in place)
 *   config     - GRAPE hyperparameters
 *
 * Returns: convergence status via result->status
 */
void qoc_grape_optimize(QOCOptimizationResult* result,
                        const QOCVector* psi_init,
                        const QOCVector* psi_target,
                        const QOCQuantumSystem* system,
                        QOCControlPulse* pulse,
                        const QOCGrapeConfig* config);

/*
 * GRAPE for unitary gate synthesis.
 *
 * Instead of state fidelity, optimizes gate fidelity:
 *   J = 1 - |Tr(U_target^dag * U(T))|^2 / d^2
 *
 * The adjoint gradient formula is modified for gate optimization.
 *
 * Parameters:
 *   result     - optimization result
 *   U_target   - target unitary gate (d x d matrix)
 *   system     - quantum system specification
 *   pulse      - control pulse (initial guess, modified in place)
 *   config     - GRAPE hyperparameters
 */
void qoc_grape_gate_optimize(QOCOptimizationResult* result,
                             const QOCMatrix* U_target,
                             const QOCQuantumSystem* system,
                             QOCControlPulse* pulse,
                             const QOCGrapeConfig* config);

/*
 * GRAPE with monotonic convergence guarantee (Krotov-type update).
 *
 * Uses the Krotov-inspired update formula:
 *   u_{k,j}^{new} = u_{k,j}^{old} +
 *       alpha * Im[<chi_j| H_k |psi_j^{new}>] / lambda
 *
 * This guarantees J^{i+1} <= J^i (monotonic convergence).
 *
 * Reference: Reich, Ndong & Koch (2012), J. Chem. Phys. 136, 104103
 */
void qoc_grape_monotonic(QOCOptimizationResult* result,
                         const QOCVector* psi_init,
                         const QOCVector* psi_target,
                         const QOCQuantumSystem* system,
                         QOCControlPulse* pulse,
                         const QOCGrapeConfig* config);

#endif /* QOC_GRAPE_H */
