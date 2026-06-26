#ifndef QOC_OPTIMAL_H
#define QOC_OPTIMAL_H

#include "qoc_core.h"
#include "qoc_dynamics.h"

/*
 * Quantum Optimal Control -- Optimization Engine
 *
 * L2 Core Concepts:
 *   - Objective functional J[u] mapping control pulses to real numbers
 *   - Gradient of J with respect to control parameters
 *   - First-order necessary conditions (Pontryagin's Minimum Principle)
 *   - Adjoint state method for gradient computation
 *   - Monotonic convergence criteria
 *
 * L4 Fundamental Laws:
 *   - Pontryagin's Maximum Principle (PMP) for quantum systems:
 *     The optimal control u*(t) minimizes the control Hamiltonian
 *     H_c(p,psi,u) = p^dag * (-i/hbar)*H(u)*psi at each time t
 *   - Gradient formula from adjoint method:
 *     dJ/du_k(t) = -2 * Im[ <chi(t)| H_k |psi(t)> ]
 *     where chi(t) is the adjoint state (costate)
 */

/* ============================================================================
 * L2: Objective Functionals
 * ============================================================================ */

/*
 * State fidelity cost: J = 1 - |<psi_target|psi(T)>|^2
 *
 * This is the standard cost for state-to-state transfer problems.
 * J = 0 means perfect transfer achieved.
 * J > 0 measures infidelity.
 *
 * Reference: Khaneja et al. (2005), JMR 172, 296-305
 */
double qoc_cost_state_fidelity(const QOCVector* psi_final,
                               const QOCVector* psi_target);

/*
 * Gate fidelity cost: J = 1 - |Tr(U_target^dag * U(T))|^2 / d^2
 *
 * Used for unitary gate synthesis problems.
 * U_target is the desired unitary operation.
 * J = 0 means perfect gate implemented.
 *
 * Reference: Palao & Kosloff (2002), PRL 89, 188301
 */
double qoc_cost_gate_fidelity(const QOCPropagator* U_final,
                              const QOCMatrix* U_target);

/*
 * Observable expectation cost:
 *   J = 1 - Tr(O * rho(T))   (maximizing expectation)
 * or
 *   J = |Tr(O * rho(T)) - target_value|^2
 *
 * Reference: Brif et al. (2010), New J. Phys. 12, 075008
 */
double qoc_cost_observable(const QOCDensityMatrix* rho_final,
                           const QOCMatrix* observable,
                           double target_value);

/*
 * Control energy penalty (L2 regularization):
 *   J_energy = sum_{k,j} |u_{k,j}|^2 * dt
 *
 * Penalizes large amplitude controls. Essential for experimental
 * feasibility since hardware has maximum power constraints.
 */
double qoc_cost_energy(const QOCControlPulse* pulse);

/*
 * Total cost with multi-objective weighting:
 *   J_total = w_fid * J_fidelity + w_energy * J_energy
 */
double qoc_cost_total(const QOCVector* psi_final,
                      const QOCVector* psi_target,
                      const QOCControlPulse* pulse,
                      double w_fidelity, double w_energy);

/* ============================================================================
 * L4: Pontryagin's Minimum Principle for Quantum Systems
 * ============================================================================ */

/*
 * Compute the control Hamiltonian (Pontryagin function):
 *   H_c(psi, chi, u) = <chi| (-i/hbar) * H(u) |psi>
 *
 * where chi is the costate (adjoint state).
 * The PMP states that the optimal u*(t) minimizes H_c pointwise.
 *
 * Theorem (Pontryagin for bilinear quantum control):
 *   For H(t) = H0 + sum u_k(t) H_k, the optimal control satisfies:
 *   u*_k(t) = -Im[ <chi(t)| H_k |psi(t)> ] / lambda  (for L2 penalty)
 *   where lambda is the energy penalty weight.
 */
QOCComplex qoc_control_hamiltonian(const QOCVector* psi,
                                   const QOCVector* chi,
                                   const QOCMatrix* H0,
                                   const QOCMatrix* Hk,
                                   double uk);

/*
 * Solve the adjoint equation backward in time:
 *   d(chi)/dt = -i/hbar * H(t) * chi
 *   chi(T) = dJ/d(psi(T))
 *
 * For state fidelity cost:
 *   chi(T) = - <psi_target|psi(T)> * psi_target
 *
 * Parameters:
 *   chi       - adjoint state (modified in place, backward evolution)
 *   psi_fwd   - forward states at each time step [n_steps+1]
 *   H_series  - Hamiltonians at each time step [n_steps]
 *   n_steps   - number of time steps
 *   dt        - time step
 *   psi_target - target state
 */
void qoc_adjoint_evolution(QOCVector* chi, const QOCVector* psi_fwd,
                           const QOCMatrix* H_series, int n_steps,
                           double dt, const QOCVector* psi_target);

/* ============================================================================
 * L5: Gradient Computation
 * ============================================================================ */

/*
 * Compute the gradient of the state-fidelity cost with respect to
 * control pulse amplitudes using the adjoint method.
 *
 * Formula (adjoint gradient):
 *   dJ/du_{k,j} = -2 * dt * Im[ <chi_j| H_k |psi_j> ]
 *
 * where psi_j is the forward state at time step j,
 * and chi_j is the adjoint state at time step j.
 *
 * This is O(n_steps * n_ctrl * d^2) using the adjoint method,
 * compared to O(n_steps^2 * n_ctrl * d^3) for finite differences.
 *
 * Reference: Khaneja et al. (2005), JMR 172, 296
 *
 * Parameters:
 *   gradient    - output gradient array [n_ctrl * n_steps]
 *   psi_states  - forward states at each time step [n_steps+1]
 *   chi_states  - adjoint states at each time step [n_steps+1]
 *   H_ctrl      - control Hamiltonians [n_ctrl]
 *   n_ctrl      - number of control channels
 *   n_steps     - number of time steps
 *   dt          - time step
 *   energy_weight - regularization weight for energy penalty
 *   pulse       - current control pulse (for energy gradient)
 */
void qoc_gradient_adjoint(double* gradient,
                          const QOCVector* psi_states,
                          const QOCVector* chi_states,
                          const QOCHermitian* H_ctrl,
                          int n_ctrl, int n_steps, double dt,
                          double energy_weight,
                          const QOCControlPulse* pulse);

/*
 * Verify gradient using finite differences (for debugging/testing).
 *
 * Uses central differences:
 *   dJ/du_k = (J(u + eps*e_k) - J(u - eps*e_k)) / (2*eps)
 *
 * Complexity: O(n_steps * n_ctrl * d^3) per gradient component.
 * NOT recommended for production optimization.
 *
 * Parameters:
 *   fd_gradient - output finite-difference gradient
 *   psi_init    - initial state
 *   psi_target  - target state
 *   system      - quantum system
 *   pulse       - current control pulse
 *   eps         - finite difference step (suggest 1e-6)
 */
void qoc_gradient_finite_diff(double* fd_gradient,
                              const QOCVector* psi_init,
                              const QOCVector* psi_target,
                              const QOCQuantumSystem* system,
                              const QOCControlPulse* pulse,
                              double eps);

/*
 * Compare adjoint gradient with finite-difference gradient.
 * Returns the relative L2 error: ||g_adj - g_fd|| / ||g_fd||
 *
 * A relative error < 1e-4 confirms correct adjoint implementation.
 */
double qoc_gradient_verify(const QOCVector* psi_init,
                           const QOCVector* psi_target,
                           const QOCQuantumSystem* system,
                           const QOCControlPulse* pulse,
                           double eps);

/* ============================================================================
 * L5: Line Search Methods
 * ============================================================================ */

/*
 * Backtracking line search with Armijo condition:
 *   J(u + alpha * d) <= J(u) + c * alpha * grad^T * d
 *
 * Parameters:
 *   alpha      - output step size
 *   psi_init   - initial state
 *   psi_target - target state
 *   system     - quantum system
 *   pulse      - current pulse (u)
 *   direction  - search direction (negative gradient)
 *   alpha_init - initial step size guess
 *   c          - Armijo constant (typically 1e-4)
 *   tau        - backtracking factor (typically 0.5)
 *   max_iter   - maximum backtracking iterations
 */
double qoc_backtracking_line_search(
    const QOCVector* psi_init, const QOCVector* psi_target,
    const QOCQuantumSystem* system, QOCControlPulse* pulse,
    const double* direction, double alpha_init,
    double c, double tau, int max_iter);

#endif /* QOC_OPTIMAL_H */
