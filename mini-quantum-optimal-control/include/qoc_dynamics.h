#ifndef QOC_DYNAMICS_H
#define QOC_DYNAMICS_H

#include "qoc_core.h"

/*
 * Quantum Optimal Control -- Dynamics Module
 *
 * Implements quantum time evolution under controlled Hamiltonians.
 *
 * L2 Core Concepts:
 *   - Schrodinger equation: i*hbar * d|psi>/dt = H(t)|psi>
 *   - Liouville-von Neumann: d(rho)/dt = -i/hbar * [H(t), rho]
 *   - Unitary propagator: U(t) = T exp(-i/hbar * integral_0^t H(s) ds)
 *   - Time-ordered exponential (Dyson series)
 *   - Interaction picture transformation
 *   - Trotter-Suzuki decomposition for simulation
 *
 * L4 Fundamental Laws:
 *   - Stone's theorem: one-to-one correspondence between
 *     strongly continuous one-parameter unitary groups and
 *     self-adjoint operators
 *   - Quantum Liouville theorem: unitary evolution preserves
 *     eigenvalues of density matrix (entropy conservation)
 *   - Noether's theorem for quantum systems: continuous
 *     symmetries yield conserved observables
 */

/* ============================================================================
 * L2: Time Evolution Methods
 * ============================================================================ */

/*
 * Compute the commutator [A, B] = A*B - B*A
 * For Hermitian A, B, the commutator is anti-Hermitian: [A,B]^dag = -[A,B]
 * Complexity: O(d^3) for d x d matrices
 */
void qoc_commutator(QOCMatrix* result, const QOCMatrix* A, const QOCMatrix* B);

/*
 * Compute the anti-commutator {A, B} = A*B + B*A
 * Complexity: O(d^3)
 */
void qoc_anticommutator(QOCMatrix* result, const QOCMatrix* A, const QOCMatrix* B);

/* ============================================================================
 * L4: Matrix Exponential ( essential for quantum evolution)
 *
 * For a Hamiltonian H (Hermitian), U = exp(-i*H*t/hbar) is unitary.
 * We use Pade approximation with scaling-and-squaring for stability.
 * ============================================================================ */

/*
 * Compute matrix exponential exp(A) using Pade approximant
 * with scaling-and-squaring (Al-Mohy & Higham, 2009).
 * Result is stored in 'result' (must be pre-allocated, square, same size as A).
 * Complexity: O(d^3 * log2(||A||))
 */
void qoc_matrix_exp(QOCMatrix* result, const QOCMatrix* A);

/*
 * Compute unitary propagator U = exp(-i * H * dt / hbar)
 * This is the fundamental building block of quantum simulation.
 * H must be Hermitian for U to be unitary.
 * Complexity: O(d^3) for d x d Hamiltonian
 */
void qoc_unitary_step(QOCMatrix* U, const QOCMatrix* H, double dt);

/* ============================================================================
 * L5: Schrodinger Equation Solvers
 * ============================================================================ */

/*
 * Evolve pure state |psi> under time-dependent Hamiltonian H(t).
 *
 * Uses 4th-order Runge-Kutta (RK4) for the Schrodinger equation:
 *   d|psi>/dt = -i/hbar * H(t) |psi>
 *
 * Parameters:
 *   psi       - initial state (modified in place to final state)
 *   H_series  - array of Hamiltonians at each time step [n_steps]
 *   n_steps   - number of time steps
 *   dt        - time step size
 *
 * Theorem (RK4 for Schrodinger):
 *   Local truncation error O(dt^5), global error O(dt^4) for smooth H(t).
 *   Unitarity is preserved to O(dt^5) per step.
 */
void qoc_schrodinger_rk4(QOCVector* psi, const QOCMatrix* H_series,
                         int n_steps, double dt);

/*
 * Evolve pure state using the split-operator (Trotter-Suzuki) method.
 *
 * For H = T + V, decompose:
 *   exp(-i*(T+V)*dt) ~ exp(-i*V*dt/2) * exp(-i*T*dt) * exp(-i*V*dt/2)
 *
 * This is explicitly unitary and symplectic.
 * Second-order Trotter error: O(dt^3) per step.
 *
 * Parameters:
 *   psi       - state vector (modified in place)
 *   H_drift   - time-independent drift Hamiltonian H0
 *   H_ctrl    - array of control Hamiltonians [n_ctrl]
 *   u         - control amplitudes at current time [n_ctrl]
 *   dt        - time step
 */
void qoc_schrodinger_trotter(QOCVector* psi, const QOCMatrix* H_drift,
                             const QOCMatrix* H_ctrl, const double* u,
                             int n_ctrl, double dt);

/*
 * Evolve using Chebyshev polynomial expansion of the propagator.
 *
 * U(dt) = exp(-i*H*dt) = sum_{k=0}^K c_k * T_k(-i*H*dt)
 *
 * where T_k are Chebyshev polynomials and K is chosen for desired accuracy.
 * This method is highly efficient for time-independent Hamiltonians
 * and preserves unitarity exactly (in exact arithmetic).
 */
void qoc_schrodinger_chebyshev(QOCVector* psi, const QOCMatrix* H,
                               double dt, int chebyshev_order);

/* ============================================================================
 * L5: Liouville-von Neumann (Density Matrix) Solvers
 * ============================================================================ */

/*
 * Evolve density matrix under H(t) using RK4:
 *   d(rho)/dt = -i/hbar * [H(t), rho]
 *
 * Preserves trace and Hermiticity to machine precision.
 *
 * Parameters:
 *   rho       - density matrix (modified in place)
 *   H_series  - Hamiltonian at each time step [n_steps]
 *   n_steps   - number of time steps
 *   dt        - time step size
 */
void qoc_liouville_rk4(QOCDensityMatrix* rho, const QOCMatrix* H_series,
                       int n_steps, double dt);

/* ============================================================================
 * L5: Full Evolution with Control Pulses
 * ============================================================================ */

/*
 * Simulate full quantum evolution under piecewise-constant control.
 *
 * H(t_j) = H0 + sum_{k=0}^{n_ctrl-1} u_{k,j} * H_k
 *
 * where u_{k,j} = pulse->amplitudes[k * n_steps + j] for step j.
 *
 * This is the workhorse for quantum optimal control:
 * given a control pulse, compute the resulting final state.
 *
 * Parameters:
 *   psi_out   - output state vector (allocated by caller)
 *   psi_init  - initial state vector
 *   system    - quantum system specification
 *   pulse     - control pulse discretization
 *   method    - 0=RK4, 1=Trotter, 2=Chebyshev
 */
void qoc_evolve_state(QOCVector* psi_out, const QOCVector* psi_init,
                      const QOCQuantumSystem* system,
                      const QOCControlPulse* pulse, int method);

/*
 * Compute the full propagator U(T,0) under piecewise-constant control.
 *
 * U(T,0) = U_N * U_{N-1} * ... * U_1
 * where U_j = exp(-i * H(t_j) * dt)
 *
 * Parameters:
 *   U         - output propagator (d x d, allocated by caller)
 *   system    - quantum system specification
 *   pulse     - control pulse discretization
 */
void qoc_compute_propagator(QOCPropagator* U, const QOCQuantumSystem* system,
                            const QOCControlPulse* pulse);

#endif /* QOC_DYNAMICS_H */
