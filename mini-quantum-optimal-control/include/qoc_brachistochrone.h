#ifndef QOC_BRACHISTOCHRONE_H
#define QOC_BRACHISTOCHRONE_H

#include "qoc_core.h"
#include "qoc_dynamics.h"

/*
 * Quantum Optimal Control -- Quantum Brachistochrone & Speed Limits
 *
 * The quantum brachistochrone problem asks:
 *   Given initial and target states/gates, what is the time-optimal
 *   control that achieves the transfer in minimum time T_min?
 *
 * This is the quantum analog of the classical brachistochrone problem
 * (curve of fastest descent).
 *
 * L4 Fundamental Laws (Quantum Speed Limits):
 *
 *   1. Mandelstam-Tamm bound (1945):
 *      T >= (hbar/Delta E) * arccos(|<psi_i|psi_f>|)
 *      where Delta E = sqrt(<H^2> - <H>^2) is the energy uncertainty.
 *
 *   2. Margolus-Levitin bound (1998):
 *      T >= (pi*hbar/2) / (E - E_0)
 *      where E = <H> is the average energy above ground state E_0.
 *
 *   Combined bound: T >= max(MT_bound, ML_bound)
 *
 *   3. Quantum speed limit for unitary gates:
 *      T >= (pi*hbar/2) / ||H_ctrl||_F
 *      where ||H||_F is the Frobenius norm of the control Hamiltonian.
 *
 * L6 Canonical Problems:
 *   - Time-optimal control of a two-level system (spin-1/2)
 *   - Minimum time for CNOT gate implementation
 *   - Quantum speed limit for state transfer in spin chains
 *
 * L8 Advanced Topics:
 *   - Geometric quantum speed limits (Aharonov-Anandan phase)
 *   - Speed limits for open quantum systems
 *   - Trade-off between speed and fidelity
 */

/* ============================================================================
 * L4: Quantum Speed Limit Computation
 * ============================================================================ */

/*
 * Compute the Mandelstam-Tamm quantum speed limit.
 *
 * Formula: T_MT = (hbar / Delta_E) * arccos(|<psi_i|psi_f>|)
 *
 * This bound is tight for time-independent Hamiltonians
 * that generate the geodesic path between initial and final states.
 *
 * Parameters:
 *   psi_init    - initial state |psi_i>
 *   psi_target  - final state |psi_f>
 *   delta_e     - energy uncertainty Delta E = sqrt(<H^2> - <H>^2)
 *
 * Returns: T_MT in seconds
 */
double qoc_speed_limit_mandelstam_tamm(const QOCVector* psi_init,
                                       const QOCVector* psi_target,
                                       double delta_e);

/*
 * Compute the Margolus-Levitin quantum speed limit.
 *
 * Formula: T_ML = (pi * hbar / 2) / (E_avg - E_0)
 *
 * Parameters:
 *   psi_init   - initial state (used to compute <H>)
 *   H          - Hamiltonian for energy expectation
 *   e_ground   - ground state energy E_0
 *
 * Returns: T_ML in seconds
 */
double qoc_speed_limit_margolus_levitin(const QOCVector* psi_init,
                                        const QOCMatrix* H,
                                        double e_ground);

/*
 * Combined quantum speed limit (tightest known bound).
 *
 * T_min_theory = max(T_MT, T_ML)
 *
 * This provides a theoretical lower bound on the minimum time
 * required to achieve perfect state transfer.
 */
double qoc_speed_limit_combined(const QOCVector* psi_init,
                                const QOCVector* psi_target,
                                const QOCMatrix* H,
                                double e_ground, double delta_e);

/*
 * Compute the quantum speed limit for unitary gate synthesis.
 *
 * For a target gate U_target, the minimum time is bounded by:
 *   T >= (hbar / ||H_ctrl||_F) * ||log(U_target)||_F
 *
 * where log(U) is the principal matrix logarithm.
 *
 * Parameters:
 *   U_target    - target unitary gate (d x d matrix)
 *   H_ctrl_norm - Frobenius norm of the control Hamiltonian ||H_ctrl||_F
 *   dimension   - Hilbert space dimension d
 *
 * Returns: T_min in seconds
 */
double qoc_speed_limit_gate(const QOCMatrix* U_target,
                            double H_ctrl_norm, int dimension);

/* ============================================================================
 * L6: Quantum Brachistochrone Equation Solver
 * ============================================================================ */

/*
 * Solve the quantum brachistochrone equation for a two-level system.
 *
 * For a spin-1/2 system with Hamiltonian:
 *   H(t) = omega_x(t) * sigma_x + omega_y(t) * sigma_y
 *
 * The time-optimal trajectory follows a geodesic on the Bloch sphere,
 * which is a great-circle arc. The optimal control is:
 *   omega_x(t) = Omega * cos(phi)
 *   omega_y(t) = Omega * sin(phi)
 *
 * where Omega is the maximum allowed Rabi frequency and phi is
 * the angle of the great-circle arc.
 *
 * Parameters:
 *   pulse        - output optimal pulse (allocated by caller)
 *   psi_init     - initial state (on Bloch sphere)
 *   psi_target   - target state (on Bloch sphere)
 *   omega_max    - maximum Rabi frequency constraint
 *   n_steps      - number of time steps for discretization
 */
void qoc_brachistochrone_twolevel(QOCControlPulse* pulse,
                                  const QOCVector* psi_init,
                                  const QOCVector* psi_target,
                                  double omega_max, int n_steps);

/*
 * Verify that a trajectory satisfies the quantum brachistochrone
 * necessary conditions.
 *
 * The quantum brachistochrone equation:
 *   d/dt (dL/du_dot) - dL/du = 0
 *
 * where L = <psi| i*hbar*d/dt - H(u) |psi>
 *
 * Returns: residual norm (0 means exact solution)
 */
double qoc_brachistochrone_verify(const QOCVector* psi_trajectory,
                                  const QOCControlPulse* pulse,
                                  const QOCQuantumSystem* system);

/*
 * Compute the Fubini-Study distance between two pure states:
 *   d_FS(psi, phi) = arccos(|<psi|phi>|)
 *
 * This is the natural Riemannian metric on projective Hilbert space.
 * The quantum brachistochrone minimizes time subject to a bound on
 * the speed through Fubini-Study space.
 *
 * Parameters:
 *   psi, phi - normalized state vectors
 *
 * Returns: Fubini-Study distance in radians [0, pi/2]
 */
double qoc_fubini_study_distance(const QOCVector* psi, const QOCVector* phi);

/*
 * Compute the Fubini-Study metric (quantum Fisher information)
 * along a given direction.
 *
 * For a state |psi> and tangent vector |dpsi>:
 *   g_FS(dpsi) = <dpsi|dpsi> - |<psi|dpsi>|^2
 *
 * This metric quantifies the "speed" of quantum evolution.
 * The time-optimal trajectory maximizes g_FS at each point.
 */
double qoc_fubini_study_metric(const QOCVector* psi, const QOCVector* dpsi);

#endif /* QOC_BRACHISTOCHRONE_H */
