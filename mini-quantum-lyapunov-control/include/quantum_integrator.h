/**
 * quantum_integrator.h -- Numerical Integration of Quantum Dynamics
 *
 * Integrators for Schrodinger equation, Liouville-von Neumann equation,
 * and Lindblad master equation with time-dependent control fields.
 *
 * Course Mapping:
 *   - MIT 6.841: Simulation of quantum systems
 *   - Caltech CS 154: Numerical methods for quantum dynamics
 */

#ifndef QUANTUM_INTEGRATOR_H
#define QUANTUM_INTEGRATOR_H

#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_control.h"
#include <complex.h>

/* === Integrator Types === */

typedef enum {
    INTEGRATOR_EULER,
    INTEGRATOR_RK4,
    INTEGRATOR_RK45_ADAPTIVE,
    INTEGRATOR_CHEBYSHEV,
    INTEGRATOR_LANCZOS,
    INTEGRATOR_SPLIT_OPERATOR,
    INTEGRATOR_CRANK_NICOLSON,
    INTEGRATOR_MATRIX_EXPONENTIAL,
    INTEGRATOR_STRANG_SPLITTING,
    INTEGRATOR_SUZUKI_TROTTER_4
} IntegratorType;

typedef struct {
    IntegratorType type;
    double dt;
    double t_current;
    double t_final;
    int    n_steps;
    int    current_step;

    /* Adaptive step control */
    double atol;
    double rtol;
    double dt_min;
    double dt_max;
    int    adaptive;

    /* Lanczos parameters */
    int    lanczos_krylov_dim;

    /* Chebyshev parameters */
    double chebyshev_spectral_range;
    int    chebyshev_order;

    /* Split-operator specific */
    int    split_order;

    /* Performance tracking */
    int    matrix_multiplies;
    int    hamiltonian_evals;
    double wall_time;
} IntegratorConfig;

/* === Pure State Integration === */

/**
 * Integrate Schrodinger equation: i d|psi>/dt = H(t) |psi>
 *
 * H(t) = H0 + sum_j u_j(t) Hj
 *
 * Control fields u_j(t) are provided via callback.
 * The integrator advances the state from t_current to t_final.
 *
 * Returns 0 on success, -1 on integration failure.
 */
int integrate_schrodinger(PureState *psi,
                           const ControlSystem *cs,
                           const ControlSequence *ctrl,
                           IntegratorConfig *cfg);

/**
 * Single step of RK4 for Schrodinger equation
 *
 * k1 = -i*dt * H(t) * psi
 * k2 = -i*dt * H(t+dt/2) * (psi + k1/2)
 * k3 = -i*dt * H(t+dt/2) * (psi + k2/2)
 * k4 = -i*dt * H(t+dt) * (psi + k3)
 * psi_new = psi + (k1 + 2*k2 + 2*k3 + k4)/6
 */
int rk4_step_schrodinger(PureState *psi, const ControlSystem *cs,
                          const double *fields, double t, double dt);

/* === Density Matrix Integration === */

/**
 * Integrate Liouville-von Neumann equation: d(rho)/dt = -i[H(t), rho]
 */
int integrate_liouville(DensityMatrix *rho,
                         const ControlSystem *cs,
                         const ControlSequence *ctrl,
                         IntegratorConfig *cfg);

int rk4_step_liouville(DensityMatrix *rho, const ControlSystem *cs,
                        const double *fields, double t, double dt);

/* === Open System Integration (Lindblad) === */

/**
 * Integrate Lindblad master equation:
 * d(rho)/dt = -i[H(t), rho] + sum_k (L_k rho L_k^dag - 1/2{L_k^dag L_k, rho})
 *
 * Lindblad operators L_k model coupling to environment.
 */
int integrate_lindblad(DensityMatrix *rho,
                        const ControlSystem *cs,
                        const ControlSequence *ctrl,
                        const double complex **lindblad_ops,
                        const double *gamma_rates,
                        int n_lindblad,
                        IntegratorConfig *cfg);

/* === Closed-Loop (Feedback) Integration === */

/**
 * Integrate with Lyapunov feedback control
 *
 * At each time step:
 *   1. Compute control fields u_j = -k_j * Im(<psit|Hj|psi> <psi|psit>)
 *   2. Evolve state with these fields
 *   3. Check convergence
 *
 * This is the primary simulation loop for Lyapunov-based quantum control.
 */
int integrate_lyapunov_feedback(PureState *psi,
                                 const LyapunovFunction *V,
                                 const ControlSystem *cs,
                                 IntegratorConfig *cfg,
                                 ConvergenceAnalysis *conv);

/* === Specialized Integrators === */

/**
 * Chebyshev propagator for time-independent Hamiltonians
 *
 * Expands exp(-iHt) in Chebyshev polynomials of H.
 * Highly efficient for large sparse systems (replaces matrix exponential).
 *
 * U(t) = exp(-iHt) approx sum_{k=0}^{K} c_k(t) T_k(H_tilde)
 *
 * Reference: Tal-Ezer & Kosloff (1984), J. Chem. Phys.
 */
int integrate_chebyshev(PureState *psi, const Hamiltonian *H,
                         double t, int order,
                         double spectral_range);

/**
 * Lanczos propagator for large sparse Hamiltonians
 *
 * Projects dynamics onto Krylov subspace K_m = span{|psi>, H|psi>, ..., H^{m-1}|psi>}
 * and exponentiates the reduced m x m tridiagonal matrix.
 *
 * Reference: Park & Light (1986), J. Chem. Phys.
 */
int integrate_lanczos(PureState *psi, const ControlSystem *cs,
                       const double *fields, double dt,
                       int krylov_dim);

/**
 * Split-operator method (Strang splitting)
 *
 * For H = T + V (kinetic + potential):
 *   U(dt) approx exp(-i V dt/2) exp(-i T dt) exp(-i V dt/2)
 *
 * Error O(dt^3), unitary by construction.
 */
int integrate_split_operator(PureState *psi,
                              const Hamiltonian *H_kinetic,
                              const Hamiltonian *H_potential,
                              double dt);

/**
 * Suzuki-Trotter 4th-order splitting
 *
 * U(dt) = S_4(p1*dt) * S_4(p2*dt) * S_4(p3*dt) * S_4(p4*dt) * S_4(p5*dt)
 *
 * Error O(dt^5), unitary by construction.
 * Reference: Suzuki (1990), Phys. Lett. A
 */
int integrate_suzuki_trotter_4(PureState *psi,
                                const Hamiltonian *H_even,
                                const Hamiltonian *H_odd,
                                double dt);

/* === Integrator Utilities === */

void integrator_config_init(IntegratorConfig *cfg, IntegratorType type,
                             double dt, double t_final);
void integrator_config_set_adaptive(IntegratorConfig *cfg,
                                     double atol, double rtol,
                                     double dt_min, double dt_max);
int  integrator_step_count(const IntegratorConfig *cfg);
void integrator_print_stats(const IntegratorConfig *cfg);

#endif /* QUANTUM_INTEGRATOR_H */
