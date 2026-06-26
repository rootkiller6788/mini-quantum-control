#ifndef QOC_KROTOV_H
#define QOC_KROTOV_H

#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_optimal.h"

/*
 * Quantum Optimal Control -- Krotov Method
 *
 * The Krotov method is a monotonically convergent iterative algorithm
 * for quantum optimal control. Unlike GRAPE (which is gradient-based),
 * Krotov's method guarantees monotonic improvement at each iteration
 * through a carefully constructed update formula.
 *
 * L5 Algorithm:
 *   Krotov's method is based on the global optimization principle:
 *   given a current control u^(i), the improved control u^(i+1) is
 *   constructed to guarantee J[u^(i+1)] <= J[u^(i)].
 *
 * Key references:
 *   Krotov & Feldman (1983): Iterative method for solving optimal
 *     control problems. Eng. Cybernetics 21, 123-130.
 *   Somloi, Kazakov & Tannor (1993): Controlled dissociation of I2
 *     via optical pulses. Chem. Phys. 172, 85-98.
 *   Palao & Kosloff (2003): Optimal control theory for unitary
 *     transformations. PRA 68, 062308.
 *   Reich, Ndong & Koch (2012): Monotonically convergent optimization
 *     in quantum control using Krotov's method. J. Chem. Phys. 136.
 *
 * L4 Fundamental Law (Krotov's Global Improvement Principle):
 *   For a cost functional of the form:
 *     J[u] = J_T[psi(T)] + integral_0^T L(psi, u, t) dt
 *   if u^(i+1) maximizes the function:
 *     Phi(psi^(i), chi^(i), u, t) = <chi|H(u)|psi> - L(psi, u, t)
 *   then J[u^(i+1)] <= J[u^(i)].
 *
 * L8 Advanced Topic:
 *   Krotov's method can be extended to open quantum systems (Lindblad
 *   dynamics) and combined with time-dependent targets for robust
 *   control against parameter uncertainties.
 */

/* ============================================================================
 * L5: Krotov Method Configuration and Implementation
 * ============================================================================ */

typedef struct {
    int max_iterations;         /* Maximum number of Krotov iterations */
    double cost_tol;            /* Cost convergence tolerance */
    double lambda_a;            /* Update parameter for each control channel */
    double* lambda_per_channel; /* Per-channel lambda (NULL = use lambda_a) */
    int n_channels;             /* Number of control channels */
    bool verbose;               /* Print iteration diagnostics */
    double pulse_scale;         /* Scaling factor for pulse updates */
    bool use_sequential;        /* Sequential (true) vs concurrent (false) update */
} QOCKrotovConfig;

/*
 * Initialize default Krotov configuration.
 *
 * Defaults:
 *   max_iterations = 200
 *   cost_tol       = 1e-8
 *   lambda_a       = 1.0
 *   pulse_scale    = 0.1
 *   use_sequential = true (sequential update converges faster)
 */
void qoc_krotov_config_default(QOCKrotovConfig* config);

/*
 * Run the Krotov optimization for state-to-state transfer.
 *
 * Algorithm per iteration i:
 *   1. Forward propagation with u^(i) to get psi^(i)(t)
 *   2. Compute costate chi^(i)(t) by backward propagation
 *   3. For each time step j, compute improved control:
 *      u^(i+1)_k(t_j) = u^(i)_k(t_j) +
 *          (1/lambda_k) * Im[ <chi^(i)(t_j)| H_k |psi^(i)(t_j)> ]
 *   4. (Optional sequential mode:) Use updated u for remaining steps
 *   5. Check convergence: |J^(i+1) - J^(i)| < cost_tol
 *
 * Parameters:
 *   result     - optimization result (allocated, filled by this function)
 *   psi_init   - initial quantum state
 *   psi_target - target quantum state
 *   system     - quantum system specification
 *   pulse      - control pulse (initial guess, modified in place)
 *   config     - Krotov hyperparameters
 */
void qoc_krotov_optimize(QOCOptimizationResult* result,
                         const QOCVector* psi_init,
                         const QOCVector* psi_target,
                         const QOCQuantumSystem* system,
                         QOCControlPulse* pulse,
                         const QOCKrotovConfig* config);

/*
 * Krotov optimization for density matrix (mixed state) targets.
 *
 * Useful for:
 *   - Preparing thermal states
 *   - Open system control with Lindblad dynamics
 *   - Ensemble control (control of inhomogeneous ensembles)
 *
 * The update formula uses the density matrix and its adjoint:
 *   d(rho)/dt = -i[H(u), rho] + L_D(rho)
 *   d(sigma)/dt = -i[H(u), sigma] - L_D^dag(sigma)
 */
void qoc_krotov_density_optimize(QOCOptimizationResult* result,
                                 const QOCDensityMatrix* rho_init,
                                 const QOCDensityMatrix* rho_target,
                                 const QOCQuantumSystem* system,
                                 QOCControlPulse* pulse,
                                 const QOCKrotovConfig* config);

/*
 * Compare GRAPE vs Krotov convergence on the same problem.
 *
 * Runs both methods and reports:
 *   - Final cost achieved
 *   - Number of iterations to convergence
 *   - Wall-clock time
 *   - Whether monotonic convergence was observed
 *
 * Returns a structure with comparison metrics.
 */
typedef struct {
    double grape_final_cost;
    double krotov_final_cost;
    int grape_iterations;
    int krotov_iterations;
    double grape_time_ms;
    double krotov_time_ms;
    bool grape_monotonic;
    bool krotov_monotonic;
    char winner[16];  /* "GRAPE", "KROTOV", or "TIE" */
} QOCMethodComparison;

void qoc_compare_methods(QOCMethodComparison* comparison,
                         const QOCVector* psi_init,
                         const QOCVector* psi_target,
                         const QOCQuantumSystem* system,
                         QOCControlPulse* pulse);

#endif /* QOC_KROTOV_H */
