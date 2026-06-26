/**
 * quantum_control.h -- Control Field Design and Optimization
 *
 * Quantum optimal control: design time-dependent control fields
 * u(t) to steer quantum dynamics towards desired objectives.
 *
 * Methods include: GRAPE (gradient ascent pulse engineering),
 * Krotov (monotonic convergence), CRAB (chopped random basis),
 * and direct Lyapunov feedback control.
 *
 * Course Mapping:
 *   - MIT 6.841: Quantum control, optimal control theory
 *   - Stanford CS358: Circuit complexity and control
 *   - Caltech CS 154: Control limits and complexity
 */

#ifndef QUANTUM_CONTROL_H
#define QUANTUM_CONTROL_H

#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include <complex.h>

/* === Control Pulse Representation === */

typedef enum {
    PULSE_CONSTANT,
    PULSE_GAUSSIAN,
    PULSE_SINUSOIDAL,
    PULSE_SINC,
    PULSE_DRAG,
    PULSE_CHIRPED,
    PULSE_PIECEWISE_CONSTANT,
    PULSE_SPLINE,
    PULSE_ARBITRARY
} PulseShape;

typedef struct {
    int      n_points;
    double   t_start;
    double   t_end;
    double   dt;
    double   *values;
    PulseShape shape;
    double   amplitude;
    double   frequency;
    double   phase;
    double   width;
    double   chirp_rate;
    char     *label;
} ControlPulse;

typedef struct {
    int         n_pulses;
    ControlPulse **pulses;
    double      *current_amplitudes;
    double      t_current;
    int         n_points_total;
} ControlSequence;

/* === L5: Pulse Construction === */

int  control_pulse_init(ControlPulse *p, int n_points,
                         double t_start, double t_end,
                         PulseShape shape);
void control_pulse_free(ControlPulse *p);
int  control_pulse_copy(ControlPulse *dest, const ControlPulse *src);

/** Generate standard pulse shapes */
int control_pulse_constant(ControlPulse *p, double amplitude);
int control_pulse_gaussian(ControlPulse *p, double amp, double center, double sigma);
int control_pulse_sinusoidal(ControlPulse *p, double amp, double freq, double phase);
int control_pulse_piecewise_constant(ControlPulse *p, const double *amps,
                                      int n_pieces);
int control_pulse_drag(ControlPulse *p, double amp, double sigma,
                        double anharmonicity, double detuning);
int control_pulse_sinc(ControlPulse *p, double amp, double width, int n_lobes);

/** Evaluate pulse at time t */
double control_pulse_evaluate(const ControlPulse *p, double t);

/* === Control Sequence Operations === */

int  control_sequence_init(ControlSequence *seq, int n_pulses);
void control_sequence_free(ControlSequence *seq);
int  control_sequence_set_pulse(ControlSequence *seq, int idx, const ControlPulse *p);
int  control_sequence_get_amplitudes(const ControlSequence *seq,
                                      double t, double *amps);

/* === L5: GRAPE Algorithm (Gradient Ascent Pulse Engineering) === */

/**
 * GRAPE optimization of control fields for state transfer
 *
 * Maximizes fidelity F = |<psi_target|U(T)|psi_0>|^2
 * by gradient ascent on piecewise-constant control amplitudes.
 *
 * Gradient formula (Khaneja et al. 2005):
 *   dF/du_j[k] = 2 * Re( <psi_target| U_{k+1:N} (-i dt Hj) U_{1:k} |psi_0> )
 *
 * This is the workhorse algorithm for NMR quantum control.
 *
 * Reference: Khaneja, Reiss, Kehlet, Schulte-Herbruggen, Glaser (2005),
 *   "Optimal control of coupled spin dynamics"
 *
 * Complexity: O(N_steps * n_controls * dim^2) per iteration
 */
typedef struct {
    int    max_iterations;
    double tolerance;
    double step_size;
    double momentum;
    int    use_adam;
    double beta1;
    double beta2;
    double epsilon;
    int    verbose;
} GrapeConfig;

typedef struct {
    int    iterations;
    double final_fidelity;
    double initial_fidelity;
    double *gradient_norm_history;
    double *fidelity_history;
    ControlSequence *optimal_pulses;
} GrapeResult;

int grape_state_transfer(const PureState *psi0, const PureState *psi_target,
                          const ControlSystem *cs, int n_steps, double dt,
                          const GrapeConfig *config,
                          GrapeResult *result);

int grape_unitary_synthesis(const double complex *U_target,
                              const ControlSystem *cs, int n_steps, double dt,
                              const GrapeConfig *config,
                              GrapeResult *result);

void grape_result_free(GrapeResult *result);

/* === L5: Krotov Method (Monotonic Convergence) === */

/**
 * Krotov optimization with guarantee of monotonic convergence
 *
 * Uses the Krotov iterative method which guarantees that the
 * objective functional never decreases between iterations.
 *
 * Unlike GRAPE (gradient-based), Krotov's method is globally
 * convergent with step-wise monotonic improvement.
 *
 * Reference: Krotov (1996), "Global Methods in Optimal Control Theory"
 *            Reich, Ndong, Koch (2012), J. Chem. Phys.
 */
typedef struct {
    int    max_iterations;
    double tolerance;
    double lambda_a;       /**< Step size parameter */
    int    use_second_order;
    int    verbose;
} KrotovConfig;

typedef struct {
    int    iterations;
    double final_fidelity;
    int    monotonic;
    ControlSequence *optimal_pulses;
} KrotovResult;

int krotov_state_transfer(const PureState *psi0, const PureState *psi_target,
                           const ControlSystem *cs, int n_steps, double dt,
                           const KrotovConfig *config,
                           KrotovResult *result);

void krotov_result_free(KrotovResult *result);

/* === L5: CRAB (Chopped Random Basis) === */

/**
 * CRAB optimization: random basis expansion for reduced dimensionality
 *
 * Represents control fields in a truncated Fourier (or other) basis,
 * reducing the optimization problem from N_steps to N_basis << N_steps
 * parameters, then uses direct search (Nelder-Mead, CMA-ES).
 *
 * Reference: Caneva, Calarco, Montangero (2011),
 *   "Chopped Random Basis Quantum Optimization"
 */
typedef struct {
    int    n_basis;
    int    max_iterations;
    double tolerance;
    double frequency_range;
    int    seed;
    int    verbose;
} CrabConfig;

typedef struct {
    int    iterations;
    double final_fidelity;
    int    n_func_evals;
    ControlSequence *optimal_pulses;
} CrabResult;

int crab_state_transfer(const PureState *psi0, const PureState *psi_target,
                         const ControlSystem *cs, double T,
                         const CrabConfig *config,
                         CrabResult *result);

void crab_result_free(CrabResult *result);

/* === L7: Application-Specific Control === */

/**
 * Qubit pi-pulse: |0> -> |1> with single control
 *
 * Rabi formula: |c1(t)|^2 = sin^2(Omega*t/2) for resonant driving
 * pi-pulse: t_pi = pi/Omega achieves complete transfer
 */
int control_pi_pulse(ControlPulse *pulse, double rabi_freq);

/**
 * Qubit pi/2 pulse: creates equal superposition
 */
int control_half_pi_pulse(ControlPulse *pulse, double rabi_freq);

/**
 * Composite pulse: BB1 (Broadband 1) for robust pi pulse
 *
 * Sequence: pi/2_phi1 - pi_phi2 - pi_phi3 - pi/2_phi1
 * with phi1 = arccos(-1/4) and specific phase relations.
 *
 * Reference: Wimperis (1994), J. Magn. Reson.
 */
int control_bb1_pulse(ControlSequence *seq, double rabi_freq);

/**
 * CORPSE composite pulse: Compensation for Resonance offset
 */
int control_corpse_pulse(ControlSequence *seq, double rabi_freq,
                          double detuning);

/**
 * DRAG pulse: Derivative Removal by Adiabatic Gate
 * Suppresses leakage to non-computational states.
 */
int control_drag_pulse(ControlPulse *pulse, double rabi_freq,
                        double anharmonicity, double detuning);

/* === L8: Advanced Control Methods === */

/**
 * Time-optimal control via Pontryagin maximum principle
 *
 * Finds minimum-time control sequence to achieve state transfer
 * with bounded control amplitudes.
 *
 * The optimal control is bang-bang for linear control systems
 * (bang-bang principle for time-optimal control of bilinear systems).
 */
int control_time_optimal(const PureState *psi0, const PureState *psi_target,
                          const ControlSystem *cs,
                          double u_max, double *T_optimal,
                          ControlSequence *result);

/**
 * Robust control: optimize worst-case fidelity under parameter uncertainty
 *
 * min_{delta in Delta} F(u, delta)  ->  maximize over u
 *
 * Uses sampling-based robust optimization (structured singular value
 * approach is computationally prohibitive for quantum systems).
 */
int control_robust_optimization(const PureState *psi0,
                                 const PureState *psi_target,
                                 const ControlSystem *cs,
                                 int n_uncertainty_samples,
                                 int n_steps, double dt,
                                 ControlSequence *result);

#endif /* QUANTUM_CONTROL_H */
