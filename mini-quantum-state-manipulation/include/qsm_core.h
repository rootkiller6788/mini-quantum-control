#ifndef QSM_CORE_H
#define QSM_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>

/* Ensure I is available (C11 _Complex_I alias) */
#ifndef I
#define I _Complex_I
#endif

/* ============================================================================
 * Quantum State Manipulation — Core Types and Utilities
 *
 * Foundations of quantum state control:
 *   - Pure states |ψ⟩ ∈ ℂⁿ (complex Hilbert space vectors)
 *   - Mixed states ρ ∈ ℂⁿˣⁿ (density matrices, positive semidefinite, Tr=1)
 *   - Observables A = A† (Hermitian operators)
 *   - Unitary evolution U ∈ U(n) where UU† = I
 *   - Quantum channels (CPTP maps)
 *
 * Key References:
 *   Nielsen & Chuang (2010): Quantum Computation and Quantum Information
 *   Breuer & Petruccione (2002): Open Quantum Systems
 *   Glaser et al. (2015): Training Schrödinger's cat (quantum optimal control)
 *   d'Alessandro (2007): Introduction to Quantum Control and Dynamics
 *   Wiseman & Milburn (2010): Quantum Measurement and Control
 * ============================================================================ */

/* --- Fundamental Constants --- */
#define QSM_HBAR 1.054571817e-34       /* Planck constant (J·s) */
#define QSM_PI   3.14159265358979323846
#define QSM_I    _Complex_I             /* imaginary unit i */

/* --- Complex number type (C11 native _Complex) --- */
typedef double _Complex QSMComplex;

/* --- Quantum System Dimensionality Classification --- */
typedef enum {
    QSM_QUBIT      = 0,   /* Two-level system (spin-1/2, TLS) */
    QSM_QUTRIT     = 1,   /* Three-level system */
    QSM_QUDIT     = 2,   /* d-level system, d > 3 */
    QSM_HARMONIC  = 3,   /* Quantum harmonic oscillator */
    QSM_MULTIQUBIT = 4,  /* N-qubit register */
    QSM_CONTINUUM = 5    /* Continuous-variable system */
} QSMSystemType;

/* --- Density Matrix Positivity Classification --- */
typedef enum {
    QSM_PURE      = 0,   /* Tr(ρ²) = 1, rank = 1 */
    QSM_MIXED     = 1,   /* Tr(ρ²) < 1, rank > 1 */
    QSM_MAXMIXED  = 2,   /* ρ = I/d, maximal entropy */
    QSM_INVALID   = 3    /* Not a valid density matrix */
} QSMPurityClass;

/* --- Control Protocol Taxonomy --- */
typedef enum {
    QSM_OPEN_LOOP    = 0,   /* Pre-computed pulse sequence */
    QSM_CLOSED_LOOP  = 1,   /* Measurement-based feedback */
    QSM_ADIABATIC    = 2,   /* Slowly varying Hamiltonian */
    QSM_SHORTCUT     = 3,   /* Transitionless tracking */
    QSM_MEASUREMENT  = 4,   /* Measurement-induced steering */
    QSM_HYBRID       = 5    /* Combined approaches */
} QSMControlProtocol;

/* --- Interaction Picture --- */
typedef enum {
    QSM_SCHRODINGER = 0,   /* Full evolution in state */
    QSM_INTERACTION = 1,   /* H = H₀ + V, rotate with H₀ */
    QSM_HEISENBERG  = 2    /* Evolution in operators, state static */
} QSMPicture;

/* --- Noise Model Types --- */
typedef enum {
    QSM_NOISELESS       = 0,   /* Ideal unitary evolution */
    QSM_DEPHASING       = 1,   /* Phase damping (T₂ process) */
    QSM_AMPLITUDE_DAMP  = 2,   /* Energy relaxation (T₁ process) */
    QSM_DEPOLARIZING    = 3,   /* Symmetric error channel */
    QSM_GAUSSIAN        = 4    /* Continuous diffusive noise */
} QSMNoiseModel;

/* --- Gate Error Taxonomy --- */
typedef enum {
    QSM_ERR_COHERENT    = 0,   /* Systematic unitary error */
    QSM_ERR_INCOHERENT  = 1,   /* Stochastic decoherence */
    QSM_ERR_LEAKAGE     = 2,   /* Population outside subspace */
    QSM_ERR_CROSSTALK   = 3    /* Unwanted cross-qubit coupling */
} QSMErrorType;

/* ============================================================================
 * Core Mathematical Structures
 * ============================================================================ */

/* --- Quantum State Vector |ψ⟩ ∈ ℂⁿ --- */
typedef struct {
    double _Complex* amplitudes;  /* Complex amplitudes aⱼ = ⟨j|ψ⟩ */
    int dimension;                /* Hilbert space dimension n */
    double norm;                  /* ||ψ|| = √⟨ψ|ψ⟩ (cached) */
    bool normalized;              /* Is the state normalized? */
} QSMState;

/* --- Density Matrix ρ ∈ ℂⁿˣⁿ (Hermitian, PSD, Tr=1) --- */
typedef struct {
    double _Complex* data;   /* Matrix elements ρᵢⱼ, row-major */
    int dimension;            /* Hilbert space dimension n */
    double trace;             /* Cached trace (≈1 for valid states) */
    double purity;            /* Cached Tr(ρ²) */
    QSMPurityClass class;     /* Pure/Mixed/MaxMixed/Invalid */
} QSMDensityMatrix;

/* --- Hermitian Operator (Observable / Hamiltonian) A = A† --- */
typedef struct {
    double _Complex* data;   /* Matrix elements, row-major */
    int dimension;            /* Matrix dimension n */
    double* eigenvalues;      /* Real eigenvalues (sorted) */
    bool decomposed;          /* Eigenvalue decomposition cached? */
} QSMOperator;

/* --- Pauli Matrices (specialized for 2D) --- */
typedef struct {
    double _Complex sigma_x[4];  /* σₓ = [[0,1],[1,0]] */
    double _Complex sigma_y[4];  /* σ_y = [[0,-i],[i,0]] */
    double _Complex sigma_z[4];  /* σ_z = [[1,0],[0,-1]] */
    double _Complex identity[4]; /* I₂ = [[1,0],[0,1]] */
} QSMPauliSet;

/* --- Control Pulse (time-dependent Hamiltonian component) --- */
typedef struct {
    double* amplitudes;     /* Pulse amplitudes at each time step */
    double* times;           /* Time grid points */
    int num_steps;           /* Number of time steps */
    double total_duration;   /* Total pulse duration T */
    QSMOperator* control_op; /* Control Hamiltonian operator H_c */
} QSMPulse;

/* --- Quantum Channel (CPTP map in Kraus form) --- */
typedef struct {
    QSMOperator** kraus_ops; /* {K₀, K₁, ..., K_{m-1}}, ΣKᵢ†Kᵢ = I */
    int num_ops;             /* Number of Kraus operators */
    int dimension;           /* Hilbert space dimension */
    bool trace_preserving;   /* Verified ΣKᵢ†Kᵢ = I? */
} QSMChannel;

/* --- Bloch Vector (for single-qubit geometric representation) --- */
typedef struct {
    double x;   /* ⟨σₓ⟩ = 2Re(ρ₀₁) */
    double y;   /* ⟨σ_y⟩ = 2Im(ρ₀₁) */
    double z;   /* ⟨σ_z⟩ = ρ₀₀ - ρ₁₁ */
    double r;   /* |r| = √(x²+y²+z²), ≤1 (pure: =1) */
} QSMBlochVector;

/* --- Quantum Control System (full state of the control problem) --- */
typedef struct {
    int hilbert_dim;         /* System dimension n */
    QSMSystemType sys_type;  /* Classification */
    QSMOperator* H0;         /* Drift Hamiltonian (time-independent) */
    QSMOperator** Hc;        /* Control Hamiltonians {H₁, ..., Hₘ} */
    int num_controls;        /* Number of independent controls m */
    QSMState* initial;       /* Initial state |ψ₀⟩ */
    QSMState* target;        /* Target state |ψ_target⟩ */
    QSMDensityMatrix* rho0;  /* Initial density matrix (mixed case) */
    QSMDensityMatrix* rhoT;  /* Target density matrix */
    QSMNoiseModel noise;     /* Noise model */
    double t1_time;          /* T₁ relaxation time (amplitude) */
    double t2_time;          /* T₂ dephasing time (phase) */
    double control_budget;   /* Maximum total pulse energy */
    double time_horizon;     /* Available evolution time T */
    QSMControlProtocol protocol; /* Control strategy */
    QSMPicture picture;      /* Interaction picture */
} QSMControlSystem;

/* ============================================================================
 * Core API: State Operations
 * ============================================================================ */

/* Allocation / deallocation */
QSMState* qsm_state_create(int dimension);
void qsm_state_free(QSMState* state);
QSMState* qsm_state_clone(const QSMState* state);

/* Initialization */
void qsm_state_set_computational(QSMState* state, int index);
void qsm_state_set_uniform(QSMState* state);
void qsm_state_set_random_pure(QSMState* state);
void qsm_state_set_zero(QSMState* state);

/* Access / normalization */
double qsm_state_norm(const QSMState* state);
void qsm_state_normalize(QSMState* state);
QSMComplex qsm_state_amplitude(const QSMState* state, int index);
void qsm_state_set_amplitude(QSMState* state, int index, QSMComplex amp);

/* Inner product and fidelity */
QSMComplex qsm_inner_product(const QSMState* a, const QSMState* b);
double qsm_fidelity_pure(const QSMState* a, const QSMState* b);
double qsm_overlap(const QSMState* a, const QSMState* b);

/* Expectation value ⟨ψ|A|ψ⟩ */
QSMComplex qsm_expectation_value(const QSMState* state, const QSMOperator* op);

/* ============================================================================
 * Core API: Density Matrix Operations
 * ============================================================================ */

QSMDensityMatrix* qsm_dm_create(int dimension);
void qsm_dm_free(QSMDensityMatrix* dm);
QSMDensityMatrix* qsm_dm_from_state(const QSMState* state);
void qsm_dm_to_state(const QSMDensityMatrix* dm, QSMState* state);

double qsm_dm_trace(QSMDensityMatrix* dm);
double qsm_dm_purity(QSMDensityMatrix* dm);
QSMPurityClass qsm_dm_classify(QSMDensityMatrix* dm);
bool qsm_dm_is_valid(QSMDensityMatrix* dm);
double qsm_fidelity_dm(QSMDensityMatrix* a, QSMDensityMatrix* b);
double qsm_von_neumann_entropy(QSMDensityMatrix* dm);
double qsm_trace_distance(QSMDensityMatrix* a, QSMDensityMatrix* b);
QSMDensityMatrix* qsm_partial_trace(QSMDensityMatrix* dm, int subsys_dim, int keep_subsys);

/* ============================================================================
 * Core API: Operator Operations
 * ============================================================================ */

QSMOperator* qsm_op_create(int dimension);
void qsm_op_free(QSMOperator* op);
QSMOperator* qsm_op_clone(const QSMOperator* op);
void qsm_op_set_identity(QSMOperator* op);
void qsm_op_set_zero(QSMOperator* op);
bool qsm_op_is_hermitian(const QSMOperator* op);
bool qsm_op_is_unitary(const QSMOperator* op);
void qsm_op_add(QSMOperator* result, const QSMOperator* a, const QSMOperator* b);
void qsm_op_scale(QSMOperator* result, QSMComplex scalar);
void qsm_op_mul(QSMOperator* result, const QSMOperator* a, const QSMOperator* b);
QSMComplex qsm_op_trace(const QSMOperator* op);
void qsm_op_commutator(QSMOperator* result, const QSMOperator* a, const QSMOperator* b);
void qsm_op_adjoint(QSMOperator* result, const QSMOperator* op);
int qsm_op_eigendecompose(QSMOperator* op);
void qsm_op_matrix_function(QSMOperator* result, const QSMOperator* op,
                             double _Complex (*fn)(double _Complex));

/* ============================================================================
 * Core API: Pauli Matrices
 * ============================================================================ */

QSMPauliSet* qsm_pauli_create(void);
void qsm_pauli_free(QSMPauliSet* pauli);
QSMOperator* qsm_pauli_to_operator(const QSMPauliSet* pauli, int which);
void qsm_bloch_from_dm(const QSMDensityMatrix* dm, QSMBlochVector* bv);
QSMDensityMatrix* qsm_bloch_to_dm(const QSMBlochVector* bv);
bool qsm_bloch_is_physical(const QSMBlochVector* bv);

/* ============================================================================
 * Core API: Utilities
 * ============================================================================ */

double qsm_complex_abs(QSMComplex z);
double _Complex qsm_complex_exp(QSMComplex z);
double qsm_random_uniform(void);
double qsm_random_gaussian(void);
void qsm_print_state(const QSMState* state);
void qsm_print_dm(QSMDensityMatrix* dm);
void qsm_print_op(const QSMOperator* op);

#endif /* QSM_CORE_H */
