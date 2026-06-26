#ifndef LME_CORE_H
#define LME_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <complex.h>

#ifndef I
#define I _Complex_I
#endif

/* ============================================================================
 * Lindblad Master Equation — Core Types and Utilities
 *
 * The GKSL (Gorini-Kossakowski-Sudarshan-Lindblad) master equation:
 *   dρ/dt = -i[H, ρ] + Σ_k γ_k (L_k ρ L_k† - ½{L_k† L_k, ρ})
 *
 * Most general continuous-time Markovian CPTP quantum master equation.
 *
 * Refs: Lindblad (1976), GKS (1976), Breuer & Petruccione (2002)
 * ============================================================================ */

#define LME_HBAR      1.054571817e-34
#define LME_PI        3.14159265358979323846
#define LME_E         2.71828182845904523536
#define LME_K_B       1.380649e-23
#define LME_I         _Complex_I

typedef double _Complex LMEComplex;

/* ========================================================================
 * L1: Enumeration Types — System, Channel, State Classification
 * ======================================================================== */

typedef enum {
    LME_SYS_TWO_LEVEL    = 0,
    LME_SYS_THREE_LEVEL  = 1,
    LME_SYS_N_LEVEL      = 2,
    LME_SYS_HARMONIC     = 3,
    LME_SYS_SPIN_CHAIN   = 4,
    LME_SYS_CAVITY_QED   = 5,
    LME_SYS_QUANTUM_DOT  = 6
} LMESystemType;

typedef enum {
    LME_DECOHERENCE_DEPHASING       = 0,
    LME_DECOHERENCE_AMPLITUDE_DAMP  = 1,
    LME_DECOHERENCE_DEPOLARIZING    = 2,
    LME_DECOHERENCE_THERMAL         = 3,
    LME_DECOHERENCE_PHASE_DAMP      = 4,
    LME_DECOHERENCE_CUSTOM          = 5
} LMEDecoherenceType;

typedef enum {
    LME_PURE_STATE       = 0,
    LME_MIXED_STATE      = 1,
    LME_MAXIMALLY_MIXED  = 2,
    LME_THERMAL_STATE    = 3,
    LME_INVALID_STATE    = 4
} LMEPurityClass;

typedef enum {
    LME_SCHRODINGER_PICTURE = 0,
    LME_INTERACTION_PICTURE = 1,
    LME_HEISENBERG_PICTURE  = 2
} LMEPicture;

typedef enum {
    LME_INT_RK4           = 0,
    LME_INT_RK45          = 1,
    LME_INT_MATRIX_EXP    = 2,
    LME_INT_TROTTER       = 3,
    LME_INT_CHEBYSHEV     = 4,
    LME_INT_IMPLICIT_MID  = 5
} LMEIntegratorType;

typedef enum {
    LME_SS_NULLSPACE    = 0,
    LME_SS_ITERATIVE    = 1,
    LME_SS_EIGENSOLVE   = 2,
    LME_SS_TIME_EVOLVE  = 3,
    LME_SS_MATRIX_SIGN  = 4
} LMESteadySolver;

typedef enum {
    LME_QJ_DIRECT       = 0,
    LME_QJ_MONTE_CARLO  = 1,
    LME_QJ_DELAYED      = 2,
    LME_QJ_NONMARKOV    = 3
} LMEQuantumJumpType;

/* ========================================================================
 * L1+L3: Core Mathematical Structures
 * ======================================================================== */

/* Density Matrix: ρ = ρ† ≥ 0, Tr(ρ) = 1 */
typedef struct {
    double _Complex* data;
    int dimension;
    double trace;
    double purity;
    double von_neumann_entropy;
    LMEPurityClass purity_class;
    bool properties_computed;
} LMEDensityMatrix;

/* Hermitian Operator: H = H† */
typedef struct {
    double _Complex* data;
    int dimension;
    double* eigenvalues;
    double _Complex* eigenvectors;
    bool eigensystem_computed;
} LMEHermitianOp;

/* Lindblad Jump Operator L_k */
typedef struct {
    double _Complex* data;
    int dimension;
    double rate;
    char label[32];
    bool is_hermitian;
    double _Complex* ldl_adj;
    bool ldl_computed;
} LMEJumpOperator;

/* Dissipator D[L]ρ = LρL† - ½{L†L, ρ} (superoperator) */
typedef struct {
    LMEJumpOperator* jump_op;
    double _Complex* matrix;
    int dimension;
    int liouville_dim;
    bool liouville_matrix_computed;
} LMEDissipator;

/* Liouvillian L: the full n²×n² generator matrix */
typedef struct {
    double _Complex* data;
    int dim_liouville;
    int dim_hilbert;
    LMEHermitianOp* hamiltonian;
    LMEJumpOperator** jump_ops;
    int num_jump_ops;
    bool matrix_assembled;
} LMELiouvillian;

/* Vectorized density matrix |ρ⟩⟩ ∈ ℂ^(n²) */
typedef struct {
    double _Complex* data;
    int liouville_dim;
    int hilbert_dim;
    double norm;
} LMEVectorizedDM;

/* ODE integration configuration */
typedef struct {
    double t_start;
    double t_end;
    double dt;
    double rtol;
    double atol;
    LMEIntegratorType integrator;
    LMEPicture picture;
    int max_steps;
    bool store_trajectory;
    int trajectory_interval;
} LMEEvolutionConfig;

/* Trajectory storage */
typedef struct {
    LMEDensityMatrix** snapshots;
    double* times;
    int num_snapshots;
    int capacity;
} LMEEvolutionRecord;

/* Expectation value tracking */
typedef struct {
    double* values;
    double* times;
    int num_points;
    double _Complex** operators;
    int num_observables;
} LMEExpectationRecord;

/* Steady state solver result */
typedef struct {
    LMEDensityMatrix* rho_ss;
    double _Complex* eigenvalues;
    int num_eigenvalues;
    double eigenvalue_zero_err;
    bool is_unique;
    bool converged;
    int iterations;
    double residual;
} LMESteadyStateResult;

/* Spectral decomposition of Liouvillian */
typedef struct {
    double _Complex* eigenvalues;
    double _Complex* right_eigenvectors;
    double _Complex* left_eigenvectors;
    int num_eigenvalues;
    double spectral_gap;
    int dominant_mode_idx;
} LMESpectralDecomposition;

/* Choi matrix: C = (I⊗E)(|Ω⟩⟨Ω|), C≥0 ⇔ CP */
typedef struct {
    double _Complex* data;
    int dim_hilbert;
    int dim_choi;
    bool is_positive;
} LMEChoiMatrix;

/* Kraus channel: E(ρ)=ΣK_kρK_k† */
typedef struct {
    double _Complex** operators;
    int num_operators;
    int dimension;
    bool is_unital;
    bool is_trace_preserving;
    char label[64];
} LMEKrausChannel;

/* CPTP map (unified representation) */
typedef struct {
    LMEKrausChannel* kraus;
    LMEChoiMatrix* choi;
    LMELiouvillian* liouvillian;
    bool is_cptp_verified;
} LMECPTPMap;

/* ========================================================================
 * Density Matrix API
 * ======================================================================== */

LMEDensityMatrix* lme_dm_create(int dimension);
void lme_dm_free(LMEDensityMatrix* dm);
LMEDensityMatrix* lme_dm_clone(const LMEDensityMatrix* dm);
LMEDensityMatrix* lme_dm_zeros(int dimension);

void lme_dm_set_pure(LMEDensityMatrix* dm, int state_index);
void lme_dm_set_maximally_mixed(LMEDensityMatrix* dm);
void lme_dm_set_thermal(LMEDensityMatrix* dm, const LMEHermitianOp* H, double beta);
void lme_dm_set_random(LMEDensityMatrix* dm);
void lme_dm_set_identity_scaled(LMEDensityMatrix* dm);

double lme_dm_trace(const LMEDensityMatrix* dm);
double lme_dm_purity(const LMEDensityMatrix* dm);
double lme_dm_von_neumann_entropy(const LMEDensityMatrix* dm);
LMEPurityClass lme_dm_classify(LMEDensityMatrix* dm);
void lme_dm_compute_properties(LMEDensityMatrix* dm);
bool lme_dm_is_valid(const LMEDensityMatrix* dm, double tolerance);

double lme_dm_fidelity(const LMEDensityMatrix* a, const LMEDensityMatrix* b);
double lme_dm_trace_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b);
double lme_dm_bures_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b);
double lme_dm_relative_entropy(const LMEDensityMatrix* rho, const LMEDensityMatrix* sigma);
double lme_dm_hilbert_schmidt_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b);

void lme_dm_add(LMEDensityMatrix* result, const LMEDensityMatrix* a, const LMEDensityMatrix* b);
void lme_dm_sub(LMEDensityMatrix* result, const LMEDensityMatrix* a, const LMEDensityMatrix* b);
void lme_dm_scale(LMEDensityMatrix* result, double scalar);
void lme_dm_commutator(LMEDensityMatrix* result, const LMEHermitianOp* H,
                        const LMEDensityMatrix* rho);
void lme_dm_anticommutator(LMEDensityMatrix* result, const LMEHermitianOp* H,
                            const LMEDensityMatrix* rho);
void lme_dm_print(const LMEDensityMatrix* dm);
void lme_dm_fprint(FILE* fp, const LMEDensityMatrix* dm);

/* ========================================================================
 * Hermitian Operator API
 * ======================================================================== */

LMEHermitianOp* lme_hop_create(int dimension);
void lme_hop_free(LMEHermitianOp* op);
LMEHermitianOp* lme_hop_clone(const LMEHermitianOp* op);
void lme_hop_set_zero(LMEHermitianOp* op);
void lme_hop_set_identity(LMEHermitianOp* op);
void lme_hop_set_two_level(LMEHermitianOp* H, double omega, double delta);
void lme_hop_set_harmonic_oscillator(LMEHermitianOp* H, double omega, int truncation);
void lme_hop_set_heisenberg_xxz(LMEHermitianOp* H, double J, double Delta, int num_spins);
void lme_hop_set_jaynes_cummings(LMEHermitianOp* H, double omega_c, double omega_a, double g,
                                   int fock_truncation);
bool lme_hop_is_hermitian(const LMEHermitianOp* op, double tolerance);
void lme_hop_add(LMEHermitianOp* result, const LMEHermitianOp* a, const LMEHermitianOp* b);
void lme_hop_scale(LMEHermitianOp* result, double scalar);
int lme_hop_eigensolve(LMEHermitianOp* op);
double lme_hop_ground_state_energy(const LMEHermitianOp* op);
double lme_hop_expectation(const LMEHermitianOp* op, const LMEDensityMatrix* rho);
void lme_hop_print(const LMEHermitianOp* op);

/* ========================================================================
 * Vectorized DM API
 * ======================================================================== */

LMEVectorizedDM* lme_vec_create(int hilbert_dim);
void lme_vec_free(LMEVectorizedDM* vec);
void lme_vec_from_dm(LMEVectorizedDM* vec, const LMEDensityMatrix* dm);
void lme_vec_to_dm(const LMEVectorizedDM* vec, LMEDensityMatrix* dm);
double lme_vec_norm(const LMEVectorizedDM* vec);
void lme_vec_normalize(LMEVectorizedDM* vec);

/* ========================================================================
 * Utilities
 * ======================================================================== */

double lme_complex_abs(LMEComplex z);
double lme_complex_abs2(LMEComplex z);
LMEComplex lme_complex_exp(LMEComplex z);
LMEComplex lme_complex_log(LMEComplex z);
double lme_complex_real(LMEComplex z);
double lme_complex_imag(LMEComplex z);
double lme_random_uniform(void);
double lme_random_gaussian(void);
int lme_rank_revealing(double* singular_values, int n, double tol);
double lme_frobenius_norm(const double _Complex* mat, int rows, int cols);
bool lme_matrix_is_psd(const double _Complex* mat, int n, double tol);

#endif /* LME_CORE_H */