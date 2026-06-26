#ifndef QOC_CORE_H
#define QOC_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>

#ifndef I
#define I _Complex_I
#endif

/*
 * Quantum Optimal Control -- Core Types and Utilities
 *
 * Quantum optimal control theory addresses the fundamental problem:
 * Given a quantum system with Hamiltonian H(t) = H0 + sum_k u_k(t) H_k,
 * find control functions u_k(t) that steer the system from an initial
 * state to a target state or unitary gate while minimizing a cost.
 *
 * Core mathematical structures:
 *   - Hilbert space states |psi> in C^n (pure) or rho in C^{n x n} (mixed)
 *   - Hermitian operators A = A^dag (observables, Hamiltonians)
 *   - Unitary propagators U(t) in U(n)
 *   - Control pulses u_k(t): [0,T] -> R
 *   - Objective functional J[u] = J_fidelity + lambda * J_penalty
 *
 * Foundational References:
 *   d'Alessandro (2007): Introduction to Quantum Control and Dynamics
 *   Glaser et al. (2015): Training Schrodinger's cat (Rev. Mod. Phys. 87, 1009)
 *   Brif, Chakrabarti & Rabitz (2010): Control of quantum phenomena
 *   Werschnik & Gross (2007): Quantum optimal control theory (J. Phys. B)
 *   Pontryagin et al. (1962): Mathematical Theory of Optimal Processes
 *   Nielsen & Chuang (2010): Quantum Computation and Quantum Information
 */

#define QOC_HBAR      1.054571817e-34
#define QOC_PI        3.14159265358979323846
#define QOC_SQRT2     1.41421356237309504880
#define QOC_EPS       1e-12

typedef double _Complex QOCComplex;

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================ */

typedef enum {
    QOC_TWOLEVEL     = 0,
    QOC_THREELEVEL   = 1,
    QOC_MULTILEVEL   = 2,
    QOC_HARMONIC     = 3,
    QOC_MULTIQUBIT   = 4,
    QOC_CONTINUUM    = 5
} QOCSystemClass;

typedef enum {
    QOC_PULSE_CONSTANT   = 0,
    QOC_PULSE_SINUSOIDAL = 1,
    QOC_PULSE_SPLINE     = 2,
    QOC_PULSE_GAUSSIAN   = 3,
    QOC_PULSE_ARBITRARY  = 4
} QOCPulseType;

typedef enum {
    QOC_OPT_GRAPE    = 0,
    QOC_OPT_KROTOV   = 1,
    QOC_OPT_CRAB     = 2,
    QOC_OPT_BFGS     = 3,
    QOC_OPT_NELMEAD  = 4
} QOCOptimizerType;

typedef enum {
    QOC_COST_STATE_FIDELITY  = 0,
    QOC_COST_GATE_FIDELITY   = 1,
    QOC_COST_OBSERVABLE      = 2,
    QOC_COST_MIN_TIME        = 3,
    QOC_COST_MIN_ENERGY      = 4,
    QOC_COST_MULTIOBJ        = 5
} QOCCostType;

typedef enum {
    QOC_CONVERGED        = 0,
    QOC_MAX_ITERATIONS   = 1,
    QOC_STAGNATED        = 2,
    QOC_DIVERGED         = 3,
    QOC_NOT_STARTED      = 4
} QOCConvergenceStatus;

typedef enum {
    QOC_CONTROLLABLE       = 0,
    QOC_NOT_CONTROLLABLE   = 1,
    QOC_PURE_STATE_CONT    = 2,
    QOC_KINEMATIC_CONT     = 3,
    QOC_UNDETERMINED       = 4
} QOCControllability;

/* L3: Mathematical Data Structures */

typedef struct {
    QOCComplex* components;
    int dimension;
    double norm;
    bool normalized;
} QOCVector;

typedef struct {
    QOCComplex* data;
    int rows;
    int cols;
} QOCMatrix;

typedef struct {
    QOCComplex* data;
    int dimension;
    double purity;
    double trace;
    bool is_physical;
} QOCDensityMatrix;

typedef struct {
    QOCComplex* data;
    int dimension;
    bool is_hermitian;
} QOCHermitian;

typedef struct {
    double* amplitudes;
    int n_steps;
    double dt;
    double total_time;
    QOCPulseType pulse_type;
    double min_amplitude;
    double max_amplitude;
} QOCControlPulse;

typedef struct {
    QOCComplex* data;
    int dimension;
    double time;
} QOCPropagator;

typedef struct {
    QOCHermitian* drift;
    QOCHermitian* controls;
    int n_controls;
} QOCHamiltonian;

typedef struct {
    QOCSystemClass system_class;
    int dimension;
    QOCHamiltonian* hamiltonian;
    QOCControllability ctrl_type;
    double t1_relaxation;
    double t2_dephasing;
    char name[64];
} QOCQuantumSystem;

typedef struct {
    QOCControlPulse* best_pulse;
    double best_cost;
    double initial_cost;
    double gradient_norm;
    int iterations;
    QOCConvergenceStatus status;
    double* cost_history;
    int history_length;
} QOCOptimizationResult;

/* Complex Number Operations */
QOCComplex qoc_cadd(QOCComplex a, QOCComplex b);
QOCComplex qoc_csub(QOCComplex a, QOCComplex b);
QOCComplex qoc_cmul(QOCComplex a, QOCComplex b);
QOCComplex qoc_cdiv(QOCComplex a, QOCComplex b);
QOCComplex qoc_conj(QOCComplex z);
double     qoc_cabs_val(QOCComplex z);
double     qoc_carg(QOCComplex z);
QOCComplex qoc_cexp(QOCComplex z);
QOCComplex qoc_cpolar(double r, double theta);
double     qoc_creal(QOCComplex z);
double     qoc_cimag(QOCComplex z);

/* Vector and Matrix Operations */
QOCVector*  qoc_vector_create(int dimension);
void        qoc_vector_free(QOCVector* v);
void        qoc_vector_basis(QOCVector* v, int k);
QOCComplex  qoc_vector_inner(const QOCVector* a, const QOCVector* b);
double      qoc_vector_norm(const QOCVector* v);
void        qoc_vector_normalize(QOCVector* v);
void        qoc_vector_scale(QOCVector* v, QOCComplex alpha);
void        qoc_vector_copy(QOCVector* dst, const QOCVector* src);
void        qoc_vector_zero(QOCVector* v);
double      qoc_fidelity(const QOCVector* psi, const QOCVector* phi);

QOCMatrix*  qoc_matrix_create(int rows, int cols);
void        qoc_matrix_free(QOCMatrix* m);
void        qoc_matrix_identity(QOCMatrix* m);
void        qoc_matrix_zero(QOCMatrix* m);
void        qoc_matrix_mul(QOCMatrix* C, const QOCMatrix* A, const QOCMatrix* B);
void        qoc_matrix_vec_mul(QOCVector* y, const QOCMatrix* A, const QOCVector* x);
QOCMatrix*  qoc_matrix_dagger(const QOCMatrix* A);
void        qoc_matrix_add(QOCMatrix* C, const QOCMatrix* A, const QOCMatrix* B);
void        qoc_matrix_scale(QOCMatrix* A, QOCComplex alpha);
QOCComplex  qoc_matrix_trace(const QOCMatrix* A);
double      qoc_matrix_frobenius(const QOCMatrix* A);
void        qoc_matrix_copy(QOCMatrix* dst, const QOCMatrix* src);
QOCMatrix*  qoc_matrix_kron(const QOCMatrix* A, const QOCMatrix* B);
bool        qoc_matrix_is_hermitian(const QOCMatrix* A, double tol);
bool        qoc_matrix_is_unitary(const QOCMatrix* A, double tol);

/* Density Matrix Operations */
QOCDensityMatrix* qoc_density_create(int dimension);
void              qoc_density_free(QOCDensityMatrix* rho);
void              qoc_density_from_pure(QOCDensityMatrix* rho, const QOCVector* psi);
void              qoc_density_validate(QOCDensityMatrix* rho);
double            qoc_von_neumann_entropy(const QOCDensityMatrix* rho);
double            qoc_density_fidelity(const QOCDensityMatrix* rho, const QOCDensityMatrix* sigma);
QOCDensityMatrix* qoc_partial_trace(const QOCDensityMatrix* rho, int dim_a, int dim_b, bool trace_out_b);

#endif /* QOC_CORE_H */
