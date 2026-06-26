/**
 * quantum_state.h — Quantum State Data Structures
 *
 * Implements finite-dimensional quantum state representations:
 * pure states (state vectors), mixed states (density matrices),
 * and Bloch sphere coordinates.
 *
 * Course Mapping:
 *   - MIT 6.841: Quantum states, density operators
 *   - Caltech CS 154: State-space formalism
 *   - Oxford Adv. Complexity: Quantum information basics
 *
 * Knowledge Levels: L1 (Definitions), L3 (Math Structures)
 *
 * References:
 *   - Nielsen & Chuang, "Quantum Computation and Quantum Information" (2010), Ch. 2
 *   - Breuer & Petruccione, "Theory of Open Quantum Systems" (2002), Ch. 3
 */

#ifndef QUANTUM_STATE_H
#define QUANTUM_STATE_H

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Definitions — Quantum State Types
 * ================================================================ */

/**
 * PureState — Hilbert space state vector |ψ⟩ ∈ ℂ^dim
 *
 * Normalization condition: ⟨ψ|ψ⟩ = Σᵢ |cᵢ|² = 1
 * Global phase invariance: |ψ⟩ ≅ e^{iφ}|ψ⟩
 */
typedef struct {
    int      dim;
    double complex *coeffs;
    double   norm;
} PureState;

/**
 * DensityMatrix — Mixed state operator ρ ∈ ℂ^{dim×dim}
 *
 * Conditions: Hermitian (ρ†=ρ), PSD, Tr(ρ)=1, Tr(ρ²)≤1
 */
typedef struct {
    int      dim;
    double complex *matrix;
    double   purity;
} DensityMatrix;

/**
 * BlochVector — Single-qubit Bloch sphere coordinates
 * ρ = ½(I + r⃗·σ⃗) with r⃗ ∈ ℝ³, |r⃗| ≤ 1
 */
typedef struct {
    double x, y, z;
    double radius;
} BlochVector;

/**
 * PauliBasis — Expansion coefficients in Pauli basis
 * For single-qubit operators: O = ½(c₀I + c⃗·σ⃗)
 */
typedef struct {
    double c0;
    double cx, cy, cz;
} PauliBasis;

/* ================================================================
 * L1: Fidelity and Distance Measures
 * ================================================================ */

/**
 * StateFidelity — Fidelity between two quantum states
 */
typedef struct {
    double uhlmann;
    double trace_dist;
    double hilbert_schmidt;
    double bures_angle;
} StateFidelity;

/**
 * StateDistanceType — Quantum distance measures for Lyapunov functions
 */
typedef enum {
    DISTANCE_FIDELITY,
    DISTANCE_TRACE,
    DISTANCE_HILBERT_SCHMIDT,
    DISTANCE_BURES,
    DISTANCE_RELATIVE_ENTROPY,
    DISTANCE_OVERLAP
} StateDistanceType;

/* ================================================================
 * L2: Measurement and Observables
 * ================================================================ */

/**
 * QuantumObservable — Hermitian operator (measurable quantity)
 * Spectral decomposition: O = Σᵢ λᵢ |i⟩⟨i|, λᵢ ∈ ℝ
 */
typedef struct {
    int      dim;
    double complex *matrix;
    double   *eigenvalues;
    double complex *eigenvectors;
    char     *label;
    int      eigencomputed;
} QuantumObservable;

/**
 * MeasurementOutcome — Result of a projective measurement
 */
typedef struct {
    int      outcome_index;
    double   eigenvalue;
    double   probability;
    PureState *post_state;
} MeasurementOutcome;

/* ================================================================
 * L7: State Tomography Data (Experimental Feedback Control)
 * ================================================================ */

typedef struct {
    int      n_measurements;
    int      n_shots;
    double   *frequencies;
    double complex *pauli_expect;
    int      n_qubits;
} TomographyData;

/* ================================================================
 * L3: State Manipulation Functions
 * ================================================================ */

/* Pure state constructors and destructors */
int   pure_state_init(PureState *state, int dim);
int   pure_state_init_basis(PureState *state, int dim, int k);
int   pure_state_init_from_array(PureState *state, int dim,
                                  const double complex *coeffs);
void  pure_state_free(PureState *state);
int   pure_state_copy(PureState *dest, const PureState *src);
double pure_state_normalize(PureState *state);

/* Hilbert space operations */
double complex inner_product(const PureState *bra, const PureState *ket);
int   outer_product(const PureState *ket, const PureState *bra,
                     DensityMatrix *result);
int   pure_state_apply_unitary(const double complex *U, PureState *state);

/* Density matrix constructors and operations */
int   density_matrix_init(DensityMatrix *rho, int dim);
int   density_matrix_from_pure(DensityMatrix *rho, const PureState *psi);
int   density_matrix_maximally_mixed(DensityMatrix *rho, int dim);
void  density_matrix_free(DensityMatrix *rho);
int   density_matrix_copy(DensityMatrix *dest, const DensityMatrix *src);
double complex density_matrix_trace(const DensityMatrix *rho);
double density_matrix_purity(const DensityMatrix *rho);
double density_matrix_entropy(const DensityMatrix *rho);
int   density_matrix_apply_unitary(const double complex *U,
                                    DensityMatrix *rho);
double observable_expectation(const double complex *O,
                               const DensityMatrix *rho, int dim);
int   density_matrix_validate(const DensityMatrix *rho, double tol);

/* Bloch sphere conversions */
int   density_matrix_to_bloch(const DensityMatrix *rho, BlochVector *bloch);
int   bloch_to_density_matrix(const BlochVector *bloch, DensityMatrix *rho);

/* Fidelity and distance measures */
double pure_state_fidelity(const PureState *psi, const PureState *phi);
double uhlmann_fidelity(const DensityMatrix *rho, const DensityMatrix *sigma);
double trace_distance(const DensityMatrix *rho, const DensityMatrix *sigma);
double hilbert_schmidt_distance(const DensityMatrix *rho,
                                 const DensityMatrix *sigma);
double relative_entropy(const DensityMatrix *rho, const DensityMatrix *sigma);
double state_distance(const DensityMatrix *rho, const DensityMatrix *target,
                      StateDistanceType type);

/* Bloch sphere angle utilities */
void  pure_state_from_bloch_angles(PureState *state, double theta, double phi);
int   pure_state_to_bloch_angles(const PureState *psi,
                                  double *theta, double *phi);

/* Composite system operations */
int   partial_trace(const DensityMatrix *rho_AB, int dimA, int dimB,
                     DensityMatrix *rho_A);
int   density_matrix_thermal(DensityMatrix *rho, const double complex *H,
                              int dim, double beta);

#endif /* QUANTUM_STATE_H */
