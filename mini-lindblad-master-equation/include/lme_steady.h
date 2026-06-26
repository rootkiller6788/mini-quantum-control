#ifndef LME_STEADY_H
#define LME_STEADY_H

#include "lme_core.h"
#include "lme_dissipator.h"

/* ============================================================================
 * Lindblad Steady State — Stationary Solutions and Spectral Analysis
 *
 * The steady state ρ_ss satisfies L[ρ_ss] = 0, i.e., ρ_ss is in the
 * nullspace of the Liouvillian superoperator.
 *
 * Key questions:
 *   1. Does a steady state exist? (Always yes for finite-dimensional CPTP)
 *   2. Is it unique? (Depends on connectivity of transition graph)
 *   3. How fast does ρ(t) → ρ_ss? (Spectral gap determines rate)
 *
 * Refs: Spohn (1977) "An algebraic condition for the approach to equilibrium"
 *       Albert & Jiang (2014) "Symmetries in open quantum systems"
 *       Baumgartner & Narnhofer (2008) "Steady states in open quantum systems"
 * ============================================================================ */

/* ========================================================================
 * L5: Steady State Solvers
 * ======================================================================== */

/* Find the steady state ρ_ss of the Lindblad equation.
 * Solves L|ρ_ss⟩⟩ = 0 subject to Tr(ρ_ss) = 1. */
LMESteadyStateResult* lme_steady_solve(const LMELiouvillian* L,
                                         LMESteadySolver method,
                                         double tolerance,
                                         int max_iterations);

void lme_steady_result_free(LMESteadyStateResult* result);

/* ========================================================================
 * L5: Nullspace Method
 *
 * Find the nullspace of the n²×n² Liouvillian matrix via SVD.
 * The right singular vector corresponding to the smallest singular value
 * (which should be ≈0 for a valid Liouvillian) is reshaped into ρ_ss.
 *
 * Complexity: O(n^6) for direct SVD. For n ≤ 8 this is tractable.
 * For larger systems, use iterative methods.
 * ======================================================================== */

int lme_steady_nullspace(const LMELiouvillian* L,
                          LMESteadyStateResult* result);

/* ========================================================================
 * L5: Iterative Arnoldi Method
 *
 * Uses the implicitly restarted Arnoldi method to find the eigenvector
 * corresponding to λ ≈ 0. Much more efficient for large systems.
 * Complexity: O(n² × m) where m = Krylov subspace dimension.
 * ======================================================================== */

int lme_steady_arnoldi(const LMELiouvillian* L,
                        int krylov_dim,
                        LMESteadyStateResult* result);

/* ========================================================================
 * L5: Eigendecomposition Method
 *
 * Compute the full eigendecomposition of the Liouvillian.
 * λ = 0 eigenvalue's right eigenvector gives the steady state.
 * All Re(λ) ≤ 0 for a valid Lindblad generator.
 * ======================================================================== */

int lme_steady_eigensolve(const LMELiouvillian* L,
                           LMESteadyStateResult* result);

/* ========================================================================
 * L5: Time-Evolution Method
 *
 * Evolve ρ(t) to sufficiently long time t ≫ 1/Δ, where Δ is the
 * spectral gap. This is the most general method but may be slow.
 * ======================================================================== */

int lme_steady_time_evolve(const LMELiouvillian* L,
                            const LMEDensityMatrix* rho_init,
                            double final_time,
                            LMESteadyStateResult* result);

/* ========================================================================
 * L5: Matrix Sign Function Method
 *
 * ρ_ss = (I - sign(L)) |ρ₀⟩⟩ / 2 where sign(L) is the matrix sign function.
 * sign(L) = L (L²)^(-1/2).
 * Efficient for moderate-sized systems.
 * ======================================================================== */

int lme_steady_matrix_sign(const LMELiouvillian* L,
                            LMESteadyStateResult* result);

/* ========================================================================
 * L4: Spectral Decomposition — Analysis of Liouvillian Spectrum
 * ======================================================================== */

LMESpectralDecomposition* lme_spectral_decompose(const LMELiouvillian* L,
                                                   int num_eigenvalues);
void lme_spectral_free(LMESpectralDecomposition* spec);

/* Compute the spectral gap Δ = min_{k: Re(λ_k) ≠ 0} |Re(λ_k)|
 * This determines the slowest relaxation time scale τ = 1/Δ.
 * Larger Δ → faster convergence to steady state. */
double lme_spectral_gap(const LMESpectralDecomposition* spec);

/* Liouvillian gap (full gap): ℓ_gap = min_k |λ_k| for λ_k ≠ 0 */
double lme_liouvillian_gap(const LMESpectralDecomposition* spec);

/* ========================================================================
 * L4: Spohn Theorem — Algebraic Steady State Condition
 *
 * Theorem (Spohn 1977): Let L be a Lindblad generator with jump operators
 * {L_k} and Hamiltonian H. Then ρ_ss is the unique steady state iff
 * the only operators commuting with both H and all L_k, L_k† are
 * scalar multiples of the identity.
 *
 * i.e., {H, L_k, L_k†}' = {cI : c ∈ ℂ}.
 *
 * This function checks the condition and reports the commutant algebra.
 * ======================================================================== */

bool lme_spohn_condition_check(const LMELiouvillian* L,
                                 int* commutant_dim,
                                 double tolerance);

/* Compute the commutant of {H, L_k, L_k†}: find all operators X such that
 * [H, X] = 0 and [L_k, X] = 0 and [L_k†, X] = 0 for all k.
 * Returns the dimension of the commutant. */
int lme_commutant_dimension(const LMEHermitianOp* H,
                              LMEJumpOperator** jump_ops,
                              int num_ops,
                              double tolerance);

/* ========================================================================
 * L4: Uniqueness of Steady State
 * ======================================================================== */

/* Check if the steady state is unique:
 * - Compute multiplicity of λ=0 eigenvalue
 * - Apply Spohn condition
 * - Check if the system is irreducible */
bool lme_steady_is_unique(const LMELiouvillian* L, double tolerance);

/* ========================================================================
 * L2: Convergence Rate Analysis
 * ======================================================================== */

/* Estimate convergence time τ_conv = C/Δ where C depends on initial state.
 * Returns the estimated number of 1/e damping times. */
double lme_convergence_timescale(const LMELiouvillian* L,
                                   const LMEDensityMatrix* rho0);

/* Compute the distance to steady state: D(ρ(t), ρ_ss) */
double lme_distance_to_steady(const LMEDensityMatrix* rho,
                                const LMEDensityMatrix* rho_ss,
                                int distance_metric);

#define LME_DIST_TRACE       0
#define LME_DIST_FIDELITY    1
#define LME_DIST_BURES       2
#define LME_DIST_HS          3

/* ========================================================================
 * L6: Canonical Steady States
 * ======================================================================== */

/* Thermal (Gibbs) state: ρ_th = exp(-βH) / Z */
LMEDensityMatrix* lme_steady_thermal(const LMEHermitianOp* H, double beta);

/* Check if a given steady state is thermal relative to H */
bool lme_steady_is_thermal(const LMEDensityMatrix* rho_ss,
                             const LMEHermitianOp* H, double tol);

/* Compute effective temperature from a steady state */
double lme_steady_effective_temperature(const LMEDensityMatrix* rho_ss,
                                          const LMEHermitianOp* H);

/* ========================================================================
 * L2: Detailed Balance Condition
 *
 * A Lindblad equation satisfies quantum detailed balance if:
 *   ⟨m| L[|n⟩⟨n|] |m⟩ e^{-βE_n} = ⟨n| L[|m⟩⟨m|] |n⟩ e^{-βE_m}
 *
 * for all energy eigenstates |n⟩, |m⟩ of H.
 * ======================================================================== */

bool lme_check_detailed_balance(const LMELiouvillian* L, double beta, double tol);

/* ========================================================================
 * L8: Symmetry-Protected Steady States
 *
 * When the Liouvillian has a symmetry [L, U(·)U†] = 0 for some unitary U,
 * the steady state manifold may be degenerate (multiple steady states).
 * Each symmetry sector can host its own steady state.
 * ======================================================================== */

typedef struct {
    LMEHermitianOp* symmetry_op;     /* Conserved quantity J */
    double _Complex eigenvalue;       /* Eigenvalue of symmetry sector */
    LMEDensityMatrix* rho_ss_sector; /* Steady state in this sector */
} LMESymmetrySector;

int lme_find_symmetry_sectors(const LMELiouvillian* L,
                                LMESymmetrySector** sectors,
                                int max_sectors,
                                double tolerance);

void lme_symmetry_sectors_free(LMESymmetrySector* sectors, int num_sectors);

/* ========================================================================
 * L5: Perturbation Theory for Steady States
 *
 * Given L = L₀ + ε L₁, compute ρ_ss = ρ_ss^(0) + ε ρ_ss^(1) + O(ε²).
 * Requires L₀ has a unique steady state with a gap.
 * ======================================================================== */

int lme_steady_perturbation(const LMELiouvillian* L0,
                              const LMELiouvillian* L1,
                              double epsilon,
                              LMEDensityMatrix* rho_ss_out,
                              int order);

#endif /* LME_STEADY_H */