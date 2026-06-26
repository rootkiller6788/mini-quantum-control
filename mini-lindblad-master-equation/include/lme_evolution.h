#ifndef LME_EVOLUTION_H
#define LME_EVOLUTION_H

#include "lme_core.h"
#include "lme_dissipator.h"

/* ============================================================================
 * Lindblad Evolution — Time Integration of the Master Equation
 *
 * Solves: dρ/dt = L[ρ] = -i[H, ρ] + Σ_k D[L_k](ρ)
 *
 * Multiple integration methods:
 *   - RK4: Classic 4th-order Runge-Kutta
 *   - RK45: Dormand-Prince adaptive step
 *   - Matrix Exponential: exp(L t) |ρ₀⟩⟩
 *   - Trotter-Suzuki: Split coherent and dissipative parts
 *   - Chebyshev: Polynomial expansion of exp(L t)
 *
 * Refs: Press et al. (2007) Numerical Recipes
 *       Moler & Van Loan (2003) "19 Dubious Ways to Compute exp(A)"
 *       Higham (2008) Functions of Matrices
 * ============================================================================ */

/* ========================================================================
 * L5: Core Evolution API
 * ======================================================================== */

/* Initialize evolution config with defaults */
LMEEvolutionConfig lme_evolve_config_default(void);

/* Solve Lindblad equation from t_start to t_end */
int lme_evolve(const LMELiouvillian* L,
               const LMEDensityMatrix* rho0,
               const LMEEvolutionConfig* config,
               LMEEvolutionRecord* record,
               LMEDensityMatrix* rho_final);

/* Single time step of the Lindblad equation:
 *   ρ(t+dt) ≈ ρ(t) + dt * ( -i[H,ρ] + Σ_k D[L_k](ρ) + ... )
 */
int lme_evolve_step(const LMELiouvillian* L,
                     LMEDensityMatrix* rho,
                     double t, double dt,
                     LMEIntegratorType method);

/* ========================================================================
 * L5: RK4 Integrator (4th-order Runge-Kutta)
 *
 * k1 = dt * L[ρ(t)]
 * k2 = dt * L[ρ(t) + k1/2]
 * k3 = dt * L[ρ(t) + k2/2]
 * k4 = dt * L[ρ(t) + k3]
 * ρ(t+dt) = ρ(t) + (k1 + 2k2 + 2k3 + k4)/6
 *
 * Local truncation error: O(dt^5)
 * Global error: O(dt^4)
 * ======================================================================== */

void lme_rk4_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt);

/* ========================================================================
 * L5: Adaptive RK45 (Dormand-Prince)
 *
 * Uses 6 stages to produce both 4th and 5th order estimates.
 * Error estimate = ||ρ_5th - ρ_4th||, used for adaptive step sizing.
 * ======================================================================== */

int lme_rk45_adaptive(const LMELiouvillian* L,
                       const LMEDensityMatrix* rho0,
                       const LMEEvolutionConfig* config,
                       LMEEvolutionRecord* record,
                       LMEDensityMatrix* rho_final);

/* ========================================================================
 * L5: Matrix Exponentiation Method
 *
 * ρ(t) = exp(L*t)[ρ₀]
 *
 * For small systems (n ≤ 10), use direct matrix exponentiation
 * via Padé approximant with scaling-and-squaring.
 * For larger systems, use Krylov subspace methods.
 * ======================================================================== */

/* Compute matrix exponential exp(M*t) for an n×n matrix M */
void lme_expm(const double _Complex* M, int n, double t, double _Complex* result);

/* Evolution via matrix exponentiation: |ρ(t)⟩⟩ = exp(L*t) |ρ₀⟩⟩ */
int lme_evolve_expm(const LMELiouvillian* L,
                     const LMEVectorizedDM* vec0,
                     double t,
                     LMEVectorizedDM* vec_out);

/* ========================================================================
 * L5: Trotter-Suzuki Splitting Methods
 *
 * Split L = L_coherent + L_dissipative
 *
 * 1st-order (Lie-Trotter):
 *   exp(dt L) ≈ exp(dt L_coh) * exp(dt L_diss)
 *
 * 2nd-order (Strang splitting):
 *   exp(dt L) ≈ exp(dt/2 L_coh) * exp(dt L_diss) * exp(dt/2 L_coh)
 *
 * Higher-order Suzuki: 4th, 6th order splittings
 * ======================================================================== */

/* Lie-Trotter 1st order splitting step */
void lme_trotter1_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt);

/* Strang 2nd order splitting step */
void lme_strang_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt);

/* Suzuki 4th order splitting step */
void lme_suzuki4_step(const LMELiouvillian* L, LMEDensityMatrix* rho, double dt);

/* ========================================================================
 * L5: Chebyshev Polynomial Method
 *
 * exp(L t) |ρ₀⟩⟩ ≈ Σ_{k=0}^{m} c_k(t) T_k(L̃) |ρ₀⟩⟩
 *
 * where L̃ is the normalized Liouvillian and T_k are Chebyshev polynomials.
 * Efficient for large systems where matrix exponential is too expensive,
 * but action of L on vectors is cheap.
 * ======================================================================== */

int lme_evolve_chebyshev(const LMELiouvillian* L,
                          const LMEVectorizedDM* vec0,
                          const LMEEvolutionConfig* config,
                          LMEVectorizedDM* vec_out);

/* ========================================================================
 * L5: Implicit Methods (for stiff systems)
 * ======================================================================== */

/* Implicit midpoint: ρ_{n+1} = ρ_n + dt * L[(ρ_n + ρ_{n+1})/2]
 * Solved via fixed-point iteration or Newton method.
 * A-stable and symplectic for Hamiltonian part. */
int lme_implicit_midpoint_step(const LMELiouvillian* L,
                                 LMEDensityMatrix* rho,
                                 double dt,
                                 int max_iter,
                                 double tol);

/* Crank-Nicolson: ρ_{n+1} = ρ_n + dt/2 * (L[ρ_n] + L[ρ_{n+1}])
 * 2nd order, A-stable. */
int lme_crank_nicolson_step(const LMELiouvillian* L,
                              LMEDensityMatrix* rho,
                              double dt,
                              int max_iter,
                              double tol);

/* ========================================================================
 * L5: Expectation Value Tracking During Evolution
 * ======================================================================== */

LMEExpectationRecord* lme_expectation_record_create(int max_points);
void lme_expectation_record_free(LMEExpectationRecord* rec);
void lme_expectation_add_observable(LMEExpectationRecord* rec,
                                      const LMEHermitianOp* obs);
void lme_expectation_record_point(LMEExpectationRecord* rec,
                                    const LMEDensityMatrix* rho, double t);

/* ========================================================================
 * L4: Invariant Preservation Checks
 * ======================================================================== */

/* Check trace preservation: |Tr(ρ(t)) - 1| < tol */
bool lme_check_trace_preserved(const LMEDensityMatrix* rho, double tol);

/* Check Hermiticity: ||ρ - ρ†|| < tol */
bool lme_check_hermiticity(const LMEDensityMatrix* rho, double tol);

/* Check positivity: all eigenvalues of ρ ≥ -tol */
bool lme_check_positivity(const LMEDensityMatrix* rho, double tol);

/* ========================================================================
 * L5: Evolution Record Management
 * ======================================================================== */

LMEEvolutionRecord* lme_record_create(int capacity);
void lme_record_free(LMEEvolutionRecord* record);
void lme_record_append(LMEEvolutionRecord* record,
                         const LMEDensityMatrix* snapshot, double t);
void lme_record_print_summary(const LMEEvolutionRecord* record);
int lme_record_export_csv(const LMEEvolutionRecord* record, const char* filename);

/* ========================================================================
 * L2: Markovianity Checks During Evolution
 * ======================================================================== */

/* Compute the CP-divisibility measure (BLP measure):
 *   g(t) = lim_{ε→0} (||(I⊗E_{t,t+ε})(|Φ⟩⟨Φ|)||_1 - 1)/ε
 * If g(t) ≥ 0 ∀t, the dynamics is CP-divisible (Markovian).
 * Negative g(t) indicates non-Markovianity. */
double lme_cp_divisibility_measure(const LMEEvolutionRecord* record, int idx_t);

/* RHP (Rivas-Huelga-Plenio) measure: based on trace-distance rate of change.
 * d/dt D(ρ₁(t), ρ₂(t)) ≤ 0 ∀ pairs of states ↔ Markovian. */
double lme_rhp_markovianity_measure(const LMEEvolutionRecord* rec1,
                                      const LMEEvolutionRecord* rec2);

#endif /* LME_EVOLUTION_H */