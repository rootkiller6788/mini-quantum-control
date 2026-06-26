#ifndef LME_DISSIPATOR_H
#define LME_DISSIPATOR_H

#include "lme_core.h"

/* ============================================================================
 * Lindblad Dissipator — Jump Operators and Superoperator Construction
 *
 * The dissipative part of the Lindblad master equation:
 *   D[L]ρ = L ρ L† - ½ (L† L ρ + ρ L† L)
 *
 * For multiple channels with rates γ_k ≥ 0:
 *   D_total(ρ) = Σ_k γ_k D[L_k](ρ)
 *
 * This module handles construction, validation, and manipulation of
 * Lindblad jump operators and their associated dissipative superoperators.
 * ============================================================================ */

/* ========================================================================
 * L1: Jump Operator Creation and Standard Sets
 * ======================================================================== */

LMEJumpOperator* lme_jo_create(int dimension);
void lme_jo_free(LMEJumpOperator* jo);
LMEJumpOperator* lme_jo_clone(const LMEJumpOperator* jo);

/* Standard jump operators for common decoherence channels */

/* Lowering operator σ₋ = |0⟩⟨1| = [[0,1],[0,0]] — amplitude damping */
LMEJumpOperator* lme_jo_create_lowering(int dimension, int level_from, int level_to,
                                          double rate, const char* label);

/* Raising operator σ₊ = |1⟩⟨0| = [[0,0],[1,0]] — thermal excitation */
LMEJumpOperator* lme_jo_create_raising(int dimension, int level_from, int level_to,
                                         double rate, const char* label);

/* Projector Π_k = |k⟩⟨k| — pure dephasing */
LMEJumpOperator* lme_jo_create_projector(int dimension, int level, double rate,
                                           const char* label);

/* Pauli σ_z — dephasing for qubits */
LMEJumpOperator* lme_jo_create_sigma_z(double rate);

/* Pauli σ_x — bit flip for qubits */
LMEJumpOperator* lme_jo_create_sigma_x(double rate);

/* Pauli σ_y — bit-phase flip */
LMEJumpOperator* lme_jo_create_sigma_y(double rate);

/* Annihilation operator a for harmonic oscillator (truncated) */
LMEJumpOperator* lme_jo_create_annihilation(int fock_dim, double rate);

/* Creation operator a† for harmonic oscillator (truncated) */
LMEJumpOperator* lme_jo_create_creation(int fock_dim, double rate);

/* Number operator n = a†a — phase diffusion for harmonic oscillator */
LMEJumpOperator* lme_jo_create_number(int fock_dim, double rate);

/* Collective spin operator S₋ = Σ_j σ₋^(j) for spin chains */
LMEJumpOperator* lme_jo_create_collective_lowering(int num_spins, double rate);

/* Custom jump operator from user-supplied matrix data */
LMEJumpOperator* lme_jo_create_custom(int dimension,
                                        const double _Complex* matrix_data,
                                        double rate, const char* label);

/* ========================================================================
 * L2: Jump Operator Properties and Validation
 * ======================================================================== */

/* Compute L†L and cache in jo->ldl_adj */
void lme_jo_compute_ldl(LMEJumpOperator* jo);

/* Check if L†L = LL† (normal operator) */
bool lme_jo_is_normal(const LMEJumpOperator* jo, double tol);

/* Compute the operator norm ||L|| = max singular value */
double lme_jo_operator_norm(const LMEJumpOperator* jo);

/* Compute the Hilbert-Schmidt norm ||L||_{HS} = sqrt(Tr(L†L)) */
double lme_jo_hilbert_schmidt_norm(const LMEJumpOperator* jo);

/* Compute singular values of the jump operator */
int lme_jo_singular_values(const LMEJumpOperator* jo, double* svals, int max_svals);

/* ========================================================================
 * L3: Dissipator Superoperator in Liouville Space
 * ======================================================================== */

/* Allocate a dissipator for a given jump operator */
LMEDissipator* lme_dissipator_create(LMEJumpOperator* jo);

void lme_dissipator_free(LMEDissipator* diss);

/* Build the Liouville-space matrix representation of D[L].
 * D[L] in vectorized form:
 *   D_vec = L⊗L* - ½(L†L⊗I + I⊗(L†L)^T)
 */
void lme_dissipator_build_liouville_matrix(LMEDissipator* diss);

/* Apply the dissipator to a density matrix: ρ_out = D[L](ρ_in) */
void lme_dissipator_apply(const LMEDissipator* diss,
                           const LMEDensityMatrix* rho_in,
                           LMEDensityMatrix* rho_out);

/* Apply the dissipator in vectorized form */
void lme_dissipator_apply_vec(const LMEDissipator* diss,
                                const LMEVectorizedDM* vec_in,
                                LMEVectorizedDM* vec_out);

/* ========================================================================
 * L3: Liouvillian Assembly — Full Generator Construction
 * ======================================================================== */

/* Allocate a Liouvillian with given Hilbert space dimension */
LMELiouvillian* lme_liouvillian_create(int hilbert_dim);

void lme_liouvillian_free(LMELiouvillian* L);

/* Set the Hamiltonian part of the Liouvillian */
void lme_liouvillian_set_hamiltonian(LMELiouvillian* L, LMEHermitianOp* H);

/* Add a jump operator to the Liouvillian */
void lme_liouvillian_add_jump_operator(LMELiouvillian* L, LMEJumpOperator* jo);

/* Build the full n²×n² Liouvillian matrix:
 *   L = -i(H⊗I - I⊗H^T) + Σ_k γ_k (L_k⊗L_k* - ½(L_k†L_k⊗I + I⊗(L_k†L_k)^T))
 */
void lme_liouvillian_assemble(LMELiouvillian* L);

/* Check CPTP conditions for the Liouvillian */
bool lme_liouvillian_is_cptp(const LMELiouvillian* L);

/* ========================================================================
 * L5: Liouvillian Operations
 * ======================================================================== */

/* Apply the Liouvillian to a vectorized density matrix: |ρ_out⟩⟩ = L |ρ_in⟩⟩ */
void lme_liouvillian_apply_vec(const LMELiouvillian* L,
                                 const LMEVectorizedDM* vec_in,
                                 LMEVectorizedDM* vec_out);

/* Apply the Liouvillian to a density matrix (matrix form): ρ_out = L[ρ_in] */
void lme_liouvillian_apply(const LMELiouvillian* L,
                             const LMEDensityMatrix* rho_in,
                             LMEDensityMatrix* rho_out);

/* Compute the adjoint Liouvillian L† acting on observables:
 *   L†[A] = i[H, A] + Σ_k γ_k (L_k† A L_k - ½{L_k† L_k, A})
 */
void lme_liouvillian_adjoint_apply(const LMELiouvillian* L,
                                     const LMEHermitianOp* obs_in,
                                     LMEHermitianOp* obs_out);

/* Extract the Hamiltonian part (coherent) of the Liouvillian */
void lme_liouvillian_get_coherent_part(const LMELiouvillian* L,
                                         LMEDensityMatrix* result,
                                         const LMEDensityMatrix* rho);

/* Extract the dissipative part (incoherent) of the Liouvillian */
void lme_liouvillian_get_dissipative_part(const LMELiouvillian* L,
                                            LMEDensityMatrix* result,
                                            const LMEDensityMatrix* rho);

/* ========================================================================
 * L3: Tensor Product Utilities (for Liouville space construction)
 * ======================================================================== */

/* Kronecker product: C = A ⊗ B, dimensions: A(m×n), B(p×q), C(mp×nq) */
void lme_kron(const double _Complex* A, int ma, int na,
               const double _Complex* B, int mb, int nb,
               double _Complex* C);

/* Trace of matrix product: Tr(AB) */
LMEComplex lme_trace_product(const double _Complex* A,
                               const double _Complex* B, int n);

/* ========================================================================
 * L2: Standard Dissipator Sets for Common Models
 * ======================================================================== */

/* Create standard dephasing dissipator for an N-level system:
 *   L_k = |k⟩⟨k| for k=0..N-1, equal rates γ
 */
typedef struct {
    LMEJumpOperator** jump_ops;
    int num_ops;
} LMEStandardDissipators;

LMEStandardDissipators* lme_std_create_dephasing(int N, double gamma);
LMEStandardDissipators* lme_std_create_amplitude_damping(int N, double gamma);
LMEStandardDissipators* lme_std_create_thermal(int N, double gamma_down, double gamma_up,
                                                  double temperature, double level_spacing);
LMEStandardDissipators* lme_std_create_depolarizing(int N, double gamma);
void lme_std_free(LMEStandardDissipators* sd);

/* Add all standard dissipators to a Liouvillian at once */
void lme_liouvillian_add_standard_set(LMELiouvillian* L,
                                        const LMEStandardDissipators* sd);

/* ========================================================================
 * L5: Jump Operator Time Dependence
 * ======================================================================== */

/* Time-dependent jump operator: L(t) = f(t) * L₀ */
typedef struct {
    LMEJumpOperator* base_op;     /* Base operator L₀ */
    double (*amplitude_fn)(double t, void* params); /* f(t) */
    void* params;                  /* Parameters for f(t) */
    char param_desc[64];           /* Description of parameters */
} LMETimeDependentJO;

LMETimeDependentJO* lme_tdjo_create(LMEJumpOperator* base,
                                      double (*fn)(double t, void* params),
                                      void* params, const char* desc);
void lme_tdjo_free(LMETimeDependentJO* tdjo);
void lme_tdjo_evaluate(const LMETimeDependentJO* tdjo, double t,
                         LMEJumpOperator* result);

/* Common time-dependent amplitude functions */
double lme_amplitude_constant(double t, void* params);
double lme_amplitude_gaussian(double t, void* params);
double lme_amplitude_exponential_decay(double t, void* params);
double lme_amplitude_sinusoidal(double t, void* params);
double lme_amplitude_lorentzian(double t, void* params);

/* ========================================================================
 * L8: Non-Markovian Extensions — Time-Convolutionless (TCL) Form
 * ======================================================================== */

/* Time-dependent rates for TCL master equation:
 *   dρ/dt = -i[H(t), ρ] + Σ_k γ_k(t) D[L_k](ρ)
 */
typedef struct {
    LMEJumpOperator** jump_ops;
    double* rates;           /* γ_k(t) at current time */
    double (*rate_fns[16])(double t, void* params);
    void* rate_params[16];
    int num_ops;
} LMETCLGenerator;

LMETCLGenerator* lme_tcl_create(int max_ops);
void lme_tcl_free(LMETCLGenerator* tcl);
void lme_tcl_set_rate_function(LMETCLGenerator* tcl, int idx,
                                 double (*fn)(double t, void* p), void* p);
void lme_tcl_evaluate_rates(LMETCLGenerator* tcl, double t);
void lme_tcl_apply_to_dm(const LMETCLGenerator* tcl,
                           const LMEDensityMatrix* rho_in,
                           LMEDensityMatrix* rho_out,
                           const LMEHermitianOp* H);

#endif /* LME_DISSIPATOR_H */