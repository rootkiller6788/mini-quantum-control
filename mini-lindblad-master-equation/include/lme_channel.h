#ifndef LME_CHANNEL_H
#define LME_CHANNEL_H

#include "lme_core.h"

/* ============================================================================
 * Quantum Channels — CPTP Maps, Kraus, Choi, and Stinespring
 *
 * A quantum channel Φ is a completely positive, trace-preserving (CPTP)
 * linear map on density matrices. Every Lindblad generator L defines
 * a CPTP dynamical semigroup via Φ_t = exp(L t).
 *
 * The relationship between Lindblad and channels:
 *   - Φ_t(ρ) = exp(L t)[ρ] is CPTP for all t ≥ 0
 *   - Conversely, under smoothness conditions, every CPTP semigroup
 *     has a Lindblad generator L
 *
 * Representations:
 *   - Kraus: Φ(ρ) = Σ_k K_k ρ K_k†,  Σ_k K_k† K_k = I
 *   - Choi-Jamiołkowski: C_Φ = (I ⊗ Φ)(|Ω⟩⟨Ω|),  Φ CP ⇔ C_Φ ≥ 0
 *   - Stinespring: Φ(ρ) = Tr_E[U(ρ ⊗ |e₀⟩⟨e₀|)U†]
 *
 * Refs: Kraus (1983) "States, Effects, and Operations"
 *       Choi (1975) "CP linear maps on C*-algebras"
 *       Watrous (2018) "Theory of Quantum Information"
 * ============================================================================ */

/* ========================================================================
 * L1+L3: Kraus Channel Construction
 * ======================================================================== */

LMEKrausChannel* lme_kraus_create(int dimension, int num_operators);
void lme_kraus_free(LMEKrausChannel* channel);
LMEKrausChannel* lme_kraus_clone(const LMEKrausChannel* channel);

/* Set individual Kraus operator */
void lme_kraus_set_operator(LMEKrausChannel* channel, int idx,
                              const double _Complex* op_data);

/* ========================================================================
 * L1: Standard Quantum Channels (Canonical Examples)
 * ======================================================================== */

/* Dephasing channel: E(ρ) = (1-p)ρ + p σ_z ρ σ_z for qubits */
LMEKrausChannel* lme_channel_dephasing_qubit(double p);

/* Amplitude damping channel (T1 decay):
 * K₀ = [[1,0],[0,√(1-γ)]], K₁ = [[0,√γ],[0,0]] */
LMEKrausChannel* lme_channel_amplitude_damping(double gamma);

/* Depolarizing channel: E(ρ) = (1-p)ρ + p I/2 for qubits */
LMEKrausChannel* lme_channel_depolarizing_qubit(double p);

/* Phase damping channel — pure phase noise without energy decay */
LMEKrausChannel* lme_channel_phase_damping(double lambda);

/* Thermal channel for qubits (generalized amplitude damping):
 * Combines cooling (γ↓) and heating (γ↑) */
LMEKrausChannel* lme_channel_thermal_qubit(double gamma_down, double gamma_up);

/* Bit flip channel: E(ρ) = (1-p)ρ + p σ_x ρ σ_x */
LMEKrausChannel* lme_channel_bit_flip(double p);

/* Phase flip channel: E(ρ) = (1-p)ρ + p σ_z ρ σ_z */
LMEKrausChannel* lme_channel_phase_flip(double p);

/* Bit-phase flip channel: E(ρ) = (1-p)ρ + p σ_y ρ σ_y */
LMEKrausChannel* lme_channel_bit_phase_flip(double p);

/* ========================================================================
 * L3: Channel Transformations (Channel Arithmetic)
 * ======================================================================== */

/* Concatenation: (Φ₂ ∘ Φ₁)(ρ) = Φ₂(Φ₁(ρ)) */
LMEKrausChannel* lme_channel_concatenate(const LMEKrausChannel* ch1,
                                            const LMEKrausChannel* ch2);

/* Convex combination: Φ = λ Φ₁ + (1-λ) Φ₂ */
LMEKrausChannel* lme_channel_convex_combination(const LMEKrausChannel* ch1,
                                                   const LMEKrausChannel* ch2,
                                                   double lambda);

/* Tensor product: (Φ₁ ⊗ Φ₂)(ρ₁₂) = Σ_{i,j} (K_i⊗M_j) ρ₁₂ (K_i⊗M_j)† */
LMEKrausChannel* lme_channel_tensor_product(const LMEKrausChannel* ch1,
                                               const LMEKrausChannel* ch2);

/* ========================================================================
 * L2: Channel Properties and Verification
 * ======================================================================== */

/* Apply channel to density matrix */
void lme_channel_apply(const LMEKrausChannel* channel,
                         const LMEDensityMatrix* rho_in,
                         LMEDensityMatrix* rho_out);

/* Verify trace preservation: ||Σ_k K_k† K_k - I|| < tol */
bool lme_channel_is_trace_preserving(const LMEKrausChannel* channel, double tol);

/* Verify complete positivity via Choi matrix */
bool lme_channel_is_completely_positive(const LMEKrausChannel* channel, double tol);

/* Verify unitality: Φ(I) = I */
bool lme_channel_is_unital(const LMEKrausChannel* channel, double tol);

/* Compute the diamond norm distance between two channels:
 * ||Φ₁ - Φ₂||_◇ = sup_ρ ||(I ⊗ Φ₁)(ρ) - (I ⊗ Φ₂)(ρ)||_1 */
double lme_channel_diamond_norm(const LMEKrausChannel* ch1,
                                  const LMEKrausChannel* ch2);

/* Compute channel fidelity: F(Φ₁, Φ₂) = min_ρ F((I⊗Φ₁)(ρ), (I⊗Φ₂)(ρ)) */
double lme_channel_fidelity(const LMEKrausChannel* ch1,
                              const LMEKrausChannel* ch2);

/* ========================================================================
 * L3: Choi-Jamiolkowski Isomorphism
 * ======================================================================== */

/* Build Choi matrix from Kraus channel:
 * C_Φ = Σ_k vec(K_k) vec(K_k)†  where vec(K) is column-stacking. */
LMEChoiMatrix* lme_choi_from_kraus(const LMEKrausChannel* channel);
void lme_choi_free(LMEChoiMatrix* choi);

/* Build Choi matrix directly from a CP map */
LMEChoiMatrix* lme_choi_create(int hilbert_dim);
bool lme_choi_is_positive(const LMEChoiMatrix* choi, double tol);

/* Reconstruct Kraus operators from Choi matrix:
 * K_k = √(λ_k) unvec(v_k) where (λ_k, v_k) are eigenpairs of C_Φ. */
LMEKrausChannel* lme_kraus_from_choi(const LMEChoiMatrix* choi,
                                        double truncation_tol);

/* ========================================================================
 * L3: Stinespring Dilation
 *
 * Every CPTP map Φ on system A can be dilated to a unitary U_{AE} on
 * A⊗E such that Φ(ρ) = Tr_E[U_{AE}(ρ ⊗ |0⟩⟨0|_E)U_{AE}†].
 * The environment E has dimension at most (dim A)².
 * ======================================================================== */

typedef struct {
    double _Complex* unitary;    /* Dilation unitary U_{AE} */
    int dim_A;                    /* System dimension */
    int dim_E;                    /* Environment dimension */
    LMEKrausChannel* channel;    /* Original channel */
} LMEStinespringDilation;

/* Construct Stinespring dilation from Kraus channel */
LMEStinespringDilation* lme_stinespring_from_kraus(
    const LMEKrausChannel* channel);

void lme_stinespring_free(LMEStinespringDilation* dilation);

/* Apply the dilated unitary to system+environment */
void lme_stinespring_apply(const LMEStinespringDilation* dilation,
                             const LMEDensityMatrix* rho_A,
                             LMEDensityMatrix* rho_AE_out);

/* ========================================================================
 * L4: From Lindblad to Kraus — Channel at Finite Time
 *
 * Given Liouvillian L, compute the CPTP channel at time t:
 *   Φ_t = exp(L t),  Φ_t(ρ) = exp(L t)[ρ]
 *
 * The Kraus operators can be obtained from the Choi matrix of Φ_t.
 * ======================================================================== */

/* Compute the channel at time t from the Liouvillian */
LMEKrausChannel* lme_channel_from_lindblad(const LMELiouvillian* L,
                                              double t,
                                              double truncation_tol);

/* Compute the channel in Choi representation at time t */
LMEChoiMatrix* lme_choi_from_lindblad(const LMELiouvillian* L, double t);

/* ========================================================================
 * L2: Channel Capacities
 * ======================================================================== */

/* Holevo capacity (one-shot): χ(Φ) = max_{p_x,ρ_x} [S(Φ(Σp_xρ_x)) - Σp_x S(Φ(ρ_x))]
 * where S is von Neumann entropy. */
double lme_channel_holevo_capacity(const LMEKrausChannel* channel,
                                     int num_ensemble_states,
                                     int max_iterations);

/* Quantum capacity (coherent information):
 * Q(Φ) = lim_{n→∞} max_ρ [S(Φ^{⊗n}(ρ)) - S((I⊗Φ^{⊗n})(|ψ_ρ⟩⟨ψ_ρ|))]/n */
double lme_channel_quantum_capacity_lower_bound(
    const LMEKrausChannel* channel, const LMEDensityMatrix* rho);

/* Classical capacity: C(Φ) = lim_{n→∞} χ(Φ^{⊗n})/n */
double lme_channel_classical_capacity_lower_bound(
    const LMEKrausChannel* channel);

/* ========================================================================
 * L2: Entanglement Breaking and Degradability
 * ======================================================================== */

/* Check if channel is entanglement-breaking:
 * (I ⊗ Φ)(|Φ⁺⟩⟨Φ⁺|) is separable. */
bool lme_channel_is_entanglement_breaking(const LMEKrausChannel* channel,
                                            double tol);

/* Check if channel is degradable: ∃ complementary channel Ψ s.t.
 * Ψ∘Φ^c = Φ for some CPTP Ψ.
 * Degradable channels have additive coherent information. */
bool lme_channel_is_degradable(const LMEKrausChannel* channel, double tol);

/* Compute the complementary channel Φ^c */
LMEKrausChannel* lme_channel_complementary(const LMEKrausChannel* channel);

/* ========================================================================
 * L8: Random Unitary Channels and Twirling
 * ======================================================================== */

/* Random unitary channel: Φ(ρ) = Σ_k p_k U_k ρ U_k† */
LMEKrausChannel* lme_channel_random_unitary(int dimension, int num_unitaries,
                                               double* probabilities,
                                               double _Complex** unitaries);

/* Pauli twirl: removes off-diagonal terms of a channel */
LMEKrausChannel* lme_channel_pauli_twirl(const LMEKrausChannel* channel);

/* Clifford twirl: transforms channel to Pauli channel (for qubits) */
LMEKrausChannel* lme_channel_clifford_twirl(const LMEKrausChannel* channel);

/* ========================================================================
 * L7: Application — Quantum Error Correction Channel Model
 * ======================================================================== */

/* Pauli error channel with independent X, Y, Z error probabilities */
LMEKrausChannel* lme_channel_pauli_error(double p_x, double p_y, double p_z);

/* Correlated noise channel for two qubits */
LMEKrausChannel* lme_channel_correlated_two_qubit(double p_single,
                                                     double p_correlated);

#endif /* LME_CHANNEL_H */