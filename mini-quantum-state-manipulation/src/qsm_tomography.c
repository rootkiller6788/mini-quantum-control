#include "qsm_measurement.h"
#include "qsm_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

/* ============================================================================
 * Quantum State Verification & Fidelity Benchmarks
 *
 * Utilities for verifying the quality of state manipulation:
 *   - Multi-qubit state preparation fidelity
 *   - Bell inequality violation tests
 *   - Entanglement witnesses
 *   - State purity and coherence tracking
 * ============================================================================ */

/* --- Entanglement Witness for Bell states --- */
typedef struct {
    double chsh_s;           /* CHSH S value: S = E(a,b)-E(a,b')+E(a',b)+E(a',b') */
    bool violates_bell;      /* S > 2 violates local realism */
    double violation_margin; /* S - 2 */
} QSMBellTestResult;

/* --- Bell state fidelity from density matrix elements --- */
typedef struct {
    double population_00;    /* |⟨00|ρ|00⟩| */
    double population_11;    /* |⟨11|ρ|11⟩| */
    double coherence_term;   /* |ρ_{00,11}| */
    double bell_fidelity;    /* F = ⟨Φ⁺|ρ|Φ⁺⟩ */
    double concurrence;      /* Entanglement measure C */
    double negativity;       /* Logarithmic negativity E_N */
} QSMBellStateMetrics;

/* --- Multi-qubit State Analysis --- */
typedef struct {
    int num_qubits;
    double* single_qubit_purity;  /* Purity of each reduced qubit */
    double* pairwise_concurrence; /* Concurrence between qubit pairs */
    double global_purity;         /* Tr(ρ²) of full state */
    double gme;                   /* Genuine multipartite entanglement measure */
    bool is_fully_separable;
} QSMMultiQubitAnalysis;

/* ============================================================================
 * Bell State Preparation Verification
 * ============================================================================ */

static QSMState* bell_state_phi_plus(void) {
    /* |Φ⁺⟩ = (|00⟩ + |11⟩)/√2 */
    QSMState* state = qsm_state_create(4);
    state->amplitudes[0] = 1.0 / sqrt(2.0);
    state->amplitudes[3] = 1.0 / sqrt(2.0);
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

static QSMState* bell_state_psi_plus(void) {
    /* |Ψ⁺⟩ = (|01⟩ + |10⟩)/√2 */
    QSMState* state = qsm_state_create(4);
    state->amplitudes[1] = 1.0 / sqrt(2.0);
    state->amplitudes[2] = 1.0 / sqrt(2.0);
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

static QSMState* bell_state_phi_minus(void) {
    /* |Φ⁻⟩ = (|00⟩ - |11⟩)/√2 */
    QSMState* state = qsm_state_create(4);
    state->amplitudes[0] = 1.0 / sqrt(2.0);
    state->amplitudes[3] = -1.0 / sqrt(2.0);
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

static QSMState* bell_state_psi_minus(void) {
    /* |Ψ⁻⟩ = (|01⟩ - |10⟩)/√2 */
    QSMState* state = qsm_state_create(4);
    state->amplitudes[1] = 1.0 / sqrt(2.0);
    state->amplitudes[2] = -1.0 / sqrt(2.0);
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

QSMBellStateMetrics qsm_compute_bell_metrics(const QSMDensityMatrix* rho,
                                               int bell_type) {
    /* Compute fidelity, concurrence, and negativity for a 2-qubit state. */
    QSMBellStateMetrics metrics;
    memset(&metrics, 0, sizeof(metrics));
    if (!rho || rho->dimension != 4) return metrics;

    QSMState* target;
    switch (bell_type) {
        case 0: target = bell_state_phi_plus(); break;
        case 1: target = bell_state_psi_plus(); break;
        case 2: target = bell_state_phi_minus(); break;
        case 3: target = bell_state_psi_minus(); break;
        default: target = bell_state_phi_plus(); break;
    }

    /* Fidelity F = ⟨ψ|ρ|ψ⟩ = Σᵢⱼ ψᵢ* ρᵢⱼ ψⱼ */
    double _Complex fid = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            fid += conj(target->amplitudes[i]) * rho->data[i * 4 + j]
                   * target->amplitudes[j];
    metrics.bell_fidelity = creal(fid);
    if (metrics.bell_fidelity < 0) metrics.bell_fidelity = 0;

    /* Concurrence C = max(0, √λ₁ - √λ₂ - √λ₃ - √λ₄)
     * where λᵢ are eigenvalues of ρ(σ_y⊗σ_y)ρ*(σ_y⊗σ_y) in descending order. */
    double _Complex spin_flip[16] = {
        0, 0, 0, -1,
        0, 0, 1, 0,
        0, 1, 0, 0,
        -1, 0, 0, 0
    };
    /* Compute R = ρ (σ_y ⊗ σ_y) ρ* (σ_y ⊗ σ_y) */
    QSMOperator* R = qsm_op_create(4);
    /* temp = ρ (σ_y ⊗ σ_y), then R = temp * ρ* * (σ_y ⊗ σ_y) */
    QSMOperator* temp = qsm_op_create(4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex s = 0;
            for (int k = 0; k < 4; k++)
                s += rho->data[i * 4 + k] * spin_flip[k * 4 + j];
            temp->data[i * 4 + j] = s;
        }
    /* conj_rho */
    QSMOperator* rho_conj = qsm_op_create(4);
    for (int i = 0; i < 16; i++) rho_conj->data[i] = conj(rho->data[i]);
    QSMOperator* temp2 = qsm_op_create(4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex s = 0;
            for (int k = 0; k < 4; k++)
                s += temp->data[i * 4 + k] * rho_conj->data[k * 4 + j];
            temp2->data[i * 4 + j] = s;
        }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex s = 0;
            for (int k = 0; k < 4; k++)
                s += temp2->data[i * 4 + k] * spin_flip[k * 4 + j];
            R->data[i * 4 + j] = s;
        }
    qsm_op_eigendecompose(R);
    /* Sort eigenvalues descending */
    double ev[4];
    for (int i = 0; i < 4; i++) ev[i] = R->eigenvalues[i];
    for (int i = 0; i < 3; i++)
        for (int j = i + 1; j < 4; j++)
            if (ev[j] > ev[i]) { double t = ev[i]; ev[i] = ev[j]; ev[j] = t; }
    double s1 = sqrt(ev[0] > 0 ? ev[0] : 0);
    double s2 = sqrt(ev[1] > 0 ? ev[1] : 0);
    double s3 = sqrt(ev[2] > 0 ? ev[2] : 0);
    double s4 = sqrt(ev[3] > 0 ? ev[3] : 0);
    metrics.concurrence = (s1 > s2 + s3 + s4) ? (s1 - s2 - s3 - s4) : 0.0;

    /* Negativity N = (||ρ^{T_A}||₁ - 1)/2 */
    /* Partial transpose on first qubit */
    QSMOperator* rho_TA = qsm_op_create(4);
    /* ρ^{T_A}_{ij,kl} → ρ^{T_A}_{kj,il} */
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            for (int k = 0; k < 2; k++)
                for (int l = 0; l < 2; l++)
                    rho_TA->data[(k * 2 + j) * 4 + (i * 2 + l)] =
                        rho->data[(i * 2 + j) * 4 + (k * 2 + l)];
    qsm_op_eigendecompose(rho_TA);
    double neg_sum = 0.0;
    for (int i = 0; i < 4; i++)
        if (rho_TA->eigenvalues[i] < 0)
            neg_sum -= rho_TA->eigenvalues[i];
    metrics.negativity = neg_sum;

    qsm_state_free(target);
    qsm_op_free(R); qsm_op_free(temp); qsm_op_free(temp2);
    qsm_op_free(rho_conj); qsm_op_free(rho_TA);
    return metrics;
}

QSMBellTestResult qsm_chsh_test(QSMDensityMatrix* rho) {
    /* CHSH inequality test for 2-qubit state ρ.
     * Measures: A = σ_z⊗I, A' = σ_x⊗I, B = I⊗(-σ_z-σ_x)/√2, B' = I⊗(σ_z-σ_x)/√2
     * S = E(a,b) - E(a,b') + E(a',b) + E(a',b') */
    QSMBellTestResult result;
    memset(&result, 0, sizeof(result));
    if (!rho || rho->dimension != 4) return result;

    /* Define measurement operators */
    QSMOperator *A  = qsm_op_create(4);  /* σ_z ⊗ I */
    QSMOperator *Ap = qsm_op_create(4);  /* σ_x ⊗ I */
    QSMOperator *B  = qsm_op_create(4);  /* I ⊗ (σ_z+σ_x)/√2 */
    QSMOperator *Bp = qsm_op_create(4);  /* I ⊗ (σ_z-σ_x)/√2 */

    double isqrt2 = 1.0 / sqrt(2.0);

    /* σ_z ⊗ I: diag(1,1,-1,-1) */
    A->data[0] = 1.0; A->data[1 * 4 + 1] = 1.0;
    A->data[2 * 4 + 2] = -1.0; A->data[3 * 4 + 3] = -1.0;

    /* σ_x ⊗ I: [[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]] */
    Ap->data[0 * 4 + 2] = Ap->data[1 * 4 + 3] = 1.0;
    Ap->data[2 * 4 + 0] = Ap->data[3 * 4 + 1] = 1.0;

    /* I ⊗ M where M = (σ_z+σ_x)/√2.
     * I⊗M has M in top-left 2x2 and bottom-right 2x2 blocks, zeros elsewhere.
     * M = [[1/√2, 1/√2], [1/√2, -1/√2]] */
    B->data[0 * 4 + 0] = isqrt2; B->data[0 * 4 + 1] = isqrt2;
    B->data[1 * 4 + 0] = isqrt2; B->data[1 * 4 + 1] = -isqrt2;
    B->data[2 * 4 + 2] = isqrt2; B->data[2 * 4 + 3] = isqrt2;
    B->data[3 * 4 + 2] = isqrt2; B->data[3 * 4 + 3] = -isqrt2;

    /* I ⊗ M' where M' = (-σ_z+σ_x)/√2 (b' = 3π/4 on Bloch equator).
     * M' = [[-1/√2, 1/√2], [1/√2, 1/√2]] */
    Bp->data[0 * 4 + 0] = -isqrt2; Bp->data[0 * 4 + 1] = isqrt2;
    Bp->data[1 * 4 + 0] = isqrt2; Bp->data[1 * 4 + 1] = isqrt2;
    Bp->data[2 * 4 + 2] = -isqrt2; Bp->data[2 * 4 + 3] = isqrt2;
    Bp->data[3 * 4 + 2] = isqrt2; Bp->data[3 * 4 + 3] = isqrt2;

    /* E(a,b) = Tr(ρ · M) where M = A·B = A⊗B (since they act on different subsystems).
     * Compute Tr(M·ρ) = Σᵢⱼ Mᵢⱼ ρⱼᵢ */
    QSMOperator* prod = qsm_op_create(4);
    double Eab = 0.0, Eabp = 0.0, Eapb = 0.0, Eapbp = 0.0;

    /* Helper to compute expectation value Tr(M·rho) properly */
    #define COMPUTE_EXPECT(M_A, M_B, OUT) do { \
        for (int i2 = 0; i2 < 4; i2++) \
            for (int j2 = 0; j2 < 4; j2++) { \
                double _Complex s2 = 0; \
                for (int k2 = 0; k2 < 4; k2++) \
                    s2 += (M_A)->data[i2 * 4 + k2] * (M_B)->data[k2 * 4 + j2]; \
                prod->data[i2 * 4 + j2] = s2; \
            } \
        double _Complex tr2 = 0; \
        for (int i3 = 0; i3 < 4; i3++) \
            for (int j3 = 0; j3 < 4; j3++) \
                tr2 += prod->data[i3 * 4 + j3] * rho->data[j3 * 4 + i3]; \
        OUT = creal(tr2); \
    } while(0)

    COMPUTE_EXPECT(A,  B,  Eab);
    COMPUTE_EXPECT(A,  Bp, Eabp);
    COMPUTE_EXPECT(Ap, B,  Eapb);
    COMPUTE_EXPECT(Ap, Bp, Eapbp);

    #undef COMPUTE_EXPECT

    result.chsh_s = Eab - Eabp + Eapb + Eapbp;
    result.violates_bell = (result.chsh_s > 2.0);
    result.violation_margin = result.chsh_s - 2.0;

    qsm_op_free(A); qsm_op_free(Ap); qsm_op_free(B); qsm_op_free(Bp);
    qsm_op_free(prod);
    return result;
}

/* ============================================================================
 * Entanglement Witness Construction
 * ============================================================================ */

double qsm_entanglement_witness(QSMDensityMatrix* rho, int witness_type) {
    /* Compute entanglement witness value.
     * type=0: W = ½I - |Φ⁺⟩⟨Φ⁺| (detects non-separability near |Φ⁺⟩)
     * Returns Tr(Wρ). Negative value → entangled. */
    if (!rho || rho->dimension != 4) return 1.0;
    (void)witness_type;
    /* W = 0.5*I - |Φ⁺⟩⟨Φ⁺| */
    QSMState* bp = bell_state_phi_plus();
    QSMDensityMatrix* projector = qsm_dm_from_state(bp);
    double tr_wr = 0.5 * qsm_dm_trace(rho);
    /* Tr(|Φ⁺⟩⟨Φ⁺| ρ) = ⟨Φ⁺|ρ|Φ⁺⟩ */
    double _Complex fid = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            fid += conj(bp->amplitudes[i]) * rho->data[i * 4 + j] * bp->amplitudes[j];
    tr_wr -= creal(fid);
    qsm_state_free(bp);
    qsm_dm_free(projector);
    return tr_wr;
}

/* ============================================================================
 * GHZ State Preparation & Verification
 * ============================================================================ */

QSMState* qsm_ghz_state_create(int num_qubits) {
    /* |GHZ⟩ = (|0...0⟩ + |1...1⟩)/√2 */
    int dim = 1 << num_qubits;
    QSMState* state = qsm_state_create(dim);
    state->amplitudes[0] = 1.0 / sqrt(2.0);
    state->amplitudes[dim - 1] = 1.0 / sqrt(2.0);
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

QSMState* qsm_w_state_create(int num_qubits) {
    /* |W⟩ = (|10...0⟩ + |01...0⟩ + ... + |0...01⟩)/√N */
    int dim = 1 << num_qubits;
    QSMState* state = qsm_state_create(dim);
    double amp = 1.0 / sqrt(num_qubits);
    for (int i = 0; i < num_qubits; i++)
        state->amplitudes[1 << i] = amp;
    state->norm = 1.0;
    state->normalized = true;
    return state;
}

double qsm_ghz_fidelity(QSMDensityMatrix* rho) {
    /* Fidelity with ideal GHZ state: F = ⟨GHZ|ρ|GHZ⟩
     * For 2-qubit: same as Bell state fidelity */
    if (!rho) return 0.0;
    int dim = rho->dimension;
    QSMState* ghz = qsm_ghz_state_create(0);
    /* Figure out num_qubits from dim */
    int nq = 0;
    while ((1 << nq) != dim) nq++;
    qsm_state_free(ghz);
    ghz = qsm_ghz_state_create(nq);
    double _Complex fid = 0;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            fid += conj(ghz->amplitudes[i]) * rho->data[i * dim + j] * ghz->amplitudes[j];
    qsm_state_free(ghz);
    return creal(fid);
}

/* ============================================================================
 * Quantum State Tracking Over Time
 * ============================================================================ */

typedef struct {
    double* fidelities;
    double* purities;
    double* entropies;
    double* times;
    int num_points;
} QSMStateTrajectory;

QSMStateTrajectory* qsm_trajectory_create(int num_points) {
    QSMStateTrajectory* traj = (QSMStateTrajectory*)calloc(1, sizeof(QSMStateTrajectory));
    traj->num_points = num_points;
    traj->fidelities = (double*)calloc(num_points, sizeof(double));
    traj->purities = (double*)calloc(num_points, sizeof(double));
    traj->entropies = (double*)calloc(num_points, sizeof(double));
    traj->times = (double*)calloc(num_points, sizeof(double));
    return traj;
}

void qsm_trajectory_free(QSMStateTrajectory* traj) {
    if (!traj) return;
    free(traj->fidelities);
    free(traj->purities);
    free(traj->entropies);
    free(traj->times);
    free(traj);
}

/* ============================================================================
 * Noise Channel Simulation (for state manipulation verification)
 * ============================================================================ */

void qsm_apply_depolarizing_channel(QSMDensityMatrix* rho, double p) {
    /* ρ → (1-p)ρ + p I/d (d-dimensional depolarizing) */
    if (!rho || p < 0 || p > 1) return;
    int dim = rho->dimension;
    for (int i = 0; i < dim * dim; i++)
        rho->data[i] = (1.0 - p) * rho->data[i];
    for (int i = 0; i < dim; i++)
        rho->data[i * dim + i] += p / dim;
    qsm_dm_trace(rho);
    qsm_dm_purity(rho);
    qsm_dm_classify(rho);
}

void qsm_apply_dephasing_channel(QSMDensityMatrix* rho, double p) {
    /* Phase damping (dephasing): ρ → (1-p)ρ + p ZρZ (for single qubit) */
    if (!rho || rho->dimension != 2 || p < 0 || p > 1) return;
    QSMDensityMatrix* result = qsm_dm_create(2);
    /* σ_z ρ σ_z */
    result->data[0] = rho->data[0];
    result->data[1] = -rho->data[1];
    result->data[2] = -rho->data[2];
    result->data[3] = rho->data[3];
    for (int i = 0; i < 4; i++)
        rho->data[i] = (1.0 - p) * rho->data[i] + p * result->data[i];
    qsm_dm_free(result);
    qsm_dm_trace(rho);
    qsm_dm_purity(rho);
    qsm_dm_classify(rho);
}

void qsm_apply_amplitude_damping(QSMDensityMatrix* rho, double gamma) {
    /* Amplitude damping (T₁ process):
     * ρ → E₀ρE₀† + E₁ρE₁†
     * E₀ = [[1,0],[0,√(1-γ)]], E₁ = [[0,√γ],[0,0]] */
    if (!rho || rho->dimension != 2 || gamma < 0 || gamma > 1) return;
    double sg = sqrt(1.0 - gamma);
    QSMDensityMatrix* result = qsm_dm_create(2);
    /* E₀ ρ E₀† = [[ρ₀₀, sg·ρ₀₁], [sg·ρ₁₀, (1-γ)ρ₁₁]] */
    result->data[0] = rho->data[0];
    result->data[1] = sg * rho->data[1];
    result->data[2] = sg * rho->data[2];
    result->data[3] = (1.0 - gamma) * rho->data[3];
    /* E₁ ρ E₁† = [[γ·ρ₁₁, 0], [0, 0]] */
    result->data[0] += gamma * rho->data[3];
    for (int i = 0; i < 4; i++)
        rho->data[i] = result->data[i];
    qsm_dm_free(result);
    qsm_dm_trace(rho);
    qsm_dm_purity(rho);
    qsm_dm_classify(rho);
}
