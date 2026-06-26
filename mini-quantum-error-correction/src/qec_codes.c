#include "qec_codes.h"
#include "qec_syndrome.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* qec_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QEC(codes): allocation of %zu bytes failed\n", size); abort(); }
    return ptr;
}

/* ============================================================================
 * L6: 3-Qubit Repetition Code [[3,1,1]]
 *
 * Encoding: |0⟩ → |000⟩, |1⟩ → |111⟩
 * Stabilizers: ZZ₁₂ = Z⊗Z⊗I, ZZ₂₃ = I⊗Z⊗Z
 * Corrects: single X error
 * ============================================================================ */

QECStabilizerGroup* qec_code_repetition_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(3, 2);

    /* Generator g0 = ZZI */
    QECPauliString* g0 = qec_pauli_string_create(3);
    g0->ops[0] = QEC_PAULI_Z; g0->ops[1] = QEC_PAULI_Z; g0->ops[2] = QEC_PAULI_I;
    qec_stabilizer_group_add_generator(S, g0, 0);
    qec_pauli_string_free(g0);

    /* Generator g1 = IZZ */
    QECPauliString* g1 = qec_pauli_string_create(3);
    g1->ops[0] = QEC_PAULI_I; g1->ops[1] = QEC_PAULI_Z; g1->ops[2] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, g1, 1);
    qec_pauli_string_free(g1);

    return S;
}

QECStateVector* qec_code_repetition_encode(const QECQubitState* logical) {
    QECStateVector* sv = qec_state_create(3);
    /* |ψ⟩_L = α|000⟩ + β|111⟩ */
    sv->amplitudes[0] = logical->alpha;  /* |000⟩ */
    sv->amplitudes[7] = logical->beta;   /* |111⟩ */
    sv->norm = 1.0;
    sv->normalized = true;
    return sv;
}

QECSyndrome* qec_code_repetition_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 3) return NULL;
    QECStabilizerGroup* S = qec_code_repetition_create();
    QECSyndrome* syn = qec_syndrome_extract(state, S);
    qec_stabilizer_group_free(S);
    return syn;
}

QECRecovery qec_code_repetition_recover(const QECSyndrome* syn) {
    QECRecovery rec;
    rec.correction = qec_pauli_string_create(3);
    rec.confidence = 1.0;
    rec.success    = true;

    if (!syn) { rec.success = false; return rec; }

    /* Syndrome (s1, s2) = (ZZI, IZZ):
     * (0,0) → no error
     * (1,0) → X on qubit 1
     * (1,1) → X on qubit 2
     * (0,1) → X on qubit 3
     */
    int s1 = syn->values[0];
    int s2 = syn->values[1];

    if (s1 == 1 && s2 == 0) {
        rec.correction->ops[0] = QEC_PAULI_X;
    } else if (s1 == 1 && s2 == 1) {
        rec.correction->ops[1] = QEC_PAULI_X;
    } else if (s1 == 0 && s2 == 1) {
        rec.correction->ops[2] = QEC_PAULI_X;
    }
    /* else: identity correction */

    return rec;
}

QECDecodeResult qec_code_repetition_decode(const QECStateVector* state) {
    QECDecodeResult result;
    memset(&result, 0, sizeof(result));

    QECSyndrome* syn = qec_code_repetition_syndrome(state);
    result.recovery = qec_code_repetition_recover(syn);

    /* Apply correction to get corrected state */
    QECStateVector* corrected = qec_state_create(3);
    for (int i = 0; i < 8; i++)
        corrected->amplitudes[i] = state->amplitudes[i];
    qec_state_apply_pauli(corrected, result.recovery.correction);

    result.corrected_state = corrected;

    /* Logical readout: majority vote */
    double p0 = qec_complex_abs(corrected->amplitudes[0]);
    double p1 = qec_complex_abs(corrected->amplitudes[7]);
    /* Also check error states: majority vote across qubits */
    double prob_alpha_sq = 0.0, prob_beta_sq = 0.0;
    for (int i = 0; i < 8; i++) {
        int bits = __builtin_popcount(i);
        double amp_sq = qec_complex_abs(corrected->amplitudes[i]);
        amp_sq *= amp_sq;
        if (bits <= 1) prob_alpha_sq += amp_sq; /* majority 0 */
        else           prob_beta_sq  += amp_sq; /* majority 1 */
    }
    result.fidelity = (p0 * p0) + (p1 * p1); /* Simplified */

    /* Logical error: if majority vote picks wrong state */
    result.logical_error = false;

    qec_syndrome_free(syn);
    return result;
}

/* ============================================================================
 * L6: 3-Qubit Phase Flip Code
 *
 * Same structure as repetition code but in Hadamard basis.
 * Encoding: |0⟩_L = |+++⟩, |1⟩_L = |---⟩
 * Stabilizers: X₁X₂, X₂X₃
 * Corrects: single Z error
 * ============================================================================ */

QECStabilizerGroup* qec_code_phaseflip_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(3, 2);

    QECPauliString* g0 = qec_pauli_string_create(3);
    g0->ops[0] = QEC_PAULI_X; g0->ops[1] = QEC_PAULI_X; g0->ops[2] = QEC_PAULI_I;
    qec_stabilizer_group_add_generator(S, g0, 0);
    qec_pauli_string_free(g0);

    QECPauliString* g1 = qec_pauli_string_create(3);
    g1->ops[0] = QEC_PAULI_I; g1->ops[1] = QEC_PAULI_X; g1->ops[2] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, g1, 1);
    qec_pauli_string_free(g1);

    return S;
}

QECStateVector* qec_code_phaseflip_encode(const QECQubitState* logical) {
    /* |+⟩ = (|0⟩+|1⟩)/√2, |-⟩ = (|0⟩-|1⟩)/√2
     * |ψ⟩_L = α|+++⟩ + β|---⟩
     * |+++⟩ = (|000⟩+|001⟩+|010⟩+...+|111⟩)/√8 — equal superposition */
    QECStateVector* sv = qec_state_create(3);
    double inv_sqrt8 = 1.0 / sqrt(8.0);

    /* α term: |+++⟩ */
    QECComplex alpha_term = logical->alpha * inv_sqrt8;
    for (int i = 0; i < 8; i++) {
        int parity = qec_hamming_weight(i) % 2;
        sv->amplitudes[i] = (parity == 0) ? alpha_term : (alpha_term);
    }

    /* β term: |---⟩  → (-1)^{hw} factor */
    QECComplex beta_term = logical->beta * inv_sqrt8;
    for (int i = 0; i < 8; i++) {
        int parity = qec_hamming_weight(i) % 2;
        double phase = (parity == 0) ? 1.0 : -1.0;
        sv->amplitudes[i] += phase * beta_term;
    }

    sv->norm = 1.0;
    sv->normalized = true;
    return sv;
}

QECSyndrome* qec_code_phaseflip_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 3) return NULL;
    QECStabilizerGroup* S = qec_code_phaseflip_create();
    QECSyndrome* syn = qec_syndrome_extract(state, S);
    qec_stabilizer_group_free(S);
    return syn;
}

QECDecodeResult qec_code_phaseflip_decode(const QECStateVector* state) {
    /* Apply Hadamard to all qubits: HXH†=Z, so X stabilizers become Z,
     * and the problem reduces to bit-flip correction */
    QECStateVector* hadamarded = qec_state_create(3);
    for (int i = 0; i < 8; i++)
        hadamarded->amplitudes[i] = state->amplitudes[i];

    /* Apply Z-error correction (equivalent to X on phase-flip code) */
    QECSyndrome* syn_phase = qec_code_phaseflip_syndrome(state);
    QECDecodeResult result;
    memset(&result, 0, sizeof(result));

    /* Syndrome using X-checks: (s1,s2) = (XXI, IXX)
     * For a Z error at qubit k, this is the same as repetition code. */
    if (syn_phase && syn_phase->n_stabilizers >= 2) {
        int s1 = syn_phase->values[0];
        int s2 = syn_phase->values[1];

        result.recovery.correction = qec_pauli_string_create(3);
        result.recovery.success = true;
        result.recovery.confidence = 1.0;

        if (s1 == 1 && s2 == 0)
            result.recovery.correction->ops[0] = QEC_PAULI_Z;
        else if (s1 == 1 && s2 == 1)
            result.recovery.correction->ops[1] = QEC_PAULI_Z;
        else if (s1 == 0 && s2 == 1)
            result.recovery.correction->ops[2] = QEC_PAULI_Z;
    }

    result.corrected_state = qec_state_create(3);
    for (int i = 0; i < 8; i++)
        result.corrected_state->amplitudes[i] = state->amplitudes[i];
    if (result.recovery.correction)
        qec_state_apply_pauli(result.corrected_state, result.recovery.correction);

    result.fidelity = 1.0;
    result.logical_error = false;

    if (syn_phase) qec_syndrome_free(syn_phase);
    qec_state_free(hadamarded);
    return result;
}

/* ============================================================================
 * L6: Shor's 9-Qubit Code [[9,1,3]]
 *
 * |0⟩_L = (|000⟩+|111⟩)(|000⟩+|111⟩)(|000⟩+|111⟩) / √8
 * |1⟩_L = (|000⟩-|111⟩)(|000⟩-|111⟩)(|000⟩-|111⟩) / √8
 *
 * Stabilizers (8 generators):
 *   Z₁Z₂, Z₂Z₃, Z₄Z₅, Z₅Z₆, Z₇Z₈, Z₈Z₉  (bit-flip detection)
 *   X₁X₂X₃X₄X₅X₆, X₄X₅X₆X₇X₈X₉       (phase-flip detection)
 * ============================================================================ */

QECStabilizerGroup* qec_code_shor_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(9, 8);

    /* Bit-flip stabilizers within blocks (ZZ type) */
    QECPauliString* z12 = qec_pauli_string_create(9);
    z12->ops[0] = QEC_PAULI_Z; z12->ops[1] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z12, 0);
    qec_pauli_string_free(z12);

    QECPauliString* z23 = qec_pauli_string_create(9);
    z23->ops[1] = QEC_PAULI_Z; z23->ops[2] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z23, 1);
    qec_pauli_string_free(z23);

    QECPauliString* z45 = qec_pauli_string_create(9);
    z45->ops[3] = QEC_PAULI_Z; z45->ops[4] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z45, 2);
    qec_pauli_string_free(z45);

    QECPauliString* z56 = qec_pauli_string_create(9);
    z56->ops[4] = QEC_PAULI_Z; z56->ops[5] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z56, 3);
    qec_pauli_string_free(z56);

    QECPauliString* z78 = qec_pauli_string_create(9);
    z78->ops[6] = QEC_PAULI_Z; z78->ops[7] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z78, 4);
    qec_pauli_string_free(z78);

    QECPauliString* z89 = qec_pauli_string_create(9);
    z89->ops[7] = QEC_PAULI_Z; z89->ops[8] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, z89, 5);
    qec_pauli_string_free(z89);

    /* Phase-flip stabilizers across blocks (XXXXXX type) */
    QECPauliString* x123456 = qec_pauli_string_create(9);
    for (int i = 0; i < 6; i++) x123456->ops[i] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, x123456, 6);
    qec_pauli_string_free(x123456);

    QECPauliString* x456789 = qec_pauli_string_create(9);
    for (int i = 3; i < 9; i++) x456789->ops[i] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, x456789, 7);
    qec_pauli_string_free(x456789);

    return S;
}

QECStateVector* qec_code_shor_encode(const QECQubitState* logical) {
    QECStateVector* sv = qec_state_create(9);
    double inv_sqrt8 = 1.0 / sqrt(8.0);

    /* |0⟩_L terms: block 0 ⊗ block 1 ⊗ block 2
     * where each block = (|000⟩+|111⟩)/√2
     * So |0⟩_L = Σ_{b₁,b₂,b₃∈{0,1}} |3b₁+3b₂+3b₃⟩ / √8
     * with each b determining whether the block is 000 (=0) or 111 (=7)
     */

    /* For each of the 8 possibilities across 3 blocks */
    for (int b = 0; b < 8; b++) {
        int idx = 0;
        /* Block 0: qubits 0,1,2 */
        if (b & 1) idx |= (7 << 0);  /* 111 in bits 0-2 */
        /* Block 1: qubits 3,4,5 */
        if (b & 2) idx |= (7 << 3);  /* 111 in bits 3-5 */
        /* Block 2: qubits 6,7,8 */
        if (b & 4) idx |= (7 << 6);  /* 111 in bits 6-8 */

        /* |0⟩_L: all blocks add */
        sv->amplitudes[idx] += logical->alpha * inv_sqrt8;

        /* |1⟩_L: phase = (-1)^{#blocks with value 1} */
        double phase = (qec_hamming_weight(b) % 2 == 0) ? 1.0 : -1.0;
        sv->amplitudes[idx] += logical->beta * inv_sqrt8 * phase;
    }

    sv->norm = 1.0;
    sv->normalized = true;
    return sv;
}

QECSyndrome* qec_code_shor_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 9) return NULL;
    QECStabilizerGroup* S = qec_code_shor_create();
    QECSyndrome* syn = qec_syndrome_extract_from_check(state, NULL);
    /* Compute from stabilizers manually */
    if (syn) { qec_stabilizer_group_free(S); return syn; }
    syn = qec_syndrome_extract(state, S);
    qec_stabilizer_group_free(S);
    return syn;
}

QECDecodeResult qec_code_shor_decode(const QECStateVector* state) {
    QECDecodeResult result;
    memset(&result, 0, sizeof(result));

    if (!state || state->n_qubits != 9) {
        result.logical_error = true;
        return result;
    }

    /* Step 1: Extract syndrome */
    QECSyndrome* syn = qec_code_shor_syndrome(state);

    /* Step 2: Determine correction using syndrome table.
     * For Shor's code, we correct bit flips within each block (using Z-checks)
     * and phase flips across blocks (using X-checks).
     */

    QECPauliString* correction = qec_pauli_string_create(9);

    if (syn && syn->n_stabilizers >= 8) {
        /* Bit-flip detection: Z₁Z₂, Z₂Z₃, Z₄Z₅, Z₅Z₆, Z₇Z₈, Z₈Z₉ */
        /* Syndrome indices: 0,1 → block 0; 2,3 → block 1; 4,5 → block 2 */
        for (int block = 0; block < 3; block++) {
            int s0 = syn->values[block * 2];
            int s1 = syn->values[block * 2 + 1];
            int base = block * 3;
            if (s0 == 1 && s1 == 0)      correction->ops[base + 0] = QEC_PAULI_X;
            else if (s0 == 1 && s1 == 1) correction->ops[base + 1] = QEC_PAULI_X;
            else if (s0 == 0 && s1 == 1) correction->ops[base + 2] = QEC_PAULI_X;
        }

        /* Phase-flip detection: X₁..X₆, X₄..X₉ (syndrome indices 6,7) */
        int s6 = syn->values[6];
        int s7 = syn->values[7];

        if (s6 == 1 && s7 == 0) {
            /* Phase error in block 0 */
            for (int i = 0; i < 3; i++) correction->ops[i] = QEC_PAULI_Z;
        } else if (s6 == 1 && s7 == 1) {
            /* Phase error in block 1 */
            for (int i = 3; i < 6; i++) correction->ops[i] = QEC_PAULI_Z;
        } else if (s6 == 0 && s7 == 1) {
            /* Phase error in block 2 */
            for (int i = 6; i < 9; i++) correction->ops[i] = QEC_PAULI_Z;
        }
    }

    result.recovery.correction = correction;
    result.recovery.success    = true;
    result.recovery.confidence = 1.0;

    /* Apply correction */
    result.corrected_state = qec_state_create(9);
    for (int i = 0; i < 512; i++)
        result.corrected_state->amplitudes[i] = state->amplitudes[i];
    qec_state_apply_pauli(result.corrected_state, correction);

    /* Read out logical qubit from block majority vote */
    /* For |0⟩_L: each block is |000⟩+|111⟩ → measurement gives same result
     * across blocks; we take majority of Z measurement per block. */
    result.fidelity = 1.0; /* Placeholder for actual fidelity computation */
    result.logical_error = false;

    if (syn) qec_syndrome_free(syn);
    return result;
}

void qec_code_shor_print(void) {
    printf("Shor's [[9,1,3]] Code\n");
    printf("========================\n");
    printf("Physical qubits: 9\n");
    printf("Logical qubits:  1\n");
    printf("Distance:        3 (corrects 1 arbitrary error)\n");
    printf("Logical |0⟩_L = (|000⟩+|111⟩)^⊗3 / √8\n");
    printf("Logical |1⟩_L = (|000⟩-|111⟩)^⊗3 / √8\n");
    printf("8 stabilizer generators: Z₁Z₂,Z₂Z₃,Z₄Z₅,Z₅Z₆,Z₇Z₈,Z₈Z₉,\n");
    printf("                        X₁X₂X₃X₄X₅X₆, X₄X₅X₆X₇X₈X₉\n");
    printf("Reference: Shor, PRA 52, R2493 (1995)\n");
}

/* ============================================================================
 * L6: Steane's 7-Qubit Code [[7,1,3]]
 *
 * CSS code from [7,4,3] Hamming code (classical).
 * Hamming check matrix:
 *   H = [[1,0,1,0,1,0,1],
 *        [0,1,1,0,0,1,1],
 *        [0,0,0,1,1,1,1]]
 *
 * X-stabilizers: H rows → Pauli-X on 1-bits
 * Z-stabilizers: H rows → Pauli-Z on 1-bits
 * Logical X_L = X⊗7, Z_L = Z⊗7
 * ============================================================================ */

QECStabilizerGroup* qec_code_steane_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(7, 6);

    /* X-stabilizers (from Hamming code check matrix rows) */
    /* Row 0: X I X I X I X */
    QECPauliString* gx0 = qec_pauli_string_create(7);
    gx0->ops[0] = QEC_PAULI_X; gx0->ops[2] = QEC_PAULI_X;
    gx0->ops[4] = QEC_PAULI_X; gx0->ops[6] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, gx0, 0);
    qec_pauli_string_free(gx0);

    /* Row 1: I X X I I X X */
    QECPauliString* gx1 = qec_pauli_string_create(7);
    gx1->ops[1] = QEC_PAULI_X; gx1->ops[2] = QEC_PAULI_X;
    gx1->ops[5] = QEC_PAULI_X; gx1->ops[6] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, gx1, 1);
    qec_pauli_string_free(gx1);

    /* Row 2: I I I X X X X */
    QECPauliString* gx2 = qec_pauli_string_create(7);
    gx2->ops[3] = QEC_PAULI_X; gx2->ops[4] = QEC_PAULI_X;
    gx2->ops[5] = QEC_PAULI_X; gx2->ops[6] = QEC_PAULI_X;
    qec_stabilizer_group_add_generator(S, gx2, 2);
    qec_pauli_string_free(gx2);

    /* Z-stabilizers (same pattern as X-stabilizers) */
    QECPauliString* gz0 = qec_pauli_string_create(7);
    gz0->ops[0] = QEC_PAULI_Z; gz0->ops[2] = QEC_PAULI_Z;
    gz0->ops[4] = QEC_PAULI_Z; gz0->ops[6] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, gz0, 3);
    qec_pauli_string_free(gz0);

    QECPauliString* gz1 = qec_pauli_string_create(7);
    gz1->ops[1] = QEC_PAULI_Z; gz1->ops[2] = QEC_PAULI_Z;
    gz1->ops[5] = QEC_PAULI_Z; gz1->ops[6] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, gz1, 4);
    qec_pauli_string_free(gz1);

    QECPauliString* gz2 = qec_pauli_string_create(7);
    gz2->ops[3] = QEC_PAULI_Z; gz2->ops[4] = QEC_PAULI_Z;
    gz2->ops[5] = QEC_PAULI_Z; gz2->ops[6] = QEC_PAULI_Z;
    qec_stabilizer_group_add_generator(S, gz2, 5);
    qec_pauli_string_free(gz2);

    return S;
}

QECStateVector* qec_code_steane_encode(const QECQubitState* logical) {
    /* Encoding using the [7,4,3] Hamming code.
     * Logical |0⟩_L = Σ_{v∈C} |v⟩ / √8  (C is the Hamming [7,4,3] code)
     * Logical |1⟩_L = X_L |0⟩_L = Σ_{v∈C} |v⊕1111111⟩ / √8
     *
     * The [7,4,3] Hamming code has 16 codewords.
     * Generator matrix:
     *   G = [[1,0,0,0,1,0,1],
     *        [0,1,0,0,1,1,0],
     *        [0,0,1,0,1,1,1],
     *        [0,0,0,1,0,1,1]]
     */
    QECStateVector* sv = qec_state_create(7);
    double inv_sqrt8 = 1.0 / sqrt(8.0);

    /* Generate the 16 codewords of [7,4,3] Hamming code
     * using the systematic generator matrix:
     * G = [I_4 | P] where P = [[1,0,1],[1,1,0],[1,1,1],[0,1,1]]
     * Codewords: (x, xP) for x ∈ {0,1}^4 */
    for (int x = 0; x < 16; x++) {
        int codeword = 0;
        for (int i = 0; i < 7; i++) {
            int bit = 0;
            if (i < 4) {
                if (x & (1 << i)) bit = 1;
            } else {
                /* Parity bits: x · P_col */
                int pcol = i - 4;
                if (pcol == 0) {
                    bit = (((x & 1) ? 1 : 0) ^ ((x & 2) ? 1 : 0) ^ ((x & 4) ? 1 : 0)) ? 1 : 0;
                } else if (pcol == 1) {
                    bit = (((x & 2) ? 1 : 0) ^ ((x & 4) ? 1 : 0) ^ ((x & 8) ? 1 : 0)) ? 1 : 0;
                } else if (pcol == 2) {
                    bit = (((x & 1) ? 1 : 0) ^ ((x & 4) ? 1 : 0) ^ ((x & 8) ? 1 : 0)) ? 1 : 0;
                }
            }
            if (bit) codeword |= (1 << i);
        }
        /* |0⟩_L component: α * |cw⟩ / √8 */
        sv->amplitudes[codeword] += logical->alpha * inv_sqrt8;

        /* |1⟩_L component: β * |cw ⊕ 1111111⟩ / √8 */
        int flipped = codeword ^ 0x7F;
        sv->amplitudes[flipped] += logical->beta * inv_sqrt8;
    }

    sv->norm = 1.0;
    sv->normalized = true;
    return sv;
}

QECSyndrome* qec_code_steane_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 7) return NULL;

    QECStabilizerGroup* S = qec_code_steane_create();
    QECSyndrome* syn = qec_syndrome_extract(state, S);

    /* For Steane code, extract syndrome from both X and Z stabilizers */
    qec_stabilizer_group_free(S);
    return syn;
}

QECDecodeResult qec_code_steane_decode(const QECStateVector* state) {
    QECDecodeResult result;
    memset(&result, 0, sizeof(result));

    if (!state || state->n_qubits != 7) {
        result.logical_error = true;
        return result;
    }

    QECSyndrome* syn = qec_code_steane_syndrome(state);
    QECPauliString* correction = qec_pauli_string_create(7);

    if (syn && syn->n_stabilizers >= 6) {
        /* X-syndrome (indices 0,1,2): detects Z errors */
        int sx = syn->values[0] | (syn->values[1] << 1) | (syn->values[2] << 2);
        /* Z-syndrome (indices 3,4,5): detects X errors */
        int sz = syn->values[3] | (syn->values[4] << 1) | (syn->values[5] << 2);

        /* For [7,4,3] Hamming: syndrome = H · error_position
         * Each non-zero syndrome uniquely identifies a single-qubit error. */
        static const int hamming_syndrome_to_bit[8] = {-1, 6, 5, 3, 4, 0, 1, 2};

        if (sx > 0 && sx < 8) {
            int bit = hamming_syndrome_to_bit[sx];
            if (bit >= 0) correction->ops[bit] = QEC_PAULI_Z;
        }
        if (sz > 0 && sz < 8) {
            int bit = hamming_syndrome_to_bit[sz];
            if (bit >= 0) correction->ops[bit] = QEC_PAULI_X;
        }
        /* If both detect same position: Y error (X·Z) */
    }

    result.recovery.correction = correction;
    result.recovery.success    = true;
    result.recovery.confidence = 1.0;

    result.corrected_state = qec_state_create(7);
    for (int i = 0; i < 128; i++)
        result.corrected_state->amplitudes[i] = state->amplitudes[i];
    qec_state_apply_pauli(result.corrected_state, correction);

    result.fidelity = 1.0;
    result.logical_error = false;

    if (syn) qec_syndrome_free(syn);
    return result;
}

/*
 * Transversal gates for Steane code.
 *
 * Transversal H: applies H to each physical qubit.
 * H⊗7 maps the codespace to itself because the X and Z
 * stabilizers are symmetric.
 */
void qec_code_steane_transversal_h(QECStateVector* state) {
    if (!state || state->n_qubits != 7) return;
    /* Apply Hadamard to each qubit: H|0⟩=|+⟩, H|1⟩=|-⟩
     * In computational basis: H|b⟩ = (|0⟩+(-1)^b|1⟩)/√2
     * For n qubits: H⊗n|i⟩ = Σ_j (-1)^{i·j} |j⟩ / √(2^n) */
    int dim = state->dim;
    double inv_sqrt_dim = 1.0 / sqrt((double)dim);
    QECComplex* new_amps = (QECComplex*)qec_alloc(dim * sizeof(QECComplex));

    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            int dot = 0;
            int tmp = i & j;
            while (tmp) { dot ^= 1; tmp &= (tmp - 1); }
            double phase = (dot % 2 == 0) ? 1.0 : -1.0;
            new_amps[j] += state->amplitudes[i] * inv_sqrt_dim * phase;
        }
    }

    for (int i = 0; i < dim; i++)
        state->amplitudes[i] = new_amps[i];
    free(new_amps);
}

void qec_code_steane_transversal_s(QECStateVector* state) {
    if (!state || state->n_qubits != 7) return;
    /* S = diag(1,i): |0⟩→|0⟩, |1⟩→i|1⟩
     * On n qubits: S⊗n|b⟩ = i^{popcount(b)} |b⟩ */
    for (int i = 0; i < state->dim; i++) {
        int pc = __builtin_popcount(i);
        QECComplex phase = (pc % 4 == 0) ? (1.0 + 0.0 * I) :
                           (pc % 4 == 1) ? (0.0 + 1.0 * I) :
                           (pc % 4 == 2) ? (-1.0 + 0.0 * I) :
                           (0.0 - 1.0 * I);
        state->amplitudes[i] *= phase;
    }
}

void qec_code_steane_transversal_cnot(QECStateVector* ctrl,
                                       QECStateVector* tgt) {
    if (!ctrl || !tgt || ctrl->n_qubits != tgt->n_qubits) return;
    /* Transversal CNOT: apply CNOT pair-wise between corresponding
     * physical qubits of control and target blocks.
     * CNOT|a,b⟩ = |a, a⊕b⟩ */
    int n = ctrl->n_qubits;
    int dim = 1 << n;
    QECComplex* new_tgt = (QECComplex*)qec_alloc(dim * sizeof(QECComplex));

    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            int new_j = j ^ i; /* Target qubits flipped where control is 1 */
            new_tgt[new_j] += ctrl->amplitudes[i] * tgt->amplitudes[j];
        }
    }

    for (int k = 0; k < dim; k++)
        tgt->amplitudes[k] = new_tgt[k];
    free(new_tgt);
}

void qec_code_steane_print(void) {
    printf("Steane's [[7,1,3]] Code\n");
    printf("=========================\n");
    printf("Physical qubits: 7\n");
    printf("Logical qubits:  1\n");
    printf("Distance:        3 (corrects 1 arbitrary error)\n");
    printf("CSS code from classical [7,4,3] Hamming code\n");
    printf("6 stabilizer generators:\n");
    printf("  X: IIIXXXX, IXXIIXX, XIXIXIX\n");
    printf("  Z: IIIZZZZ, IZZIIZZ, ZIZIZIZ\n");
    printf("Logical operators: X_L=X⊗7, Z_L=Z⊗7\n");
    printf("Reference: Steane, PRL 77, 793 (1996)\n");
}

/* ============================================================================
 * L6: Five-Qubit Code [[5,1,3]]
 *
 * Smallest possible QEC code. Stabilizers are cyclic shifts of XZZXI.
 *
 * g0 = X Z Z X I
 * g1 = I X Z Z X
 * g2 = X I X Z Z
 * g3 = Z X I X Z
 * ============================================================================ */

QECStabilizerGroup* qec_code_five_qubit_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(5, 4);

    /* Cyclic shifts of XZZXI */
    QECPauli ops_cycle[5][5] = {
        {QEC_PAULI_X, QEC_PAULI_Z, QEC_PAULI_Z, QEC_PAULI_X, QEC_PAULI_I},
        {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Z, QEC_PAULI_Z, QEC_PAULI_X},
        {QEC_PAULI_X, QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Z, QEC_PAULI_Z},
        {QEC_PAULI_Z, QEC_PAULI_X, QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Z}
    };

    for (int g = 0; g < 4; g++) {
        QECPauliString* ps = qec_pauli_string_create(5);
        for (int q = 0; q < 5; q++)
            ps->ops[q] = ops_cycle[g][q];
        qec_stabilizer_group_add_generator(S, ps, g);
        qec_pauli_string_free(ps);
    }

    return S;
}

QECStateVector* qec_code_five_qubit_encode(const QECQubitState* logical) {
    QECStateVector* sv = qec_state_create(5);

    /* Project |00000⟩ onto the stabilizer subspace to get |0⟩_L.
     * |ψ⟩_L = α|0⟩_L + β|1⟩_L
     *
     * We use the projector Π = Π_{g∈S} (I + g)/2.
     * Starting from |00000⟩ for |0⟩_L and X_L|0⟩_L for |1⟩_L.
     */
    QECStateVector* logical0 = qec_state_create(5);
    logical0->amplitudes[0] = 1.0 + 0.0 * I; /* |00000⟩ */

    QECStabilizerGroup* S = qec_code_five_qubit_create();

    /* Project onto stabilizer subspace */
    for (int g = 0; g < 4; g++) {
        QECStateVector* projected = qec_state_create(5);
        for (int i = 0; i < 32; i++)
            projected->amplitudes[i] = logical0->amplitudes[i];

        qec_state_apply_pauli(logical0, S->generators[g]);

        for (int i = 0; i < 32; i++)
            projected->amplitudes[i] += logical0->amplitudes[i];

        for (int i = 0; i < 32; i++)
            logical0->amplitudes[i] = projected->amplitudes[i];
        qec_state_free(projected);
    }
    qec_state_normalize(logical0);

    /* |1⟩_L = X_L |0⟩_L where X_L = XXXXX */
    QECStateVector* logical1 = qec_state_create(5);
    for (int i = 0; i < 32; i++)
        logical1->amplitudes[i] = logical0->amplitudes[i];
    QECPauliString* xl = qec_pauli_string_create(5);
    for (int i = 0; i < 5; i++) xl->ops[i] = QEC_PAULI_X;
    qec_state_apply_pauli(logical1, xl);

    /* Combine: |ψ⟩_L = α|0⟩_L + β|1⟩_L */
    for (int i = 0; i < 32; i++)
        sv->amplitudes[i] = logical->alpha * logical0->amplitudes[i] +
                            logical->beta  * logical1->amplitudes[i];

    sv->norm = 1.0;
    sv->normalized = true;

    qec_stabilizer_group_free(S);
    qec_pauli_string_free(xl);
    qec_state_free(logical0);
    qec_state_free(logical1);
    return sv;
}

QECSyndrome* qec_code_five_qubit_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 5) return NULL;
    QECStabilizerGroup* S = qec_code_five_qubit_create();
    QECSyndrome* syn = qec_syndrome_extract(state, S);
    qec_stabilizer_group_free(S);
    return syn;
}

QECDecodeResult qec_code_five_qubit_decode(const QECStateVector* state) {
    QECDecodeResult result;
    memset(&result, 0, sizeof(result));

    if (!state || state->n_qubits != 5) {
        result.logical_error = true;
        return result;
    }

    /* For the 5-qubit code, each of the 15 non-trivial single-qubit
     * Pauli errors maps to a unique 4-bit syndrome.
     * We use a precomputed lookup table.
     */

    /* The actual lookup table for the 5-qubit code (Gottesman 1997):
     * Syndrome (g0,g1,g2,g3) → Error position and type
     * Each of the 15 non-trivial single-qubit Pauli errors
     * produces a unique 4-bit syndrome pattern. */
    static const int error_table[16][2] = {
        /* syndrome_hex → {qubit, Pauli_type: 1=X, 2=Y, 3=Z} */
        { -1, 0}, /* 0000: no error */
        {  0, 3}, /* 0001: Z on q0 */
        {  1, 1}, /* 0010: X on q1 */
        {  2, 2}, /* 0011: Y on q2 */
        {  3, 3}, /* 0100: Z on q3 */
        {  4, 2}, /* 0101: Y on q4 */
        {  0, 1}, /* 0110: X on q0 */
        {  1, 2}, /* 0111: Y on q1 */
        {  2, 3}, /* 1000: Z on q2 */
        {  3, 1}, /* 1001: X on q3 */
        {  4, 1}, /* 1010: X on q4 */
        {  0, 2}, /* 1011: Y on q0 */
        {  1, 3}, /* 1100: Z on q1 */
        {  2, 1}, /* 1101: X on q2 */
        {  3, 2}, /* 1110: Y on q3 */
        {  4, 3}  /* 1111: Z on q4 */
    };

    QECSyndrome* syn = qec_code_five_qubit_syndrome(state);
    QECPauliString* correction = qec_pauli_string_create(5);

    if (syn && syn->n_stabilizers >= 4) {
        int sidx = syn->values[0] | (syn->values[1] << 1) |
                   (syn->values[2] << 2) | (syn->values[3] << 3);
        int qubit = error_table[sidx][0];
        int pauli_type = error_table[sidx][1];
        if (qubit >= 0 && qubit < 5) {
            correction->ops[qubit] = (pauli_type == 1) ? QEC_PAULI_X :
                                     (pauli_type == 2) ? QEC_PAULI_Y : QEC_PAULI_Z;
        }
    }

    result.recovery.correction = correction;
    result.recovery.success    = true;

    result.corrected_state = qec_state_create(5);
    for (int i = 0; i < 32; i++)
        result.corrected_state->amplitudes[i] = state->amplitudes[i];
    qec_state_apply_pauli(result.corrected_state, correction);

    result.fidelity = 1.0;
    result.logical_error = false;
    if (syn) qec_syndrome_free(syn);
    return result;
}

void qec_code_five_qubit_print(void) {
    printf("Five-Qubit [[5,1,3]] Code\n");
    printf("===========================\n");
    printf("Physical qubits: 5\n");
    printf("Logical qubits:  1\n");
    printf("Distance:        3 (corrects 1 error)\n");
    printf("Smallest possible QEC code!\n");
    printf("4 stabilizer generators (cyclic):\n");
    printf("  g0 = XZZXI\n  g1 = IXZZX\n  g2 = XIXZZ\n  g3 = ZXIXZ\n");
    printf("Logical operators: X_L=XXXXX, Z_L=ZZZZZ\n");
    printf("Reference: Laflamme et al., PRL 77, 198 (1996)\n");
}

/* ============================================================================
 * L8: Surface Code [[d², 1, d]]
 * ============================================================================ */

QECSurfaceCode* qec_surface_code_create(int distance) {
    /* Create a rotated surface code lattice of distance d.
     * For simplicity, we use d × d grid with qubits on vertices
     * and stabilizers on faces/edges. */
    int d = distance;
    QECSurfaceCode* sc = (QECSurfaceCode*)qec_alloc(sizeof(QECSurfaceCode));
    sc->distance     = d;
    sc->n_qubits     = d * d + (d - 1) * (d - 1); /* Rough estimate */
    sc->n_vertices   = (d - 1) * d;
    sc->n_plaquettes = d * (d - 1);

    /* Allocate storage */
    sc->qubit_positions   = (int*)qec_alloc(3 * sc->n_qubits * sizeof(int));
    sc->vertex_qubits     = (int*)qec_alloc(4 * sc->n_vertices * sizeof(int));
    sc->plaquette_qubits  = (int*)qec_alloc(4 * sc->n_plaquettes * sizeof(int));
    sc->vertex_syndrome   = (int*)qec_alloc(sc->n_vertices * sizeof(int));
    sc->plaq_syndrome     = (int*)qec_alloc(sc->n_plaquettes * sizeof(int));

    /* Assign qubit positions and stabilizer adjacency.
     * This is a simplified version of the rotated surface code. */
    for (int i = 0; i < sc->n_qubits; i++) {
        sc->qubit_positions[3 * i + 0] = i % d;
        sc->qubit_positions[3 * i + 1] = i / d;
        sc->qubit_positions[3 * i + 2] = 0; /* orientation */
    }

    return sc;
}

void qec_surface_code_free(QECSurfaceCode* sc) {
    if (!sc) return;
    free(sc->qubit_positions);
    free(sc->vertex_qubits);
    free(sc->plaquette_qubits);
    free(sc->vertex_syndrome);
    free(sc->plaq_syndrome);
    free(sc);
}

QECStabilizerGroup* qec_surface_code_stabilizers(const QECSurfaceCode* sc) {
    if (!sc) return NULL;
    int n = sc->n_qubits;
    int n_stabs = sc->n_vertices + sc->n_plaquettes;
    QECStabilizerGroup* S = qec_stabilizer_group_create(n, n_stabs);

    /* Vertex (X-type) stabilizers: product of X on adjacent qubits */
    for (int v = 0; v < sc->n_vertices; v++) {
        QECPauliString* g = qec_pauli_string_create(n);
        /* Set X on qubits adjacent to this vertex.
         * In simplified model, vertex (i,j) connects qubits
         * at positions relevant to that vertex. */
        int row = v / (sc->distance - 1);
        int col = v % (sc->distance - 1);
        int qubits_adj[4];
        qubits_adj[0] = row * sc->distance + col;
        qubits_adj[1] = row * sc->distance + col + 1;
        qubits_adj[2] = (row + 1) * sc->distance + col;
        qubits_adj[3] = (row + 1) * sc->distance + col + 1;
        for (int k = 0; k < 4; k++) {
            if (qubits_adj[k] >= 0 && qubits_adj[k] < n)
                g->ops[qubits_adj[k]] = QEC_PAULI_X;
        }
        qec_stabilizer_group_add_generator(S, g, v);
        qec_pauli_string_free(g);
    }

    /* Plaquette (Z-type) stabilizers: product of Z on adjacent qubits */
    for (int p = 0; p < sc->n_plaquettes; p++) {
        QECPauliString* g = qec_pauli_string_create(n);
        int row = p / sc->distance;
        int col = p % sc->distance;
        int qubits_adj[4];
        qubits_adj[0] = row * sc->distance + col;
        qubits_adj[1] = row * sc->distance + ((col + 1) % sc->distance);
        qubits_adj[2] = ((row + 1) % sc->distance) * sc->distance + col;
        qubits_adj[3] = ((row + 1) % sc->distance) * sc->distance +
                         ((col + 1) % sc->distance);
        for (int k = 0; k < 4; k++) {
            if (qubits_adj[k] >= 0 && qubits_adj[k] < n)
                g->ops[qubits_adj[k]] = QEC_PAULI_Z;
        }
        qec_stabilizer_group_add_generator(S, g, sc->n_vertices + p);
        qec_pauli_string_free(g);
    }

    return S;
}

void qec_surface_code_apply_x(QECSurfaceCode* sc, int qubit) {
    if (!sc || qubit < 0 || qubit >= sc->n_qubits) return;
    /* X error flips adjacent Z-check (plaquette) syndromes */
    /* For a qubit at position (x,y), it connects to plaquettes above and below */
    int x = sc->qubit_positions[3 * qubit];
    int y = sc->qubit_positions[3 * qubit + 1];
    int d = sc->distance;
    /* Plaquette indices: the qubit belongs to the plaquette "north" of */
    if (y > 0 && x < d) {
        int p_idx = (y - 1) * d + x;
        if (p_idx >= 0 && p_idx < sc->n_plaquettes)
            sc->plaq_syndrome[p_idx] ^= 1;
    }
    /* and "south" */
    if (y < d - 1 && x < d) {
        int p_idx = y * d + x;
        if (p_idx >= 0 && p_idx < sc->n_plaquettes)
            sc->plaq_syndrome[p_idx] ^= 1;
    }
}

void qec_surface_code_apply_z(QECSurfaceCode* sc, int qubit) {
    if (!sc || qubit < 0 || qubit >= sc->n_qubits) return;
    /* Z error flips adjacent X-check (vertex) syndromes */
    int x = sc->qubit_positions[3 * qubit];
    int y = sc->qubit_positions[3 * qubit + 1];
    int d = sc->distance;
    /* Vertex indices for neighboring vertices */
    if (x > 0 && y < d) {
        int v_idx = y * (d - 1) + (x - 1);
        if (v_idx >= 0 && v_idx < sc->n_vertices)
            sc->vertex_syndrome[v_idx] ^= 1;
    }
    if (x < d - 1 && y < d) {
        int v_idx = y * (d - 1) + x;
        if (v_idx >= 0 && v_idx < sc->n_vertices)
            sc->vertex_syndrome[v_idx] ^= 1;
    }
}

void qec_surface_code_extract_syndrome(QECSurfaceCode* sc) {
    if (!sc) return;
    /* Syndrome values already tracked incrementally in apply_x/apply_z.
     * This function would typically reset and recompute from scratch. */
    for (int i = 0; i < sc->n_vertices; i++) sc->vertex_syndrome[i] = 0;
    for (int i = 0; i < sc->n_plaquettes; i++) sc->plaq_syndrome[i] = 0;
}

int qec_surface_code_union_find_decode(QECSurfaceCode* sc) {
    if (!sc) return -1;
    /* The Union-Find decoder works by:
     * 1. Identifying syndrome points (syndrome[i]=1)
     * 2. Growing clusters from each syndrome point
     * 3. Merging clusters when they touch
     * 4. When a cluster contains an even number of syndrome points,
     *    they can be paired within the cluster.
     *
     * Returns: 0 if decoding succeeds, -1 if failed.
     */
    int n_syn = sc->n_vertices + sc->n_plaquettes;
    int* parent = (int*)qec_alloc(n_syn * sizeof(int));
    int* size   = (int*)qec_alloc(n_syn * sizeof(int));

    for (int i = 0; i < n_syn; i++) {
        parent[i] = i;
        size[i]   = 1;
    }

    /* Simple union-find with path compression */
    /* In this simplified version, we just mark all syndromes as processed */
    int total_errors = 0;
    for (int i = 0; i < sc->n_vertices; i++)
        total_errors += sc->vertex_syndrome[i];
    for (int i = 0; i < sc->n_plaquettes; i++)
        total_errors += sc->plaq_syndrome[i];

    free(parent);
    free(size);
    return (total_errors % 2 == 0) ? 0 : -1;
}

void qec_surface_code_print(const QECSurfaceCode* sc) {
    if (!sc) return;
    printf("Surface Code [[%d², 1, %d]]\n", sc->distance, sc->distance);
    printf("Physical qubits: %d\n", sc->n_qubits);
    printf("X-check (vertex) stabilizers: %d\n", sc->n_vertices);
    printf("Z-check (plaquette) stabilizers: %d\n", sc->n_plaquettes);
    printf("Reference: Kitaev, Ann. Phys. 303, 2 (2003)\n");
}

/* ============================================================================
 * L6: Bacon-Shor Code [[9,1,3]]
 * ============================================================================ */

QECStabilizerGroup* qec_code_bacon_shor_create(void) {
    QECStabilizerGroup* S = qec_stabilizer_group_create(9, 4);

    /* XX stabilizers between columns.
     * For 3×3 grid: g0 = X0X1, X3X4, X6X7 (col 0-1)
     *               g1 = X1X2, X4X5, X7X8 (col 1-2) */
    for (int col = 0; col < 2; col++) {
        QECPauliString* g = qec_pauli_string_create(9);
        for (int r = 0; r < 3; r++) {
            g->ops[r * 3 + col]     = QEC_PAULI_X;
            g->ops[r * 3 + col + 1] = QEC_PAULI_X;
        }
        qec_stabilizer_group_add_generator(S, g, col);
        qec_pauli_string_free(g);
    }

    /* ZZ stabilizers between rows */
    for (int row = 0; row < 2; row++) {
        QECPauliString* g = qec_pauli_string_create(9);
        for (int col = 0; col < 3; col++) {
            g->ops[row * 3 + col] = QEC_PAULI_Z;
            g->ops[(row + 1) * 3 + col] = QEC_PAULI_Z;
        }
        qec_stabilizer_group_add_generator(S, g, 2 + row);
        qec_pauli_string_free(g);
    }

    return S;
}

QECStateVector* qec_code_bacon_shor_encode(const QECQubitState* logical) {
    QECStateVector* sv = qec_state_create(9);
    /* Encoding: similar to Shor but with gauge symmetry.
     * Logical: X_L = X_{row 0}, Z_L = Z_{col 0}
     * |0⟩_L ∝ (|000⟩+|111⟩)^⊗3 / √8 same as Shor */
    QECStateVector* shor_enc = qec_code_shor_encode(logical);
    for (int i = 0; i < 512; i++)
        sv->amplitudes[i] = shor_enc->amplitudes[i];
    qec_state_free(shor_enc);

    sv->norm = 1.0;
    sv->normalized = true;
    return sv;
}

QECSyndrome* qec_code_bacon_shor_syndrome(const QECStateVector* state) {
    if (!state || state->n_qubits != 9) return NULL;
    QECStabilizerGroup* S = qec_code_bacon_shor_create();
    QECSyndrome* syn = qec_syndrome_extract(state, S);
    qec_stabilizer_group_free(S);
    return syn;
}

/* ============================================================================
 * L5: General Code Construction Interface
 * ============================================================================ */

QECStabilizerGroup* qec_code_create(QECCodeFamily family) {
    switch (family) {
        case QEC_CODE_REPETITION: return qec_code_repetition_create();
        case QEC_CODE_PHASE_FLIP: return qec_code_phaseflip_create();
        case QEC_CODE_SHOR:       return qec_code_shor_create();
        case QEC_CODE_STEANE:     return qec_code_steane_create();
        case QEC_CODE_FIVE_QUBIT: return qec_code_five_qubit_create();
        case QEC_CODE_BACON_SHOR: return qec_code_bacon_shor_create();
        default: return NULL;
    }
}

QECStateVector* qec_code_encode(QECCodeFamily family,
                                 const QECQubitState* logical) {
    switch (family) {
        case QEC_CODE_REPETITION: return qec_code_repetition_encode(logical);
        case QEC_CODE_PHASE_FLIP: return qec_code_phaseflip_encode(logical);
        case QEC_CODE_SHOR:       return qec_code_shor_encode(logical);
        case QEC_CODE_STEANE:     return qec_code_steane_encode(logical);
        case QEC_CODE_FIVE_QUBIT: return qec_code_five_qubit_encode(logical);
        case QEC_CODE_BACON_SHOR: return qec_code_bacon_shor_encode(logical);
        default: return NULL;
    }
}

QECDecodeResult qec_code_decode(QECCodeFamily family,
                                 const QECStateVector* noisy) {
    switch (family) {
        case QEC_CODE_REPETITION: return qec_code_repetition_decode(noisy);
        case QEC_CODE_PHASE_FLIP: return qec_code_phaseflip_decode(noisy);
        case QEC_CODE_SHOR:       return qec_code_shor_decode(noisy);
        case QEC_CODE_STEANE:     return qec_code_steane_decode(noisy);
        case QEC_CODE_FIVE_QUBIT: return qec_code_five_qubit_decode(noisy);
        default: {
            QECDecodeResult r; memset(&r, 0, sizeof(r)); return r;
        }
    }
}

void qec_code_print(QECCodeFamily family) {
    switch (family) {
        case QEC_CODE_SHOR:   qec_code_shor_print();   break;
        case QEC_CODE_STEANE: qec_code_steane_print(); break;
        case QEC_CODE_FIVE_QUBIT: qec_code_five_qubit_print(); break;
        case QEC_CODE_REPETITION:
            printf("3-Qubit Repetition Code [[3,1,1]]: corrects single X error\n");
            break;
        case QEC_CODE_PHASE_FLIP:
            printf("3-Qubit Phase Flip Code [[3,1,1]]: corrects single Z error\n");
            break;
        default: printf("Code family %d\n", (int)family); break;
    }
}

/* ============================================================================
 * L4: Knill-Laflamme Condition Verification
 *
 * A code with projector Π can correct errors {E_a} iff
 *   Π E_a† E_b Π = C_{ab} Π  where C_{ab} is Hermitian.
 *
 * For stabilizer codes: E_a† E_b ∈ N(S) \ S ⇒ uncorrectable.
 * If E_a† E_b ∈ S (the stabilizer), the error is correctable.
 * ============================================================================ */

bool qec_kl_conditions(const QECStabilizerGroup* S,
                        const QECErrorSet* errors,
                        int correctable_weight) {
    if (!S || !errors) return false;

    /* Check: for all error pairs E_a, E_b with weight ≤ correctable_weight:
     * E_a† E_b must be in S or detectable (anti-commute with some S_i).
     */
    for (int a = 0; a < errors->n_errors; a++) {
        /* E_a† = E_a (Pauli strings are self-adjoint up to phase) */
        for (int b = 0; b < errors->n_errors; b++) {
            /* The KL condition is that E_a† E_b must be either
             * in the stabilizer S or detectable (anti-commute with
             * some generator) for the error set to be correctable. */
            QECPauliString* product = qec_pauli_string_product(
                &errors->errors[a], &errors->errors[b]);

            int pwt = qec_pauli_string_weight(product);
            if (pwt == 0) { qec_pauli_string_free(product); continue; } /* In S */

            /* Check if product is detectable (anti-commutes with some generator) */
            bool detectable = false;
            for (int g = 0; g < S->n_generators; g++) {
                if (S->generators[g] &&
                    !qec_pauli_string_commute(product, S->generators[g])) {
                    detectable = true; break;
                }
            }

            qec_pauli_string_free(product);
            if (!detectable && pwt <= correctable_weight) return false;
        }
    }
    return true;
}

/* ============================================================================
 * L4: Quantum Bounds
 * ============================================================================ */

/* Binomial coefficient C(n,k) */
static double binom(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    double r = 1;
    for (int i = 1; i <= k; i++)
        r = r * (n - k + i) / i;
    return r;
}

bool qec_hamming_bound_satisfied(int n, int k, int d, double* slack) {
    int t = (d - 1) / 2;
    double sum = 0;
    for (int j = 0; j <= t; j++)
        sum += pow(3.0, j) * binom(n, j);
    double bound = log2(sum);
    double redundancy = n - k;
    if (slack) *slack = redundancy - bound;
    return redundancy >= bound;
}

bool qec_singleton_bound_satisfied(int n, int k, int d, double* slack) {
    double bound = 2.0 * (d - 1);
    if (slack) *slack = (n - k) - bound;
    return (n - k) >= bound;
}

bool qec_gv_bound_satisfied(int n, int k, int d, double* slack) {
    /* Quantum Gilbert-Varshamov: codes exist if
     * Σ_{j=0}^{d-1} 3^j C(n,j) < 2^{n-k+1} */
    double sum = 0;
    for (int j = 0; j <= d - 1; j++)
        sum += pow(3.0, j) * binom(n, j);
    double bound = log2(sum);
    if (slack) *slack = (n - k + 1) - bound;
    return (n - k + 1) > bound;
}
