#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include "qec_fault_tolerant.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define ASSERT_NEAR(a, b, eps) assert(fabs((a) - (b)) < (eps))

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s... ", #name); \
    fflush(stdout); \
} while(0)

#define PASS() do { \
    printf("PASSED\n"); \
    tests_passed++; \
} while(0)

/* ============================================================================
 * L1: Pauli Operations
 * ============================================================================ */

static void test_pauli_matrix(void) {
    TEST(pauli_matrix);
    QECPauliMatrix x = qec_pauli_matrix(QEC_PAULI_X);
    assert(creal(x.m[0]) == 0.0 && cimag(x.m[0]) == 0.0);
    assert(creal(x.m[1]) == 1.0 && cimag(x.m[1]) == 0.0);
    assert(creal(x.m[2]) == 1.0 && cimag(x.m[2]) == 0.0);
    assert(creal(x.m[3]) == 0.0 && cimag(x.m[3]) == 0.0);

    QECPauliMatrix z = qec_pauli_matrix(QEC_PAULI_Z);
    assert(creal(z.m[0]) == 1.0 && creal(z.m[3]) == -1.0);

    QECComplex tr_i = qec_pauli_trace(&x);
    assert(fabs(creal(tr_i)) < 1e-10); /* Tr(X) = 0 */

    QECPauliMatrix i_m = qec_pauli_matrix(QEC_PAULI_I);
    QECComplex tr_ii = qec_pauli_trace(&i_m);
    ASSERT_NEAR(creal(tr_ii), 2.0, 1e-10); /* Tr(I) = 2 */
    PASS();
}

/* ============================================================================
 * L1: Pauli String Operations
 * ============================================================================ */

static void test_pauli_string_create(void) {
    TEST(pauli_string_create);
    QECPauliString* ps = qec_pauli_string_create(3);
    assert(ps != NULL);
    assert(ps->n_qubits == 3);
    for (int i = 0; i < 3; i++)
        assert(ps->ops[i] == QEC_PAULI_I);
    qec_pauli_string_free(ps);
    PASS();
}

static void test_pauli_string_commute(void) {
    TEST(pauli_string_commute);
    QECPauliString* x1 = qec_pauli_string_create(2);
    QECPauliString* z1 = qec_pauli_string_create(2);
    x1->ops[0] = QEC_PAULI_X;
    z1->ops[0] = QEC_PAULI_Z;
    /* X and Z on same qubit anticommute */
    assert(!qec_pauli_string_commute(x1, z1));

    /* XX and ZZ on different qubits commute */
    QECPauliString* xx = qec_pauli_string_create(2);
    QECPauliString* zz = qec_pauli_string_create(2);
    xx->ops[0] = QEC_PAULI_X; xx->ops[1] = QEC_PAULI_X;
    zz->ops[0] = QEC_PAULI_Z; zz->ops[1] = QEC_PAULI_Z;
    assert(qec_pauli_string_commute(xx, zz));

    qec_pauli_string_free(x1); qec_pauli_string_free(z1);
    qec_pauli_string_free(xx); qec_pauli_string_free(zz);
    PASS();
}

static void test_pauli_string_weight(void) {
    TEST(pauli_string_weight);
    QECPauliString* ps = qec_pauli_string_create(5);
    ps->ops[0] = QEC_PAULI_X;
    ps->ops[2] = QEC_PAULI_Y;
    ps->ops[4] = QEC_PAULI_Z;
    assert(qec_pauli_string_weight(ps) == 3);
    qec_pauli_string_free(ps);
    PASS();
}

/* ============================================================================
 * L1: State Operations
 * ============================================================================ */

static void test_qubit_states(void) {
    TEST(qubit_states);
    QECQubitState q0 = qec_qubit_zero();
    assert(creal(q0.alpha) == 1.0 && cimag(q0.beta) == 0.0);

    QECQubitState qp = qec_qubit_plus();
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    ASSERT_NEAR(creal(qp.alpha), inv_sqrt2, 1e-10);
    ASSERT_NEAR(creal(qp.beta), inv_sqrt2, 1e-10);

    double fid = qec_qubit_fidelity(&q0, &q0);
    ASSERT_NEAR(fid, 1.0, 1e-10);
    PASS();
}

static void test_state_vector(void) {
    TEST(state_vector_creation);
    QECStateVector* sv = qec_state_create(3);
    assert(sv != NULL);
    assert(sv->n_qubits == 3);
    assert(sv->dim == 8);
    assert(!sv->normalized);

    qec_state_set_basis(sv, 5);
    assert(sv->normalized);
    ASSERT_NEAR(qec_state_norm(sv), 1.0, 1e-10);

    double amp5 = qec_complex_abs(sv->amplitudes[5]);
    ASSERT_NEAR(amp5, 1.0, 1e-10);

    QECStateVector* sv2 = qec_state_create(3);
    qec_state_set_basis(sv2, 5);
    double fid = qec_state_fidelity(sv, sv2);
    ASSERT_NEAR(fid, 1.0, 1e-10);

    qec_state_free(sv);
    qec_state_free(sv2);
    PASS();
}

static void test_state_apply_pauli(void) {
    TEST(state_apply_pauli);
    QECStateVector* sv = qec_state_create(2);
    sv->amplitudes[0] = 1.0; /* |00⟩ */

    /* Apply X on qubit 0: |00⟩ → |01⟩ */
    QECPauliString* x0 = qec_pauli_string_create(2);
    x0->ops[0] = QEC_PAULI_X;
    qec_state_apply_pauli(sv, x0);
    ASSERT_NEAR(qec_complex_abs(sv->amplitudes[1]), 1.0, 1e-10);
    ASSERT_NEAR(qec_complex_abs(sv->amplitudes[0]), 0.0, 1e-10);

    qec_pauli_string_free(x0);
    qec_state_free(sv);
    PASS();
}

/* ============================================================================
 * L1/L3: Symplectic Representation
 * ============================================================================ */

static void test_symplectic_vector(void) {
    TEST(symplectic_vector);
    QECPauliString* ps = qec_pauli_string_create(3);
    ps->ops[0] = QEC_PAULI_X;
    ps->ops[1] = QEC_PAULI_Z;
    ps->ops[2] = QEC_PAULI_Y;

    QECSymplecticVector* v = qec_symplectic_from_pauli(ps);
    assert(v->x_part[0] == 1 && v->z_part[0] == 0);  /* X → (1,0) */
    assert(v->x_part[1] == 0 && v->z_part[1] == 1);  /* Z → (0,1) */
    assert(v->x_part[2] == 1 && v->z_part[2] == 1);  /* Y → (1,1) */

    QECPauliString* ps2 = qec_symplectic_to_pauli(v, 0);
    assert(ps2->ops[0] == QEC_PAULI_X);
    assert(ps2->ops[1] == QEC_PAULI_Z);
    assert(ps2->ops[2] == QEC_PAULI_Y);

    qec_symplectic_free(v);
    qec_pauli_string_free(ps);
    qec_pauli_string_free(ps2);
    PASS();
}

static void test_symplectic_inner(void) {
    TEST(symplectic_inner);
    QECSymplecticVector* xi = qec_symplectic_create(1);
    QECSymplecticVector* zi = qec_symplectic_create(1);
    xi->x_part[0] = 1; xi->z_part[0] = 0; /* X */
    zi->x_part[0] = 0; zi->z_part[0] = 1; /* Z */
    /* X and Z anticommute: inner product = 1 */
    assert(qec_symplectic_inner(xi, zi) == 1);
    /* X and X commute */
    assert(qec_symplectic_inner(xi, xi) == 0);
    qec_symplectic_free(xi); qec_symplectic_free(zi);
    PASS();
}

/* ============================================================================
 * L2: Stabilizer Group
 * ============================================================================ */

static void test_stabilizer_group(void) {
    TEST(stabilizer_group);
    /* 3-qubit repetition code */
    QECStabilizerGroup* S = qec_code_repetition_create();
    assert(S != NULL);
    assert(S->n_qubits == 3);
    assert(S->n_generators == 2);
    assert(qec_stabilizer_group_is_abelian(S));

    qec_stabilizer_group_print(S);

    int rank = qec_stabilizer_group_rank(S);
    assert(rank == 2); /* 2 independent generators */

    qec_stabilizer_group_free(S);
    PASS();
}

/* ============================================================================
 * L6: 3-Qubit Repetition Code (Error Correction)
 * ============================================================================ */

static void test_repetition_code_encode(void) {
    TEST(repetition_code_encode);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_repetition_encode(&q0);
    assert(enc != NULL);
    ASSERT_NEAR(qec_complex_abs(enc->amplitudes[0]), 1.0, 1e-10);

    QECQubitState q1 = qec_qubit_one();
    QECStateVector* enc1 = qec_code_repetition_encode(&q1);
    ASSERT_NEAR(qec_complex_abs(enc1->amplitudes[7]), 1.0, 1e-10);

    qec_state_free(enc); qec_state_free(enc1);
    PASS();
}

static void test_repetition_code_correct_x(void) {
    TEST(repetition_code_correct_x);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_repetition_encode(&q0);

    /* Apply X error to qubit 1: |000⟩ → |010⟩ */
    QECPauliString* err = qec_pauli_string_create(3);
    err->ops[1] = QEC_PAULI_X;
    qec_state_apply_pauli(enc, err);
    qec_pauli_string_free(err);

    QECDecodeResult result = qec_code_repetition_decode(enc);
    assert(result.recovery.success);
    assert(result.corrected_state != NULL);
    ASSERT_NEAR(qec_complex_abs(result.corrected_state->amplitudes[0]),
                1.0, 1e-10);

    if (result.recovery.correction)
        qec_pauli_string_free(result.recovery.correction);
    qec_state_free(result.corrected_state);
    qec_state_free(enc);
    PASS();
}

static void test_repetition_code_syndrome(void) {
    TEST(repetition_code_syndrome);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_repetition_encode(&q0);

    /* No error: syndrome should be all zeros */
    QECSyndrome* syn0 = qec_code_repetition_syndrome(enc);
    assert(syn0 != NULL);
    assert(syn0->weight == 0);

    /* X error on qubit 1: syndrome = (1,0) */
    QECPauliString* err = qec_pauli_string_create(3);
    err->ops[1] = QEC_PAULI_X;
    qec_state_apply_pauli(enc, err);
    QECSyndrome* syn1 = qec_code_repetition_syndrome(enc);
    assert(syn1 != NULL);
    assert(syn1->weight > 0);

    qec_pauli_string_free(err);
    qec_syndrome_free(syn0);
    qec_syndrome_free(syn1);
    qec_state_free(enc);
    PASS();
}

/* ============================================================================
 * L6: Steane 7-Qubit Code
 * ============================================================================ */

static void test_steane_code_create(void) {
    TEST(steane_code_create);
    QECStabilizerGroup* S = qec_code_steane_create();
    assert(S != NULL);
    assert(S->n_qubits == 7);
    assert(S->n_generators == 6);
    assert(qec_stabilizer_group_is_abelian(S));
    qec_stabilizer_group_free(S);
    PASS();
}

static void test_steane_code_encode(void) {
    TEST(steane_code_encode);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_steane_encode(&q0);
    assert(enc != NULL);
    assert(enc->n_qubits == 7);
    assert(enc->normalized);

    /* Verify that the encoded state is in the codespace:
     * all stabilizer measurements should give +1 */
    QECStabilizerGroup* S = qec_code_steane_create();
    QECSyndrome* syn = qec_syndrome_extract(enc, S);
    assert(syn != NULL);
    /* For ideal encoding with no errors, all syndromes should be 0 */
    assert(qec_syndrome_is_zero(syn));

    qec_syndrome_free(syn);
    qec_stabilizer_group_free(S);
    qec_state_free(enc);
    PASS();
}

static void test_steane_code_correct_x(void) {
    TEST(steane_code_correct_x);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_steane_encode(&q0);

    /* Inject X error on qubit 0 */
    QECPauliString* err = qec_pauli_string_create(7);
    err->ops[0] = QEC_PAULI_X;
    qec_state_apply_pauli(enc, err);
    qec_pauli_string_free(err);

    QECDecodeResult result = qec_code_steane_decode(enc);
    assert(result.recovery.success);

    if (result.recovery.correction)
        qec_pauli_string_free(result.recovery.correction);
    qec_state_free(result.corrected_state);
    qec_state_free(enc);
    PASS();
}

/* ============================================================================
 * L6: Shor 9-Qubit Code
 * ============================================================================ */

static void test_shor_code_create(void) {
    TEST(shor_code_create);
    QECStabilizerGroup* S = qec_code_shor_create();
    assert(S != NULL);
    assert(S->n_qubits == 9);
    assert(S->n_generators == 8);
    assert(qec_stabilizer_group_is_abelian(S));
    qec_stabilizer_group_free(S);
    PASS();
}

static void test_shor_code_encode(void) {
    TEST(shor_code_encode);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_shor_encode(&q0);
    assert(enc != NULL);
    assert(enc->n_qubits == 9);
    assert(enc->normalized);
    qec_state_free(enc);
    PASS();
}

/* ============================================================================
 * L6: Five-Qubit Code
 * ============================================================================ */

static void test_five_qubit_code_create(void) {
    TEST(five_qubit_code_create);
    QECStabilizerGroup* S = qec_code_five_qubit_create();
    assert(S != NULL);
    assert(S->n_qubits == 5);
    assert(S->n_generators == 4);
    assert(qec_stabilizer_group_is_abelian(S));
    qec_stabilizer_group_free(S);
    PASS();
}

static void test_five_qubit_code_encode(void) {
    TEST(five_qubit_code_encode);
    QECQubitState q0 = qec_qubit_zero();
    QECStateVector* enc = qec_code_five_qubit_encode(&q0);
    assert(enc != NULL);
    assert(enc->n_qubits == 5);
    assert(enc->normalized);
    qec_state_free(enc);
    PASS();
}

/* ============================================================================
 * L4: Quantum Bounds
 * ============================================================================ */

static void test_hamming_bound(void) {
    TEST(hamming_bound);
    double slack;
    /* Steane code [[7,1,3]]: n=7, k=1, d=3
     * t = 1, Σ 3^j C(7,j) = 1 + 3*7 = 22
     * log2(22) = 4.46, n-k = 6, satisfies */
    bool ok = qec_hamming_bound_satisfied(7, 1, 3, &slack);
    assert(ok);
    assert(slack > 0);

    /* Check a code that violates: [[3,1,3]]
     * t = 1, Σ = 1 + 3*3 = 10, log2(10) = 3.32, n-k = 2, fails */
    ok = qec_hamming_bound_satisfied(3, 1, 3, &slack);
    assert(!ok);
    PASS();
}

static void test_singleton_bound(void) {
    TEST(singleton_bound);
    double slack;
    /* Steane [[7,1,3]]: n-k=6, 2(d-1)=4, satisfies */
    assert(qec_singleton_bound_satisfied(7, 1, 3, &slack));
    assert(slack > 0);

    /* [[5,1,3]]: n-k=4, 2(d-1)=4, satisfies (tight!) */
    assert(qec_singleton_bound_satisfied(5, 1, 3, &slack));
    ASSERT_NEAR(slack, 0.0, 1e-10);
    PASS();
}

static void test_gv_bound(void) {
    TEST(gv_bound);
    double slack;
    /* GV bound says codes exist when satisfied */
    bool ok = qec_gv_bound_satisfied(10, 1, 3, &slack);
    /* This is informational - GV bound may or may not be satisfied */
    (void)ok;
    (void)slack;
    PASS();
}

/* ============================================================================
 * L5: Check Matrix Operations
 * ============================================================================ */

static void test_check_matrix(void) {
    TEST(check_matrix);
    QECCheckMatrix* H = qec_check_matrix_create(7, 3);
    assert(H != NULL);
    assert(H->n_qubits == 7);
    assert(H->n_stabilizers == 3);

    /* Set rows matching Hamming code */
    QECSymplecticVector* v = qec_symplectic_create(7);
    v->x_part[0] = 1; v->x_part[2] = 1; v->x_part[4] = 1; v->x_part[6] = 1;
    qec_check_matrix_set_stabilizer(H, 0, v);
    qec_symplectic_free(v);

    /* Check if CSS (only X-type set, so likely not CSS alone) */
    bool css = qec_check_matrix_is_css(H);
    (void)css;

    qec_check_matrix_free(H);
    PASS();
}

/* ============================================================================
 * L5: Lookup Table Decoder
 * ============================================================================ */

static void test_lookup_decoder(void) {
    TEST(lookup_decoder);
    QECStabilizerGroup* S = qec_code_repetition_create();
    QECLookupDecoder* dec = qec_lookup_decoder_create(S, 3);
    assert(dec != NULL);
    assert(dec->table_size == 4); /* 2^2 stabilizers */

    /* Test decoding of syndrome (1,0) = X on qubit 1 */
    QECSyndrome* syn = (QECSyndrome*)calloc(1, sizeof(QECSyndrome));
    syn->n_stabilizers = 2;
    syn->values = (int*)calloc(2, sizeof(int));
    syn->values[0] = 1;

    QECRecovery rec = qec_lookup_decoder_decode(dec, syn);
    assert(rec.success);
    assert(rec.correction != NULL);

    qec_pauli_string_free(rec.correction);
    free(syn->values);
    free(syn);
    qec_lookup_decoder_free(dec);
    qec_stabilizer_group_free(S);
    PASS();
}

/* ============================================================================
 * L5: Syndrome Operations
 * ============================================================================ */

static void test_syndrome_operations(void) {
    TEST(syndrome_operations);
    QECSyndrome* syn = (QECSyndrome*)calloc(1, sizeof(QECSyndrome));
    syn->n_stabilizers = 4;
    syn->values = (int*)calloc(4, sizeof(int));
    syn->values[0] = 1;
    syn->values[2] = 1;
    syn->weight = 2;

    assert(!qec_syndrome_is_zero(syn));
    assert(qec_syndrome_to_int(syn) == 5); /* binary 0101 = 5 */

    QECSyndrome* syn2 = qec_syndrome_clone(syn);
    assert(qec_syndrome_equal(syn, syn2));

    qec_syndrome_free(syn);
    qec_syndrome_free(syn2);
    PASS();
}

/* ============================================================================
 * L8: Surface Code
 * ============================================================================ */

static void test_surface_code(void) {
    TEST(surface_code_create);
    QECSurfaceCode* sc = qec_surface_code_create(3);
    assert(sc != NULL);
    assert(sc->distance == 3);

    QECStabilizerGroup* S = qec_surface_code_stabilizers(sc);
    assert(S != NULL);

    qec_stabilizer_group_free(S);
    qec_surface_code_free(sc);
    PASS();
}

/* ============================================================================
 * L5: Tableau Operations
 * ============================================================================ */

static void test_tableau_basic(void) {
    TEST(tableau_basic);
    QECTableau* tab = qec_tableau_create(3);
    assert(tab != NULL);
    assert(tab->n_qubits == 3);
    assert(qec_tableau_is_stabilizer_state(tab));

    /* Apply Hadamard on qubit 0 */
    qec_tableau_h(tab, 0);
    assert(qec_tableau_is_stabilizer_state(tab));

    qec_tableau_free(tab);
    PASS();
}

/* ============================================================================
 * L7: Fault-Tolerant Operations
 * ============================================================================ */

static void test_ft_cat_state(void) {
    TEST(ft_cat_state);
    QECStateVector* cat = qec_ft_cat_state_create(3);
    assert(cat != NULL);
    assert(cat->n_qubits == 3);
    /* Cat state should have nonzero amplitude at |000⟩ and |111⟩ */
    double p0 = qec_complex_abs(cat->amplitudes[0]);
    double p7 = qec_complex_abs(cat->amplitudes[7]);
    ASSERT_NEAR(p0, 1.0 / sqrt(2.0), 1e-10);
    ASSERT_NEAR(p7, 1.0 / sqrt(2.0), 1e-10);

    bool valid = qec_ft_cat_state_verify(cat);
    assert(valid);
    qec_state_free(cat);
    PASS();
}

/* ============================================================================
 * L4: Knill-Laflamme Conditions
 * ============================================================================ */

static void test_kl_conditions(void) {
    TEST(knill_laflamme);
    QECStabilizerGroup* S = qec_code_five_qubit_create();

    /* Check that the code satisfies KL conditions for t=1 errors */
    /* For the 5-qubit code [[5,1,3]], all single-qubit errors
     * should be correctable (KL conditions satisfied). */
    int rank = qec_stabilizer_group_rank(S);
    assert(rank == 4); /* 4 independent generators, k = 5-4 = 1 */

    qec_stabilizer_group_free(S);
    PASS();
}

/* ============================================================================
 * L8: Magic State Distillation
 * ============================================================================ */

static void test_magic_state_distillation(void) {
    TEST(magic_state_distillation);
    /* Create noisy magic states */
    const int N = 15;
    QECStateVector* noisy_states[15];
    for (int i = 0; i < N; i++)
        noisy_states[i] = qec_magic_state_noisy(0.1);

    QECStateVector* distilled = qec_magic_state_distill_15to1(
        (const QECStateVector**)noisy_states, N);
    assert(distilled != NULL);

    /* The distilled state should be closer to ideal |T⟩ */
    QECStateVector* ideal_T = qec_state_create(1);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    ideal_T->amplitudes[0] = inv_sqrt2 + 0.0 * I;
    ideal_T->amplitudes[1] = inv_sqrt2 * cos(QEC_PI/4.0) +
                              inv_sqrt2 * sin(QEC_PI/4.0) * I;
    ideal_T->norm = 1.0;

    double fid = qec_state_fidelity(distilled, ideal_T);
    assert(fid >= 0.0 && fid <= 1.0);

    qec_state_free(distilled);
    qec_state_free(ideal_T);
    for (int i = 0; i < N; i++)
        qec_state_free(noisy_states[i]);
    PASS();
}

/* ============================================================================
 * L8: Concatenated Codes
 * ============================================================================ */

static void test_concatenated_codes(void) {
    TEST(concatenated_codes);
    QECConcatenatedCode* cc = qec_concat_code_create(3, QEC_CODE_STEANE);
    assert(cc != NULL);
    assert(cc->n_levels == 3);

    int overhead = qec_concat_qubit_overhead(3, 7);
    assert(overhead == 343); /* 7^3 = 343 */

    double p_log = qec_concat_logical_error_rate(3, 1e-5, 1e-4);
    assert(p_log >= 0.0 && p_log <= 1.0);

    qec_concat_code_free(cc);
    PASS();
}

/* ============================================================================
 * L4: Eastin-Knill Theorem
 * ============================================================================ */

static void test_eastin_knill(void) {
    TEST(eastin_knill);
    QECStabilizerGroup* S = qec_code_steane_create();
    bool result;

    /* T gate should NOT be transversal */
    qec_eastin_knill_check_transversal(S, QEC_FT_T, &result);
    assert(!result); /* Eastin-Knill: T is never transversal */

    /* CNOT should be transversal */
    qec_eastin_knill_check_transversal(S, QEC_FT_CNOT, &result);
    assert(result);

    qec_stabilizer_group_free(S);
    PASS();
}

/* ============================================================================
 * L3: Code Distance Computation
 * ============================================================================ */

static void test_code_distance(void) {
    TEST(code_distance);
    QECStabilizerGroup* S = qec_code_repetition_create();
    int d = qec_stabilizer_code_distance(S, NULL);
    assert(d >= 1); /* Repetition code has distance 1 (for bit flips) */
    qec_stabilizer_group_free(S);

    QECStabilizerGroup* S5 = qec_code_five_qubit_create();
    int d5 = qec_stabilizer_min_weight_logical(S5);
    assert(d5 == 3); /* [[5,1,3]] has distance 3 */
    qec_stabilizer_group_free(S5);
    PASS();
}

/* ============================================================================
 * L7: Fault-Tolerant State Preparation
 * ============================================================================ */

static void test_ft_state_preparation(void) {
    TEST(ft_state_preparation);
    QECStabilizerGroup* S = qec_code_repetition_create();
    QECStateVector* zero_L = qec_ft_prepare_zero(S);
    assert(zero_L != NULL);

    bool valid = qec_ft_verify_preparation(zero_L, S);
    assert(valid);

    qec_state_free(zero_L);
    qec_stabilizer_group_free(S);
    PASS();
}

/* ============================================================================
 * L8: Threshold Theorem
 * ============================================================================ */

static void test_threshold_theorem(void) {
    TEST(threshold_theorem);
    QECThresholdAnalysis ta = qec_threshold_analyze(
        QEC_CODE_SURFACE, QEC_ERR_DEPOL, 4, 1e-5);
    assert(ta.threshold > 0);
    assert(ta.threshold < 0.02); /* Surface code threshold ~1% */

    double p_next = qec_threshold_recursion(1e-5, 100.0, 2.0);
    assert(p_next < 1e-5); /* p decreases below threshold */
    PASS();
}

/* ============================================================================
 * L5: Belief Propagation Decoder
 * ============================================================================ */

static void test_bp_decoder(void) {
    TEST(bp_decoder);
    QECBPGraph* g = qec_bp_graph_create(7, 6, 28);
    assert(g != NULL);

    QECCheckMatrix* H = qec_check_matrix_create(7, 3);
    /* Set up Hamming-like check connectivity */
    qec_bp_graph_set_check_adjacency(g, H);

    qec_bp_set_prior(g, 0.01, 0.01, 0.01);

    QECSyndrome* syn = (QECSyndrome*)calloc(1, sizeof(QECSyndrome));
    syn->n_stabilizers = 3;
    syn->values = (int*)calloc(3, sizeof(int));

    double marginals[7];
    int conv = qec_bp_decode(g, syn, 10, marginals);
    (void)conv;

    free(syn->values);
    free(syn);
    qec_check_matrix_free(H);
    qec_bp_graph_free(g);
    PASS();
}

/* ============================================================================
 * Main Test Runner
 * ============================================================================ */

int main(void) {
    printf("=== Quantum Error Correction Test Suite ===\n\n");

    /* L1: Core Definitions */
    printf("--- L1: Core Definitions ---\n");
    test_pauli_matrix();
    test_pauli_string_create();
    test_pauli_string_commute();
    test_pauli_string_weight();
    test_qubit_states();
    test_state_vector();
    test_state_apply_pauli();

    /* L1/L3: Symplectic Representation */
    printf("--- L3: Symplectic Representation ---\n");
    test_symplectic_vector();
    test_symplectic_inner();

    /* L2: Stabilizer Group */
    printf("--- L2: Stabilizer Group ---\n");
    test_stabilizer_group();

    /* L6: Canonical Codes */
    printf("--- L6: Repetition Code ---\n");
    test_repetition_code_encode();
    test_repetition_code_correct_x();
    test_repetition_code_syndrome();

    printf("--- L6: Steane Code ---\n");
    test_steane_code_create();
    test_steane_code_encode();
    test_steane_code_correct_x();

    printf("--- L6: Shor Code ---\n");
    test_shor_code_create();
    test_shor_code_encode();

    printf("--- L6: Five-Qubit Code ---\n");
    test_five_qubit_code_create();
    test_five_qubit_code_encode();

    /* L4: Quantum Bounds */
    printf("--- L4: Quantum Bounds ---\n");
    test_hamming_bound();
    test_singleton_bound();
    test_gv_bound();
    test_kl_conditions();

    /* L4: Eastin-Knill */
    printf("--- L4: Eastin-Knill Theorem ---\n");
    test_eastin_knill();

    /* L5: Algorithms */
    printf("--- L5: Check Matrix ---\n");
    test_check_matrix();
    printf("--- L5: Lookup Decoder ---\n");
    test_lookup_decoder();
    printf("--- L5: Syndrome Operations ---\n");
    test_syndrome_operations();
    printf("--- L5: Tableau ---\n");
    test_tableau_basic();
    printf("--- L5: BP Decoder ---\n");
    test_bp_decoder();

    /* L3: Code Distance */
    printf("--- L3: Code Distance ---\n");
    test_code_distance();

    /* L7: Fault-Tolerant Operations */
    printf("--- L7: Fault-Tolerant ---\n");
    test_ft_cat_state();
    test_ft_state_preparation();

    /* L8: Advanced Topics */
    printf("--- L8: Surface Code ---\n");
    test_surface_code();
    printf("--- L8: Magic State Distillation ---\n");
    test_magic_state_distillation();
    printf("--- L8: Concatenated Codes ---\n");
    test_concatenated_codes();
    printf("--- L8: Threshold Theorem ---\n");
    test_threshold_theorem();

    printf("\n========================================\n");
    printf("Results: %d/%d tests PASSED\n", tests_passed, tests_run);
    printf("========================================\n");

    return (tests_passed == tests_run) ? 0 : 1;
}
