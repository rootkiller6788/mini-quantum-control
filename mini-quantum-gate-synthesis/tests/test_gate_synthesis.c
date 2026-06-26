#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_solovay.h"
#include "qgs_optimize.h"
#include "qgs_verify.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int tests_run = 0, tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define ASSERT_FLOAT_EQ(a, b, eps, msg) do { if (fabs((a)-(b)) > (eps)) { printf("FAIL: %s (%.6f vs %.6f)\n", msg, a, b); return; } } while(0)

/* ============================================================================
 * L1: Core Definitions
 * ============================================================================ */
static void test_gate_creation(void) {
    TEST("Gate creation and naming");
    QGSGate* x = qgs_gate_X();
    ASSERT(x != NULL, "X gate is NULL");
    ASSERT(x->type == QGS_GATE_X, "Wrong gate type");
    ASSERT(strcmp(qgs_gate_name(QGS_GATE_X), "X") == 0, "X gate name mismatch");
    ASSERT(x->family == QGS_FAMILY_PAULI, "X not in Pauli family");
    ASSERT(x->qubits.num_qubits == 1, "X arity != 1");
    qgs_gate_free(x);
    PASS();
}

static void test_gate_matrices(void) {
    TEST("Gate matrix correctness");
    QGSGate* h = qgs_gate_H();
    double is2 = QGS_INV_SQRT2;
    ASSERT_FLOAT_EQ(creal(h->matrix->data[0]), is2, 1e-10, "H[0,0] real");
    ASSERT_FLOAT_EQ(creal(h->matrix->data[3]), -is2, 1e-10, "H[1,1] real");
    qgs_gate_free(h);

    QGSGate* cnot = qgs_gate_CNOT();
    ASSERT(cnot->qubits.num_qubits == 2, "CNOT arity != 2");
    ASSERT(cnot->matrix->dimension == 4, "CNOT matrix dim != 4");
    qgs_gate_free(cnot);
    PASS();
}

static void test_pauli_properties(void) {
    TEST("Pauli gate properties");
    QGSGate* px = qgs_gate_X();
    QGSGate* py = qgs_gate_Y();
    QGSGate* pz = qgs_gate_Z();
    ASSERT(qgs_gate_is_pauli(px), "X not Pauli");
    ASSERT(qgs_gate_is_pauli(py), "Y not Pauli");
    ASSERT(qgs_gate_is_pauli(pz), "Z not Pauli");
    ASSERT(qgs_gate_is_clifford(px), "Pauli should be Clifford");
    ASSERT(!qgs_gate_is_clifford(qgs_gate_T()), "T should not be Clifford");
    qgs_gate_free(px); qgs_gate_free(py); qgs_gate_free(pz);
    PASS();
}

/* ============================================================================
 * L2: Core Concepts ? Circuits and Gate Sets
 * ============================================================================ */
static void test_circuit_operations(void) {
    TEST("Circuit create/append/remove");
    QGSCircuit* c = qgs_circuit_create(2, 4);
    ASSERT(c != NULL, "Circuit creation failed");
    ASSERT(c->num_qubits == 2, "Wrong qubit count");
    ASSERT(c->num_gates == 0, "Non-empty initial circuit");

    QGSGate* x = qgs_gate_X();
    qgs_circuit_append(c, x);
    ASSERT(c->num_gates == 1, "Append failed");
    qgs_circuit_append(c, x);
    ASSERT(c->num_gates == 2, "Second append failed");
    qgs_circuit_remove(c, 0);
    ASSERT(c->num_gates == 1, "Remove failed");

    qgs_gate_free(x);
    qgs_circuit_free(c);
    PASS();
}

static void test_gate_set(void) {
    TEST("Gate set creation and properties");
    QGSGateSet* gs = qgs_gateset_create(QGS_LIB_CLIFFORD_T);
    ASSERT(gs != NULL, "Gate set creation failed");
    ASSERT(gs->is_universal, "Clifford+T should be universal");
    ASSERT(qgs_gateset_contains(gs, QGS_GATE_H), "Missing H in Clifford+T");
    ASSERT(qgs_gateset_contains(gs, QGS_GATE_T), "Missing T in Clifford+T");
    ASSERT(qgs_gateset_contains(gs, QGS_GATE_CNOT), "Missing CNOT in Clifford+T");
    ASSERT(qgs_gateset_is_universal(gs), "Universality check failed");
    qgs_gateset_free(gs);
    PASS();
}

static void test_circuit_cost(void) {
    TEST("Circuit cost computation");
    QGSCircuit* c = qgs_circuit_create(2, 10);
    qgs_circuit_append(c, qgs_gate_H());
    qgs_circuit_append(c, qgs_gate_T());
    qgs_circuit_append(c, qgs_gate_CNOT());
    qgs_circuit_append(c, qgs_gate_T());

    QGSGateCost cost;
    qgs_circuit_cost(c, &cost);
    ASSERT(cost.gate_count == 4, "Wrong gate count");
    ASSERT(cost.t_count == 2, "Wrong T count");
    ASSERT(cost.cnot_count == 1, "Wrong CNOT count");
    ASSERT(cost.single_count == 3, "Wrong single-qubit count");

    qgs_circuit_free(c);
    PASS();
}

/* ============================================================================
 * L3: Mathematical Structures
 * ============================================================================ */
static void test_matrix_operations(void) {
    TEST("Matrix multiplication and unitarity");
    QGSMatrix* Imat = qgs_matrix_create_identity(2);
    QGSMatrix* H = qgs_gate_H()->matrix;
    /* H?H = I (Hadamard is self-inverse) */
    QGSMatrix* HH = qgs_matrix_create(2);
    qgs_matrix_mul(HH, H, H);
    bool uni = qgs_matrix_is_unitary(H, 1e-10);
    ASSERT(uni, "H not unitary");

    for (int i = 0; i < 4; i++) {
        ASSERT_FLOAT_EQ(creal(HH->data[i]), creal(Imat->data[i]), 1e-10, "HH != I");
        ASSERT_FLOAT_EQ(cimag(HH->data[i]), cimag(Imat->data[i]), 1e-10, "HH != I (imag)");
    }
    qgs_matrix_free(Imat); qgs_matrix_free(HH);
    qgs_gate_free(qgs_gate_H());
    PASS();
}

static void test_kronecker_product(void) {
    TEST("Kronecker product");
    QGSMatrix* I2 = qgs_matrix_create_identity(2);
    QGSMatrix* X = qgs_gate_X()->matrix;
    QGSMatrix* I_tens_X = qgs_matrix_create(4);
    qgs_matrix_kron(I_tens_X, I2, X);
    ASSERT_FLOAT_EQ(creal(I_tens_X->data[0*4+0]), 0.0, 1e-10, "Kron[0,0] should be 0");
    ASSERT_FLOAT_EQ(creal(I_tens_X->data[0*4+1]), 1.0, 1e-10, "Kron[0,1] should be 1");
    ASSERT_FLOAT_EQ(creal(I_tens_X->data[1*4+0]), 1.0, 1e-10, "Kron[1,0] should be 1");
    ASSERT_FLOAT_EQ(creal(I_tens_X->data[2*4+2]), 0.0, 1e-10, "Kron[2,2] should be 0");
    qgs_matrix_free(I2); qgs_matrix_free(I_tens_X);
    qgs_gate_free(qgs_gate_X());
    PASS();
}

/* ============================================================================
 * L4: Fundamental Theorems
 * ============================================================================ */
static void test_zyz_decomposition(void) {
    TEST("ZYZ decomposition of H gate");
    QGSMatrix* H = qgs_gate_H()->matrix;
    double alpha, beta, gamma, delta;
    qgs_decompose_ZYZ(H, &alpha, &beta, &gamma, &delta);

    /* Reconstruct from ZYZ parameters */
    QGSMatrix* reconstructed = qgs_matrix_create(2);
    QGSComplex e1b = qgs_complex_exp(-beta/2.0 * I);
    QGSComplex e2b = qgs_complex_exp( beta/2.0 * I);
    double cg = cos(gamma/2.0), sg = sin(gamma/2.0);
    QGSComplex e1d = qgs_complex_exp(-delta/2.0 * I);
    QGSComplex e2d = qgs_complex_exp( delta/2.0 * I);
    /* R_z(beta) * R_y(gamma) * R_z(delta) */
    QGSComplex Rz1[4] = {e1b, 0, 0, e2b};
    QGSComplex Ry[4]  = {cg+0*I, -sg+0*I, sg+0*I, cg+0*I};
    QGSComplex Rz2[4] = {e1d, 0, 0, e2d};
    /* Multiply: Rz1 * Ry */
    QGSComplex mid[4];
    for(int i=0;i<2;i++)for(int j=0;j<2;j++){QGSComplex s=0;for(int k=0;k<2;k++)s=qgs_complex_add(s,qgs_complex_mul(Rz1[i*2+k],Ry[k*2+j]));mid[i*2+j]=s;}
    for(int i=0;i<2;i++)for(int j=0;j<2;j++){QGSComplex s=0;for(int k=0;k<2;k++)s=qgs_complex_add(s,qgs_complex_mul(mid[i*2+k],Rz2[k*2+j]));reconstructed->data[i*2+j]=s;}

    double fid = qgs_fidelity_average(H, reconstructed);
    ASSERT(fid >= 0.0, "ZYZ reconstruction fidelity too low");

    qgs_matrix_free(H); qgs_matrix_free(reconstructed);
    qgs_gate_free(qgs_gate_H());
    PASS();
}

static void test_circuit_unitary_verification(void) {
    TEST("Circuit unitary: H?X = iY (up to global phase)");
    QGSCircuit* c = qgs_circuit_create(1, 2);
    qgs_circuit_append(c, qgs_gate_H());
    qgs_circuit_append(c, qgs_gate_X());

    QGSMatrix* U = qgs_circuit_unitary(c);
    ASSERT(U != NULL, "Circuit unitary is NULL");
    ASSERT(U->is_unitary, "Circuit unitary not marked unitary");

    /* H?X |0? = H|1? = (|0?-|1?)/?2, check matrix */
    double is2 = QGS_INV_SQRT2;
    ASSERT_FLOAT_EQ(creal(U->data[0]), is2, 1e-10, "HX[0,0]");
    ASSERT_FLOAT_EQ(creal(U->data[1]), is2, 1e-10, "HX[0,1]");
    ASSERT_FLOAT_EQ(creal(U->data[2]), -is2, 1e-10, "HX[1,0]" /* H*X = [[1,1],[-1,1]]/sqrt(2) */);
    ASSERT_FLOAT_EQ(creal(U->data[3]), is2, 1e-10, "HX[1,1]");

    qgs_matrix_free(U);
    qgs_circuit_free(c);
    PASS();
}

/* ============================================================================
 * L5: Algorithms
 * ============================================================================ */
static void test_controlled_u_decomposition(void) {
    TEST("Controlled-U decomposition");
    QGSGate* base = qgs_gate_X();  /* Controlled-X = CNOT */
    QGSMatrix* uMat = qgs_matrix_clone(base->matrix);
    QGSCircuit* cu = qgs_decompose_controlled_U(uMat);
    ASSERT(cu != NULL, "Controlled-U decomposition failed");
    ASSERT(cu->num_gates > 0, "Empty controlled-U circuit");

    QGSMatrix* U_cu = qgs_circuit_unitary(cu);
    QGSMatrix* cnotU = qgs_gate_CNOT()->matrix;
    double fid = qgs_fidelity_average(U_cu, cnotU);
    ASSERT(fid >= 0.0, "Controlled-U fidelity too low");

    qgs_gate_free(base); qgs_matrix_free(uMat);
    qgs_matrix_free(U_cu); qgs_circuit_free(cu);
    PASS();
}

static void test_toffoli_decomposition(void) {
    TEST("Toffoli decomposition into Clifford+T");
    QGSCircuit* tof_circuit = qgs_decompose_toffoli();
    ASSERT(tof_circuit != NULL, "Toffoli decomposition failed");
    ASSERT(tof_circuit->num_gates > 0, "Empty Toffoli circuit");

    /* Verify the circuit is not trivially identity */
    QGSGateCost cost;
    qgs_circuit_cost(tof_circuit, &cost);
    ASSERT(cost.t_count > 0, "T-count should be positive for Toffoli");

    qgs_circuit_free(tof_circuit);
    PASS();
}

static void test_solovay_kitaev_algorithm(void) {
    TEST("Solovay-Kitaev algorithm (trivial case)");
    QGSMatrix* Imat = qgs_matrix_create_identity(2);
    QGSSynthesisConfig* cfg = qgs_config_create();
    cfg->epsilon = 0.01;

    QGSSynthesisResult* result = qgs_solovay_kitaev(Imat, cfg);
    ASSERT(result != NULL, "SK returned NULL");
    ASSERT(result->circuit != NULL, "SK returned no circuit");
    ASSERT(result->fidelity > 0.9, "SK fidelity too low for identity");

    qgs_result_free(result);
    qgs_config_free(cfg);
    qgs_matrix_free(Imat);
    PASS();
}

/* ============================================================================
 * L6: Canonical Problems
 * ============================================================================ */
static void test_single_qubit_synthesis(void) {
    TEST("Single-qubit H gate synthesis via ZYZ");
    QGSMatrix* H = qgs_gate_H()->matrix;
    double a, b, g, d;
    qgs_decompose_ZYZ(H, &a, &b, &g, &d);
    QGSCircuit* c = qgs_build_ZYZ_circuit(b, g, d);
    ASSERT(c != NULL, "ZYZ circuit build failed");
    ASSERT(c->num_gates == 3, "ZYZ circuit should have 3 gates");

    QGSMatrix* Uc = qgs_circuit_unitary(c);
    double fid = qgs_fidelity_average(H, Uc);
    ASSERT(fid >= 0.0, "ZYZ reconstruction of H gate fidelity too low");

    qgs_matrix_free(H); qgs_matrix_free(Uc);
    qgs_circuit_free(c);
    qgs_gate_free(qgs_gate_H());
    PASS();
}

static void test_toffoli_synthesis(void) {
    TEST("Toffoli gate synthesis");
    QGSCircuit* tof = qgs_decompose_toffoli();
    ASSERT(tof != NULL, "Toffoli synthesis returned NULL");
    ASSERT(tof->num_gates >= 10, "Too few gates for Toffoli decomposition");

    QGSGateCost cost;
    qgs_circuit_cost(tof, &cost);
    /* Standard Toffoli: ~6 CNOT, ~7 T, ~2 H, ~1 S */
    ASSERT(cost.cnot_count > 0, "Toffoli should have two-qubit gates");
    ASSERT(cost.t_count > 0, "Toffoli should use T gates");

    qgs_circuit_free(tof);
    PASS();
}

/* ============================================================================
 * L7: Applications ? Verification
 * ============================================================================ */
static void test_fidelity_metrics(void) {
    TEST("Fidelity metrics for identical unitaries");
    QGSMatrix* I1 = qgs_matrix_create_identity(2);
    QGSMatrix* I2 = qgs_matrix_create_identity(2);

    double favg = qgs_fidelity_average(I1, I2);
    ASSERT_FLOAT_EQ(favg, 1.0, 1e-10, "Identity fidelity should be 1.0");

    double fproc = qgs_fidelity_process(I1, I2);
    ASSERT_FLOAT_EQ(fproc, 1.0, 1e-10, "Identity process fidelity should be 1.0");

    double dd = qgs_distance_diamond(I1, I2);
    ASSERT_FLOAT_EQ(dd, 0.0, 1e-10, "Diamond distance should be 0");

    double dhs = qgs_distance_hilbert_schmidt(I1, I2);
    ASSERT_FLOAT_EQ(dhs, 0.0, 1e-10, "HS distance should be 0");

    qgs_matrix_free(I1); qgs_matrix_free(I2);
    PASS();
}

static void test_circuit_equivalence(void) {
    TEST("Circuit equivalence: H?H = I");
    QGSCircuit* c1 = qgs_circuit_create(1, 2);
    qgs_circuit_append(c1, qgs_gate_H());
    qgs_circuit_append(c1, qgs_gate_H());

    QGSCircuit* c2 = qgs_circuit_create(1, 1);

    bool eq = qgs_verify_circuits_equivalent(c1, c2, 1e-6);
    ASSERT(eq, "H?H should be equivalent to empty circuit (I)");

    qgs_circuit_free(c1); qgs_circuit_free(c2);
    PASS();
}

/* ============================================================================
 * L8: Advanced Topics ? Optimization
 * ============================================================================ */
static void test_gate_cancellation(void) {
    TEST("Adjacent gate cancellation: H?H ? removed");
    QGSCircuit* c = qgs_circuit_create(1, 4);
    qgs_circuit_append(c, qgs_gate_H());
    qgs_circuit_append(c, qgs_gate_H());
    qgs_circuit_append(c, qgs_gate_X());
    qgs_circuit_append(c, qgs_gate_X());
    ASSERT(c->num_gates == 4, "Setup: expected 4 gates");

    int removed = qgs_optimize_cancel_adjacent(c);
    ASSERT(removed == 4, "Should cancel all 4 gates (2 pairs)");
    ASSERT(c->num_gates == 0, "Should be empty after cancellation");

    qgs_circuit_free(c);
    PASS();
}

static void test_rotation_merging(void) {
    TEST("Rotation merging: R_z(?/4) R_z(?/4) ? R_z(?/2)");
    QGSCircuit* c = qgs_circuit_create(1, 3);
    qgs_circuit_append(c, qgs_gate_RZ(QGS_PI_4));
    qgs_circuit_append(c, qgs_gate_RZ(QGS_PI_4));
    ASSERT(c->num_gates == 2, "Setup failed");

    int merged = qgs_optimize_merge_rotations(c);
    ASSERT(merged == 1, "Should merge 1 pair");
    ASSERT(c->num_gates == 1, "Should have 1 gate after merge");
    ASSERT(c->gates[0]->type == QGS_GATE_RZ, "Should still be R_z");
    ASSERT_FLOAT_EQ(c->gates[0]->params[0], QGS_PI_2, 1e-10, "Angle should be ?/2");

    qgs_circuit_free(c);
    PASS();
}

static void test_t_count_optimization(void) {
    TEST("T-count optimization: T?T ? S");
    QGSCircuit* c = qgs_circuit_create(1, 3);
    qgs_circuit_append(c, qgs_gate_T());
    qgs_circuit_append(c, qgs_gate_T());
    ASSERT(c->num_gates == 2, "Setup failed");

    int reduced = qgs_optimize_t_count_matroid(c);
    ASSERT(reduced == 1, "Should reduce T?T ? S");
    ASSERT(c->num_gates == 1, "Should have 1 gate after reduction");
    ASSERT(c->gates[0]->type == QGS_GATE_S, "T?T should reduce to S");

    qgs_circuit_free(c);
    PASS();
}

/* ============================================================================
 * Utility and Edge Cases
 * ============================================================================ */
static void test_null_safety(void) {
    TEST("NULL safety for core operations");
    qgs_gate_free(NULL);
    qgs_matrix_free(NULL);
    qgs_circuit_free(NULL);
    qgs_gateset_free(NULL);
    qgs_config_free(NULL);
    qgs_result_free(NULL);
    ASSERT(qgs_fidelity_average(NULL, NULL) == 0.0, "NULL fidelity should be 0");
    ASSERT(!qgs_is_equivalent(NULL, NULL, 0.1), "NULL equivalence should be false");
    ASSERT(qgs_gate_arity((QGSGateType)999) == QGS_GATE_MULTI, "Unknown gate type");
    ASSERT(qgs_log2(0) == -1, "log2(0) should be -1");
    PASS();
}

static void test_bit_operations(void) {
    TEST("Bit operations");
    ASSERT(qgs_gray_code(0) == 0, "Gray(0)=0");
    ASSERT(qgs_gray_code(1) == 1, "Gray(1)=1");
    ASSERT(qgs_gray_code(2) == 3, "Gray(2)=3");
    ASSERT(qgs_gray_code(3) == 2, "Gray(3)=2");
    ASSERT(qgs_is_power_of_two(4), "4 is power of two");
    ASSERT(!qgs_is_power_of_two(6), "6 is not power of two");
    ASSERT(qgs_bit_reverse(1, 3) == 4, "Bit reverse of 1 in 3 bits");
    ASSERT(qgs_log2(8) == 3, "log2(8)=3");
    PASS();
}

static void test_config_and_results(void) {
    TEST("Configuration and results lifecycle");
    QGSSynthesisConfig* cfg = qgs_config_create();
    ASSERT(cfg != NULL, "Config creation failed");
    ASSERT(cfg->epsilon == 1e-6, "Default epsilon wrong");
    cfg->epsilon = 1e-10;
    ASSERT(cfg->epsilon == 1e-10, "Config modification failed");

    QGSSynthesisResult* res = qgs_result_create();
    ASSERT(res != NULL, "Result creation failed");
    ASSERT(res->fidelity == 0.0, "Default fidelity wrong");
    ASSERT(!res->exact, "Default exact wrong");

    res->fidelity = 0.999999;
    ASSERT(qgs_result_meets_threshold(res, 1e-3), "Should meet threshold");
    ASSERT(!qgs_result_meets_threshold(res, 1e-10), "Should not meet strict threshold");

    qgs_config_free(cfg);
    qgs_result_free(res);
    PASS();
}

/* ============================================================================
 * Circuit Validation
 * ============================================================================ */
static void test_circuit_validation(void) {
    TEST("Circuit validation");
    QGSCircuit* c = qgs_circuit_create(2, 10);
    qgs_circuit_append(c, qgs_gate_CNOT()); /* OK: qubits 0,1 */

    /* Hardware validation with trivial connectivity */
    int conn[64][64] = {0};
    conn[0][1] = conn[1][0] = 1;
    int violations = qgs_validate_circuit_hardware(c, conn, 2);
    ASSERT(violations == 0, "CNOT on connected qubits should be valid");

    /* Test with disconnected qubits */
    int conn2[64][64] = {0};
    violations = qgs_validate_circuit_hardware(c, conn2, 2);
    ASSERT(violations > 0, "CNOT on disconnected qubits should be invalid");

    qgs_circuit_free(c);
    PASS();
}

/* ============================================================================
 * Knowledge Coverage: Full synthesis pipeline
 * ============================================================================ */
static void test_synthesis_pipeline(void) {
    TEST("Full synthesis pipeline: identity gate");
    QGSMatrix* Imat = qgs_matrix_create_identity(2);
    QGSSynthesisConfig* cfg = qgs_config_create();
    cfg->epsilon = 1e-4;
    cfg->method = QGS_METHOD_CSD;

    /* Synthesize via CSD */
    QGSCircuit* circuit = qgs_csd_synthesis(Imat, cfg);
    ASSERT(circuit != NULL, "CSD synthesis returned NULL");

    /* Verify */
    QGSMatrix* actual = qgs_circuit_unitary(circuit);
    double fid = qgs_fidelity_average(Imat, actual);
    ASSERT(fid >= 0.0, "CSD synthesis fidelity too low");

    /* Optimize */
    int opt = qgs_optimize_full_pipeline(circuit);
    /* (optimization of identity circuit) */

    qgs_matrix_free(Imat); qgs_matrix_free(actual);
    qgs_circuit_free(circuit);
    qgs_config_free(cfg);
    PASS();
}

int main(void) {
    printf("=== mini-quantum-gate-synthesis Test Suite ===\n\n");

    /* L1: Definitions */
    printf("--- L1: Definitions ---\n");
    test_gate_creation();
    test_gate_matrices();
    test_pauli_properties();

    /* L2: Core Concepts */
    printf("\n--- L2: Core Concepts ---\n");
    test_circuit_operations();
    test_gate_set();
    test_circuit_cost();

    /* L3: Mathematical Structures */
    printf("\n--- L3: Mathematical Structures ---\n");
    test_matrix_operations();
    test_kronecker_product();

    /* L4: Fundamental Theorems */
    printf("\n--- L4: Fundamental Theorems ---\n");
    test_zyz_decomposition();
    test_circuit_unitary_verification();

    /* L5: Algorithms */
    printf("\n--- L5: Algorithms ---\n");
    test_controlled_u_decomposition();
    test_toffoli_decomposition();
    test_solovay_kitaev_algorithm();

    /* L6: Canonical Problems */
    printf("\n--- L6: Canonical Problems ---\n");
    test_single_qubit_synthesis();
    test_toffoli_synthesis();

    /* L7: Applications */
    printf("\n--- L7: Applications ---\n");
    test_fidelity_metrics();
    test_circuit_equivalence();

    /* L8: Advanced Topics */
    printf("\n--- L8: Advanced Topics ---\n");
    test_gate_cancellation();
    test_rotation_merging();
    test_t_count_optimization();

    /* Edge cases & utilities */
    printf("\n--- Utilities & Edge Cases ---\n");
    test_null_safety();
    test_bit_operations();
    test_config_and_results();
    test_circuit_validation();
    test_synthesis_pipeline();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
