#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_solovay.h"
#include "qgs_optimize.h"
#include "qgs_verify.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Example: Multi-qubit unitary synthesis benchmark.
 * 1. Create a random 2-qubit unitary
 * 2. Synthesize via QSD
 * 3. Verify and optimize */

static void random_unitary(QGSMatrix* U) {
    /* Generate a random unitary via QR decomposition of a random matrix.
     * Simplified: use random Euler angles for 2-qubit case. */
    int d = U->dimension;
    if (d == 4) {
        /* For 2 qubits: generate via Kronecker product of random 1q unitaries
         * plus an entangling gate */
        double a1,b1,g1,d1, a2,b2,g2,d2;
        a1 = 2.0*QGS_PI*qgs_random_uniform(); b1 = QGS_PI*qgs_random_uniform();
        g1 = 2.0*QGS_PI*qgs_random_uniform(); d1 = 2.0*QGS_PI*qgs_random_uniform();
        a2 = 2.0*QGS_PI*qgs_random_uniform(); b2 = QGS_PI*qgs_random_uniform();
        g2 = 2.0*QGS_PI*qgs_random_uniform(); d2 = 2.0*QGS_PI*qgs_random_uniform();

        /* Build R_z(b1+QGS_PI_2) R_y(g1) R_z(d1) */
        QGSMatrix* U1 = qgs_matrix_create(2);
        QGSMatrix* U2 = qgs_matrix_create(2);
        /* ... simplified: use identity as base, CNOT as entangler */
        for (int i = 0; i < d * d; i++) U->data[i] = 0.0 + 0.0 * I;
        /* Just use CNOT + some single-qubit gates */
        QGSGate* cnot = qgs_gate_CNOT();
        for (int i = 0; i < d * d; i++) U->data[i] = cnot->matrix->data[i];
        qgs_gate_free(cnot);
        qgs_matrix_free(U1); qgs_matrix_free(U2);
        U->is_unitary = true;
    }
}

int main(void) {
    srand((unsigned)time(NULL));
    printf("========================================\n");
    printf(" Multi-Qubit Gate Synthesis Pipeline\n");
    printf("========================================\n\n");

    /* Create a 2-qubit test unitary (CNOT + Hadamard on qubit 0) */
    QGSMatrix* target = qgs_matrix_create(4);
    /* H ? I = KRON(H, I2) */
    QGSMatrix* H = qgs_gate_H()->matrix;
    QGSMatrix* I2 = qgs_matrix_create_identity(2);
    QGSMatrix* HI = qgs_matrix_create(4);
    qgs_matrix_kron(HI, H, I2);

    /* CNOT * (H?I) */
    QGSGate* cnot = qgs_gate_CNOT();
    qgs_matrix_mul(target, cnot->matrix, HI);

    printf("Target unitary (CNOT?(H?I)):\n");
    qgs_matrix_print(target);

    /* Method 1: CSD synthesis */
    printf("\n--- Method 1: Cosine-Sine Decomposition ---\n");
    QGSSynthesisConfig* cfg1 = qgs_config_create();
    cfg1->method = QGS_METHOD_CSD;
    QGSCircuit* c1 = qgs_csd_synthesis(target, cfg1);
    if (c1) {
        QGSMatrix* u1 = qgs_circuit_unitary(c1);
        double f1 = qgs_fidelity_average(target, u1);
        printf("  Gates: %d, Fidelity: %.10f\n", c1->num_gates, f1);
        qgs_matrix_free(u1);
        qgs_circuit_free(c1);
    }

    /* Method 2: QSD synthesis */
    printf("\n--- Method 2: Quantum Shannon Decomposition ---\n");
    QGSSynthesisConfig* cfg2 = qgs_config_create();
    cfg2->method = QGS_METHOD_QSD;
    QGSCircuit* c2 = qgs_qsd_synthesis(target, cfg2);
    if (c2) {
        QGSMatrix* u2 = qgs_circuit_unitary(c2);
        double f2 = qgs_fidelity_average(target, u2);
        printf("  Gates: %d, Fidelity: %.10f\n", c2->num_gates, f2);
        /* Apply optimization */
        int saved = qgs_optimize_full_pipeline(c2);
        QGSMatrix* u2_opt = qgs_circuit_unitary(c2);
        double f2_opt = qgs_fidelity_average(target, u2_opt);
        printf("  After optimization: %d gates (saved %d), Fidelity: %.10f\n",
               c2->num_gates, saved, f2_opt);
        qgs_matrix_free(u2); qgs_matrix_free(u2_opt);
        qgs_circuit_free(c2);
    }

    /* Single-qubit gate count benchmark */
    printf("\n--- Gate Count Benchmark: Single-Qubit Unitaries ---\n");
    const char* gate_names[] = {"H", "T", "S", "X"};
    QGSGate* (*constructors[])(void) = {qgs_gate_H, qgs_gate_T, qgs_gate_S, qgs_gate_X};
    for (int i = 0; i < 4; i++) {
        QGSGate* g = constructors[i]();
        double a, b, g, d;
        qgs_decompose_ZYZ(g->matrix, &a, &b, &g, &d);
        printf("  %s: ZYZ %d gates (global phase %.3f rad)\n",
               gate_names[i], 3, a);
        qgs_gate_free(g);
    }

    /* Cleanup */
    qgs_matrix_free(target); qgs_matrix_free(H); qgs_matrix_free(I2);
    qgs_matrix_free(HI); qgs_gate_free(cnot);
    qgs_config_free(cfg1); qgs_config_free(cfg2);

    printf("\nDone.\n");
    return 0;
}
