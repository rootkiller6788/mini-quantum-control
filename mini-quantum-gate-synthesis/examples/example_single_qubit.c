#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_verify.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Example: Synthesize an arbitrary single-qubit gate into {R_z, R_y}
 * using ZYZ decomposition, then verify the result. */

int main(void) {
    printf("========================================\n");
    printf(" Single-Qubit Gate Synthesis via ZYZ\n");
    printf("========================================\n\n");

    /* Create a Hadamard gate as the target */
    QGSGate* h_target = qgs_gate_H();
    printf("Target gate: H\n");
    printf("Matrix:\n");
    qgs_matrix_print(h_target->matrix);

    /* Decompose via ZYZ */
    double alpha, beta, gamma, delta;
    qgs_decompose_ZYZ(h_target->matrix, &alpha, &beta, &gamma, &delta);

    printf("\nZYZ decomposition:\n");
    printf("  alpha = %.6f rad\n", alpha);
    printf("  beta  = %.6f rad (%.2f deg)\n", beta, beta * 180.0 / QGS_PI);
    printf("  gamma = %.6f rad (%.2f deg)\n", gamma, gamma * 180.0 / QGS_PI);
    printf("  delta = %.6f rad (%.2f deg)\n", delta, delta * 180.0 / QGS_PI);

    /* Build circuit from ZYZ parameters */
    QGSCircuit* circuit = qgs_build_ZYZ_circuit(beta, gamma, delta);
    printf("\nSynthesized circuit (%d gates):\n", circuit->num_gates);
    qgs_circuit_print(circuit);

    /* Compile and verify */
    QGSMatrix* actual = qgs_circuit_unitary(circuit);
    double fidelity = qgs_fidelity_average(h_target->matrix, actual);
    double error = 1.0 - fidelity;

    printf("\nVerification:\n");
    printf("  Average gate fidelity: %.10f\n", fidelity);
    printf("  Error: %.2e\n", error);

    if (fidelity > 0.999999) {
        printf("  Status: EXACT (up to floating point)\n");
    } else {
        printf("  Status: APPROXIMATE\n");
    }

    /* Also demonstrate some other common gates */
    printf("\n\n--- Other single-qubit gate decompositions ---\n");

    const char* names[] = {"X (NOT)", "S (Phase)", "T (pi/8)", "Rx(pi/3)"};
    QGSGate** gates = (QGSGate**)malloc(4 * sizeof(QGSGate*));
    gates[0] = qgs_gate_X();
    gates[1] = qgs_gate_S();
    gates[2] = qgs_gate_T();
    gates[3] = qgs_gate_RX(QGS_PI / 3.0);

    for (int i = 0; i < 4; i++) {
        qgs_decompose_ZYZ(gates[i]->matrix, &alpha, &beta, &gamma, &delta);
        printf("\n  %s: ZYZ params = (?=%.2f?, ?=%.2f?, ?=%.2f?)\n",
               names[i],
               beta * 180.0 / QGS_PI,
               gamma * 180.0 / QGS_PI,
               delta * 180.0 / QGS_PI);
        QGSCircuit* c = qgs_build_ZYZ_circuit(beta, gamma, delta);
        QGSMatrix* u = qgs_circuit_unitary(c);
        double f = qgs_fidelity_average(gates[i]->matrix, u);
        printf("    Fidelity: %.10f\n", f);
        qgs_matrix_free(u);
        qgs_circuit_free(c);
        qgs_gate_free(gates[i]);
    }
    free(gates);

    /* Cleanup */
    qgs_matrix_free(actual);
    qgs_circuit_free(circuit);
    qgs_gate_free(h_target);

    printf("\nDone.\n");
    return 0;
}
