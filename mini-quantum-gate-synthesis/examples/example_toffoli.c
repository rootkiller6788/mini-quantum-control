#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_optimize.h"
#include "qgs_verify.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Example: Decompose Toffoli gate into Clifford+T, optimize, verify. */

int main(void) {
    printf("========================================\n");
    printf(" Toffoli Gate ? Clifford+T Synthesis\n");
    printf("========================================\n\n");

    /* Target: Toffoli (CCNOT) gate */
    QGSGate* toffoli = qgs_gate_Toffoli();
    printf("Target: Toffoli (CCNOT) gate on 3 qubits\n");

    /* Decompose into Clifford+T */
    QGSCircuit* circuit = qgs_decompose_toffoli();
    printf("\nBefore optimization:\n");
    printf("  Gates: %d\n", circuit->num_gates);
    QGSGateCost pre_cost;
    qgs_circuit_cost(circuit, &pre_cost);
    printf("  T-count: %d, CNOT-count: %d\n", pre_cost.t_count, pre_cost.cnot_count);

    /* Optimize */
    printf("\nRunning optimization pipeline...\n");
    QGSGateCost before, after;
    qgs_optimize_for_cost(circuit, QGS_COST_COMPOSITE, &before, &after);

    printf("\nAfter optimization:\n");
    printf("  Gates: %d\n", circuit->num_gates);
    QGSGateCost post_cost;
    qgs_circuit_cost(circuit, &post_cost);
    printf("  T-count: %d, CNOT-count: %d\n", post_cost.t_count, post_cost.cnot_count);
    printf("  Depth: %d, Composite cost: %.1f\n", post_cost.circuit_depth, post_cost.composite_cost);

    /* Verify */
    QGSMatrix* actual = qgs_circuit_unitary(circuit);
    double fidelity = qgs_fidelity_average(toffoli->matrix, actual);
    double diamond = qgs_verify_diamond_norm(toffoli->matrix, actual);
    double hs_dist = qgs_verify_hs_distance(toffoli->matrix, actual);

    printf("\nVerification:\n");
    printf("  Average fidelity: %.10f\n", fidelity);
    printf("  Diamond norm:     %.2e\n", diamond);
    printf("  HS distance:      %.2e\n", hs_dist);

    if (fidelity > 0.99999) printf("  Status: ? CORRECT\n");
    else printf("  Status: ? DEGRADED\n");

    /* Print final circuit */
    printf("\nFinal circuit:\n");
    qgs_circuit_print(circuit);

    /* Clean up */
    qgs_matrix_free(actual);
    qgs_circuit_free(circuit);
    qgs_gate_free(toffoli);
    printf("\nDone.\n");
    return 0;
}
