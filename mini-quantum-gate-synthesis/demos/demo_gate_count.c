#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_optimize.h"
#include <math.h>
#include <stdio.h>
#include <time.h>
int main(void) {
    srand((unsigned)time(NULL));
    printf("=== Gate Count Demo: Standard Gate Decompositions ===\n\n");
    printf("%-20s %8s %8s %8s %8s\n", "Gate", "Gates", "T-count", "CNOT", "Depth");
    printf("%-20s %8s %8s %8s %8s\n", "--------------------", "--------", "--------", "--------", "--------");

    /* Single-qubit gates */
    QGSGate* single_gates[] = {qgs_gate_H(), qgs_gate_T(), qgs_gate_S(), qgs_gate_X(), qgs_gate_RX(0.5)};
    const char* s_names[] = {"H", "T", "S", "X", "Rx(0.5)"};
    for (int i = 0; i < 5; i++) {
        double a,b,g,d; qgs_decompose_ZYZ(single_gates[i]->matrix,&a,&b,&g,&d);
        QGSCircuit* c=qgs_build_ZYZ_circuit(b,g,d);
        QGSGateCost cost; qgs_circuit_cost(c,&cost);
        printf("%-20s %8d %8d %8d %8d\n", s_names[i], cost.gate_count, cost.t_count, cost.cnot_count, cost.circuit_depth);
        qgs_circuit_free(c); qgs_gate_free(single_gates[i]);
    }

    /* Two-qubit gates */
    printf("\n--- Two-Qubit Gates ---\n");
    QGSGate* cnot = qgs_gate_CNOT();
    QGSGateCost cost; QGSCircuit* c0=qgs_circuit_create(2,1); qgs_circuit_append(c0,cnot);
    qgs_circuit_cost(c0,&cost); printf("%-20s %8d %8d %8d %8d\n","CNOT",cost.gate_count,cost.t_count,cost.cnot_count,cost.circuit_depth);
    qgs_circuit_free(c0); qgs_gate_free(cnot);

    /* Toffoli */
    printf("\n--- Three-Qubit Gates ---\n");
    QGSCircuit* tof = qgs_decompose_toffoli();
    QGSGateCost tof_cost; qgs_circuit_cost(tof,&tof_cost);
    printf("%-20s %8d %8d %8d %8d\n","Toffoli?{H,T,CNOT}",tof_cost.gate_count,tof_cost.t_count,tof_cost.cnot_count,tof_cost.circuit_depth);
    /* Optimize */
    int saved = qgs_optimize_full_pipeline(tof);
    qgs_circuit_cost(tof,&tof_cost);
    printf("%-20s %8d %8d %8d %8d (saved %d)\n","Toffoli optimized",tof_cost.gate_count,tof_cost.t_count,tof_cost.cnot_count,tof_cost.circuit_depth,saved);
    qgs_circuit_free(tof);

    printf("\nDone.\n"); return 0;
}
