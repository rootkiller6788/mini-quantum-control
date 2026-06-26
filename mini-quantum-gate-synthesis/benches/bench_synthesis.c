#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_optimize.h"
#include <math.h>
#include <stdio.h>
#include <time.h>

#define BENCH_ITERATIONS 1000

int main(void) {
    clock_t start, end;
    printf("=== Performance Benchmarks ===\n\n");

    /* Benchmark: Gate creation */
    start = clock();
    for (int i = 0; i < BENCH_ITERATIONS; i++) {
        QGSGate* g = qgs_gate_H(); qgs_gate_free(g);
        g = qgs_gate_T(); qgs_gate_free(g);
        g = qgs_gate_CNOT(); qgs_gate_free(g);
    }
    end = clock();
    printf("Gate creation (3 types ? %d): %.3f ms\n", BENCH_ITERATIONS,
           1000.0 * (end - start) / CLOCKS_PER_SEC);

    /* Benchmark: Circuit building */
    start = clock();
    for (int i = 0; i < BENCH_ITERATIONS / 10; i++) {
        QGSCircuit* c = qgs_circuit_create(2, 50);
        for (int j = 0; j < 50; j++) {
            if (j % 3 == 0) qgs_circuit_append(c, qgs_gate_H());
            else if (j % 3 == 1) qgs_circuit_append(c, qgs_gate_T());
            else qgs_circuit_append(c, qgs_gate_CNOT());
        }
        qgs_circuit_free(c);
    }
    end = clock();
    printf("Circuit building (50 gates ? %d): %.3f ms\n", BENCH_ITERATIONS / 10,
           1000.0 * (end - start) / CLOCKS_PER_SEC);

    /* Benchmark: Matrix operations */
    QGSMatrix *I2 = qgs_matrix_create_identity(2), *I4 = qgs_matrix_create_identity(4);
    QGSMatrix *result = qgs_matrix_create(4);
    start = clock();
    for (int i = 0; i < BENCH_ITERATIONS * 10; i++)
        qgs_matrix_kron(result, I2, I2);
    end = clock();
    printf("Kronecker product (4?4, ?%dk): %.3f ms\n", BENCH_ITERATIONS * 10 / 1000,
           1000.0 * (end - start) / CLOCKS_PER_SEC);

    /* Benchmark: ZYZ decomposition */
    QGSMatrix* H = qgs_gate_H()->matrix;
    start = clock();
    double a,b,g,d;
    for (int i = 0; i < BENCH_ITERATIONS * 100; i++)
        qgs_decompose_ZYZ(H, &a, &b, &g, &d);
    end = clock();
    printf("ZYZ decomposition (?%dk): %.3f ms\n", BENCH_ITERATIONS * 100 / 1000,
           1000.0 * (end - start) / CLOCKS_PER_SEC);

    /* Benchmark: Circuit optimization */
    start = clock();
    for (int i = 0; i < BENCH_ITERATIONS / 10; i++) {
        QGSCircuit* c = qgs_circuit_create(1, 20);
        for (int j = 0; j < 10; j++) { qgs_circuit_append(c, qgs_gate_H()); qgs_circuit_append(c, qgs_gate_H()); }
        qgs_optimize_cancel_adjacent(c);
        qgs_circuit_free(c);
    }
    end = clock();
    printf("Gate cancellation (20 gates ? %d): %.3f ms\n", BENCH_ITERATIONS / 10,
           1000.0 * (end - start) / CLOCKS_PER_SEC);

    qgs_matrix_free(I2); qgs_matrix_free(I4); qgs_matrix_free(result);
    qgs_matrix_free(H); qgs_gate_free(qgs_gate_H());
    printf("\nDone.\n"); return 0;
}
