#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <complex.h>
#include "qoc_core.h"
#include "qoc_dynamics.h"

#ifndef I
#define I _Complex_I
#endif

/*
 * bench_core.c -- Performance benchmarks for core operations.
 *
 * Measures throughput of matrix operations, evolution, and
 * gradient computation for typical quantum control workloads.
 */

static double bench_matrix_mul(int n, int trials) {
    QOCMatrix *A = qoc_matrix_create(n, n);
    QOCMatrix *B = qoc_matrix_create(n, n);
    QOCMatrix *C = qoc_matrix_create(n, n);
    for (int i = 0; i < n*n; i++) {
        A->data[i] = (double)rand()/RAND_MAX + I*(double)rand()/RAND_MAX;
        B->data[i] = (double)rand()/RAND_MAX + I*(double)rand()/RAND_MAX;
    }
    clock_t start = clock();
    for (int t = 0; t < trials; t++) qoc_matrix_mul(C, A, B);
    clock_t end = clock();
    double ms = 1000.0*(end-start)/CLOCKS_PER_SEC/trials;
    qoc_matrix_free(A); qoc_matrix_free(B); qoc_matrix_free(C);
    return ms;
}

static double bench_matrix_exp(int n, int trials) {
    QOCMatrix *A = qoc_matrix_create(n, n);
    QOCMatrix *R = qoc_matrix_create(n, n);
    for (int i = 0; i < n*n; i++)
        A->data[i] = 0.1*((double)rand()/RAND_MAX + I*(double)rand()/RAND_MAX);
    clock_t start = clock();
    for (int t = 0; t < trials; t++) qoc_matrix_exp(R, A);
    clock_t end = clock();
    double ms = 1000.0*(end-start)/CLOCKS_PER_SEC/trials;
    qoc_matrix_free(A); qoc_matrix_free(R);
    return ms;
}

int main(void) {
    printf("=== QOC Core Benchmarks ===\n\n");
    srand(42);

    printf("Matrix multiplication (d x d):\n");
    for (int d = 2; d <= 32; d *= 2) {
        int trials = (d <= 8) ? 1000 : 100;
        double ms = bench_matrix_mul(d, trials);
        printf("  d=%2d: %.4f ms/op\n", d, ms);
    }

    printf("\nMatrix exponential (d x d):\n");
    for (int d = 2; d <= 16; d *= 2) {
        int trials = (d <= 4) ? 500 : 50;
        double ms = bench_matrix_exp(d, trials);
        printf("  d=%2d: %.4f ms/op\n", d, ms);
    }

    printf("\n=== Benchmarks complete ===\n");
    return 0;
}