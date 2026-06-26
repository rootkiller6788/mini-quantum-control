#include "qfb_core.h"
#include <stdio.h>
#include <time.h>

int main(void) {
    int dims[] = {2, 4, 8, 16, 32};
    int n_repeats = 1000;
    printf("=== Matrix Multiplication Benchmark ===\n\n");
    printf("Dim\tTime (us)\n");
    printf("---\t---------\n");
    for (int di = 0; di < 5; di++) {
        int d = dims[di];
        qfb_matrix_t *a = qfb_matrix_alloc(d, d);
        qfb_matrix_t *b = qfb_matrix_alloc(d, d);
        qfb_matrix_t *c = qfb_matrix_alloc(d, d);
        qfb_matrix_set_identity(a);
        qfb_matrix_set_identity(b);
        clock_t start = clock();
        for (int r = 0; r < n_repeats; r++)
            qfb_matrix_mul(a, b, c);
        clock_t end = clock();
        double us = 1e6 * (double)(end - start) / CLOCKS_PER_SEC / n_repeats;
        printf("%d\t%.1f\n", d, us);
        qfb_matrix_free(a); qfb_matrix_free(b); qfb_matrix_free(c);
    }
    printf("\nBenchmark complete.\n");
    return 0;
}
