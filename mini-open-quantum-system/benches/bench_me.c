#include "oqs_core.h"
#include "oqs_master_equation.h"
#include "oqs_quantum_channel.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* Performance benchmark for master equation integration and channel operations.
 * Measures operations/sec for typical open quantum system workloads. */

int main(void) {
    clock_t start, end;
    int d = 2, N = 5000;

    /* Benchmark: Density matrix operations */
    start = clock();
    for (int i = 0; i < N; i++) {
        OQSDensityMatrix* dm = oqs_dm_create(d);
        oqs_dm_set_pure(dm, i % 2);
        double tr = oqs_dm_trace(dm);
        double p = oqs_dm_purity(dm);
        double S = oqs_dm_vn_entropy(dm);
        oqs_dm_free(dm);
        (void)tr; (void)p; (void)S;
    }
    end = clock();
    double dm_time = (double)(end - start) / CLOCKS_PER_SEC;
    printf("Benchmark: Density Matrix    | %d ops in %.4f s | %.0f ops/s\n",
           N, dm_time, N / dm_time);

    /* Benchmark: Operator operations */
    start = clock();
    for (int i = 0; i < N; i++) {
        OQSOperator *a = oqs_op_create(d), *b = oqs_op_create(d), *c = oqs_op_create(d);
        oqs_op_set_pauli(a, 1); oqs_op_set_pauli(b, 3);
        oqs_op_mul(c, a, b);
        oqs_op_free(a); oqs_op_free(b); oqs_op_free(c);
    }
    end = clock();
    double op_time = (double)(end - start) / CLOCKS_PER_SEC;
    printf("Benchmark: Operator Multiply  | %d ops in %.4f s | %.0f ops/s\n",
           N, op_time, N / op_time);

    /* Benchmark: Kraus channel application */
    start = clock();
    OQSKrausChannel* ch = oqs_channel_depolarizing(0.1);
    for (int i = 0; i < N; i++) {
        OQSDensityMatrix *in = oqs_dm_create(d), *out = oqs_dm_create(d);
        oqs_dm_set_pure(in, 0);
        oqs_kraus_apply(ch, in, out);
        oqs_dm_free(in); oqs_dm_free(out);
    }
    oqs_kraus_free(ch);
    end = clock();
    double ch_time = (double)(end - start) / CLOCKS_PER_SEC;
    printf("Benchmark: Kraus Channel      | %d ops in %.4f s | %.0f ops/s\n",
           N, ch_time, N / ch_time);

    /* Benchmark: Master equation step */
    OQSOperator* H = oqs_op_create(d);
    H->data[0] = 1.0; H->data[3] = -1.0;
    OQSMasterEqConfig* cfg = oqs_me_config_create_lindblad(1);
    cfg->H_sys = H;
    OQSOperator* Lop = oqs_op_create(d);
    Lop->data[2] = 1.0;
    oqs_me_add_lindblad(cfg, Lop, 0.1, false);

    start = clock();
    for (int i = 0; i < N/10; i++) {
        OQSDensityMatrix *in = oqs_dm_create(d), *out = oqs_dm_create(d);
        oqs_dm_set_pure(in, 1);
        oqs_me_step_rk4(in, cfg, 0.01, out);
        oqs_dm_free(in); oqs_dm_free(out);
    }
    end = clock();
    double me_time = (double)(end - start) / CLOCKS_PER_SEC;
    printf("Benchmark: ME RK4 Step       | %d ops in %.4f s | %.0f ops/s\n",
           N/10, me_time, (N/10) / me_time);

    oqs_op_free(H); oqs_op_free(Lop); oqs_me_config_free(cfg);
    printf("\nBenchmark complete.\n");
    return 0;
}

