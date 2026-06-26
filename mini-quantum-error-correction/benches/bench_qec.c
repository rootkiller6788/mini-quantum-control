#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/*
 * Benchmark: Quantum Error Correction Performance
 *
 * Measures:
 *   1. Encoding throughput (logical qubits/sec)
 *   2. Syndrome extraction latency
 *   3. Decoding speed (lookup table vs BP vs ML)
 *   4. Stabilizer simulation (tableau) performance
 *   5. Memory usage of each code
 */

static double wall_time(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void) {
    printf("QEC Performance Benchmarks\n");
    printf("===========================\n\n");

    /* Benchmark 1: Encoding */
    printf("1. Encoding Throughput:\n");
    QECQubitState q0 = qec_qubit_zero();
    int n_encode = 1000;

    /* Repetition code */
    double t0 = wall_time();
    for (int i = 0; i < n_encode; i++) {
        QECStateVector* sv = qec_code_repetition_encode(&q0);
        qec_state_free(sv);
    }
    double t1 = wall_time();
    printf("  3-qubit repetition: %d encodings in %.4f sec (%.1f/sec)\n",
           n_encode, t1 - t0, n_encode / (t1 - t0 + 1e-9));

    /* Steane code */
    t0 = wall_time();
    for (int i = 0; i < n_encode / 10; i++) {
        QECStateVector* sv = qec_code_steane_encode(&q0);
        qec_state_free(sv);
    }
    t1 = wall_time();
    printf("  Steane [[7,1,3]]:   %d encodings in %.4f sec (%.1f/sec)\n",
           n_encode / 10, t1 - t0, (n_encode / 10) / (t1 - t0 + 1e-9));

    /* Shor code */
    t0 = wall_time();
    for (int i = 0; i < n_encode / 10; i++) {
        QECStateVector* sv = qec_code_shor_encode(&q0);
        qec_state_free(sv);
    }
    t1 = wall_time();
    printf("  Shor [[9,1,3]]:     %d encodings in %.4f sec (%.1f/sec)\n",
           n_encode / 10, t1 - t0, (n_encode / 10) / (t1 - t0 + 1e-9));
    printf("\n");

    /* Benchmark 2: Syndrome extraction */
    printf("2. Syndrome Extraction:\n");
    QECStateVector* steane_enc = qec_code_steane_encode(&q0);
    QECStabilizerGroup* steane_S = qec_code_steane_create();
    int n_syn = 500;

    t0 = wall_time();
    for (int i = 0; i < n_syn; i++) {
        QECSyndrome* syn = qec_syndrome_extract(steane_enc, steane_S);
        qec_syndrome_free(syn);
    }
    t1 = wall_time();
    printf("  Steane syndrome:    %d extractions in %.4f sec (%.1f/sec)\n",
           n_syn, t1 - t0, n_syn / (t1 - t0 + 1e-9));

    qec_stabilizer_group_free(steane_S);
    qec_state_free(steane_enc);
    printf("\n");

    /* Benchmark 3: Lookup decoder construction */
    printf("3. Lookup Decoder Construction:\n");
    QECStabilizerGroup* S5 = qec_code_five_qubit_create();

    t0 = wall_time();
    QECLookupDecoder* dec5 = qec_lookup_decoder_create(S5, 3);
    t1 = wall_time();
    printf("  5-qubit code:       table_size=%d, construction=%.4f sec\n",
           dec5 ? dec5->table_size : 0, t1 - t0);

    QECStabilizerGroup* S3 = qec_code_repetition_create();
    t0 = wall_time();
    QECLookupDecoder* dec3 = qec_lookup_decoder_create(S3, 3);
    t1 = wall_time();
    printf("  3-qubit code:       table_size=%d, construction=%.4f sec\n",
           dec3 ? dec3->table_size : 0, t1 - t0);

    if (dec5) qec_lookup_decoder_free(dec5);
    if (dec3) qec_lookup_decoder_free(dec3);
    qec_stabilizer_group_free(S5);
    qec_stabilizer_group_free(S3);
    printf("\n");

    /* Benchmark 4: Tableau operations */
    printf("4. Tableau (Gottesman-Knill) Simulation:\n");
    int n_tableau = 5000;
    t0 = wall_time();
    for (int i = 0; i < n_tableau; i++) {
        QECTableau* tab = qec_tableau_create(5);
        qec_tableau_h(tab, 0);
        qec_tableau_cnot(tab, 0, 1);
        qec_tableau_s(tab, 2);
        qec_tableau_free(tab);
    }
    t1 = wall_time();
    printf("  5-qubit tableau ops: %d circuits in %.4f sec (%.1f kHz)\n",
           n_tableau, t1 - t0, n_tableau / (t1 - t0 + 1e-9) / 1000.0);
    printf("\n");

    /* Benchmark 5: Error correction throughput */
    printf("5. Full Error Correction Cycle:\n");
    int n_cycle = 200;

    /* Repetition code */
    t0 = wall_time();
    for (int i = 0; i < n_cycle; i++) {
        QECStateVector* sv = qec_code_repetition_encode(&q0);
        QECPauliString* err = qec_pauli_string_create(3);
        err->ops[rand() % 3] = QEC_PAULI_X;
        qec_state_apply_pauli(sv, err);
        QECDecodeResult res = qec_code_repetition_decode(sv);
        qec_pauli_string_free(err);
        qec_state_free(sv);
        if (res.recovery.correction)
            qec_pauli_string_free(res.recovery.correction);
        if (res.corrected_state)
            qec_state_free(res.corrected_state);
    }
    t1 = wall_time();
    printf("  3-qubit full cycle:  %d cycles in %.4f sec (%.1f/sec)\n",
           n_cycle, t1 - t0, n_cycle / (t1 - t0 + 1e-9));

    /* Five-qubit code */
    t0 = wall_time();
    for (int i = 0; i < n_cycle / 4; i++) {
        QECStateVector* sv = qec_code_five_qubit_encode(&q0);
        QECPauliString* err = qec_pauli_string_create(5);
        err->ops[rand() % 5] = (QECPauli)(1 + rand() % 3);
        qec_state_apply_pauli(sv, err);
        QECDecodeResult res = qec_code_five_qubit_decode(sv);
        qec_pauli_string_free(err);
        qec_state_free(sv);
        if (res.recovery.correction)
            qec_pauli_string_free(res.recovery.correction);
        if (res.corrected_state)
            qec_state_free(res.corrected_state);
    }
    t1 = wall_time();
    printf("  5-qubit full cycle:  %d cycles in %.4f sec (%.1f/sec)\n",
           n_cycle / 4, t1 - t0, (n_cycle / 4) / (t1 - t0 + 1e-9));
    printf("\n");

    printf("Benchmark complete! ✅\n");
    return 0;
}
