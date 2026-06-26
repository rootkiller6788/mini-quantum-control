#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: Five-Qubit Code [[5,1,3]]
 *
 * Demonstrates the smallest possible QEC code:
 *   1. Stabilizer construction (cyclic generators)
 *   2. Encoding of logical states via stabilizer projection
 *   3. Error correction for all 15 single-qubit Pauli errors
 *   4. Syndrome lookup table for efficient decoding
 *   5. Benchmarking decoder performance under depolarizing noise
 */

int main(void) {
    printf("Five-Qubit [[5,1,3]] Code Example\n");
    printf("===================================\n");
    printf("Smallest possible QEC code!\n\n");

    /* Step 1: Create the code */
    QECStabilizerGroup* S = qec_code_five_qubit_create();
    qec_code_five_qubit_print();
    printf("\n");

    /* Step 2: Encode logical states */
    QECQubitState logical0 = qec_qubit_zero();
    QECStateVector* encoded0 = qec_code_five_qubit_encode(&logical0);
    printf("Encoded |0⟩_L prepared (n=%d, dim=%d)\n\n",
           encoded0->n_qubits, encoded0->dim);

    /* Step 3: Verify encoding by checking stabilizers */
    QECSyndrome* syn0 = qec_syndrome_extract(encoded0, S);
    printf("Stabilizer syndrome for |0⟩_L: ");
    qec_syndrome_print(syn0);
    printf("(Should be all zeros: [0 0 0 0])\n\n");
    qec_syndrome_free(syn0);

    /* Step 4: Test all 15 single-qubit Pauli errors */
    printf("Testing all 15 single-qubit errors:\n");
    printf("--------------------------------------\n");

    QECPauli paulis[] = {QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z};
    const char* pauli_names[] = {"X", "Y", "Z"};
    int n_corrected = 0;
    int n_total = 0;

    for (int qubit = 0; qubit < 5; qubit++) {
        for (int p = 0; p < 3; p++) {
            n_total++;
            /* Inject error */
            QECStateVector* noisy = qec_state_create(5);
            for (int i = 0; i < noisy->dim; i++)
                noisy->amplitudes[i] = encoded0->amplitudes[i];

            QECPauliString* err = qec_pauli_string_create(5);
            err->ops[qubit] = paulis[p];
            qec_state_apply_pauli(noisy, err);
            qec_pauli_string_free(err);

            /* Decode */
            QECDecodeResult result = qec_code_five_qubit_decode(noisy);
            int corrected = result.recovery.success ? 1 : 0;
            n_corrected += corrected;

            printf("  Q%d %s: %s", qubit, pauli_names[p],
                   corrected ? "CORRECTED ✅" : "FAILED ❌");
            if (result.recovery.correction) {
                printf(" → ");
                qec_pauli_string_print(result.recovery.correction);
            }
            printf("\n");

            qec_state_free(noisy);
            if (result.recovery.correction)
                qec_pauli_string_free(result.recovery.correction);
            if (result.corrected_state)
                qec_state_free(result.corrected_state);
        }
    }

    printf("\nResult: %d/%d single-qubit errors corrected\n\n",
           n_corrected, n_total);

    /* Step 5: Test logical state preservation */
    printf("Logical state identity test:\n");
    printf("-----------------------------\n");

    /* Encode |+⟩ = (|0⟩+|1⟩)/√2 */
    QECQubitState logical_plus = qec_qubit_plus();
    QECStateVector* encoded_plus = qec_code_five_qubit_encode(&logical_plus);

    /* No error → syndrome should be zero */
    QECSyndrome* syn_plus = qec_code_five_qubit_syndrome(encoded_plus);
    int syn_zero = qec_syndrome_is_zero(syn_plus);
    printf("  |+⟩_L syndrome zero: %s\n", syn_zero ? "YES" : "NO");
    qec_syndrome_free(syn_plus);

    /* Step 6: Code distance check */
    int distance = qec_stabilizer_code_distance(S, NULL);
    printf("  Code distance: %d (expected 3)\n", distance);

    /* Step 7: Build and use lookup table decoder */
    printf("\nLookup Table Decoder:\n");
    printf("----------------------\n");
    QECLookupDecoder* dec = qec_lookup_decoder_create(S, 3);
    if (dec) {
        printf("  Table size: %d entries\n", dec->table_size);
        printf("  Code distance: %d\n", dec->code_distance);

        /* Test decoding of a known syndrome */
        QECPauliString* test_err = qec_pauli_string_create(5);
        test_err->ops[2] = QEC_PAULI_Y;
        QECSyndrome* test_syn = qec_syndrome_from_error(test_err, S);
        printf("  Syndrome for Y on qubit 2: ");
        qec_syndrome_print(test_syn);

        QECRecovery test_rec = qec_lookup_decoder_decode(dec, test_syn);
        printf("  Decoder recovery: ");
        if (test_rec.correction)
            qec_pauli_string_print(test_rec.correction);
        printf("  (success=%s)\n", test_rec.success ? "YES" : "NO");

        qec_pauli_string_free(test_err);
        qec_pauli_string_free(test_rec.correction);
        qec_syndrome_free(test_syn);
        qec_lookup_decoder_free(dec);
    }

    /* Step 8: Quantum bounds */
    printf("\nQuantum Bounds:\n");
    printf("---------------\n");
    double slack;
    if (qec_singleton_bound_satisfied(5, 1, 3, &slack)) {
        printf("  Singleton bound: n-k=%d, 2(d-1)=4, slack=%.1f\n",
               4, slack);
        printf("  [[5,1,3]] is optimal (bound is tight!)\n");
    }

    /* Cleanup */
    qec_state_free(encoded0);
    qec_state_free(encoded_plus);
    qec_stabilizer_group_free(S);

    printf("\nFive-qubit code example complete! ✅\n");
    return 0;
}
