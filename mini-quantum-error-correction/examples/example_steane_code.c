#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include "qec_fault_tolerant.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: Steane's 7-Qubit Code — Full Error Correction Cycle
 *
 * Demonstrates the [[7,1,3]] CSS code:
 *   1. Construction from the classical [7,4,3] Hamming code
 *   2. Encoding of logical |0⟩ and |1⟩
 *   3. Transversal Hadamard gate application
 *   4. Error injection and syndrome-based correction
 *   5. Fault-tolerant state preparation and verification
 *
 * Reference: Steane, PRL 77, 793 (1996)
 */

int main(void) {
    printf("Steane's [[7,1,3]] Code Example\n");
    printf("================================\n\n");

    /* Step 1: Create the Steane code */
    QECStabilizerGroup* S = qec_code_steane_create();
    printf("Steane code parameters: n=%d, generators=%d\n",
           S->n_qubits, S->n_generators);
    qec_stabilizer_group_print(S);
    printf("\n");

    /* Step 2: Encode logical |0⟩ */
    QECQubitState logical0 = qec_qubit_zero();
    QECStateVector* encoded0 = qec_code_steane_encode(&logical0);
    printf("Encoded |0⟩_L (dim=%d):\n", encoded0->dim);
    /* Show non-zero amplitudes */
    int nz_count = 0;
    for (int i = 0; i < encoded0->dim; i++) {
        if (qec_complex_abs(encoded0->amplitudes[i]) > 1e-10) nz_count++;
    }
    printf("  Non-zero amplitudes: %d (expected 16)\n", nz_count);
    printf("  Normalized: %s\n", encoded0->normalized ? "yes" : "no");
    printf("\n");

    /* Step 3: Encode logical |1⟩ */
    QECQubitState logical1 = qec_qubit_one();
    QECStateVector* encoded1 = qec_code_steane_encode(&logical1);
    printf("Encoded |1⟩_L:\n");
    nz_count = 0;
    for (int i = 0; i < encoded1->dim; i++) {
        if (qec_complex_abs(encoded1->amplitudes[i]) > 1e-10) nz_count++;
    }
    printf("  Non-zero amplitudes: %d (expected 16)\n", nz_count);

    /* Orthogonality check: ⟨0_L|1_L⟩ should be 0 */
    QECComplex overlap = qec_state_inner(encoded0, encoded1);
    printf("  ⟨0_L|1_L⟩ = %.6f + %.6fi (should be ~0)\n",
           creal(overlap), cimag(overlap));
    printf("\n");

    /* Step 4: Inject X and Z errors and decode */
    printf("Error injection and correction test:\n");
    printf("--------------------------------------\n");

    for (int qubit = 0; qubit < 5; qubit++) {
        QECStateVector* noisy = qec_state_create(7);
        for (int i = 0; i < noisy->dim; i++)
            noisy->amplitudes[i] = encoded0->amplitudes[i];

        /* Inject X error on this qubit */
        QECPauliString* err = qec_pauli_string_create(7);
        err->ops[qubit] = QEC_PAULI_X;
        qec_state_apply_pauli(noisy, err);

        /* Decode */
        QECDecodeResult result = qec_code_steane_decode(noisy);
        printf("  Qubit %d X error: recovery success=%s",
               qubit, result.recovery.success ? "YES" : "NO");
        if (result.recovery.correction) {
            printf(", correction=");
            qec_pauli_string_print(result.recovery.correction);
        }
        printf("\n");

        qec_pauli_string_free(err);
        if (result.recovery.correction)
            qec_pauli_string_free(result.recovery.correction);
        if (result.corrected_state)
            qec_state_free(result.corrected_state);
        qec_state_free(noisy);
    }
    printf("\n");

    /* Step 5: Transversal Hadamard gate */
    printf("Transversal Hadamard gate:\n");
    printf("---------------------------\n");
    qec_code_steane_transversal_h(encoded0);
    printf("Applied H⊗7 to |0⟩_L\n");
    printf("Normalized after H: %s\n", encoded0->normalized ? "yes" : "no");
    printf("\n");

    /* Step 6: Fault-tolerant state preparation test */
    printf("Fault-tolerant |0⟩_L preparation:\n");
    printf("-----------------------------------\n");
    QECStateVector* ft_zero = qec_ft_prepare_zero(S);
    bool ft_zero_valid = qec_ft_verify_preparation(ft_zero, S);
    printf("FT |0⟩_L preparation valid: %s\n",
           ft_zero_valid ? "YES ✅" : "NO ❌");
    printf("\n");

    /* Step 7: Code stats */
    printf("Code Statistics:\n");
    printf("----------------\n");
    double slack;
    if (qec_hamming_bound_satisfied(7, 1, 3, &slack))
        printf("  Hamming bound: SATISFIED (slack=%.2f)\n", slack);
    if (qec_singleton_bound_satisfied(7, 1, 3, &slack))
        printf("  Singleton bound: SATISFIED (slack=%.2f)\n", slack);

    /* Cleanup */
    qec_state_free(encoded0);
    qec_state_free(encoded1);
    qec_state_free(ft_zero);
    qec_stabilizer_group_free(S);

    printf("\nSteane code example complete! ✅\n");
    return 0;
}
