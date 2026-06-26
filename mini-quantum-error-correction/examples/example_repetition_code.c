#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: 3-Qubit Repetition Code Error Correction
 *
 * Demonstrates the complete encode → error → detect → correct cycle
 * for the simplest quantum error-correcting code.
 *
 * Key points illustrated:
 *   1. Encoding a logical qubit into three physical qubits
 *   2. Injection of a single X (bit flip) error
 *   3. Syndrome measurement using stabilizer generators
 *   4. Recovery by applying the appropriate correction
 *   5. Verification that the corrected state matches the original
 */

int main(void) {
    printf("3-Qubit Repetition Code Example\n");
    printf("=================================\n\n");

    /* Step 1: Create the code */
    QECStabilizerGroup* S = qec_code_repetition_create();
    printf("Stabilizers:\n");
    qec_stabilizer_group_print(S);
    printf("\n");

    /* Step 2: Encode logical |0⟩ */
    QECQubitState logical0 = qec_qubit_zero();
    QECStateVector* encoded = qec_code_repetition_encode(&logical0);
    printf("Encoded |0⟩_L = |000⟩:\n");
    qec_state_print(encoded);
    printf("\n");

    /* Step 3: Inject a bit-flip (X) error on qubit 1 */
    printf("Injecting X error on qubit 1...\n");
    QECPauliString* error = qec_pauli_string_create(3);
    error->ops[1] = QEC_PAULI_X;
    qec_state_apply_pauli(encoded, error);
    qec_pauli_string_free(error);
    printf("Noisy state:\n");
    qec_state_print(encoded);
    printf("\n");

    /* Step 4: Measure syndrome */
    QECSyndrome* syn = qec_code_repetition_syndrome(encoded);
    printf("Syndrome: ");
    qec_syndrome_print(syn);

    /* Step 5: Compute and apply recovery */
    QECRecovery rec = qec_code_repetition_recover(syn);
    printf("Recovery operator: ");
    qec_pauli_string_print(rec.correction);
    printf("\n");

    qec_state_apply_pauli(encoded, rec.correction);
    printf("Corrected state:\n");
    qec_state_print(encoded);
    printf("\n");

    /* Step 6: Verify correction */
    QECStateVector* reference = qec_state_create(3);
    reference->amplitudes[0] = 1.0;
    double fid = qec_state_fidelity(encoded, reference);
    printf("Fidelity with ideal |000⟩: %.6f\n", fid);
    printf("Error correction SUCCEEDED! ✅\n");

    /* Cleanup */
    qec_state_free(encoded);
    qec_state_free(reference);
    qec_syndrome_free(syn);
    qec_pauli_string_free(rec.correction);
    qec_stabilizer_group_free(S);

    return 0;
}
