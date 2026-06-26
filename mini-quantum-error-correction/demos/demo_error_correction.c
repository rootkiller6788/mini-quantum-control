#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"
#include "qec_syndrome.h"
#include "qec_fault_tolerant.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/*
 * Demo: Quantum Error Correction Visualization
 *
 * Interactive demonstration of quantum error correction across
 * multiple codes. Shows the effectiveness of QEC at protecting
 * quantum information against noise.
 *
 * Compares: Unprotected qubit vs 3-qubit code vs Shor code vs Steane code
 * under depolarizing noise at various error rates.
 */

static void run_code_benchmark(QECCodeFamily family, const char* name,
                                 double p_phys, int n_trials) {
    int successes = 0;
    int logical_errors = 0;
    double total_fidelity = 0.0;

    for (int trial = 0; trial < n_trials; trial++) {
        QECQubitState q0 = qec_qubit_zero();
        QECStateVector* enc = qec_code_encode(family, &q0);
        if (!enc) continue;

        /* Apply depolarizing noise */
        QECErrorChannel ch;
        qec_channel_depolarizing(&ch, p_phys);
        qec_apply_pauli_channel(enc, &ch);

        /* Decode */
        QECDecodeResult result = qec_code_decode(family, enc);

        if (result.recovery.success) successes++;
        if (result.logical_error) logical_errors++;

        if (result.corrected_state) {
            QECStateVector* ideal = qec_code_encode(family, &q0);
            if (ideal) {
                total_fidelity += qec_state_fidelity(result.corrected_state, ideal);
                qec_state_free(ideal);
            }
            qec_state_free(result.corrected_state);
        }
        if (result.recovery.correction)
            qec_pauli_string_free(result.recovery.correction);
        qec_state_free(enc);
    }

    double avg_fid = n_trials > 0 ? total_fidelity / n_trials : 0.0;
    double logical_rate = n_trials > 0 ? (double)logical_errors / n_trials : 0.0;

    printf("%-20s | p=%-8.4f | success=%-3d/%-3d | log_err=%-6.4f | fid=%-8.6f\n",
           name, p_phys, successes, n_trials, logical_rate, avg_fid);
}

int main(void) {
    srand((unsigned)time(NULL));
    printf("Quantum Error Correction — Performance Demo\n");
    printf("============================================\n\n");

    int n_trials = 100;

    printf("Code                 | Physical Error | Success    | LogErr Rate | Fidelity  \n");
    printf("---------------------|----------------|------------|------------|-----------\n");

    /* Test at various error rates */
    double error_rates[] = {0.001, 0.01, 0.05};
    QECCodeFamily codes[] = {QEC_CODE_REPETITION, QEC_CODE_PHASE_FLIP,
                              QEC_CODE_SHOR, QEC_CODE_STEANE,
                              QEC_CODE_FIVE_QUBIT};
    const char* code_names[] = {"3-Qubit Repetition", "3-Qubit Phase Flip",
                                 "Shor [[9,1,3]]", "Steane [[7,1,3]]",
                                 "Five-Qubit [[5,1,3]]"};

    for (int er = 0; er < 3; er++) {
        double p = error_rates[er];
        for (int c = 0; c < 5; c++) {
            run_code_benchmark(codes[c], code_names[c], p, n_trials);
        }
        printf("---------------------|----------------|------------|------------|-----------\n");
    }

    /* Show unprotected qubit comparison */
    printf("\nUnprotected qubit (for reference):\n");
    for (int er = 0; er < 3; er++) {
        double p = error_rates[er];
        double p_survive = 1.0 - p;
        printf("  p=%.4f → survival probability: %.6f\n", p, p_survive);
    }

    /* Threshold Theorem comparison */
    printf("\nThreshold Theorem Analysis:\n");
    printf("----------------------------\n");
    QECThresholdAnalysis ta_surf = qec_threshold_analyze(
        QEC_CODE_SURFACE, QEC_ERR_DEPOL, 4, 1e-5);
    printf("  Surface code threshold:      %f\n", ta_surf.threshold);

    QECThresholdAnalysis ta_steane = qec_threshold_analyze(
        QEC_CODE_STEANE, QEC_ERR_DEPOL, 4, 1e-5);
    printf("  Steane code threshold:       %f\n", ta_steane.threshold);

    printf("\nConcatenation effectiveness:\n");
    for (int L = 1; L <= 4; L++) {
        double p_log = qec_concat_logical_error_rate(L, 1e-5, 1e-4);
        printf("  L=%d → logical error rate: %e\n", L, p_log);
    }

    printf("\nDemo complete! ✅\n");
    return 0;
}
