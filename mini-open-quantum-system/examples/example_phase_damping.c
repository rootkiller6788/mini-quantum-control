#include "oqs_core.h"
#include "oqs_quantum_channel.h"
#include "oqs_decoherence.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: Phase Damping (T2 Dephasing)
 *
 * Demonstrates loss of quantum coherence while preserving energy.
 * The off-diagonal elements decay as:
 *   |rho_01(t)| = |rho_01(0)| * exp(-t/T2)
 *
 * Phase damping Kraus operators:
 *   K0 = sqrt(1-p) I, K1 = sqrt(p) sigma_z
 */

int main(void) {
    printf("=== Phase Damping (T2 Dephasing) ===\n\n");

    /* Start with superposition state: |+> = (|0>+|1>)/sqrt(2) */
    OQSDensityMatrix* rho = oqs_dm_create(2);
    rho->data[0] = 0.5; rho->data[1] = 0.5;
    rho->data[2] = 0.5; rho->data[3] = 0.5;
    rho->trace = 1.0; rho->purity = 1.0; rho->is_physical = true;

    printf("Initial |+> state density matrix:\n");
    oqs_dm_print(rho);
    printf("Initial coherence: |rho_01| = %.6f\n\n",
           sqrt(creal(rho->data[1])*creal(rho->data[1]) + cimag(rho->data[1])*cimag(rho->data[1])));

    double T2 = 1e-6; /* 1 us T2 */
    double dt = 0.2e-6;
    int steps = 10;

    printf("T2 = %.1e s, coherence decay:\n", T2);
    printf("  t (us)    |  |rho_01|    |  Purity      |  Bloch-r\n");
    printf("  --------  |  ---------  |  -----------  |  -------\n");

    for (int k = 0; k <= steps; k++) {
        double t = k * dt;
        double p = 0.5 * (1.0 - exp(-t / T2));
        if (p > 0.5) p = 0.5;
        OQSKrausChannel* ch = oqs_channel_dephasing(2.0 * p);
        OQSDensityMatrix* rho_t = oqs_dm_create(2);
        rho_t->data[0] = 0.5; rho_t->data[1] = 0.5;
        rho_t->data[2] = 0.5; rho_t->data[3] = 0.5;
        rho_t->trace = 1.0; rho_t->purity = 1.0;
        OQSDensityMatrix* rho_out = oqs_dm_create(2);
        oqs_kraus_apply(ch, rho_t, rho_out);
        double coherence = sqrt(creal(rho_out->data[1])*creal(rho_out->data[1])
                              + cimag(rho_out->data[1])*cimag(rho_out->data[1]));
        OQSBlochVector bv;
        oqs_dm_to_bloch(rho_out, &bv);

        printf("  %.2e  |  % .6f   |  % .6f    |  %.4f\n",
               t*1e6, coherence, oqs_dm_purity(rho_out), bv.r);

        oqs_dm_free(rho_t); oqs_dm_free(rho_out);
        oqs_kraus_free(ch);
    }

    /* Decoherence combined channel */
    printf("\n=== Combined T1/T2 Decoherence ===\n");
    OQSDecoherenceTimes times = {1e-6, 0.8e-6, 0.7e-6, 1e5, 1e9, 0.01};
    OQSDensityMatrix* rho_comb = oqs_dm_create(2);
    rho_comb->data[0] = 0.5; rho_comb->data[1] = 0.5;
    rho_comb->data[2] = 0.5; rho_comb->data[3] = 0.5;
    rho_comb->trace = 1.0; rho_comb->purity = 1.0; rho_comb->is_physical = true;

    oqs_decoherence_apply(rho_comb, &times, 0.5e-6);
    printf("After 0.5us T1+T2 decoherence:\n");
    oqs_dm_print(rho_comb);
    oqs_decoherence_times_print(&times);

    oqs_dm_free(rho); oqs_dm_free(rho_comb);
    printf("\nDone.\n");
    return 0;
}

