#include "oqs_core.h"
#include "oqs_quantum_channel.h"
#include "oqs_decoherence.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Demo: Dephasing Visualization
 *
 * Shows the evolution of a qubit's Bloch vector under pure dephasing.
 * The Bloch vector contracts in the x-y plane while z is preserved.
 * Demonstrates the transition from quantum to classical (pointer states).
 */

int main(void) {
    printf("=== Dephasing Demo: Bloch Sphere Contraction ===\n\n");

    /* Initial state: equal superposition in xy-plane */
    OQSBlochVector bv0 = {1.0, 0.0, 0.0, 1.0}; /* |+x> on Bloch sphere */
    printf("Initial Bloch vector: r = (%.2f, %.2f, %.2f), |r| = %.2f\n",
           bv0.x, bv0.y, bv0.z, bv0.r);

    printf("\nDephasing evolution (T2 = 1 us):\n");
    printf("  t (ns)  |    x       |    y       |    z       |   |r|\n");
    printf("  ------- |  --------  |  --------  |  --------  |  -----\n");

    double T2 = 1e-6;
    for (int i = 0; i <= 20; i++) {
        double t = i * 0.1e-6;
        double p = 0.5 * (1.0 - exp(-t / T2));
        if (p > 0.5) p = 0.5;

        OQSDensityMatrix* rho = oqs_dm_create(2);
        oqs_dm_from_bloch(&bv0, rho);

        OQSKrausChannel* ch = oqs_channel_dephasing(2.0 * p);
        OQSDensityMatrix* rho_out = oqs_dm_create(2);
        oqs_kraus_apply(ch, rho, rho_out);

        OQSBlochVector bv;
        oqs_dm_to_bloch(rho_out, &bv);

        printf("  %6.0f  |  %+.6f  |  %+.6f  |  %+.6f  |  %.4f\n",
               t * 1e9, bv.x, bv.y, bv.z, bv.r);

        oqs_dm_free(rho); oqs_dm_free(rho_out);
        oqs_kraus_free(ch);
    }

    /* Pointer states: |0> and |1> are immune to dephasing */
    printf("\n=== Pointer States: Einselection ===\n");
    OQSBlochVector bv_z_up = {0.0, 0.0, 1.0, 1.0};
    OQSBlochVector bv_z_down = {0.0, 0.0, -1.0, 1.0};

    OQSDensityMatrix* rho_up = oqs_dm_create(2);
    OQSDensityMatrix* rho_down = oqs_dm_create(2);
    oqs_dm_from_bloch(&bv_z_up, rho_up);
    oqs_dm_from_bloch(&bv_z_down, rho_down);

    double p_full = 0.5;
    OQSKrausChannel* ch_full = oqs_channel_dephasing(2.0 * p_full);
    OQSDensityMatrix* rho_up_out = oqs_dm_create(2);
    OQSDensityMatrix* rho_down_out = oqs_dm_create(2);
    oqs_kraus_apply(ch_full, rho_up, rho_up_out);
    oqs_kraus_apply(ch_full, rho_down, rho_down_out);

    OQSBlochVector bv_up, bv_down;
    oqs_dm_to_bloch(rho_up_out, &bv_up);
    oqs_dm_to_bloch(rho_down_out, &bv_down);

    printf("After full dephasing (p=0.5):\n");
    printf("  |0> state: z = %.6f (preserved)\n", bv_up.z);
    printf("  |1> state: z = %.6f (preserved)\n", bv_down.z);
    printf("  These are \"pointer states\" — robust to decoherence.\n");

    /* DD filter function demo */
    printf("\n=== Dynamical Decoupling Filter ===\n");
    OQSDDSequence* dd = oqs_dd_create_cpmg(4, 1e-6);
    printf("CPMG-4 filter function F(omega):\n");
    printf("  omega (Hz)  |  F(omega)\n");
    printf("  ----------- |  ---------\n");
    for (int i = 0; i <= 10; i++) {
        double w = 1e6 * pow(10.0, i * 0.2);
        double F = oqs_dd_filter_function(dd, w);
        printf("  %.2e  |  %.6e\n", w, F);
    }
    oqs_dd_free(dd);

    oqs_dm_free(rho_up); oqs_dm_free(rho_down);
    oqs_dm_free(rho_up_out); oqs_dm_free(rho_down_out);
    oqs_kraus_free(ch_full);
    printf("\nDemo complete.\n");
    return 0;
}

