#include "qfb_core.h"
#include "qfb_noise.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== SNR vs Measurement Efficiency Demo ===\n\n");
    printf("Efficiency\tSNR (dB)\n");
    printf("----------\t--------\n");
    for (double eta = 0.1; eta <= 1.01; eta += 0.1) {
        double snr_linear = eta / (1.0 - eta + 1e-6);
        double snr_db = 10.0 * log10(snr_linear);
        printf("%.2f\t\t%.2f\n", eta, snr_db);
    }
    printf("\nNote: SNR improves with measurement efficiency eta.\n");
    printf("SQL sensitivity = 1/sqrt(eta*N) for N=100:\n");
    for (double eta = 0.1; eta <= 1.01; eta += 0.1) {
        printf("  eta=%.1f: SQL = %.6f\n", eta, qfb_sql_sensitivity(100.0, eta));
    }
    return 0;
}
