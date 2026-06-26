#include "qfb_core.h"
#include "qfb_filter.h"
#include "qfb_noise.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Quantum Kalman Filter Demo ===\n\n");
    qfb_kalman_filter_t kf;
    qfb_kalman_filter_init(&kf, 1, 1);
    kf.system_A->data[0] = qfb_complex_make(0.95, 0.0);
    kf.system_C->data[0] = qfb_complex_make(1.0, 0.0);
    kf.process_noise_Q->data[0] = qfb_complex_make(0.01, 0.0);
    kf.measurement_noise_R->data[0] = qfb_complex_make(0.1, 0.0);
    kf.dt = 0.1;
    double x_true = 1.0, x_est = 0.0, P = 1.0;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, 42, 1);
    printf("Time\tTrue\tEstimate\tError\tP\n");
    for (int t = 0; t < 20; t++) {
        x_true = 0.95 * x_true + 0.1 * qfb_rand_gaussian(&rng, 0.0, 1.0);
        double y = x_true + 0.3 * qfb_rand_gaussian(&rng, 0.0, 1.0);
        qfb_kalman_filter_predict(&kf, &x_est, &P);
        qfb_kalman_filter_update(&kf, &x_est, &P, &y);
        printf("%d\t%+.4f\t%+.4f\t%+.4f\t%.4f\n", t, x_true, x_est, x_true-x_est, P);
    }
    printf("\nFinal estimation error: %.6f\n", x_true - x_est);
    qfb_kalman_filter_free(&kf);
    printf("Done.\n");
    return 0;
}
