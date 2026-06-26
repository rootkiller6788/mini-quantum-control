#include "qfb_core.h"
#include "qfb_measurement.h"
#include "qfb_feedback.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Qubit Measurement and Feedback Stabilization ===\n\n");
    qfb_density_matrix_t *dm = qfb_dm_alloc(2);
    qfb_bloch_vector_t init = {0.5, 0.3, 0.7};
    qfb_dm_from_bloch(&init, dm);
    printf("Initial state: r = (%.3f, %.3f, %.3f)\n", init.x, init.y, init.z);
    printf("  Purity = %.6f, Trace = %.6f\n", qfb_dm_purity(dm), dm->trace);
    qfb_projective_measurement_t *proj = qfb_proj_meas_alloc(2, 2);
    qfb_meas_computational_basis(2, proj);
    double p0 = qfb_born_probability_projective_mixed(dm, proj, 0);
    double p1 = qfb_born_probability_projective_mixed(dm, proj, 1);
    printf("\nZ-basis measurement probabilities:\n");
    printf("  P(|0>) = %.6f\n", p0);
    printf("  P(|1>) = %.6f\n", p1);
    printf("  Sum = %.6f\n", p0 + p1);
    qfb_bloch_vector_t target = {0.0, 0.0, 1.0};
    qfb_bloch_vector_t measured;
    qfb_dm_to_bloch(dm, &measured);
    double f = qfb_qubit_stabilization_fidelity(&measured, &target);
    printf("\nFidelity to target |0>: %.6f\n", f);
    printf("Von Neumann entropy: %.6f\n", qfb_dm_von_neumann_entropy(dm));
    printf("Purity: %.6f (", qfb_dm_purity(dm));
    switch (qfb_dm_classify(dm, 1e-10)) {
        case QFB_PURE_STATE: printf("PURE"); break;
        case QFB_MIXED_STATE: printf("MIXED"); break;
        case QFB_MAXIMALLY_MIXED: printf("MAX MIXED"); break;
    }
    printf(")\n\nDone.\n");
    qfb_dm_free(dm); qfb_proj_meas_free(proj);
    return 0;
}
