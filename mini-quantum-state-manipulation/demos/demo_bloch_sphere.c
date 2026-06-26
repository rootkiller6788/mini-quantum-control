#include "qsm_core.h"
#include "qsm_evolution.h"
#include "qsm_composite.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Demo: Bloch Sphere Visualization (ASCII)
 *
 * Show the trajectory of a single qubit under various control operations
 * on the Bloch sphere. Outputs coordinates suitable for plotting.
 * ============================================================================ */

int main(void) {
    printf("=== Bloch Sphere Trajectory Demo ===\n\n");

    printf("Initial state: |0⟩ (north pole: z=+1)\n\n");

    /* --- 1. X rotation (pulse) --- */
    printf("--- X-axis rotation by π/2 ---\n");
    printf("Trajectory: north pole → equator (along x=0 plane)\n");
    QSMState* qb = qsm_state_create(2);
    qsm_state_set_computational(qb, 0);
    int steps = 20;
    printf("  step  x       y       z       |r|\n");
    printf("  ----- ------- ------- ------- ------\n");
    for (int s = 0; s <= steps; s++) {
        double theta = QSM_PI / 2.0 * s / steps;
        /* Apply R_x(θ) to fresh |0⟩ each time */
        QSMState* tmp = qsm_state_create(2);
        tmp->amplitudes[0] = cos(theta/2.0);
        tmp->amplitudes[1] = -I * sin(theta/2.0);
        tmp->normalized = true;
        QSMDensityMatrix* dm = qsm_dm_from_state(tmp);
        QSMBlochVector bv;
        qsm_bloch_from_dm(dm, &bv);
        printf("  %4d  %+7.4f %+7.4f %+7.4f %6.4f\n",
               s, bv.x, bv.y, bv.z, bv.r);
        qsm_dm_free(dm);
        qsm_state_free(tmp);
    }
    printf("Final: |ψ⟩ = (|0⟩ - i|1⟩)/√2 (on equator, y=-1)\n\n");

    /* --- 2. Hadamard gate --- */
    printf("--- Hadamard Gate: |0⟩ → |+⟩ = (|0⟩+|1⟩)/√2 ---\n");
    QSMState* had = qsm_state_create(2);
    qsm_state_set_computational(had, 0);
    QSMOperator* H_had = qsm_op_create(2);
    double is2 = 1.0/sqrt(2.0);
    H_had->data[0] = is2; H_had->data[1] = is2;
    H_had->data[2] = is2; H_had->data[3] = -is2;
    QSMState* result = qsm_state_create(2);
    for (int i = 0; i < 2; i++) {
        result->amplitudes[i] = 0;
        for (int j = 0; j < 2; j++)
            result->amplitudes[i] += H_had->data[i * 2 + j] * had->amplitudes[j];
    }
    QSMDensityMatrix* dm_had = qsm_dm_from_state(result);
    QSMBlochVector bv_had;
    qsm_bloch_from_dm(dm_had, &bv_had);
    printf("  Bloch vector: x=%+.4f, y=%+.4f, z=%+.4f, |r|=%.4f\n",
           bv_had.x, bv_had.y, bv_had.z, bv_had.r);
    printf("  Expected: x=+1.0, y=0.0, z=0.0 (|+⟩ → +x axis)\n\n");

    /* --- 3. Z rotation (phase gate) --- */
    printf("--- Z-axis rotation: π/4 phase gate ---\n");
    QSMState* phase = qsm_state_create(2);
    phase->amplitudes[0] = 1.0/sqrt(2.0);
    phase->amplitudes[1] = 1.0/sqrt(2.0); /* |+⟩ */
    phase->normalized = true;
    /* Apply R_z(π/4): |0⟩→|0⟩, |1⟩→e^{iπ/4}|1⟩ */
    phase->amplitudes[1] *= (cos(QSM_PI/4.0) + I * sin(QSM_PI/4.0));
    QSMDensityMatrix* dm_phase = qsm_dm_from_state(phase);
    QSMBlochVector bv_phase;
    qsm_bloch_from_dm(dm_phase, &bv_phase);
    printf("  Bloch vector: x=%+.4f, y=%+.4f, z=%+.4f, |r|=%.4f\n",
           bv_phase.x, bv_phase.y, bv_phase.z, bv_phase.r);
    printf("  Expected: rotation around z-axis → x²+y²=1, z=0\n\n");

    /* --- 4. Dephasing: Bloch sphere contraction --- */
    printf("--- Dephasing effect on Bloch sphere ---\n");
    printf("  T₂ dephasing shrinks x and y components:\n");
    for (double p = 0.0; p <= 0.8; p += 0.2) {
        QSMDensityMatrix* dm_dep = qsm_dm_create(2);
        dm_dep->data[0] = 0.5; dm_dep->data[1] = 0.5;
        dm_dep->data[2] = 0.5; dm_dep->data[3] = 0.5;
        dm_dep->trace = 1.0; dm_dep->purity = 1.0;
        for (int i = 0; i < 4; i++)
            dm_dep->data[i] = (1.0 - p) * dm_dep->data[i];
        dm_dep->data[0] += p * 0.5;
        dm_dep->data[3] += p * 0.5;
        QSMBlochVector bv;
        qsm_bloch_from_dm(dm_dep, &bv);
        printf("  p=%.1f: x=%+.4f, y=%+.4f, z=%+.4f, |r|=%.4f, purity=%.4f\n",
               p, bv.x, bv.y, bv.z, bv.r, qsm_dm_purity(dm_dep));
        qsm_dm_free(dm_dep);
    }

    /* Cleanup */
    qsm_state_free(qb); qsm_state_free(had); qsm_state_free(result);
    qsm_state_free(phase);
    qsm_dm_free(dm_had); qsm_dm_free(dm_phase);
    qsm_op_free(H_had);

    printf("\nDemo completed.\n");
    return 0;
}
