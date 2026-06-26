#include "qsm_adiabatic.h"
#include "qsm_core.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Example: STIRAP — Stimulated Raman Adiabatic Passage
 *
 * Transfer population |1⟩ → |3⟩ in a Λ-system without populating
 * the intermediate (lossy) state |2⟩.
 *
 * Key insight: The counterintuitive pulse sequence (Stokes before Pump)
 * creates a "dark state" that adiabatically rotates from |1⟩ to |3⟩.
 *
 * Application: Efficient state transfer in atoms, ions, NV centers,
 * superconducting circuits, and quantum dot systems.
 * ============================================================================ */

int main(void) {
    printf("=== STIRAP: Counterintuitive Pulse Sequence ===\n\n");

    printf("Λ-system: |1⟩ (initial) → |3⟩ (target) via intermediate |2⟩\n");
    printf("Pulse sequence: Stokes (|2⟩↔|3⟩) arrives BEFORE Pump (|1⟩↔|2⟩)\n\n");

    /* Configure STIRAP parameters */
    QSMStirapConfig cfg = qsm_stirap_config_default();
    cfg.pump_amplitude = 8.0;
    cfg.stokes_amplitude = 8.0;
    cfg.pulse_width = 1.2;
    cfg.pulse_delay = 1.5;
    cfg.total_time = 15.0;
    cfg.num_steps = 300;

    printf("Parameters:\n");
    printf("  Ω_p = %.1f, Ω_s = %.1f\n", cfg.pump_amplitude, cfg.stokes_amplitude);
    printf("  Pulse width = %.2f, Delay = %.2f\n", cfg.pulse_width, cfg.pulse_delay);
    printf("  Total time = %.2f, Steps = %d\n\n", cfg.total_time, cfg.num_steps);

    /* Run STIRAP simulation */
    QSMStirapResult* result = qsm_stirap_simulate(&cfg);

    printf("=== Results ===\n");
    printf("Final population transfer: %.4f (%.2f%%)\n",
           result->final_transfer, result->final_transfer * 100.0);
    printf("Dark state fidelity at midpoint: %.4f\n",
           result->dark_state_fidelity[cfg.num_steps / 2]);

    /* Check if intermediate state was populated */
    double max_pop2 = 0;
    for (int step = 0; step <= cfg.num_steps; step++) {
        if (result->population_2[step] > max_pop2)
            max_pop2 = result->population_2[step];
    }
    printf("Maximum population in |2⟩: %.6f\n\n", max_pop2);
    if (max_pop2 < 0.01)
        printf("✓ Successful! Intermediate state |2⟩ remains unpopulated (<1%%).\n");
    else
        printf("⚠ Intermediate state |2⟩ was partially populated.\n");

    /* Time evolution summary */
    printf("\n=== Time Evolution ===\n");
    printf("  t    |  Ω_p(t)  |  Ω_s(t)  |  P₁  |  P₂  |  P₃  |  Dark Fid\n");
    printf("  -----|----------|----------|------|------|------|----------\n");
    for (int k = 0; k <= 10; k++) {
        int step = k * cfg.num_steps / 10;
        if (step > cfg.num_steps) step = cfg.num_steps;
        double t = k * cfg.total_time / 10.0;
        printf("  %4.1f | %8.3f | %8.3f | %.3f| %.3f| %.3f| %.4f\n",
               t,
               (step < cfg.num_steps) ? result->pump_pulse[step] : 0.0,
               (step < cfg.num_steps) ? result->stokes_pulse[step] : 0.0,
               result->population_1[step], result->population_2[step],
               result->population_3[step],
               (step < cfg.num_steps) ? result->dark_state_fidelity[step] : 0.0);
    }

    /* Verify: the dark state at t=0 should be |1⟩ */
    QSMState* ds0 = qsm_state_create(3);
    qsm_stirap_dark_state(&cfg, 0.0, ds0);
    printf("\nDark state at t=0: |a₁|²=%.6f, |a₂|²=%.6f, |a₃|²=%.6f (should be |1⟩)\n",
           creal(ds0->amplitudes[0])*creal(ds0->amplitudes[0]) +
           cimag(ds0->amplitudes[0])*cimag(ds0->amplitudes[0]),
           creal(ds0->amplitudes[1])*creal(ds0->amplitudes[1]) +
           cimag(ds0->amplitudes[1])*cimag(ds0->amplitudes[1]),
           creal(ds0->amplitudes[2])*creal(ds0->amplitudes[2]) +
           cimag(ds0->amplitudes[2])*cimag(ds0->amplitudes[2]));

    /* Dark state at t=T should be |3⟩ */
    QSMState* dsT = qsm_state_create(3);
    qsm_stirap_dark_state(&cfg, cfg.total_time, dsT);
    printf("Dark state at t=T: |a₁|²=%.6f, |a₂|²=%.6f, |a₃|²=%.6f (should be |3⟩)\n",
           creal(dsT->amplitudes[0])*creal(dsT->amplitudes[0]) +
           cimag(dsT->amplitudes[0])*cimag(dsT->amplitudes[0]),
           creal(dsT->amplitudes[1])*creal(dsT->amplitudes[1]) +
           cimag(dsT->amplitudes[1])*cimag(dsT->amplitudes[1]),
           creal(dsT->amplitudes[2])*creal(dsT->amplitudes[2]) +
           cimag(dsT->amplitudes[2])*cimag(dsT->amplitudes[2]));

    qsm_state_free(ds0);
    qsm_state_free(dsT);
    qsm_stirap_result_free(result);

    printf("\nExample completed.\n");
    return 0;
}
