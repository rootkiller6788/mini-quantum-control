#include "qsm_core.h"
#include "qsm_evolution.h"
#include "qsm_control.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Example: Qubit State Transfer via Optimal Control
 *
 * Transfer |0⟩ → |1⟩ using GRAPE and Lyapunov control.
 * Demonstrates state preparation, control optimization, and verification.
 * ============================================================================ */

int main(void) {
    printf("=== Qubit State Transfer: |0⟩ → |1⟩ ===\n\n");

    /* Build control system: H(t) = ω₀ σ_z + u(t) σ_x */
    QSMControlSystem* sys = qsm_control_system_create(2);
    sys->H0->data[0] = 1.0;    /* σ_z / 2 + identity offset */
    sys->H0->data[3] = -1.0;

    QSMOperator* Hc = qsm_op_create(2);
    Hc->data[1] = 1.0;         /* σ_x control */
    Hc->data[2] = 1.0;
    qsm_control_add_hamiltonian(sys, Hc);

    qsm_state_set_computational(sys->initial, 0);
    qsm_state_set_computational(sys->target, 1);

    printf("Initial state: |0⟩\n");
    printf("Target state:  |1⟩\n");
    printf("Drift Hamiltonian: H₀ = σ_z\n");
    printf("Control Hamiltonian: H_c = σ_x\n\n");

    /* --- Method 1: GRAPE --- */
    printf("--- Method 1: GRAPE (Gradient Ascent Pulse Engineering) ---\n");
    QSMGRAPEConfig gcfg = qsm_grape_config_default(20, 5.0);
    gcfg.max_iterations = 100;
    gcfg.verbose = true;

    QSMGRAPEResult* gres = qsm_grape_optimize(sys, &gcfg);
    printf("GRAPE result: F=%.8f after %d iterations (status=%d, time=%.2fs)\n",
           gres->best_fidelity, gres->iterations_used, gres->status,
           gres->wall_time_sec);

    /* Propagate with optimized controls to verify */
    QSMState* final_grape = qsm_state_create(2);
    qsm_propagate_with_controls(sys, gres->best_amplitudes,
                                   gcfg.num_time_steps, gcfg.total_time,
                                   final_grape, NULL);
    printf("Verified transfer fidelity: %.8f\n\n", qsm_grape_fidelity(final_grape, sys->target));

    /* --- Method 2: Lyapunov Control --- */
    printf("--- Method 2: Lyapunov Quantum Control ---\n");
    QSMLyapunovConfig lyap_cfg = qsm_lyapunov_config_default();
    lyap_cfg.num_time_steps = 200;
    lyap_cfg.total_time = 5.0;
    lyap_cfg.feedback_gain = 2.0;
    lyap_cfg.verbose = true;

    QSMLyapunovResult* lyap_res = qsm_lyapunov_control(sys, &lyap_cfg);
    printf("Lyapunov result: final F=%.8f (status=%d)\n",
           lyap_res->final_fidelity, lyap_res->status);
    printf("Fidelity trace (every 20 steps):\n");
    for (int i = 0; i <= lyap_cfg.num_time_steps; i += 20)
        printf("  t=%.3f: F=%.6f\n", i * lyap_cfg.total_time / lyap_cfg.num_time_steps,
               lyap_res->fidelity_trace[i]);

    /* --- Method 3: Krotov --- */
    printf("\n--- Method 3: Krotov (Monotonic Convergence) ---\n");
    QSMKrotovConfig kcfg = qsm_krotov_config_default(20, 5.0);
    kcfg.max_iterations = 50;
    QSMKrotovResult* kres = qsm_krotov_optimize(sys, &kcfg);
    printf("Krotov result: F=%.8f after %d iterations\n",
           kres->best_fidelity, kres->iterations_used);

    /* Comparison */
    printf("\n=== Comparison ===\n");
    printf("Method         Fidelity    Iterations\n");
    printf("GRAPE          %.6f    %d\n", gres->best_fidelity, gres->iterations_used);
    printf("Krotov         %.6f    %d\n", kres->best_fidelity, kres->iterations_used);
    printf("Lyapunov       %.6f    %d steps\n", lyap_res->final_fidelity,
           lyap_cfg.num_time_steps);

    /* Cleanup */
    qsm_state_free(final_grape);
    qsm_grape_result_free(gres);
    qsm_krotov_result_free(kres);
    qsm_lyapunov_result_free(lyap_res);
    qsm_control_system_free(sys);

    printf("\nExample completed.\n");
    return 0;
}
