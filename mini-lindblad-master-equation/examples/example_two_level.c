/* Example: Two-Level System with Spontaneous Emission
 *
 * Lindblad master equation for a qubit with amplitude damping:
 *   H = (omega/2) * sigma_z
 *   L = sqrt(gamma) * sigma_minus
 *
 * This simulates the decay of an excited state |e> to ground state |g>
 * with rate gamma (T1 relaxation in NMR / superconducting qubits).
 */
#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include "lme_steady.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Example: Two-Level System with Spontaneous Emission ===\n\n");

    /* System parameters */
    double omega = 2.0 * LME_PI;  /* energy splitting */
    double gamma = 0.5;            /* decay rate */
    double T = 10.0;               /* total evolution time */
    double dt = 0.01;

    /* Build system */
    int n = 2;
    LMEHermitianOp* H = lme_hop_create(n);
    lme_hop_set_two_level(H, omega, 0.0);

    LMEJumpOperator* L_decay = lme_jo_create_lowering(n, 1, 0, gamma, "sigma_-");
    LMEJumpOperator* L_dephase = lme_jo_create_sigma_z(0.1);

    LMELiouvillian* L = lme_liouvillian_create(n);
    lme_liouvillian_set_hamiltonian(L, H);
    lme_liouvillian_add_jump_operator(L, L_decay);
    lme_liouvillian_add_jump_operator(L, L_dephase);
    lme_liouvillian_assemble(L);

    /* Initial state: excited |e> */
    LMEDensityMatrix* rho = lme_dm_create(n);
    lme_dm_set_pure(rho, 1);
    printf("Initial state: |e><e| = |1><1|\n");
    lme_dm_print(rho);
    printf("Initial population of excited state: %.6f\n\n", creal(rho->data[3]));

    /* Configure evolution */
    LMEEvolutionConfig cfg = lme_evolve_config_default();
    cfg.t_end = T;
    cfg.dt = dt;
    cfg.store_trajectory = true;
    cfg.trajectory_interval = (int)(0.5 / dt);

    LMEEvolutionRecord* record = lme_record_create(1000);
    LMEDensityMatrix* rho_final = lme_dm_create(n);

    /* Evolve */
    int steps = lme_evolve(L, rho, &cfg, record, rho_final);
    printf("Evolution completed: %d steps over t=[0, %.1f]\n\n", steps, T);

    /* Final state */
    printf("Final state:\n");
    lme_dm_print(rho_final);
    printf("Final population of excited state: %.6f\n", creal(rho_final->data[3]));
    printf("Final population of ground state: %.6f\n", creal(rho_final->data[0]));
    printf("Final purity: %.6f\n", lme_dm_purity(rho_final));

    /* Theoretical: exponential decay p_e(t) = exp(-gamma * t) */
    double theory = exp(-gamma * T);
    printf("Theoretical p_e(T) = exp(-%.2f * %.1f) = %.6f\n", gamma, T, theory);

    /* Steady state */
    printf("\n--- Steady State ---\n");
    LMESteadyStateResult* ss = lme_steady_solve(L, LME_SS_TIME_EVOLVE, 1e-8, 1000);
    if (ss && ss->rho_ss) {
        printf("Steady state:\n");
        lme_dm_print(ss->rho_ss);
        printf("SS purity: %.6f\n", lme_dm_purity(ss->rho_ss));
    }

    /* Trajectory export */
    lme_record_print_summary(record);

    /* Cleanup */
    lme_dm_free(rho);
    lme_dm_free(rho_final);
    lme_hop_free(H);
    lme_liouvillian_free(L);
    lme_jo_free(L_decay);
    lme_jo_free(L_dephase);
    lme_record_free(record);
    lme_steady_result_free(ss);

    printf("\n=== Done ===\n");
    return 0;
}
