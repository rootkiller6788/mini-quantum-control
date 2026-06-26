/* Example: Thermal Relaxation with Dephasing
 *
 * Lindblad equation for a qubit experiencing both T1 (energy relaxation)
 * and T2 (dephasing) processes at finite temperature:
 *   H = (omega/2) * sigma_z
 *   L1 = sqrt(gamma_down) * sigma_-  (relaxation)
 *   L2 = sqrt(gamma_up) * sigma_+    (thermal excitation)
 *   L3 = sqrt(gamma_phi/2) * sigma_z (pure dephasing)
 *
 * Expected: rho_ss = thermal state with
 *   p_e / p_g = gamma_up / gamma_down = exp(-hbar*omega/kT)
 */
#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include "lme_steady.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Example: Qubit Thermal Relaxation + Dephasing ===\n\n");

    double omega = 2.0 * LME_PI; /* natural units */
    double T1 = 1.0;
    double T2 = 0.5;
    double temperature = 2.0; /* in hbar*omega/kB units */
    double beta = 1.0 / temperature;

    /* In natural units: n_th = 1/(exp(omega/T) - 1) */
    double n_th = 1.0 / (exp(omega / temperature) - 1.0);
    double gamma1 = 1.0 / T1;
    double gamma_down = gamma1 * (n_th + 1.0);
    double gamma_up   = gamma1 * n_th;
    double gamma_phi  = 1.0 / T2 - gamma1 / 2.0;
    if (gamma_phi < 0) gamma_phi = 0;

    printf("omega=%.2f, T1=%.2f, T2=%.2f, T=%.2f\n", omega, T1, T2, temperature);
    printf("n_th=%.4f, gamma_down=%.4f, gamma_up=%.4f, gamma_phi=%.4f\n\n",
           n_th, gamma_down, gamma_up, gamma_phi);

    int n = 2;
    LMEHermitianOp* H = lme_hop_create(n);
    lme_hop_set_two_level(H, omega, 0.0);

    LMEJumpOperator* L_relax = lme_jo_create_lowering(n, 1, 0, gamma_down, "relax");
    LMEJumpOperator* L_excit = lme_jo_create_raising(n, 1, 0, gamma_up, "excite");
    LMEJumpOperator* L_deph  = lme_jo_create_sigma_z(gamma_phi);

    LMELiouvillian* L = lme_liouvillian_create(n);
    lme_liouvillian_set_hamiltonian(L, H);
    lme_liouvillian_add_jump_operator(L, L_relax);
    lme_liouvillian_add_jump_operator(L, L_excit);
    lme_liouvillian_add_jump_operator(L, L_deph);
    lme_liouvillian_assemble(L);

    /* Initial: excited state */
    LMEDensityMatrix* rho = lme_dm_create(n);
    lme_dm_set_pure(rho, 1);
    printf("Initial: |e><e|\n");

    LMEEvolutionConfig cfg = lme_evolve_config_default();
    cfg.t_end = 5.0;
    cfg.dt = 0.01;
    cfg.store_trajectory = true;
    cfg.trajectory_interval = 20;

    LMEEvolutionRecord* record = lme_record_create(1000);
    LMEDensityMatrix* rho_final = lme_dm_create(n);
    lme_evolve(L, rho, &cfg, record, rho_final);

    printf("\nFinal state:\n");
    lme_dm_print(rho_final);

    double p_e = creal(rho_final->data[3]);
    double p_g = creal(rho_final->data[0]);
    printf("p_e = %.6f, p_g = %.6f, ratio = %.6f\n", p_e, p_g, p_e / p_g);
    printf("Expected ratio (Boltzmann) = exp(-omega/T) = %.6f\n",
           exp(-omega / temperature));

    /* Coherence */
    double coherence = lme_complex_abs(rho_final->data[1]);
    printf("Coherence |rho_01| = %.6f\n", coherence);

    /* Steady state analysis */
    printf("\n--- Steady State Analysis ---\n");
    LMEDensityMatrix* rho_th = lme_steady_thermal(H, beta);
    printf("Gibbs state:\n");
    lme_dm_print(rho_th);
    printf("Trace distance final vs Gibbs: %.6f\n",
           lme_dm_trace_distance(rho_final, rho_th));

    /* Check detailed balance */
    bool db = lme_check_detailed_balance(L, beta, 1e-6);
    printf("Detailed balance satisfied: %s\n", db ? "yes" : "no");

    lme_record_print_summary(record);

    lme_dm_free(rho); lme_dm_free(rho_final); lme_dm_free(rho_th);
    lme_hop_free(H);
    lme_liouvillian_free(L);
    lme_record_free(record);
    printf("\n=== Done ===\n");
    return 0;
}
