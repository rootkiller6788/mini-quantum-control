/* Example: Damped Quantum Harmonic Oscillator
 *
 * Lindblad equation for a harmonic oscillator coupled to a thermal bath:
 *   H = omega * a^dag a
 *   L1 = sqrt(gamma*(n_th+1)) * a      (cooling / emission)
 *   L2 = sqrt(gamma*n_th) * a^dag      (heating / absorption)
 *
 * n_th = 1/(exp(hbar*omega/kT) - 1) is the Bose-Einstein occupation.
 * Demonstrates thermalization to Gibbs state at temperature T.
 */
#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include "lme_steady.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Example: Damped Quantum Harmonic Oscillator ===\n\n");

    int N = 5;               /* Fock space truncation */
    double omega = 1.0;      /* oscillator frequency (natural units, hbar=1) */
    double gamma = 0.1;      /* coupling strength */
    double temperature = 1.0; /* in units of hbar*omega/kB */
    double beta = 1.0 / temperature;  /* beta = 1/(kB T) with hbar=kB=1 */
    double n_th = 1.0 / (exp(omega / temperature) - 1.0);

    printf("Parameters: omega=%.2f, gamma=%.3f, T=%.2f, n_th=%.4f\n",
           omega, gamma, temperature, n_th);
    printf("Fock truncation: N=%d\n\n", N);

    /* Build Hamiltonian */
    LMEHermitianOp* H = lme_hop_create(N);
    lme_hop_set_harmonic_oscillator(H, omega, N);
    printf("Hamiltonian H = omega * (a^dag a + 1/2):\n");
    lme_hop_print(H);

    /* Build jump operators */
    LMEJumpOperator* L_down = lme_jo_create_annihilation(N, gamma * (n_th + 1.0));
    LMEJumpOperator* L_up   = lme_jo_create_creation(N, gamma * n_th);

    printf("Jump ops: a (cooling, gamma_down=%.4f), a^dag (heating, gamma_up=%.4f)\n\n",
           gamma*(n_th+1.0), gamma*n_th);

    /* Assemble Liouvillian */
    LMELiouvillian* L = lme_liouvillian_create(N);
    lme_liouvillian_set_hamiltonian(L, H);
    lme_liouvillian_add_jump_operator(L, L_down);
    lme_liouvillian_add_jump_operator(L, L_up);
    lme_liouvillian_assemble(L);

    /* Initial state: Fock state |2> */
    LMEDensityMatrix* rho = lme_dm_create(N);
    lme_dm_set_pure(rho, 2);
    printf("Initial state: |2><2|\n");
    lme_dm_print(rho);
    /* Compute <n> = sum_k k * rho_{k,k} */
    double n_init = 0.0;
    for (int k = 0; k < N; k++) n_init += (double)k * creal(rho->data[k*N + k]);
    printf("Initial <n> = %.4f\n\n", n_init);

    /* Evolve */
    LMEEvolutionConfig cfg = lme_evolve_config_default();
    cfg.t_end = 50.0;
    cfg.dt = 0.05;
    cfg.store_trajectory = true;
    cfg.trajectory_interval = 100;

    LMEEvolutionRecord* record = lme_record_create(2000);
    LMEDensityMatrix* rho_final = lme_dm_create(N);

    int steps = lme_evolve(L, rho, &cfg, record, rho_final);
    printf("Evolution: %d steps\n\n", steps);
    printf("Final state:\n");
    lme_dm_print(rho_final);

    /* Expected thermal average occupation: <n>_th = n_th */
    double n_avg = 0.0;
    for (int i = 0; i < N; i++)
        n_avg += (double)i * creal(rho_final->data[i*N + i]);
    printf("Final <n> = %.4f  (expected: n_th = %.4f)\n", n_avg, n_th);

    /* Thermal state for comparison */
    LMEDensityMatrix* rho_th = lme_steady_thermal(H, beta);
    double n_th_gibbs = 0.0;
    for (int k = 0; k < N; k++) n_th_gibbs += (double)k * creal(rho_th->data[k*N + k]);
    printf("\nGibbs state <n> = %.4f\n", n_th_gibbs);
    printf("Trace distance to Gibbs: %.6f\n",
           lme_dm_trace_distance(rho_final, rho_th));

    lme_record_print_summary(record);

    lme_dm_free(rho); lme_dm_free(rho_final); lme_dm_free(rho_th);
    lme_hop_free(H);
    lme_liouvillian_free(L);
    lme_record_free(record);
    printf("\n=== Done ===\n");
    return 0;
}
