#include "oqs_core.h"
#include "oqs_quantum_channel.h"
#include "oqs_master_equation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: Amplitude Damping (T1 Relaxation)
 *
 * Demonstrates energy relaxation of an excited qubit
 * under amplitude damping. The population decays as:
 *   p_e(t) = exp(-gamma*t)
 *
 * The amplitude damping Kraus operators are:
 *   K0 = |0><0| + sqrt(1-gamma) |1><1|
 *   K1 = sqrt(gamma) |0><1|
 */

int main(void) {
    printf("=== Amplitude Damping (T1 Relaxation) ===\n\n");

    int d = 2;
    OQSDensityMatrix* rho = oqs_dm_create(d);
    oqs_dm_set_pure(rho, 1); /* Excited state |1> */
    printf("Initial state (|1><1|):\n");
    oqs_dm_print(rho);

    double T1 = 1e-6;  /* 1 microsecond T1 */
    double dt = 0.1e-6; /* 100 ns time step */
    int steps = 20;

    printf("\nT1 = %.1e s, tracking evolution for %d steps:\n", T1, steps);
    printf("  t (us)    |  P_excited  |  P_ground  |  Purity\n");
    printf("  --------  |  ---------  |  ---------  |  ------\n");

    for (int k = 0; k <= steps; k++) {
        double t = k * dt;
        double gamma = 1.0 - exp(-t / T1);
        OQSKrausChannel* ch = oqs_channel_amplitude_damping(gamma);
        OQSDensityMatrix* rho_t = oqs_dm_create(d);
        oqs_dm_set_pure(rho_t, 1);
        OQSDensityMatrix* rho_out = oqs_dm_create(d);
        oqs_kraus_apply(ch, rho_t, rho_out);

        if (k % 5 == 0) {
            printf("  %.2e  |  % .6f   |  % .6f   |  %.6f\n",
                   t * 1e6, creal(rho_out->data[3]),
                   creal(rho_out->data[0]), oqs_dm_purity(rho_out));
        }

        oqs_dm_free(rho_t); oqs_dm_free(rho_out);
        oqs_kraus_free(ch);
    }

    /* Compare with Lindblad master equation */
    printf("\n=== Lindblad Master Equation Comparison ===\n");
    OQSOperator* H = oqs_op_create(d);
    H->data[0] = 1.0; H->data[3] = -1.0;
    OQSMasterEqConfig* cfg = oqs_me_config_create_lindblad(1);
    cfg->H_sys = H;
    OQSOperator* L_sigma_minus = oqs_op_create(d);
    L_sigma_minus->data[2] = 1.0; /* sigma_- */
    oqs_me_add_lindblad(cfg, L_sigma_minus, 1.0/T1, false);
    oqs_me_set_time_grid(cfg, 0.0, 2e-6, 10);

    OQSDensityMatrix* rho0 = oqs_dm_create(d);
    oqs_dm_set_pure(rho0, 1);
    OQSEvolutionResult* ev = oqs_me_evolve(rho0, cfg, OQS_SOLVER_RK4);

    printf("Final state (Lindblad, t=%.1e s):\n", 2e-6);
    printf("  P_excited = %.6f, P_ground = %.6f, Purity = %.6f\n",
           creal(ev->states[10]->data[3]),
           creal(ev->states[10]->data[0]),
           oqs_dm_purity(ev->states[10]));

    oqs_dm_free(rho); oqs_dm_free(rho0);
    oqs_op_free(H); oqs_op_free(L_sigma_minus);
    oqs_me_config_free(cfg); oqs_me_evolution_free(ev);
    printf("\nDone.\n");
    return 0;
}

