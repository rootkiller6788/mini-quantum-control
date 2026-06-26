#include "oqs_core.h"
#include "oqs_trajectories.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*
 * Example: Quantum Jumps (Monte Carlo Wave Function)
 *
 * Demonstrates the MCWF unraveling of a Lindblad master equation.
 * A single qubit undergoing amplitude damping shows discrete
 * quantum jumps from |1> to |0>.
 *
 * The effective non-Hermitian Hamiltonian is:
 *   H_eff = H_sys - i/2 gamma sigma_+ sigma_-
 *
 * Quantum jumps occur with probability:
 *   dp = gamma <psi| sigma_+ sigma_- |psi> dt
 */

int main(void) {
    printf("=== Quantum Jumps (MCWF) ===\n\n");

    int d = 2;
    /* System Hamiltonian: H = omega sigma_z */
    OQSOperator* H = oqs_op_create(d);
    H->data[0] = 1.0; H->data[3] = -1.0;

    /* Lindblad operators: sigma_- with rate gamma */
    OQSCollapseOp cops[1];
    cops[0].L = oqs_op_create(d);
    cops[0].L->data[2] = 1.0 + 0.0 * I; /* sigma_- = |0><1| */
    cops[0].gamma = 0.5;
    cops[0].is_hermitian = false;

    /* Construct effective Hamiltonian */
    OQSEffectiveHamiltonian* heff = oqs_eff_hamiltonian_create(H, cops, 1);
    printf("System Hamiltonian H_sys:\n");
    oqs_op_print(heff->H_sys);
    printf("Effective non-Hermitian Hamiltonian H_eff:\n");
    oqs_op_print(heff->H_eff);

    /* Initial state: excited |1> */
    OQSStateVector* psi0 = oqs_sv_create(d);
    oqs_sv_set_basis(psi0, 1);
    printf("\nInitial state: |1>\n");

    /* Run a single trajectory */
    OQSMCWFConfig cfg = oqs_mcwf_config_default();
    cfg.max_time_steps = 100;
    cfg.dt = 0.1;
    cfg.total_time = 10.0;
    srand(cfg.random_seed);

    OQSTrajectory traj;
    oqs_mcwf_single_trajectory(psi0, heff, &cfg, &traj);
    oqs_trajectory_print_summary(&traj);

    printf("\nTrajectory samples:\n");
    printf("  Step  |  |c0|^2   |  |c1|^2   |  Norm\n");
    printf("  ----- |  -------- |  -------- |  -----\n");
    for (int k = 0; k <= traj.num_steps; k += 10) {
        if (k >= traj.num_steps) break;
        double p0 = creal(traj.states[k]->amplitudes[0]) * creal(traj.states[k]->amplitudes[0])
                   + cimag(traj.states[k]->amplitudes[0]) * cimag(traj.states[k]->amplitudes[0]);
        double p1 = creal(traj.states[k]->amplitudes[1]) * creal(traj.states[k]->amplitudes[1])
                   + cimag(traj.states[k]->amplitudes[1]) * cimag(traj.states[k]->amplitudes[1]);
        printf("  %4d  |  %.6f  |  %.6f  |  %.6f\n", k, p0, p1, oqs_sv_norm(traj.states[k]));
    }

    /* Jump probability analysis */
    printf("\nJump probability at t=0: dp = %.4f (per dt=0.1)\n",
           oqs_jump_probability(psi0, &cops[0], cfg.dt));

    /* Run ensemble of trajectories */
    printf("\n=== MCWF Ensemble (N=%d trajectories) ===\n", cfg.max_trajectories);
    OQSMCWFEnsemble* ens = oqs_mcwf_evolve(psi0, heff, &cfg);
    printf("Ensemble average density matrix:\n");
    oqs_dm_print(ens->rho_avg);
    printf("Total jumps: %d, Avg jump rate: %.4f\n",
           ens->total_jumps, ens->jump_rate_estimates[0]);
    printf("Ensemble trace=%.6f, purity=%.6f\n",
           ens->rho_trace, ens->rho_purity);

    /* Waiting time distribution */
    printf("\n=== Waiting Time Distribution ===\n");
    OQSWaitingTimeDist* wtd = oqs_waiting_time_distribution(psi0, heff, 10.0, 20);
    printf("Estimated jump rate: %.4f\n", wtd->jump_rate);
    printf("Mean waiting time: %.4f (tau = %.4f) \n",
           wtd->mean_wait, 1.0 / (wtd->jump_rate + 1e-30));
    printf("Waiting time PDF at tau=1: p(1)=%.6f\n", wtd->pdf[2]);

    oqs_sv_free(psi0); oqs_op_free(H); oqs_op_free(cops[0].L);
    oqs_eff_hamiltonian_free(heff);
    oqs_trajectory_free(&traj);
    oqs_mcwf_ensemble_free(ens);
    oqs_waiting_time_free(wtd);
    printf("\nDone.\n");
    return 0;
}

