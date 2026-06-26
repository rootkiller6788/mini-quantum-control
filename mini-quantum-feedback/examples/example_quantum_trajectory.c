#include "qfb_core.h"
#include "qfb_noise.h"
#include "qfb_sme.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Quantum Trajectory Simulation ===\n\n");
    int d = 2, n_steps = 100;
    double dt = 0.01;
    qfb_density_matrix_t *rho0 = qfb_dm_alloc(d);
    qfb_bloch_vector_t init = {0.0, 0.0, 1.0};
    qfb_dm_from_bloch(&init, rho0);
    qfb_matrix_t *H = qfb_matrix_alloc(d, d);
    qfb_pauli_matrix(QFB_PAULI_Z, H);
    qfb_matrix_scale(H, qfb_complex_make(1.0, 0.0));
    qfb_matrix_t *L = qfb_matrix_alloc(d, d);
    qfb_pauli_matrix(QFB_PAULI_X, L);
    qfb_matrix_scale(L, qfb_complex_make(0.5, 0.0));
    qfb_sme_config_t cfg;
    cfg.hamiltonian = H;
    cfg.lindblad_ops = L;
    cfg.num_channels = 1;
    cfg.dimension = d;
    cfg.dt = dt;
    cfg.current_time = 0.0;
    cfg.use_ito = 1;
    cfg.efficiencies = (double *)calloc(1, sizeof(double));
    cfg.efficiencies[0] = 0.8;
    qfb_sme_sim_config_t sim;
    sim.seed = 12345;
    sim.use_milstein = 0;
    sim.dt_min = 0.001;
    sim.dt_max = 0.1;
    sim.error_tol = 1e-6;
    qfb_quantum_trajectory_t *traj = qfb_sme_simulate_trajectory(&cfg, rho0, &sim, n_steps);
    if (traj) {
        printf("Simulated %lld steps, T=%.3f\n", (long long)traj->num_steps, traj->total_time);
        for (int i = 0; i <= n_steps; i += 10) {
            qfb_bloch_vector_t bv;
            qfb_dm_to_bloch(&traj->states[i], &bv);
            printf("  t=%.2f: r=(%+.4f, %+.4f, %+.4f) p=%.4f\n",
                   i*dt, bv.x, bv.y, bv.z, traj->states[i].purity);
        }
    }
    qfb_sme_trajectory_free(traj);
    qfb_matrix_free(H); qfb_matrix_free(L);
    qfb_dm_free(rho0); free(cfg.efficiencies);
    printf("\nDone.\n");
    return 0;
}
