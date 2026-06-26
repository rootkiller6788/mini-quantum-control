#include "qsm_core.h"
#include "qsm_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* ============================================================================
 * Benchmark: Quantum State Evolution Performance
 *
 * Measures:
 *   - Schrödinger evolution (exact, RK4) for various dimensions
 *   - Liouville-von Neumann evolution
 *   - Lindblad master equation step time
 *   - Density matrix operations (purity, entropy, fidelity)
 * ============================================================================ */

static double get_time_sec(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Quantum State Manipulation Benchmarks ===\n\n");

    int dims[] = {2, 4, 8, 16, 32};
    int num_dims = 5;
    int num_steps = 1000;

    printf("%-8s %-16s %-16s %-16s\n", "Dim", "Schrödinger(s)", "Liouville(s)", "Lindblad(s)");
    printf("%-8s %-16s %-16s %-16s\n", "---", "--------------", "-----------", "----------");

    for (int di = 0; di < num_dims; di++) {
        int dim = dims[di];

        /* Setup */
        QSMState* psi = qsm_state_create(dim);
        qsm_state_set_zero(psi);
        psi->amplitudes[0] = 1.0; /* |0⟩ */
        psi->normalized = true;

        QSMOperator* H = qsm_op_create(dim);
        for (int i = 0; i < dim; i++)
            H->data[i * dim + i] = (double)i; /* Diagonal Hamiltonian */

        QSMDensityMatrix* rho = qsm_dm_from_state(psi);
        QSMDensityMatrix* rho_next = qsm_dm_create(dim);

        QSMOperator* lindblad_ops[1];
        lindblad_ops[0] = qsm_op_create(dim);
        lindblad_ops[0]->data[dim * dim - 1] = 1.0; /* |d-1⟩⟨0| */

        /* Benchmark Schrödinger */
        double t0 = get_time_sec();
        for (int s = 0; s < num_steps; s++)
            qsm_schrodinger_step_rk4(psi, H, 0.01, 1.0);
        double t_sch = get_time_sec() - t0;

        /* Benchmark Liouville */
        double t1 = get_time_sec();
        for (int s = 0; s < num_steps; s++)
            qsm_liouville_step(rho, H, 0.01, 1.0, rho_next);
        double t_liou = get_time_sec() - t1;

        /* Benchmark Lindblad */
        double t2 = get_time_sec();
        for (int s = 0; s < num_steps / 10; s++)
            qsm_lindblad_step(rho, H, (const QSMOperator**)lindblad_ops, 1,
                               0.01, 1.0, rho_next);
        double t_lind = get_time_sec() - t2;

        printf("%-8d %-16.6f %-16.6f %-16.6f\n", dim, t_sch, t_liou, t_lind);

        qsm_state_free(psi);
        qsm_op_free(H);
        qsm_op_free(lindblad_ops[0]);
        qsm_dm_free(rho);
        qsm_dm_free(rho_next);
    }

    printf("\n--- Density Matrix Operations (dim=16) ---\n");
    int dim = 16;
    QSMDensityMatrix* dm = qsm_dm_create(dim);
    for (int i = 0; i < dim; i++)
        dm->data[i * dim + i] = 1.0 / dim;
    dm->trace = 1.0; dm->purity = 1.0 / dim;

    int reps = 1000;
    double t_purity = get_time_sec();
    for (int r = 0; r < reps; r++) qsm_dm_purity(dm);
    t_purity = (get_time_sec() - t_purity) / reps;
    printf("purity computation:          %.6f μs\n", t_purity * 1e6);

    double t_entropy = get_time_sec();
    for (int r = 0; r < reps / 10; r++) qsm_von_neumann_entropy(dm);
    t_entropy = (get_time_sec() - t_entropy) / (reps / 10);
    printf("von Neumann entropy:         %.6f μs\n", t_entropy * 1e6);

    QSMDensityMatrix* dm2 = qsm_dm_create(dim);
    for (int i = 0; i < dim; i++) dm2->data[i * dim + i] = 1.0 / dim;
    double t_fid = get_time_sec();
    for (int r = 0; r < reps / 10; r++) qsm_fidelity_dm(dm, dm2);
    t_fid = (get_time_sec() - t_fid) / (reps / 10);
    printf("density matrix fidelity:     %.6f μs\n", t_fid * 1e6);

    qsm_dm_free(dm); qsm_dm_free(dm2);

    printf("\nBenchmarks completed.\n");
    return 0;
}
