/* Benchmark: Lindblad Equation Solvers
 *
 * Compares performance of different integration methods:
 *   - RK4
 *   - Trotter-Suzuki
 *   - Matrix exponentiation
 *
 * For a two-level system with dephasing over varying time horizons.
 */
#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include <stdio.h>
#include <time.h>

static double wall_time(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

static void setup_system(LMELiouvillian** L, LMEDensityMatrix** rho0, int n) {
    LMEHermitianOp* H = lme_hop_create(n);
    lme_hop_set_two_level(H, 2.0 * LME_PI, 0.5);
    LMEJumpOperator* Ldeph = lme_jo_create_sigma_z(0.2);
    LMEJumpOperator* Ldecay = lme_jo_create_lowering(n, 1, 0, 0.1, "decay");

    *L = lme_liouvillian_create(n);
    lme_liouvillian_set_hamiltonian(*L, H);
    lme_liouvillian_add_jump_operator(*L, Ldeph);
    lme_liouvillian_add_jump_operator(*L, Ldecay);
    lme_liouvillian_assemble(*L);

    *rho0 = lme_dm_create(n);
    lme_dm_set_pure(*rho0, 1);
}

int main(void) {
    printf("=== Lindblad Solvers Benchmark ===\n\n");
    int n = 2;
    LMELiouvillian* L;
    LMEDensityMatrix* rho0;
    setup_system(&L, &rho0, n);

    double T_vals[] = {1.0, 5.0, 10.0, 50.0};
    int num_T = 4;

    printf("Method        T=1.0    T=5.0    T=10.0   T=50.0\n");
    printf("--------      ------   ------   ------   ------\n");

    /* RK4 */
    printf("RK4           ");
    for (int i = 0; i < num_T; i++) {
        LMEEvolutionConfig cfg = lme_evolve_config_default();
        cfg.t_end = T_vals[i];
        cfg.dt = 0.005;
        cfg.store_trajectory = false;
        LMEDensityMatrix* rf = lme_dm_create(n);
        double t0 = wall_time();
        lme_evolve(L, rho0, &cfg, NULL, rf);
        double t1 = wall_time();
        printf("%.4fs  ", t1 - t0);
        lme_dm_free(rf);
    }
    printf("\n");

    /* Trotter */
    printf("Trotter1      ");
    for (int i = 0; i < num_T; i++) {
        LMEEvolutionConfig cfg = lme_evolve_config_default();
        cfg.t_end = T_vals[i];
        cfg.dt = 0.005;
        cfg.integrator = LME_INT_TROTTER;
        cfg.store_trajectory = false;
        LMEDensityMatrix* rf = lme_dm_create(n);
        double t0 = wall_time();
        lme_evolve(L, rho0, &cfg, NULL, rf);
        double t1 = wall_time();
        printf("%.4fs  ", t1 - t0);
        lme_dm_free(rf);
    }
    printf("\n");

    /* Matrix Exp */
    printf("MatrixExp     ");
    for (int i = 0; i < num_T; i++) {
        LMEEvolutionConfig cfg = lme_evolve_config_default();
        cfg.t_end = T_vals[i];
        cfg.integrator = LME_INT_MATRIX_EXP;
        cfg.store_trajectory = false;
        cfg.dt = T_vals[i];
        LMEDensityMatrix* rf = lme_dm_create(n);
        double t0 = wall_time();
        lme_evolve(L, rho0, &cfg, NULL, rf);
        double t1 = wall_time();
        printf("%.4fs  ", t1 - t0);
        lme_dm_free(rf);
    }
    printf("\n");

    lme_dm_free(rho0);
    printf("\n=== Done ===\n");
    return 0;
}
