#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include "lme_steady.h"
#include "lme_channel.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define EPS 1e-9

static int tests_passed = 0;
static int tests_failed = 0;
#define TEST(cond, msg) do { \
    if (cond) { tests_passed++; } \
    else { tests_failed++; fprintf(stderr, "FAIL: %s\n", msg); } \
} while(0)
#define TEST_NEAR(a, b, tol, msg) TEST(fabs((a)-(b)) < (tol), msg)

int main(void) {
    printf("=== Lindblad Master Equation Test Suite ===\n\n");

    /* ================================================================
     * L1: Density Matrix -- Creation and Basic Properties
     * ================================================================ */
    printf("--- L1: Density Matrix Basics ---\n");

    LMEDensityMatrix* dm2 = lme_dm_create(2);
    TEST(dm2 != NULL, "dm_create(2)");
    TEST(dm2->dimension == 2, "dm->dimension == 2");
    lme_dm_set_pure(dm2, 0);
    TEST_NEAR(lme_dm_trace(dm2), 1.0, EPS, "trace of pure |0><0|");
    TEST_NEAR(lme_dm_purity(dm2), 1.0, EPS, "purity of pure state");
    TEST(lme_dm_classify(dm2) == LME_PURE_STATE, "classify pure state");
    TEST(lme_dm_is_valid(dm2, EPS), "dm_is_valid pure");

    lme_dm_set_pure(dm2, 1);
    TEST_NEAR(creal(dm2->data[3]), 1.0, EPS, "pure |1><1|, rho_11=1");

    lme_dm_set_maximally_mixed(dm2);
    TEST_NEAR(lme_dm_trace(dm2), 1.0, EPS, "trace of max mixed");
    TEST_NEAR(lme_dm_purity(dm2), 0.5, EPS, "purity of max mixed (n=2)");
    TEST(lme_dm_classify(dm2) == LME_MAXIMALLY_MIXED, "classify max mixed");

    LMEDensityMatrix* dm3 = lme_dm_create(3);
    lme_dm_set_maximally_mixed(dm3);
    TEST_NEAR(lme_dm_purity(dm3), 1.0/3.0, EPS, "purity of max mixed (n=3)");
    lme_dm_free(dm3);

    /* Clone test */
    LMEDensityMatrix* cloned = lme_dm_clone(dm2);
    TEST_NEAR(lme_dm_trace_distance(dm2, cloned), 0.0, EPS, "clone trace distance == 0");
    lme_dm_free(cloned);

    /* Random state */
    LMEDensityMatrix* rnd = lme_dm_create(2);
    lme_dm_set_random(rnd);
    TEST(lme_dm_is_valid(rnd, 1e-8), "random dm is valid");
    lme_dm_free(rnd);

    /* ================================================================
     * L1: Fidelity and Distance Measures
     * ================================================================ */
    printf("--- L1: Distance Measures ---\n");

    LMEDensityMatrix* rho_a = lme_dm_create(2);
    LMEDensityMatrix* rho_b = lme_dm_create(2);
    lme_dm_set_pure(rho_a, 0);
    lme_dm_set_pure(rho_b, 0);
    TEST_NEAR(lme_dm_fidelity(rho_a, rho_b), 1.0, EPS, "fidelity identical states = 1");
    TEST_NEAR(lme_dm_trace_distance(rho_a, rho_b), 0.0, EPS, "trace distance identical = 0");
    TEST_NEAR(lme_dm_bures_distance(rho_a, rho_b), 0.0, EPS, "bures distance identical = 0");

    lme_dm_set_pure(rho_b, 1);
    TEST_NEAR(lme_dm_fidelity(rho_a, rho_b), 0.0, EPS, "fidelity orthogonal states = 0");
    TEST_NEAR(lme_dm_trace_distance(rho_a, rho_b), 1.0, EPS, "trace distance orthogonal = 1");

    /* ================================================================
     * L3: Hermitian Operator
     * ================================================================ */
    printf("--- L3: Hermitian Operators ---\n");

    LMEHermitianOp* H = lme_hop_create(2);
    lme_hop_set_two_level(H, 1.0, 0.5);
    TEST(lme_hop_is_hermitian(H, EPS), "H is Hermitian");

    lme_hop_eigensolve(H);
    TEST(H->eigensystem_computed, "eigensolve completed");
    TEST_NEAR(H->eigenvalues[0] + H->eigenvalues[1], 0.0, EPS, "trace(H) = sum eigenvalues");

    double exp_H = lme_hop_expectation(H, rho_a);
    /* <0|H|0> = H[0,0] = omega/2 = 0.5 for pure sigma_z */
    LMEHermitianOp* H_diag = lme_hop_create(2);
    lme_hop_set_two_level(H_diag, 1.0, 0.0);
    double exp_diag = lme_hop_expectation(H_diag, rho_a);
    TEST_NEAR(exp_diag, creal(H_diag->data[0]), EPS, "<0|H_diag|0> = H[0,0]");
    TEST_NEAR(exp_H, 0.5, EPS, "<0|H|0> = 0.5 for H with omega=1, delta=0.5");
    lme_hop_free(H_diag);

    /* ================================================================
     * L2: Jump Operators
     * ================================================================ */
    printf("--- L2: Jump Operators ---\n");

    LMEJumpOperator* Lz = lme_jo_create_sigma_z(1.0);
    TEST(Lz != NULL, "sigma_z jump op created");
    TEST(Lz->is_hermitian, "sigma_z is Hermitian");
    TEST_NEAR(creal(Lz->data[0]), 1.0, EPS, "sigma_z[0,0] = 1");

    LMEJumpOperator* La = lme_jo_create_annihilation(5, 0.1);
    TEST(La != NULL, "annihilation op created");
    TEST(!La->is_hermitian, "a is not Hermitian");

    LMEJumpOperator* L_custom = lme_jo_create_custom(2,
        (double _Complex[]){0+0*I, 1+0*I, 0+0*I, 0+0*I}, 0.5, "custom");
    TEST(L_custom != NULL, "custom jump op created");

    /* L^dag L computation */
    lme_jo_compute_ldl(Lz);
    TEST(Lz->ldl_computed, "L^dag L computed");

    /* ================================================================
     * L4: Liouvillian Construction
     * ================================================================ */
    printf("--- L4: Liouvillian ---\n");

    LMELiouvillian* L = lme_liouvillian_create(2);
    lme_liouvillian_set_hamiltonian(L, H);
    lme_liouvillian_add_jump_operator(L, Lz);
    lme_liouvillian_assemble(L);
    TEST(L->matrix_assembled, "Liouvillian assembled");
    TEST(lme_liouvillian_is_cptp(L), "Liouvillian is CPTP");

    /* ================================================================
     * L5: Evolution -- RK4 Integration
     * ================================================================ */
    printf("--- L5: RK4 Evolution ---\n");

    LMEDensityMatrix* rho_ev = lme_dm_create(2);
    lme_dm_set_pure(rho_ev, 0);

    LMEEvolutionConfig cfg = lme_evolve_config_default();
    cfg.t_end = 1.0;
    cfg.dt = 0.01;
    cfg.store_trajectory = false;

    LMEDensityMatrix* rho_final = lme_dm_create(2);
    LMEEvolutionRecord* rec = lme_record_create(200);
    int steps = lme_evolve(L, rho_ev, &cfg, rec, rho_final);
    TEST(steps > 0, "evolution completed steps");
    TEST(lme_check_trace_preserved(rho_final, 1e-6), "trace preserved");
    TEST(lme_check_hermiticity(rho_final, 1e-6), "hermiticity preserved");

    /* ================================================================
     * L5: Steady State
     * ================================================================ */
    printf("--- L5: Steady State ---\n");

    LMESteadyStateResult* ss = lme_steady_solve(L, LME_SS_NULLSPACE, 1e-8, 500);
    TEST(ss != NULL, "steady state solver returned result");
    if (ss && ss->rho_ss) {
        TEST(lme_dm_is_valid(ss->rho_ss, 1e-6), "steady state is valid dm");
        TEST_NEAR(lme_dm_trace(ss->rho_ss), 1.0, EPS, "steady state trace = 1");
        printf("  SS residual: %.2e, iterations: %d\n", ss->residual, ss->iterations);
    }

    /* ================================================================
     * L6: Trotter-Suzuki Splitting
     * ================================================================ */
    printf("--- L5: Trotter Methods ---\n");

    LMEDensityMatrix* rho_trot = lme_dm_create(2);
    lme_dm_set_pure(rho_trot, 0);
    lme_trotter1_step(L, rho_trot, 0.01);
    TEST(lme_check_trace_preserved(rho_trot, 1e-4), "Trotter1 preserves trace approx");

    LMEDensityMatrix* rho_strang = lme_dm_create(2);
    lme_dm_set_pure(rho_strang, 0);
    lme_strang_step(L, rho_strang, 0.01);

    LMEDensityMatrix* rho_suz4 = lme_dm_create(2);
    lme_dm_set_pure(rho_suz4, 0);
    lme_suzuki4_step(L, rho_suz4, 0.01);

    /* ================================================================
     * L6: Quantum Channels
     * ================================================================ */
    printf("--- L6: Quantum Channels ---\n");

    LMEKrausChannel* ad_ch = lme_channel_amplitude_damping(0.3);
    TEST(ad_ch != NULL, "amplitude damping channel created");

    LMEDensityMatrix* rho_ch_in = lme_dm_create(2);
    lme_dm_set_pure(rho_ch_in, 1);  /* start from |1><1| excited state */
    LMEDensityMatrix* rho_ch_out = lme_dm_create(2);
    lme_channel_apply(ad_ch, rho_ch_in, rho_ch_out);
    TEST_NEAR(lme_dm_trace(rho_ch_out), 1.0, EPS, "channel output trace = 1");
    /* After amplitude damping of |1>, rho_11 should decay by gamma */
    TEST_NEAR(creal(rho_ch_out->data[3]), 1.0 - 0.3, EPS, "AD: rho_11 = 1-gamma for |1> input");
    TEST_NEAR(creal(rho_ch_out->data[0]), 0.3, EPS, "AD: rho_00 = gamma (decay from |1>)");

    /* Dephasing channel */
    LMEKrausChannel* deph_ch = lme_channel_dephasing_qubit(0.2);
    lme_dm_set_pure(rho_ch_in, 0);
    rho_ch_in->data[1] = 0.5 + 0.0*I; /* create off-diagonal */
    rho_ch_in->data[2] = 0.5 + 0.0*I;
    lme_channel_apply(deph_ch, rho_ch_in, rho_ch_out);
    /* Off-diagonals should be reduced by (1-2p) */
    TEST_NEAR(creal(rho_ch_out->data[1]), 0.5 * (1.0 - 2.0*0.2), EPS,
              "dephasing reduces coherence");

    /* Depolarizing */
    LMEKrausChannel* depol_ch = lme_channel_depolarizing_qubit(0.1);
    lme_dm_set_pure(rho_ch_in, 0);
    lme_channel_apply(depol_ch, rho_ch_in, rho_ch_out);
    TEST_NEAR(lme_dm_trace(rho_ch_out), 1.0, EPS, "depol output trace = 1");
    TEST(lme_dm_purity(rho_ch_out) < 1.0, "depol reduces purity");

    /* ================================================================
     * L6: Choi-Jamiolkowski
     * ================================================================ */
    printf("--- L6: Choi Matrix ---\n");

    LMEChoiMatrix* choi = lme_choi_from_kraus(ad_ch);
    TEST(choi != NULL, "Choi matrix created");
    TEST(choi->dim_choi == 4, "Choi dim = n^2");

    /* ================================================================
     * L4: Spohn Condition
     * ================================================================ */
    printf("--- L4: Spohn Theorem ---\n");

    int cdim;
    bool spohn = lme_spohn_condition_check(L, &cdim, EPS);
    (void)spohn;
    printf("  Commutant dimension: %d\n", cdim);

    /* ================================================================
     * L7: Thermal State
     * ================================================================ */
    printf("--- L7: Thermal State ---\n");

    LMEDensityMatrix* rho_th = lme_steady_thermal(H, 1.0);
    TEST(rho_th != NULL, "thermal state created");
    TEST_NEAR(lme_dm_trace(rho_th), 1.0, EPS, "thermal state trace = 1");
    double T_eff = lme_steady_effective_temperature(rho_th, H);
    printf("  Effective temperature: %.3f K\n", T_eff);

    /* ================================================================
     * L8: Time-Dependent Jump Operators
     * ================================================================ */
    printf("--- L8: Time-Dependent Jump Ops ---\n");

    LMEJumpOperator* base = lme_jo_create_sigma_x(1.0);
    double amp_param[3] = {1.0, 0.5, 2.0};
    LMETimeDependentJO* tdjo = lme_tdjo_create(base, lme_amplitude_gaussian,
        amp_param, "Gaussian envelope");
    TEST(tdjo != NULL, "time-dependent JO created");

    LMEJumpOperator* result_jo = lme_jo_create(2);
    lme_tdjo_evaluate(tdjo, 0.5, result_jo);
    TEST(result_jo != NULL, "tdjo evaluated");

    /* ================================================================
     * L8: TCL Generator
     * ================================================================ */
    printf("--- L8: TCL Generator ---\n");

    LMETCLGenerator* tcl = lme_tcl_create(4);
    TEST(tcl != NULL, "TCL generator created");
    lme_tcl_evaluate_rates(tcl, 0.0);

    /* ================================================================
     * L7: Pauli Error Channel (QEC application)
     * ================================================================ */
    printf("--- L7: Pauli Error Channel ---\n");

    LMEKrausChannel* pauli_ch = lme_channel_pauli_error(0.01, 0.01, 0.01);
    TEST(pauli_ch != NULL, "Pauli error channel created");

    /* ================================================================
     * Cleanup
     * ================================================================ */
    lme_dm_free(dm2);
    lme_dm_free(rho_a);
    lme_dm_free(rho_b);
    lme_dm_free(rho_ev);
    lme_dm_free(rho_final);
    lme_dm_free(rho_trot);
    lme_dm_free(rho_strang);
    lme_dm_free(rho_suz4);
    lme_dm_free(rho_ch_in);
    lme_dm_free(rho_ch_out);
    lme_dm_free(rho_th);
    lme_hop_free(H);
    lme_jo_free(Lz);
    lme_jo_free(La);
    lme_jo_free(L_custom);
    lme_jo_free(base);
    lme_jo_free(result_jo);
    lme_liouvillian_free(L);
    lme_record_free(rec);
    lme_steady_result_free(ss);
    lme_kraus_free(ad_ch);
    lme_kraus_free(deph_ch);
    lme_kraus_free(depol_ch);
    lme_kraus_free(pauli_ch);
    lme_choi_free(choi);
    lme_tdjo_free(tdjo);
    lme_tcl_free(tcl);

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
