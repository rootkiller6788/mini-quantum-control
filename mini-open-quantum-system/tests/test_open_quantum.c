#include "oqs_core.h"
#include "oqs_master_equation.h"
#include "oqs_quantum_channel.h"
#include "oqs_decoherence.h"
#include "oqs_trajectories.h"
#include "oqs_spin_boson.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define EPS 1e-9

int main(void) {
    printf("=== L1: Core Definitions - Density Matrix ===\n");
    OQSDensityMatrix* rho = oqs_dm_create(2);
    assert(rho); assert(rho->dimension == 2);
    oqs_dm_set_pure(rho, 0);
    assert(fabs(oqs_dm_trace(rho) - 1.0) < EPS);
    assert(fabs(oqs_dm_purity(rho) - 1.0) < EPS);
    assert(oqs_dm_is_valid(rho));
    assert(oqs_dm_is_hermitian(rho));
    assert(oqs_dm_is_positive(rho));

    /* Max mixed state: rho = I/2 */
    oqs_dm_set_max_mixed(rho);
    assert(fabs(oqs_dm_trace(rho) - 1.0) < EPS);
    assert(fabs(oqs_dm_purity(rho) - 0.5) < EPS);
    assert(oqs_dm_is_valid);

    /* Von Neumann entropy: pure = 0, max mixed = log2(2) = 1 */
    OQSDensityMatrix* pure_rho = oqs_dm_create(2);
    oqs_dm_set_pure(pure_rho, 1);
    double S_pure = oqs_dm_vn_entropy(pure_rho);
    assert(fabs(S_pure) < EPS);

    OQSDensityMatrix* mm_rho = oqs_dm_create(2);
    oqs_dm_set_max_mixed(mm_rho);
    double S_mm = oqs_dm_vn_entropy(mm_rho);
    assert(fabs(S_mm - 1.0) < 0.01);

    printf("=== L1: Bloch Vector ===\n");
    OQSBlochVector bv_in = {0.0, 0.0, 1.0, 1.0};
    OQSDensityMatrix* dm_bloch = oqs_dm_create(2);
    oqs_dm_from_bloch(&bv_in, dm_bloch);
    assert(fabs(creal(dm_bloch->data[0]) - 1.0) < EPS);
    OQSBlochVector bv_out;
    oqs_dm_to_bloch(dm_bloch, &bv_out);
    assert(fabs(bv_out.z - 1.0) < EPS);
    assert(fabs(bv_out.r - 1.0) < EPS);

    printf("=== L2: Partial Trace ===\n");
    OQSDensityMatrix* bell = oqs_dm_create(4);
    bell->data[0] = 0.5; bell->data[3] = 0.5;
    bell->data[12] = 0.5; bell->data[15] = 0.5;
    bell->trace = 1.0; bell->purity = 1.0; bell->is_physical = true;
    OQSDensityMatrix* rho_A = oqs_partial_trace(bell, 2, 0);
    assert(rho_A);
    assert(rho_A->dimension == 2);
    assert(fabs(oqs_dm_trace(rho_A) - 1.0) < EPS);

    printf("=== L3: Operator Algebra ===\n");
    OQSOperator* op_a = oqs_op_create(2);
    oqs_op_set_pauli(op_a, 1); /* sigma_x */
    assert(oqs_op_is_hermitian(op_a));
    OQSOperator* op_b = oqs_op_create(2);
    oqs_op_set_pauli(op_b, 3); /* sigma_z */
    OQSOperator* comm = oqs_op_create(2);
    oqs_op_commutator(comm, op_a, op_b);
    /* [sigma_x, sigma_z] = -2i sigma_y */
    double c01_real = creal(comm->data[1]);
    assert(fabs(c01_real + 2.0) < 0.01);
    assert(oqs_op_is_unitary(op_a));

    OQSOperator* had = oqs_op_create(2);
    oqs_op_set_hadamard(had);
    assert(oqs_op_is_hermitian(had));

    /* Eigenvalue decomposition */
    OQSOperator* H_test = oqs_op_create(2);
    H_test->data[0] = 1.0; H_test->data[3] = -1.0;
    int n_eig = oqs_op_eigendecompose(H_test);
    assert(n_eig == 2);
    assert(fabs(H_test->eigenvalues[0] + 1.0) < EPS || fabs(H_test->eigenvalues[0] - 1.0) < EPS);
    assert(fabs(H_test->eigenvalues[1] + 1.0) < EPS || fabs(H_test->eigenvalues[1] - 1.0) < EPS);

    printf("=== L4: Fidelity and Distance Measures ===\n");
    OQSDensityMatrix* a = oqs_dm_create(2);
    OQSDensityMatrix* b = oqs_dm_create(2);
    oqs_dm_set_pure(a, 0); oqs_dm_set_pure(b, 0);
    double F = oqs_fidelity(a, b);
    assert(fabs(F - 1.0) < EPS);
    double td = oqs_trace_distance(a, b);
    assert(fabs(td) < EPS);
    double hsd = oqs_hilbert_schmidt_dist(a, b);
    assert(fabs(hsd) < EPS);
    double bd = oqs_bures_distance(a, b);
    assert(fabs(bd) < EPS);

    oqs_dm_set_pure(b, 1);
    F = oqs_fidelity(a, b);
    assert(fabs(F) < EPS);
    td = oqs_trace_distance(a, b);
    assert(fabs(td - 1.0) < EPS);

    printf("=== L5: Master Equation Integration ===\n");
    OQSOperator* H = oqs_op_create(2);
    H->data[0] = 1.0; H->data[3] = -1.0;
    OQSMasterEqConfig* cfg = oqs_me_config_create_lindblad(1);
    cfg->H_sys = H;
    OQSOperator* L_op = oqs_op_create(2);
    L_op->data[2] = 1.0; /* sigma_- */
    oqs_me_add_lindblad(cfg, L_op, 0.1, false);
    oqs_me_set_time_grid(cfg, 0.0, 1.0, 10);

    OQSDensityMatrix* rho0 = oqs_dm_create(2);
    oqs_dm_set_pure(rho0, 1); /* excited state */
    OQSEvolutionResult* ev = oqs_me_evolve(rho0, cfg, OQS_SOLVER_RK4);
    assert(ev); assert(ev->num_steps == 11);
    assert(ev->final_trace > 0.9 && ev->final_trace < 1.1);

    /* Steady state */
    OQSLiouvillian* L = oqs_liouvillian_create(2);
    OQSSteadyStateConfig ss_cfg = {1000, 1e-8, false, false, 10, false};
    OQSSteadyState* ss = oqs_me_steady_state(L, &ss_cfg);
    assert(ss);

    printf("=== L6: Quantum Channels ===\n");
    OQSKrausChannel* ch_ad = oqs_channel_amplitude_damping(0.3);
    assert(ch_ad); assert(ch_ad->num_ops == 2);
    assert(oqs_kraus_check_trace_preserving(ch_ad));
    OQSDensityMatrix* rho_ch = oqs_dm_create(2);
    oqs_dm_set_pure(rho_ch, 1);
    OQSDensityMatrix* rho_ch_out = oqs_dm_create(2);
    oqs_kraus_apply(ch_ad, rho_ch, rho_ch_out);
    assert(creal(rho_ch_out->data[0]) > 0);

    /* Dephasing channel */
    OQSKrausChannel* ch_dp = oqs_channel_dephasing(0.5);
    assert(ch_dp);
    assert(oqs_kraus_check_unital(ch_dp));

    /* Depolarizing channel */
    OQSKrausChannel* ch_dep = oqs_channel_depolarizing(0.5);
    assert(ch_dep); assert(ch_dep->num_ops == 4);

    /* Choi matrix */
    OQSChoiMatrix* J = oqs_choi_from_kraus(ch_ad);
    assert(J); assert(J->is_cptp);
    OQSKrausChannel* ch_reconstructed = oqs_kraus_from_choi(J);
    assert(ch_reconstructed);

    /* Stinespring dilation */
    OQSStinespringDilation* sd = oqs_stinespring_from_kraus(ch_ad);
    assert(sd); assert(sd->env_dim == 2);

    printf("=== L7: Decoherence Operations ===\n");
    OQSKrausChannel* ch_comb = oqs_decoherence_combined(1e-6, 1e-6, 1e-8);
    assert(ch_comb);

    OQSDecoherenceTimes dt_times = {1e-6, 0.5e-6, 0.4e-6, 1e6, 1e9, 0.01};
    OQSDensityMatrix* rho_deco = oqs_dm_create(2);
    oqs_dm_set_pure(rho_deco, 0);
    oqs_decoherence_apply(rho_deco, &dt_times, 1e-9);

    /* DFS */
    OQSOperator* H_int = oqs_op_create(2);
    oqs_op_set_pauli(H_int, 3);
    OQSDecoherenceFreeSubspace* dfs = oqs_dfs_find(H_int, 1);
    assert(dfs); assert(dfs->dfs_dimension == 2);

    /* Pointer states */
    OQSBath bath = {OQS_BATH_OHMIC, OQS_REGIME_MARKOVIAN, NULL, 0.01, 0.01*OQS_KB, 1.0, 0.1};
    OQSPointerStates* ptrs = oqs_pointer_states_compute(H, H_int, &bath);
    assert(ptrs); assert(ptrs->num_pointers == 2);

    /* DD sequences */
    OQSDDSequence* dd_cpmg = oqs_dd_create_cpmg(4, 1.0);
    assert(dd_cpmg); assert(dd_cpmg->num_pulses == 8);
    OQSDDSequence* dd_xy4 = oqs_dd_create_xy4(2, 1.0);
    assert(dd_xy4);
    OQSDDSequence* dd_udd = oqs_dd_create_udd(5, 1.0);
    assert(dd_udd);
    double ff = oqs_dd_filter_function(dd_cpmg, 1.0);
    assert(ff >= 0);

    printf("=== L8: Quantum Trajectories ===\n");
    OQSStateVector* psi0 = oqs_sv_create(2);
    oqs_sv_set_basis(psi0, 1);
    assert(fabs(oqs_sv_norm(psi0) - 1.0) < EPS);

    OQSCollapseOp cops[1];
    cops[0].L = oqs_op_create(2);
    cops[0].L->data[2] = 1.0;
    cops[0].gamma = 0.1; cops[0].is_hermitian = false;

    OQSEffectiveHamiltonian* heff = oqs_eff_hamiltonian_create(H, cops, 1);
    assert(heff); assert(heff->is_constructed);

    OQSMCWFConfig mcfg = oqs_mcwf_config_default();
    mcfg.max_trajectories = 5;
    mcfg.max_time_steps = 50;
    mcfg.total_time = 0.5;

    OQSTrajectory traj;
    oqs_mcwf_single_trajectory(psi0, heff, &mcfg, &traj);
    assert(traj.num_steps == 51);
    oqs_trajectory_free(&traj);

    OQSMCWFEnsemble* ens = oqs_mcwf_evolve(psi0, heff, &mcfg);
    assert(ens); assert(ens->num_trajectories == 5);

    double jp = oqs_jump_probability(psi0, &cops[0], 0.01);
    assert(jp >= 0.0);

    OQSWaitingTimeDist* wtd = oqs_waiting_time_distribution(psi0, heff, 10.0, 20);
    assert(wtd); assert(wtd->jump_rate >= 0);

    printf("=== L9: Spin-Boson Model ===\n");
    OQSSpectralDensity* J_sb = oqs_spectral_density_create(OQS_BATH_OHMIC, 1.0, 1e9, 1e-3, 0.01, 100);
    assert(J_sb); assert(J_sb->num_points == 100);

    double J_w0 = oqs_spectral_density_eval(J_sb, 1e8);
    assert(J_w0 >= 0);

    double g_up, g_down, g_phi;
    int n_rates = oqs_spin_boson_lindblad_rates(J_sb, 1e9, 0.01, &g_up, &g_down, &g_phi);
    assert(n_rates == 3); assert(g_down > g_up);

    OQSBathCorrelation* corr = oqs_bath_correlation_from_J(J_sb, 0.01, 1e-8, 50);
    assert(corr); assert(corr->correlation_time >= 0);

    OQSSpinBosonParams sbp = {0.0, 1e9, 1e9, 0.0, 1e9};
    OQSOperator* H_sb = oqs_op_create(2);
    oqs_spin_boson_hamiltonian(&sbp, H_sb);
    assert(fabs(creal(H_sb->data[1]) - 0.5e9) < EPS);

    OQSCaldeiraLeggett* cl = oqs_caldeira_leggett_create(1e-27, 1e6, 1e9, 0.01);
    assert(cl);

    OQSPolaronParams* pp = oqs_polaron_transform(&sbp, J_sb);
    assert(pp); assert(pp->reorg_energy >= 0);

    /* Cleanup */
    oqs_dm_free(rho); oqs_dm_free(pure_rho); oqs_dm_free(mm_rho);
    oqs_dm_free(dm_bloch); oqs_dm_free(bell); oqs_dm_free(rho_A);
    oqs_dm_free(a); oqs_dm_free(b); oqs_dm_free(rho0); oqs_dm_free(rho_ch);
    oqs_dm_free(rho_ch_out); oqs_dm_free(rho_deco);
    oqs_op_free(op_a); oqs_op_free(op_b); oqs_op_free(comm); oqs_op_free(had);
    oqs_op_free(H_test); oqs_op_free(H); oqs_op_free(L_op); oqs_op_free(H_int);
    oqs_op_free(H_sb);
    oqs_me_config_free(cfg); oqs_me_evolution_free(ev); oqs_liouvillian_free(L);
    oqs_me_steady_state_free(ss);
    oqs_kraus_free(ch_ad); oqs_kraus_free(ch_dp); oqs_kraus_free(ch_dep);
    oqs_kraus_free(ch_reconstructed); oqs_kraus_free(ch_comb);
    oqs_choi_free(J); oqs_stinespring_free(sd);
    oqs_dfs_free(dfs); oqs_pointer_states_free(ptrs);
    oqs_dd_free(dd_cpmg); oqs_dd_free(dd_xy4); oqs_dd_free(dd_udd);
    oqs_sv_free(psi0);
    oqs_op_free(cops[0].L);
    oqs_eff_hamiltonian_free(heff);
    oqs_mcwf_ensemble_free(ens);
    oqs_waiting_time_free(wtd);
    oqs_spectral_density_free(J_sb);
    oqs_bath_correlation_free(corr);
    oqs_caldeira_leggett_free(cl);
    oqs_polaron_params_free(pp);

    printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}

