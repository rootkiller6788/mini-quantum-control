#include "qsm_core.h"
#include "qsm_evolution.h"
#include "qsm_control.h"
#include "qsm_adiabatic.h"
#include "qsm_composite.h"
#include "qsm_measurement.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>

#define EPS 1e-9

/* Forward declarations from qsm_tomography.c */
typedef struct {
    double population_00;
    double population_11;
    double coherence_term;
    double bell_fidelity;
    double concurrence;
    double negativity;
} QSMBellStateMetrics;
typedef struct {
    double chsh_s;
    bool violates_bell;
    double violation_margin;
} QSMBellTestResult;

QSMBellStateMetrics qsm_compute_bell_metrics(const QSMDensityMatrix* rho, int bell_type);
QSMBellTestResult qsm_chsh_test(QSMDensityMatrix* rho);
double qsm_entanglement_witness(QSMDensityMatrix* rho, int witness_type);
void qsm_apply_depolarizing_channel(QSMDensityMatrix* rho, double p);
void qsm_apply_dephasing_channel(QSMDensityMatrix* rho, double p);
void qsm_apply_amplitude_damping(QSMDensityMatrix* rho, double gamma);
QSMState* qsm_ghz_state_create(int num_qubits);
QSMState* qsm_w_state_create(int num_qubits);
double qsm_ghz_fidelity(QSMDensityMatrix* rho);

int main(void) {
    /* ============================================================
     * L1: Core Definitions — State creation and basic operations
     * ============================================================ */
    printf("=== L1: Core State Operations ===\n");
    QSMState* psi = qsm_state_create(2);
    assert(psi);
    assert(psi->dimension == 2);
    qsm_state_set_computational(psi, 0);
    assert(fabs(creal(psi->amplitudes[0]) - 1.0) < EPS);
    assert(fabs(cimag(psi->amplitudes[0])) < EPS);
    assert(fabs(creal(psi->amplitudes[1])) < EPS);
    assert(qsm_state_norm(psi) == 1.0);

    QSMState* psi2 = qsm_state_create(2);
    qsm_state_set_computational(psi2, 1);
    assert(fabs(creal(psi2->amplitudes[0])) < EPS);
    assert(fabs(creal(psi2->amplitudes[1]) - 1.0) < EPS);

    QSMState* uni = qsm_state_create(3);
    qsm_state_set_uniform(uni);
    double nrm = qsm_state_norm(uni);
    assert(fabs(nrm - 1.0) < EPS);

    QSMState* rnd = qsm_state_create(4);
    qsm_state_set_random_pure(rnd);
    assert(fabs(qsm_state_norm(rnd) - 1.0) < 1e-8);

    /* Inner product */
    QSMComplex ip = qsm_inner_product(psi, psi2);
    assert(fabs(creal(ip)) < EPS); /* ⟨0|1⟩ = 0 */
    double fid = qsm_fidelity_pure(psi, psi2);
    assert(fid < EPS);

    /* ============================================================
     * L2: Density Matrix Operations
     * ============================================================ */
    printf("=== L2: Density Matrix Operations ===\n");
    QSMDensityMatrix* dm = qsm_dm_from_state(psi);
    assert(dm);
    assert(fabs(qsm_dm_trace(dm) - 1.0) < EPS);
    assert(fabs(qsm_dm_purity(dm) - 1.0) < EPS);
    assert(qsm_dm_classify(dm) == QSM_PURE);
    assert(qsm_dm_is_valid(dm));

    QSMDensityMatrix* dm2 = qsm_dm_from_state(psi2);
    double f_dm = qsm_fidelity_dm(dm, dm2);
    assert(f_dm < EPS);

    double S = qsm_von_neumann_entropy(dm);
    assert(fabs(S) < EPS); /* Pure state has zero entropy */

    /* Mixed state via depolarization */
    qsm_apply_depolarizing_channel(dm, 0.5);
    double purity_mixed = qsm_dm_purity(dm);
    assert(purity_mixed < 1.0);
    double S_mixed = qsm_von_neumann_entropy(dm);
    assert(S_mixed > 0);

    /* ============================================================
     * L3: Operator Operations
     * ============================================================ */
    printf("=== L3: Operator Operations ===\n");
    QSMOperator* H = qsm_op_create(2);
    qsm_op_set_identity(H);
    assert(qsm_op_is_hermitian(H));
    assert(qsm_op_is_unitary(H));

    /* Pauli matrices */
    QSMPauliSet* pauli = qsm_pauli_create();
    assert(pauli);
    QSMOperator* sx = qsm_pauli_to_operator(pauli, 1);
    assert(qsm_op_is_hermitian(sx));
    QSMOperator* sy = qsm_pauli_to_operator(pauli, 2);
    QSMOperator* sz = qsm_pauli_to_operator(pauli, 3);

    /* Commutator [σ_x, σ_y] = 2iσ_z */
    QSMOperator* comm = qsm_op_create(2);
    qsm_op_commutator(comm, sx, sy);
    /* comm should be 2i σ_z = [[2i, 0], [0, -2i]] */
    assert(fabs(creal(comm->data[0]) - 0.0) < EPS);
    assert(fabs(cimag(comm->data[0]) - 2.0) < EPS);
    assert(fabs(creal(comm->data[3]) - 0.0) < EPS);
    assert(fabs(cimag(comm->data[3]) + 2.0) < EPS);

    /* Operator multiplication I * I = I */
    QSMOperator* prod = qsm_op_create(2);
    qsm_op_mul(prod, H, H);
    assert(fabs(creal(prod->data[0]) - 1.0) < EPS);
    assert(fabs(creal(prod->data[3]) - 1.0) < EPS);
    qsm_op_free(prod);

    /* ============================================================
     * L4: Fundamental Theorems — Schrödinger & Liouville
     * ============================================================ */
    printf("=== L4: Evolution ===\n");

    /* Z-rotation by on |0⟩ → should give |0⟩ up to global phase */
    QSMState* psi3 = qsm_state_create(2);
    qsm_state_set_computational(psi3, 0);
    QSMOperator* Hz = qsm_op_create(2);
    Hz->data[0] = 1.0; Hz->data[3] = -1.0; /* σ_z */
    qsm_schrodinger_step_exact(psi3, Hz, 0.1, 1.0);
    /* |0⟩ should remain |0⟩ up to a phase: |⟨0|ψ⟩| = 1 */
    double mag_a0 = sqrt(creal(psi3->amplitudes[0])*creal(psi3->amplitudes[0])
                       + cimag(psi3->amplitudes[0])*cimag(psi3->amplitudes[0]));
    assert(fabs(mag_a0 - 1.0) < 1e-6);
    assert(fabs(qsm_state_norm(psi3) - 1.0) < 1e-6);

    /* Hadamard: from |0⟩ to (|0⟩+|1⟩)/√2 */
    QSMOperator* H_had = qsm_op_create(2);
    double is2 = 1.0/sqrt(2.0);
    H_had->data[0] = is2; H_had->data[1] = is2;
    H_had->data[2] = is2; H_had->data[3] = -is2;
    QSMState* psi_h = qsm_state_create(2);
    qsm_state_set_computational(psi_h, 0);
    qsm_schrodinger_step_exact(psi_h, H_had, QSM_PI, 1.0); /* Not how Hadamard works actually */
    /* Reset and use matrix multiplication instead */
    qsm_state_set_computational(psi_h, 0);
    /* Apply H manually via operator */
    QSMState* tmp = qsm_state_create(2);
    for (int i = 0; i < 2; i++) {
        tmp->amplitudes[i] = 0;
        for (int j = 0; j < 2; j++)
            tmp->amplitudes[i] += H_had->data[i * 2 + j] * psi_h->amplitudes[j];
    }
    assert(fabs(creal(tmp->amplitudes[0]) - is2) < EPS);
    assert(fabs(creal(tmp->amplitudes[1]) - is2) < EPS);

    /* Liouville-von Neumann evolution preserves trace */
    QSMState* ps = qsm_state_create(2);
    qsm_state_set_computational(ps, 0);
    QSMDensityMatrix* dm3 = qsm_dm_from_state(ps);
    QSMDensityMatrix* dm3_next = qsm_dm_create(2);
    QSMOperator* H0 = qsm_op_create(2);
    H0->data[0] = 0.0; H0->data[3] = 2.0; /* Hamiltonian with eigenval 0,2 */
    qsm_liouville_step(dm3, H0, 0.01, 1.0, dm3_next);
    double tr_after = qsm_dm_trace(dm3_next);
    assert(fabs(tr_after - 1.0) < 1e-6);

    /* Heisenberg uncertainty: [σ_x, σ_z] = -2iσ_y , expect |⟨[σ_x,σ_z]⟩|/2 = 1 for |0⟩ */
    double dA, dB, comm_exp;
    QSMPauliSet* p2 = qsm_pauli_create();
    QSMOperator* op_x = qsm_pauli_to_operator(p2, 1);
    QSMOperator* op_z = qsm_pauli_to_operator(p2, 3);
    qsm_heisenberg_uncertainty(ps, op_x, op_z, &dA, &dB, &comm_exp);
    assert(dA * dB >= 0.5 * fabs(comm_exp) - 1e-6);

    /* Quantum speed limit */
    double tau = qsm_quantum_speed_limit(0.9, 1.0, 0.5);
    assert(tau > 0);

    /* ============================================================
     * L5: Control Algorithms
     * ============================================================ */
    printf("=== L5: Control Algorithms ===\n");

    /* Set up control system: qubit with H₀=σ_z, H_c=σ_x */
    QSMControlSystem* csys = qsm_control_system_create(2);
    csys->H0->data[0] = 1.0; csys->H0->data[3] = -1.0; /* σ_z as drift */
    QSMOperator* Hc_x = qsm_op_create(2);
    Hc_x->data[1] = 1.0; Hc_x->data[2] = 1.0; /* σ_x as control */
    qsm_control_add_hamiltonian(csys, Hc_x);
    assert(csys->num_controls == 1);

    qsm_state_set_computational(csys->initial, 0);
    qsm_state_set_computational(csys->target, 1);

    /* GRAPE optimization */
    QSMGRAPEConfig gcfg = qsm_grape_config_default(10, 2.0);
    gcfg.max_iterations = 50;
    gcfg.verbose = false;
    QSMGRAPEResult* gres = qsm_grape_optimize(csys, &gcfg);
    assert(gres);
    assert(gres->iterations_used > 0);
    assert(gres->best_fidelity >= 0.0);

    /* Krotov optimization */
    QSMKrotovConfig kcfg = qsm_krotov_config_default(10, 2.0);
    kcfg.max_iterations = 30;
    QSMKrotovResult* kres = qsm_krotov_optimize(csys, &kcfg);
    assert(kres);
    assert(kres->iterations_used > 0);

    /* CRAB optimization */
    QSMCRABConfig ccfg = qsm_crab_config_default(5);
    ccfg.max_iterations = 30;
    QSMCRABResult* cres = qsm_crab_optimize(csys, &ccfg);
    assert(cres);
    assert(cres->iterations_used > 0);

    /* Lyapunov control */
    QSMLyapunovConfig lcfg = qsm_lyapunov_config_default();
    lcfg.num_time_steps = 100;
    lcfg.total_time = 2.0;
    QSMLyapunovResult* lres = qsm_lyapunov_control(csys, &lcfg);
    assert(lres);
    assert(lres->final_fidelity >= 0.0);

    /* ============================================================
     * L5b: Adiabatic Protocols — STIRAP
     * ============================================================ */
    printf("=== L5b: Adiabatic Protocols ===\n");

    QSMStirapConfig scfg = qsm_stirap_config_default();
    scfg.num_steps = 100;
    scfg.total_time = 5.0;
    QSMStirapResult* sres = qsm_stirap_simulate(&scfg);
    assert(sres);
    assert(sres->final_transfer >= 0.0);

    QSMState* ds = qsm_state_create(3);
    qsm_stirap_dark_state(&scfg, 2.5, ds);
    assert(fabs(qsm_state_norm(ds) - 1.0) < EPS);

    /* Landau-Zener */
    double pg, pe;
    qsm_landau_zener_probability(0.5, 1.0, &pe, &pg);
    assert(pg >= 0 && pg <= 1.0);
    assert(pe >= 0 && pe <= 1.0);

    /* ============================================================
     * L5c: Composite Pulses & Dynamical Decoupling
     * ============================================================ */
    printf("=== L5c: Composite Pulses & DD ===\n");

    QSMCompositeSequence* bb1 = qsm_composite_bb1();
    assert(bb1);
    assert(bb1->num_pulses == 4);
    QSMState* qb = qsm_state_create(2);
    qsm_state_set_computational(qb, 0);
    qsm_composite_apply(bb1, qb, 0.0);
    double nrm_after = qsm_state_norm(qb);
    assert(nrm_after > 0.99);

    QSMCompositeSequence* corpse = qsm_composite_corpse();
    assert(corpse);
    QSMCompositeSequence* scrof = qsm_composite_scrofulous();
    assert(scrof);

    /* Dynamical decoupling */
    QSMDDSequence* dd_cpmg = qsm_dd_cpmg(4, 1.0);
    assert(dd_cpmg);
    assert(dd_cpmg->num_pulses == 4);
    QSMDDSequence* dd_xy4 = qsm_dd_xy4(2, 1.0);
    assert(dd_xy4);
    QSMDDSequence* dd_udd = qsm_dd_udd(5, 1.0);
    assert(dd_udd);

    QSMDensityMatrix* rho_dd = qsm_dm_create(2);
    rho_dd->data[0] = 0.5; rho_dd->data[1] = 0.5;
    rho_dd->data[2] = 0.5; rho_dd->data[3] = 0.5;
    rho_dd->trace = 1.0; rho_dd->purity = 1.0;
    QSMDDResult* dd_res = qsm_dd_apply(dd_xy4, rho_dd, NULL, NULL, 0, 1.0, 20);
    assert(dd_res);
    assert(dd_res->num_samples == 20);

    /* ============================================================
     * L6: Canonical Problems — State Preparation & Measurement
     * ============================================================ */
    printf("=== L6: State Preparation & Measurement ===\n");

    /* Bell state preparation */
    QSMState* bell = qsm_state_create(4);
    bell->amplitudes[0] = 1.0/sqrt(2.0);
    bell->amplitudes[3] = 1.0/sqrt(2.0);
    bell->norm = 1.0; bell->normalized = true;
    QSMDensityMatrix* dm_bell = qsm_dm_from_state(bell);
    assert(qsm_dm_is_valid(dm_bell));
    QSMBellStateMetrics bm = qsm_compute_bell_metrics(dm_bell, 0);
    assert(bm.bell_fidelity > 0.99);

    /* CHSH test */
    QSMBellTestResult chsh = qsm_chsh_test(dm_bell);
    assert(chsh.violates_bell); /* Bell states violate CHSH */
    assert(chsh.chsh_s > 2.0);

    /* Entanglement witness */
    double ew = qsm_entanglement_witness(dm_bell, 0);
    assert(ew < 0); /* Negative witness → entangled */

    /* GHZ state */
    QSMState* ghz2 = qsm_ghz_state_create(2);
    assert(fabs(qsm_state_norm(ghz2) - 1.0) < EPS);

    /* W state */
    QSMState* w3 = qsm_w_state_create(3);
    assert(fabs(qsm_state_norm(w3) - 1.0) < EPS);

    /* Measurement */
    QSMProjectiveMeasurement* z_meas = qsm_measurement_create_zbasis(2);
    assert(z_meas);
    QSMMeasurementOutcome outcome;
    int meas_res = qsm_measure_simulate(dm3, z_meas, &outcome);
    assert(meas_res >= 0 && meas_res < 2);

    QSMDensityMatrix* post = qsm_measure_post_state(dm3, z_meas, 0);
    assert(post);
    assert(qsm_dm_is_valid(post));

    /* Tomography */
    QSMDensityMatrix* rho_ref = qsm_dm_create(2);
    rho_ref->data[0] = 0.7; rho_ref->data[3] = 0.3;
    rho_ref->trace = 1.0; rho_ref->purity = 0.58; rho_ref->class = QSM_MIXED;
    QSMTomographyData* tdata = qsm_tomography_generate_data(rho_ref, 100);
    assert(tdata);
    QSMTomographyResult* tres = qsm_tomography_linear_inversion(tdata);
    assert(tres);
    assert(tres->converged);

    /* ============================================================
     * L7: Noise Channels
     * ============================================================ */
    printf("=== L7: Noise Channels ===\n");

    QSMDensityMatrix* rho_noise = qsm_dm_create(2);
    rho_noise->data[0] = 1.0;
    rho_noise->trace = 1.0; rho_noise->purity = 1.0;
    qsm_apply_dephasing_channel(rho_noise, 0.3);
    double off_diag = sqrt(creal(rho_noise->data[1])*creal(rho_noise->data[1]) +
                            cimag(rho_noise->data[1])*cimag(rho_noise->data[1]));
    assert(off_diag < 1e-6); /* |0⟩⟨0| has no off-diagonal */

    QSMDensityMatrix* rho_coh = qsm_dm_create(2);
    rho_coh->data[0] = 0.5; rho_coh->data[1] = 0.5;
    rho_coh->data[2] = 0.5; rho_coh->data[3] = 0.5;
    rho_coh->trace = 1.0; rho_coh->purity = 1.0;
    qsm_apply_dephasing_channel(rho_coh, 0.3);
    double off_after = sqrt(creal(rho_coh->data[1])*creal(rho_coh->data[1]) +
                             cimag(rho_coh->data[1])*cimag(rho_coh->data[1]));
    assert(off_after < 0.5); /* Coherence reduced */

    /* Amplitude damping */
    QSMDensityMatrix* rho_ad = qsm_dm_create(2);
    rho_ad->data[3] = 1.0; /* |1⟩⟨1| */
    rho_ad->trace = 1.0; rho_ad->purity = 1.0;
    qsm_apply_amplitude_damping(rho_ad, 0.5);
    assert(creal(rho_ad->data[0]) > 0); /* Population partially transferred to |0⟩ */

    /* ============================================================
     * Cleanup
     * ============================================================ */
    qsm_state_free(psi); qsm_state_free(psi2); qsm_state_free(psi3);
    qsm_state_free(psi_h); qsm_state_free(ps); qsm_state_free(tmp);
    qsm_state_free(uni); qsm_state_free(rnd);
    qsm_state_free(qb); qsm_state_free(bell); qsm_state_free(ghz2);
    qsm_state_free(w3); qsm_state_free(ds);

    qsm_dm_free(dm); qsm_dm_free(dm2); qsm_dm_free(dm_bell);
    qsm_dm_free(dm3); qsm_dm_free(dm3_next); qsm_dm_free(post);
    qsm_dm_free(rho_dd); qsm_dm_free(rho_ref); qsm_dm_free(rho_noise);
    qsm_dm_free(rho_coh); qsm_dm_free(rho_ad);

    qsm_op_free(H); qsm_op_free(Hz); qsm_op_free(H_had); qsm_op_free(H0);
    qsm_op_free(sx); qsm_op_free(sy); qsm_op_free(sz); qsm_op_free(comm);
    qsm_op_free(op_x); qsm_op_free(op_z);

    qsm_pauli_free(pauli); qsm_pauli_free(p2);

    qsm_grape_result_free(gres);
    qsm_krotov_result_free(kres);
    qsm_crab_result_free(cres);
    qsm_lyapunov_result_free(lres);
    qsm_stirap_result_free(sres);

    qsm_composite_sequence_free(bb1);
    qsm_composite_sequence_free(corpse);
    qsm_composite_sequence_free(scrof);
    qsm_dd_sequence_free(dd_cpmg);
    qsm_dd_sequence_free(dd_xy4);
    qsm_dd_sequence_free(dd_udd);
    qsm_dd_result_free(dd_res);

    qsm_measurement_free(z_meas);
    qsm_tomography_data_free(tdata);
    qsm_tomography_result_free(tres);

    qsm_control_system_free(csys);

    printf("\nAll tests passed successfully.\n");
    return 0;
}
