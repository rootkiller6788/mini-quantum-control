#include "qsm_core.h"
#include "qsm_evolution.h"
#include "qsm_measurement.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Forward declarations from qsm_tomography.c */
typedef struct {
    double population_00; double population_11; double coherence_term;
    double bell_fidelity; double concurrence; double negativity;
} QSMBellStateMetrics;
typedef struct {
    double chsh_s; bool violates_bell; double violation_margin;
} QSMBellTestResult;
QSMBellStateMetrics qsm_compute_bell_metrics(QSMDensityMatrix* rho, int bell_type);
QSMBellTestResult qsm_chsh_test(QSMDensityMatrix* rho);
double qsm_entanglement_witness(QSMDensityMatrix* rho, int witness_type);
void qsm_apply_depolarizing_channel(QSMDensityMatrix* rho, double p);
void qsm_apply_dephasing_channel(QSMDensityMatrix* rho, double p);
QSMState* qsm_ghz_state_create(int num_qubits);
QSMState* qsm_w_state_create(int num_qubits);
double qsm_ghz_fidelity(QSMDensityMatrix* rho);

/* ============================================================================
 * Example: Bell State Preparation and Entanglement Verification
 *
 * Prepare the four Bell states and verify their entanglement properties
 * via fidelity, concurrence, CHSH violation, and entanglement witnesses.
 * Demonstrate decoherence effects on entanglement.
 *
 * Application: Quantum communication, quantum cryptography (E91 protocol),
 * quantum teleportation, and superdense coding.
 * ============================================================================ */

int main(void) {
    printf("=== Bell State Preparation & Entanglement Verification ===\n\n");

    /* Prepare |Φ⁺⟩ = (|00⟩ + |11⟩)/√2 */
    QSMState* phi_plus = qsm_state_create(4);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    phi_plus->amplitudes[0] = inv_sqrt2;
    phi_plus->amplitudes[3] = inv_sqrt2;
    phi_plus->norm = 1.0; phi_plus->normalized = true;

    QSMDensityMatrix* rho_phi_plus = qsm_dm_from_state(phi_plus);
    printf("|Φ⁺⟩ = (|00⟩ + |11⟩)/√2\n");
    qsm_print_dm(rho_phi_plus);

    /* Compute entanglement metrics */
    QSMBellStateMetrics metrics = qsm_compute_bell_metrics(rho_phi_plus, 0);
    printf("\nEntanglement Metrics for |Φ⁺⟩:\n");
    printf("  Bell fidelity:      %.6f (ideal: 1.0)\n", metrics.bell_fidelity);
    printf("  Concurrence:         %.6f (ideal: 1.0)\n", metrics.concurrence);
    printf("  Logarithmic negativity: %.6f (ideal: 0.5)\n", metrics.negativity);

    /* CHSH test */
    QSMBellTestResult chsh = qsm_chsh_test(rho_phi_plus);
    printf("\nCHSH Bell Test:\n");
    printf("  S value:            %.6f\n", chsh.chsh_s);
    printf("  Violates local realism: %s\n", chsh.violates_bell ? "YES ✓" : "NO");
    printf("  Violation margin:    %.6f (max 2√2≈2.828)\n", chsh.violation_margin);

    /* Entanglement witness */
    double ew = qsm_entanglement_witness(rho_phi_plus, 0);
    printf("  Entanglement witness: %.6f (negative=entangled)\n\n", ew);

    /* --- Decoherence effects --- */
    printf("=== Decoherence Effects on Entanglement ===\n\n");

    for (double p = 0.0; p <= 0.5; p += 0.1) {
        QSMDensityMatrix* rho_copy = qsm_dm_create(4);
        for (int i = 0; i < 16; i++) rho_copy->data[i] = rho_phi_plus->data[i];

        /* Apply depolarizing noise */
        for (int i = 0; i < 16; i++)
            rho_copy->data[i] = (1.0 - p) * rho_copy->data[i];
        for (int i = 0; i < 4; i++)
            rho_copy->data[i * 4 + i] += p / 4.0;

        QSMBellStateMetrics m = qsm_compute_bell_metrics(rho_copy, 0);
        QSMBellTestResult c = qsm_chsh_test(rho_copy);

        printf("Depolarization p=%.1f:\n", p);
        printf("  Fidelity=%.4f  Concurrence=%.4f  CHSH S=%.4f  Violates=%s\n",
               m.bell_fidelity, m.concurrence, c.chsh_s,
               c.violates_bell ? "YES" : "NO");
        qsm_dm_free(rho_copy);
    }

    /* --- Compare all four Bell states --- */
    printf("\n=== All Four Bell States ===\n\n");

    QSMState* psi_plus = qsm_state_create(4);
    psi_plus->amplitudes[1] = inv_sqrt2;
    psi_plus->amplitudes[2] = inv_sqrt2;
    psi_plus->norm = 1.0; psi_plus->normalized = true;

    QSMState* phi_minus = qsm_state_create(4);
    phi_minus->amplitudes[0] = inv_sqrt2;
    phi_minus->amplitudes[3] = -inv_sqrt2;
    phi_minus->norm = 1.0; phi_minus->normalized = true;

    QSMState* psi_minus = qsm_state_create(4);
    psi_minus->amplitudes[1] = inv_sqrt2;
    psi_minus->amplitudes[2] = -inv_sqrt2;
    psi_minus->norm = 1.0; psi_minus->normalized = true;

    /* Orthogonality check */
    printf("State pair       |⟨φ|ψ⟩|² \n");
    printf("⟨Φ⁺|Ψ⁺⟩        = %.6f\n", qsm_fidelity_pure(phi_plus, psi_plus));
    printf("⟨Φ⁺|Φ⁻⟩        = %.6f\n", qsm_fidelity_pure(phi_plus, phi_minus));
    printf("⟨Φ⁺|Ψ⁻⟩        = %.6f\n", qsm_fidelity_pure(phi_plus, psi_minus));
    printf("⟨Ψ⁺|Φ⁻⟩        = %.6f\n", qsm_fidelity_pure(psi_plus, phi_minus));

    /* --- Multi-qubit entanglement: GHZ and W states --- */
    printf("\n=== Multi-Qubit Entangled States ===\n\n");

    QSMState* ghz3 = qsm_ghz_state_create(3);
    printf("|GHZ₃⟩ = (|000⟩ + |111⟩)/√2\n");
    printf("  Amplitudes: ");
    for (int i = 0; i < 8; i++)
        printf("%.3f ", creal(ghz3->amplitudes[i]));
    printf("\n");

    QSMState* w3 = qsm_w_state_create(3);
    printf("|W₃⟩ = (|001⟩ + |010⟩ + |100⟩)/√3\n");
    printf("  Amplitudes: ");
    for (int i = 0; i < 8; i++)
        printf("%.3f ", creal(w3->amplitudes[i]));
    printf("\n");

    /* GHZ vs W: robustness to qubit loss */
    printf("\nRobustness to qubit loss:\n");
    printf("  GHZ: if one qubit is lost → separable mixed state (fragile)\n");
    printf("  W:   if one qubit is lost → still entangled Bell-like state (robust)\n");

    /* Cleanup */
    qsm_state_free(phi_plus); qsm_state_free(psi_plus);
    qsm_state_free(phi_minus); qsm_state_free(psi_minus);
    qsm_state_free(ghz3); qsm_state_free(w3);
    qsm_dm_free(rho_phi_plus);

    printf("\nExample completed.\n");
    return 0;
}
