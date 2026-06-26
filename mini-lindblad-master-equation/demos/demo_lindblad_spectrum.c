/* Demo: Liouvillian Spectrum Visualization
 *
 * Computes and displays the eigenvalues of the Liouvillian
 * for a two-level system with dephasing + amplitude damping.
 * The spectral gap determines the convergence rate to steady state.
 */
#include "lme_core.h"
#include "lme_dissipator.h"
#include "lme_steady.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Liouvillian Spectrum Demo ===\n\n");

    int n = 2;
    LMEHermitianOp* H = lme_hop_create(n);
    lme_hop_set_two_level(H, 1.0, 0.2);

    LMEJumpOperator* L1 = lme_jo_create_sigma_z(0.3);  /* dephasing */
    LMEJumpOperator* L2 = lme_jo_create_lowering(n, 1, 0, 0.5, "sigma_-");

    LMELiouvillian* L = lme_liouvillian_create(n);
    lme_liouvillian_set_hamiltonian(L, H);
    lme_liouvillian_add_jump_operator(L, L1);
    lme_liouvillian_add_jump_operator(L, L2);
    lme_liouvillian_assemble(L);

    /* Spectral decomposition */
    LMESpectralDecomposition* spec = lme_spectral_decompose(L, L->dim_liouville);
    printf("Liouvillian spectrum (first %d eigenvalues):\n", spec->num_eigenvalues);
    for (int i = 0; i < spec->num_eigenvalues; i++) {
        double re = creal(spec->eigenvalues[i]);
        double im = cimag(spec->eigenvalues[i]);
        printf("  lambda_%d = %+.6f %+.6fi", i, re, im);
        if (fabs(re) < 1e-8) printf("  <-- steady state");
        printf("\n");
    }

    double gap = lme_spectral_gap(spec);
    printf("\nSpectral gap Delta = %.6f\n", gap);
    printf("Convergence time tau = 1/Delta = %.3f\n", gap > 1e-10 ? 1.0/gap : 1e300);

    /* Check Spohn uniqueness */
    int cdim;
    bool unique = lme_spohn_condition_check(L, &cdim, 1e-10);
    printf("Commutant dimension: %d\n", cdim);
    printf("Steady state unique: %s\n", unique ? "yes" : "no (degenerate)");

    lme_spectral_free(spec);
    lme_liouvillian_free(L);
    lme_hop_free(H);
    lme_jo_free(L1);
    lme_jo_free(L2);
    return 0;
}
