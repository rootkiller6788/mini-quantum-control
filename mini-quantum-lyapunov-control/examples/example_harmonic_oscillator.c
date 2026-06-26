/**
 * example_harmonic_oscillator.c -- 3-Level System (Qutrit) Lyapunov Control
 * Target: transfer |0> to |2> in a 3-level ladder.
 * Uses Gell-Mann matrices for su(3) control access.
 */
#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_integrator.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== 3-Level System (Qutrit) Lyapunov Control ===

");
    int dim = 3;
    PureState psi, target;
    pure_state_init_basis(&psi, dim, 0);
    pure_state_init_basis(&target, dim, 2);
    printf("Initial: |0>
Target:  |2>

");

    double energies[] = {0.0, 1.5, 3.0};
    ControlSystem cs;
    control_system_init(&cs, dim, 2);
    Hamiltonian H0; hamiltonian_diagonal(&H0, energies, dim);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc1, Hc2;
    hamiltonian_gell_mann(&Hc1, 3);
    hamiltonian_gell_mann(&Hc2, 4);
    control_system_add_control(&cs, 0, &Hc1, 1.0, -3.0, 3.0, "lm4");
    control_system_add_control(&cs, 1, &Hc2, 1.0, -3.0, 3.0, "lm5");

    LyapunovFunction V;
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 3.0);
    V.tolerance = 1e-4;

    double dt = 0.01, T = 30.0;
    int n_steps = (int)(T/dt);
    double *fields = calloc(2, sizeof(double));

    printf("Step | t     | P(|0>) | P(|1>) | P(|2>) | V
");
    for (int step = 0; step < n_steps; step++) {
        double t = step * dt;
        lyapunov_continuous_feedback(&V, &psi, &cs, fields);
        rk4_step_schrodinger(&psi, &cs, fields, t, dt);
        if (step % 200 == 0) {
            double p0 = cabs(psi.coeffs[0]), p1 = cabs(psi.coeffs[1]), p2 = cabs(psi.coeffs[2]);
            printf("%4d | %.1f | %.4f | %.4f | %.4f | %.4f
",
                   step, t, p0*p0, p1*p1, p2*p2, lyapunov_evaluate_pure(&V, &psi));
        }
    }

    printf("
Final populations:
");
    for (int i = 0; i < dim; i++) {
        double p = creal(psi.coeffs[i])*creal(psi.coeffs[i]) +
                   cimag(psi.coeffs[i])*cimag(psi.coeffs[i]);
        printf("  Level %d: %.6f
", i, p);
    }
    double fid = pure_state_fidelity(&target, &psi);
    printf("Fidelity: %.8f (%s)
", fid, fid > 0.99 ? "SUCCESS" : "PARTIAL");

    int rank = control_system_controllability_rank(&cs, 5, 1e-6);
    printf("Lie algebra rank: %d (need >= %d)
", rank, dim*dim - 1);

    free(fields);
    lyapunov_free(&V);
    hamiltonian_free(&H0); hamiltonian_free(&Hc1); hamiltonian_free(&Hc2);
    control_system_free(&cs);
    pure_state_free(&psi); pure_state_free(&target);
    return 0;
}
