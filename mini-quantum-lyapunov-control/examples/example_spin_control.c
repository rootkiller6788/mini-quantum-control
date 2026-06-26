#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_integrator.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("=== Spin-1/2 Lyapunov Control Demo ===\n\n");
    int dim = 2;
    PureState psi, target;
    pure_state_init_basis(&psi, dim, 0);
    pure_state_init_basis(&target, dim, 1);
    printf("Initial: |0> = (%.2f, %.2f)\n", creal(psi.coeffs[0]), creal(psi.coeffs[1]));
    printf("Target:  |1> = (%.2f, %.2f)\n\n", creal(target.coeffs[0]), creal(target.coeffs[1]));

    ControlSystem cs;
    control_system_init(&cs, dim, 1);
    Hamiltonian H_drift; memset(&H_drift, 0, sizeof(H_drift));
    hamiltonian_pauli_z(&H_drift);
    control_system_set_drift(&cs, &H_drift);
    Hamiltonian H_ctrl; memset(&H_ctrl, 0, sizeof(H_ctrl));
    hamiltonian_pauli_x(&H_ctrl);
    control_system_add_control(&cs, 0, &H_ctrl, 1.0, -5.0, 5.0, "sx");

    LyapunovFunction V;
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 2.0);
    V.tolerance = 1e-4;

    double dt = 0.01, T = 20.0;
    int n_steps = (int)(T / dt);
    double *fields = calloc(1, sizeof(double));

    printf("Time | Fidelity | V(psi) | Control u\n");
    for (int step = 0; step < n_steps; step++) {
        double t = step * dt;
        lyapunov_continuous_feedback(&V, &psi, &cs, fields);
        rk4_step_schrodinger(&psi, &cs, fields, t, dt);
        if (step % 100 == 0) {
            double f = pure_state_fidelity(&target, &psi);
            printf("t=%.1f | %.6f | %.6f | %+.4f\n",
                   t, f, lyapunov_evaluate_pure(&V, &psi), fields[0]);
        }
    }

    double final_fid = pure_state_fidelity(&target, &psi);
    printf("\nFinal fidelity: %.8f\n", final_fid);
    printf("Status: %s\n", final_fid > 0.999 ? "SUCCESS" : "PARTIAL");

    free(fields);
    lyapunov_free(&V);
    hamiltonian_free(&H_drift); hamiltonian_free(&H_ctrl);
    control_system_free(&cs);
    pure_state_free(&psi); pure_state_free(&target);
    return 0;
}
