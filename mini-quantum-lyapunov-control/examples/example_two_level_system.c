/**
 * example_two_level_system.c -- Two-Level Atom + Lyapunov Control
 * Target: |0> -> (|0>+|1>)/sqrt(2) superposition.
 * Compares continuous feedback, speed-gradient, and bang-bang methods.
 */
#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_integrator.h"
#include "quantum_convergence.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Two-Level Atom Lyapunov Control ===

");
    int dim = 2;
    PureState psi, target;
    pure_state_init_basis(&psi, dim, 0);
    pure_state_init(&target, dim);
    target.coeffs[0] = 1.0/sqrt(2.0);
    target.coeffs[1] = 1.0/sqrt(2.0);
    printf("Initial: |0> = (1,0)
Target:  |+> = (%.2f,%.2f)

",
           creal(target.coeffs[0]), creal(target.coeffs[1]));

    ControlSystem cs;
    control_system_init(&cs, dim, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    for (int i = 0; i < 4; i++) H0.matrix[i] *= 0.25;
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -3.0, 3.0, "drive");

    double dt = 0.02, T = 10.0;
    int n_steps = (int)(T/dt);
    const char *names[] = {"Continuous Feedback","Speed-Gradient","Bang-Bang"};
    LyapunovDesignMethod methods[] = {DESIGN_CONTINUOUS_FEEDBACK,
                                       DESIGN_SPEED_GRADIENT,
                                       DESIGN_BANG_BANG};
    printf("%-25s | Final V | Steps
", "Method");

    for (int m = 0; m < 3; m++) {
        PureState psi_t; pure_state_copy(&psi_t, &psi);
        LyapunovFunction V;
        lyapunov_init_state_distance(&V, &target, methods[m], 2.0);
        V.tolerance = 1e-4;
        double *fields = calloc(1, sizeof(double));
        int conv_step = n_steps;
        for (int s = 0; s < n_steps; s++) {
            double t = s * dt;
            switch (methods[m]) {
                case DESIGN_CONTINUOUS_FEEDBACK:
                    lyapunov_continuous_feedback(&V, &psi_t, &cs, fields); break;
                case DESIGN_SPEED_GRADIENT:
                    lyapunov_speed_gradient_control(&V, &psi_t, &cs, fields); break;
                case DESIGN_BANG_BANG:
                    lyapunov_bang_bang_control(&V, &psi_t, &cs, fields, 1e-4); break;
                default: break;
            }
            rk4_step_schrodinger(&psi_t, &cs, fields, t, dt);
            if (lyapunov_evaluate_pure(&V, &psi_t) < V.tolerance && conv_step == n_steps)
                conv_step = s;
        }
        printf("%-25s | %.6f | %d
", names[m],
               lyapunov_evaluate_pure(&V, &psi_t), conv_step);
        free(fields); lyapunov_free(&V); pure_state_free(&psi_t);
    }

    /* Quantum Speed Limit */
    Hamiltonian Hq; hamiltonian_pauli_x(&Hq);
    QuantumSpeedLimit qsl;
    convergence_quantum_speed_limit(&psi, &target, &Hq, &qsl);
    printf("
QSL: Mandelstam-Tamm >= %.4f, Margolus-Levitin >= %.4f
",
           qsl.MT_bound, qsl.ML_bound);

    hamiltonian_free(&H0); hamiltonian_free(&Hc); hamiltonian_free(&Hq);
    control_system_free(&cs);
    pure_state_free(&psi); pure_state_free(&target);
    return 0;
}
