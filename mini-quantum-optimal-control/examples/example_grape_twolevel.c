#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_optimal.h"
#include "qoc_grape.h"

#ifndef I
#define I _Complex_I
#endif

/*
 * example_grape_twolevel.c
 *
 * L6 Canonical Problem: State transfer in a two-level system using GRAPE.
 *
 * Problem: Transfer |0> -> |1> using sigma_x and sigma_y controls.
 * This is a pi-pulse on the Bloch sphere.
 *
 * This example demonstrates:
 *   - Setting up a quantum system with control Hamiltonians
 *   - Configuring and running GRAPE optimization
 *   - Interpreting convergence results
 */

int main(void) {
    printf("=== GRAPE Two-Level State Transfer ===\n\n");

    int d = 2; int n_steps = 30; int n_ctrl = 2;
    double dt = 0.05, T = dt * n_steps;

    /* Build Hamiltonian: H(t) = u_x(t)*sigma_x + u_y(t)*sigma_y */
    QOCQuantumSystem sys;
    sys.dimension = d;
    sys.system_class = QOC_TWOLEVEL;
    sys.t1_relaxation = 1e-3;
    sys.t2_dephasing = 5e-4;
    snprintf(sys.name, sizeof(sys.name), "Qubit");

    QOCHermitian drift, ctrl_x, ctrl_y;
    drift.dimension = d; drift.is_hermitian = true;
    drift.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    ctrl_x.dimension = d; ctrl_x.is_hermitian = true;
    ctrl_x.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    ctrl_x.data[0*d+1] = 1.0; ctrl_x.data[1*d+0] = 1.0;
    ctrl_y.dimension = d; ctrl_y.is_hermitian = true;
    ctrl_y.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    ctrl_y.data[0*d+1] = -I; ctrl_y.data[1*d+0] = I;

    QOCHermitian ctrls[2] = {ctrl_x, ctrl_y};
    QOCHamiltonian ham;
    ham.drift = &drift; ham.controls = ctrls; ham.n_controls = n_ctrl;
    sys.hamiltonian = &ham;

    /* Initial pulse guess: small sinusoidal */
    QOCControlPulse pulse;
    pulse.n_steps = n_steps; pulse.dt = dt;
    pulse.total_time = T;
    pulse.amplitudes = (double*)calloc(n_ctrl * n_steps, sizeof(double));
    for (int j = 0; j < n_steps; j++) {
        pulse.amplitudes[j] = 0.2 * sin(2.0*QOC_PI*j/n_steps);
        pulse.amplitudes[n_steps + j] = 0.2 * cos(2.0*QOC_PI*j/n_steps);
    }
    pulse.pulse_type = QOC_PULSE_SINUSOIDAL;
    pulse.min_amplitude = -5.0; pulse.max_amplitude = 5.0;

    /* |0> -> |1> */
    QOCVector *psi0 = qoc_vector_create(d), *psiT = qoc_vector_create(d);
    qoc_vector_basis(psi0, 0);
    qoc_vector_basis(psiT, 1);

    /* Initial state and fidelity */
    QOCVector* psi_init = qoc_vector_create(d);
    qoc_evolve_state(psi_init, psi0, &sys, &pulse, 0);
    double init_fid = qoc_fidelity(psi_init, psiT);
    printf("Initial fidelity: %.6f\n", init_fid);

    /* GRAPE optimization */
    QOCGrapeConfig cfg;
    qoc_grape_config_default(&cfg);
    cfg.max_iterations = 100;
    cfg.energy_weight = 0.001;
    cfg.verbose = true;

    QOCOptimizationResult result;
    qoc_grape_optimize(&result, psi0, psiT, &sys, &pulse, &cfg);

    /* Final state */
    QOCVector* psi_final = qoc_vector_create(d);
    qoc_evolve_state(psi_final, psi0, &sys, &pulse, 0);
    double final_fid = qoc_fidelity(psi_final, psiT);

    printf("\n=== Results ===\n");
    printf("Status: %s\n",
        result.status == QOC_CONVERGED ? "CONVERGED" : "MAX_ITERATIONS");
    printf("Iterations: %d\n", result.iterations);
    printf("Initial cost: %.10f\n", result.initial_cost);
    printf("Final cost:   %.10f\n", result.best_cost);
    printf("Final fidelity: %.8f\n", final_fid);
    printf("Final gradient norm: %.10f\n", result.gradient_norm);
    printf("Control energy: %.6f\n", qoc_cost_energy(&pulse));

    /* Cleanup */
    qoc_vector_free(psi0); qoc_vector_free(psiT);
    qoc_vector_free(psi_init); qoc_vector_free(psi_final);
    free(drift.data); free(ctrl_x.data); free(ctrl_y.data);
    free(pulse.amplitudes); free(result.cost_history);

    return 0;
}