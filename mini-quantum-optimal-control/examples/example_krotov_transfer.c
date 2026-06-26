#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_optimal.h"
#include "qoc_krotov.h"

#ifndef I
#define I _Complex_I
#endif

/*
 * example_krotov_transfer.c
 *
 * L6 Canonical Problem: State transfer using Krotov's method.
 *
 * Problem: Transfer |0> -> (|0>+|1>)/sqrt(2) (Hadamard target)
 * using sigma_x and sigma_z controls.
 *
 * Demonstrates Krotov's monotonic convergence property.
 */

int main(void) {
    printf("=== Krotov State Transfer: |0> -> (|0>+|1>)/sqrt(2) ===\n\n");

    int d = 2; int n_steps = 25; int n_ctrl = 2;
    double dt = 0.06;

    QOCQuantumSystem sys;
    sys.dimension = d; sys.system_class = QOC_TWOLEVEL;
    snprintf(sys.name, sizeof(sys.name), "KrotovQubit");

    QOCHermitian drift, cx, cz;
    drift.dimension = d; drift.is_hermitian = true;
    drift.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    cx.dimension = d; cx.is_hermitian = true;
    cx.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    cx.data[0*d+1] = 1.0; cx.data[1*d+0] = 1.0;
    cz.dimension = d; cz.is_hermitian = true;
    cz.data = (QOCComplex*)calloc(d*d, sizeof(QOCComplex));
    cz.data[0*d+0] = 1.0; cz.data[1*d+1] = -1.0;

    QOCHermitian ctrls[2] = {cx, cz};
    QOCHamiltonian ham;
    ham.drift = &drift; ham.controls = ctrls; ham.n_controls = n_ctrl;
    sys.hamiltonian = &ham;

    QOCControlPulse pulse;
    pulse.n_steps = n_steps; pulse.dt = dt;
    pulse.total_time = dt * n_steps;
    pulse.amplitudes = (double*)calloc(n_ctrl * n_steps, sizeof(double));
    for (int j = 0; j < n_steps; j++) {
        pulse.amplitudes[j] = 0.3;
        pulse.amplitudes[n_steps + j] = -0.1;
    }
    pulse.pulse_type = QOC_PULSE_CONSTANT;
    pulse.min_amplitude = -5.0; pulse.max_amplitude = 5.0;

    /* Target: superposition state */
    QOCVector *psi0 = qoc_vector_create(d), *psiT = qoc_vector_create(d);
    qoc_vector_basis(psi0, 0);
    psiT->components[0] = 1.0/QOC_SQRT2;
    psiT->components[1] = 1.0/QOC_SQRT2;
    psiT->normalized = true; psiT->norm = 1.0;

    QOCVector* psi_init = qoc_vector_create(d);
    qoc_evolve_state(psi_init, psi0, &sys, &pulse, 0);
    printf("Initial fidelity: %.6f\n", qoc_fidelity(psi_init, psiT));

    /* Krotov optimization */
    QOCKrotovConfig cfg;
    qoc_krotov_config_default(&cfg);
    cfg.max_iterations = 60;
    cfg.verbose = true;
    cfg.pulse_scale = 0.05;

    QOCOptimizationResult result;
    qoc_krotov_optimize(&result, psi0, psiT, &sys, &pulse, &cfg);

    QOCVector* psi_final = qoc_vector_create(d);
    qoc_evolve_state(psi_final, psi0, &sys, &pulse, 0);
    double final_fid = qoc_fidelity(psi_final, psiT);

    printf("\n=== Results ===\n");
    printf("Status: %s\n",
        result.status == QOC_CONVERGED ? "CONVERGED" : "MAX_ITER");
    printf("Iterations: %d\n", result.iterations);
    printf("Final cost:   %.10f\n", result.best_cost);
    printf("Final fidelity: %.8f\n", final_fid);
    printf("Final state amplitudes: (%.4f + %.4fi, %.4f + %.4fi)\n",
        creal(psi_final->components[0]), cimag(psi_final->components[0]),
        creal(psi_final->components[1]), cimag(psi_final->components[1]));

    qoc_vector_free(psi0); qoc_vector_free(psiT);
    qoc_vector_free(psi_init); qoc_vector_free(psi_final);
    free(drift.data); free(cx.data); free(cz.data);
    free(pulse.amplitudes); free(result.cost_history);
    return 0;
}