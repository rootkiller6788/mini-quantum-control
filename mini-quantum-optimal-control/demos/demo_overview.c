#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_optimal.h"
#include "qoc_grape.h"
#include "qoc_krotov.h"
#include "qoc_brachistochrone.h"

#ifndef I
#define I _Complex_I
#endif

/*
 * demo_overview.c -- Quantum Optimal Control Overview
 *
 * Demonstrates the full pipeline:
 *   1. Define quantum system
 *   2. Set up control problem
 *   3. Run GRAPE and Krotov
 *   4. Compare results and speed limits
 */

static QOCQuantumSystem* make_qubit_system(void) {
    QOCQuantumSystem* sys = (QOCQuantumSystem*)calloc(1, sizeof(QOCQuantumSystem));
    sys->dimension = 2; sys->system_class = QOC_TWOLEVEL;
    snprintf(sys->name, sizeof(sys->name), "DemoQubit");

    QOCHamiltonian* ham = (QOCHamiltonian*)calloc(1, sizeof(QOCHamiltonian));
    ham->n_controls = 2;
    ham->drift = (QOCHermitian*)calloc(1, sizeof(QOCHermitian));
    ham->drift->dimension = 2; ham->drift->is_hermitian = true;
    ham->drift->data = (QOCComplex*)calloc(4, sizeof(QOCComplex));
    ham->controls = (QOCHermitian*)calloc(2, sizeof(QOCHermitian));
    for (int k = 0; k < 2; k++) {
        ham->controls[k].dimension = 2;
        ham->controls[k].is_hermitian = true;
        ham->controls[k].data = (QOCComplex*)calloc(4, sizeof(QOCComplex));
    }
    ham->controls[0].data[0*2+1] = 1.0; ham->controls[0].data[1*2+0] = 1.0;
    ham->controls[1].data[0*2+1] = -I;   ham->controls[1].data[1*2+0] = I;
    sys->hamiltonian = ham;
    return sys;
}

static void free_qubit_system(QOCQuantumSystem* sys) {
    if (!sys) return;
    free(sys->hamiltonian->drift->data);
    free(sys->hamiltonian->drift);
    for (int k = 0; k < sys->hamiltonian->n_controls; k++)
        free(sys->hamiltonian->controls[k].data);
    free(sys->hamiltonian->controls);
    free(sys->hamiltonian);
    free(sys);
}

int main(void) {
    printf("========================================\n");
    printf(" Quantum Optimal Control -- Demo\n");
    printf("========================================\n\n");

    /* System setup */
    QOCQuantumSystem* sys = make_qubit_system();
    int n_steps = 30; double dt = 0.05;
    int n_ctrl = 2;

    QOCControlPulse pulse;
    pulse.n_steps = n_steps; pulse.dt = dt;
    pulse.total_time = dt * n_steps;
    pulse.amplitudes = (double*)calloc(n_ctrl * n_steps, sizeof(double));
    for (int j = 0; j < n_steps; j++) {
        pulse.amplitudes[j] = 0.1;
        pulse.amplitudes[n_steps + j] = 0.1;
    }
    pulse.pulse_type = QOC_PULSE_CONSTANT;
    pulse.min_amplitude = -5.0; pulse.max_amplitude = 5.0;

    QOCVector *psi0 = qoc_vector_create(2), *psiT = qoc_vector_create(2);
    qoc_vector_basis(psi0, 0); qoc_vector_basis(psiT, 1);

    /* GRAPE */
    printf("[1/4] Running GRAPE...\n");
    QOCGrapeConfig gcfg; qoc_grape_config_default(&gcfg);
    gcfg.max_iterations = 60; gcfg.verbose = false;
    QOCOptimizationResult gres;
    qoc_grape_optimize(&gres, psi0, psiT, sys, &pulse, &gcfg);
    printf("  GRAPE: cost=%.8f, iters=%d\n", gres.best_cost, gres.iterations);

    /* Reset pulse and run Krotov */
    for (int j = 0; j < n_steps; j++) {
        pulse.amplitudes[j] = 0.1;
        pulse.amplitudes[n_steps + j] = 0.1;
    }

    printf("[2/4] Running Krotov...\n");
    QOCKrotovConfig kcfg; qoc_krotov_config_default(&kcfg);
    kcfg.max_iterations = 60; kcfg.verbose = false;
    QOCOptimizationResult kres;
    qoc_krotov_optimize(&kres, psi0, psiT, sys, &pulse, &kcfg);
    printf("  Krotov: cost=%.8f, iters=%d\n", kres.best_cost, kres.iterations);

    /* Speed limits */
    printf("[3/4] Computing quantum speed limits...\n");
    QOCMatrix* Hx = qoc_matrix_create(2, 2);
    Hx->data[0*2+1] = 1.0; Hx->data[1*2+0] = 1.0;
    double T_MT = qoc_speed_limit_mandelstam_tamm(psi0, psiT, 1.0);
    double T_ML = qoc_speed_limit_margolus_levitin(psi0, Hx, -1.0);
    double T_min = qoc_speed_limit_combined(psi0, psiT, Hx, -1.0, 1.0);
    printf("  Mandelstam-Tamm:  T >= %.4e s\n", T_MT);
    printf("  Margolus-Levitin: T >= %.4e s\n", T_ML);
    printf("  Combined:         T >= %.4e s\n", T_min);

    /* Brachistochrone */
    printf("[4/4] Solving quantum brachistochrone...\n");
    QOCControlPulse opt_pulse;
    opt_pulse.n_steps = 100;
    opt_pulse.amplitudes = (double*)calloc(200, sizeof(double));
    opt_pulse.min_amplitude = -2.0*QOC_PI;
    opt_pulse.max_amplitude = 2.0*QOC_PI;
    qoc_brachistochrone_twolevel(&opt_pulse, psi0, psiT, 2.0*QOC_PI, 100);
    printf("  Optimal time: %.4e s\n", opt_pulse.total_time);

    /* Summary */
    printf("\n========================================\n");
    printf(" Summary\n");
    printf("========================================\n");
    printf(" Problem: |0> -> |1> (pi rotation)\n");
    printf(" GRAPE final cost:    %.8f\n", gres.best_cost);
    printf(" Krotov final cost:   %.8f\n", kres.best_cost);
    printf(" Theoretical T_min:   %.4e s\n", T_min);
    printf(" Control duration T:  %.4e s\n", dt * n_steps);
    printf("========================================\n");

    /* Cleanup */
    qoc_vector_free(psi0); qoc_vector_free(psiT);
    qoc_matrix_free(Hx);
    free(pulse.amplitudes); free(opt_pulse.amplitudes);
    free(gres.cost_history); free(kres.cost_history);
    free_qubit_system(sys);
    return 0;
}