#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "qoc_core.h"
#include "qoc_dynamics.h"
#include "qoc_brachistochrone.h"

#ifndef I
#define I _Complex_I
#endif

/*
 * example_brachistochrone.c
 *
 * L6 Canonical Problem: Quantum brachistochrone (time-optimal control).
 *
 * Computes the time-optimal pulse for a qubit rotation and
 * verifies it against the quantum speed limit.
 */

int main(void) {
    printf("=== Quantum Brachistochrone: Time-Optimal Qubit Control ===\n\n");

    int d = 2; int n_steps = 100;
    double omega_max = 2.0 * QOC_PI; /* 1/(2pi) Rabi period, 1 unit = 1/(2pi) s */

    /* |0> -> |1> (pi rotation on Bloch sphere) */
    QOCVector *psi_i = qoc_vector_create(d);
    QOCVector *psi_f = qoc_vector_create(d);
    qoc_vector_basis(psi_i, 0);
    qoc_vector_basis(psi_f, 1);

    /* Fubini-Study distance */
    double d_FS = qoc_fubini_study_distance(psi_i, psi_f);
    printf("Fubini-Study distance: %.6f rad (%.6f * pi/2)\n",
        d_FS, d_FS / (QOC_PI/2.0));

    /* Quantum speed limits */
    QOCMatrix* H_sigma_x = qoc_matrix_create(d, d);
    H_sigma_x->data[0*d+1] = 1.0; H_sigma_x->data[1*d+0] = 1.0;

    double delta_E = 1.0; /* Energy uncertainty for sigma_x */
    double E_ground = -1.0;

    double T_MT = qoc_speed_limit_mandelstam_tamm(psi_i, psi_f, delta_E);
    double T_ML = qoc_speed_limit_margolus_levitin(psi_i, H_sigma_x, E_ground);
    double T_combined = qoc_speed_limit_combined(psi_i, psi_f, H_sigma_x,
        E_ground, delta_E);

    printf("\nQuantum Speed Limits:\n");
    printf("  Mandelstam-Tamm:  T >= %.6f (natural units)\n", T_MT / QOC_HBAR);
    printf("  Margolus-Levitin: T >= %.6f (natural units)\n", T_ML / QOC_HBAR);
    printf("  Combined bound:   T >= %.6f (natural units)\n", T_combined / QOC_HBAR);

    /* Compute time-optimal pulse */
    QOCControlPulse pulse;
    pulse.n_steps = n_steps;
    pulse.amplitudes = (double*)calloc(2 * n_steps, sizeof(double));
    pulse.min_amplitude = -omega_max;
    pulse.max_amplitude = omega_max;

    qoc_brachistochrone_twolevel(&pulse, psi_i, psi_f, omega_max, n_steps);

    double T_opt = pulse.total_time;
    printf("\nBrachistochrone solution:\n");
    printf("  Optimal time: T_opt = %.6f (natural units)\n", T_opt / QOC_HBAR);
    printf("  Time steps: %d, dt = %.6f\n", n_steps, pulse.dt);
    printf("  Is T_opt >= T_combined? %s\n",
        T_opt >= T_combined - 1e-10 ? "YES" : "NO (violation!)");
    printf("  Optimality gap: %.10f\n",
        (T_opt - T_combined) / QOC_HBAR);

    /* Control amplitudes */
    double amp_x = pulse.amplitudes[0*n_steps];
    double amp_y = pulse.amplitudes[1*n_steps];
    double amp_total = sqrt(amp_x*amp_x + amp_y*amp_y);
    printf("\nOptimal control (constant along trajectory):\n");
    printf("  omega_x = %.6f\n", amp_x);
    printf("  omega_y = %.6f\n", amp_y);
    printf("  |omega| = %.6f (vs omega_max = %.6f)\n", amp_total, omega_max);

    /* Verify: distance traveled = angular_velocity * time */
    double expected_angle = omega_max * T_opt;
    printf("\n  Bloch sphere rotation: %.6f rad (expected: %.6f = pi/2)\n",
        expected_angle, QOC_PI/2.0);

    qoc_vector_free(psi_i); qoc_vector_free(psi_f);
    qoc_matrix_free(H_sigma_x);
    free(pulse.amplitudes);
    return 0;
}