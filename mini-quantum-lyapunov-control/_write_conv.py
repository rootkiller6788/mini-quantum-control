with open('src/quantum_convergence.c', 'w') as f:
    f.write("""/**
 * quantum_convergence.c -- Convergence Analysis for Quantum Lyapunov Control
 *
 * Analyzes convergence: Lyapunov exponents, LaSalle verification,
 * quantum speed limits, control landscape analysis, sensitivity.
 * Knowledge Levels: L4 (Theorems), L5 (Algorithms), L7-L8
 */
#include "quantum_convergence.h"
#include "quantum_integrator.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void *salloc(size_t n) {
    void *p = malloc(n);
    if (!p && n > 0) fprintf(stderr,"convergence: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"convergence: calloc(%zu,%zu) failed\n",n,s);
    return p;
}

/* ================================================================
 * L4: Commutant of Control System
 * C = {A : [A, Hj] = 0 for all j}
 * Conserved quantities limit controllability.
 * ================================================================ */

int convergence_commutant(const ControlSystem *cs,
                           double complex **commutant_basis,
                           int *commutant_dim) {
    if (!cs || !commutant_basis || !commutant_dim) return -1;
    int dim = cs->n_levels;
    int max_dim = dim * dim;
    *commutant_dim = 1;
    commutant_basis[0] = scalloc(dim * dim, sizeof(double complex));
    if (!commutant_basis[0]) return -1;
    for (int i = 0; i < dim; i++)
        commutant_basis[0][i * dim + i] = 1.0;

    for (int i = 0; i < dim && *commutant_dim < max_dim; i++) {
        for (int j = 0; j < dim && *commutant_dim < max_dim; j++) {
            if (i == j && i == 0) continue;
            double complex *Eij = scalloc(dim * dim, sizeof(double complex));
            if (!Eij) continue;
            Eij[i * dim + j] = 1.0;

            int commutes = 1;
            const Hamiltonian *gens[16];
            int n_gen = 0;
            gens[n_gen++] = cs->H0;
            for (int k = 0; k < cs->n_controls && n_gen < 16; k++)
                if (cs->controls[k]) gens[n_gen++] = &cs->controls[k]->hamiltonian;

            for (int g = 0; g < n_gen && commutes; g++) {
                double complex *comm = scalloc(dim * dim, sizeof(double complex));
                if (!comm) continue;
                for (int a = 0; a < dim; a++)
                    for (int b = 0; b < dim; b++)
                        for (int c = 0; c < dim; c++)
                            comm[a * dim + b] +=
                                gens[g]->matrix[a * dim + c] * Eij[c * dim + b] -
                                Eij[a * dim + c] * gens[g]->matrix[c * dim + b];
                double fnorm = 0.0;
                for (int idx = 0; idx < dim * dim; idx++)
                    fnorm += creal(comm[idx]) * creal(comm[idx]) +
                             cimag(comm[idx]) * cimag(comm[idx]);
                if (sqrt(fnorm) > 1e-6) commutes = 0;
                free(comm);
            }
            if (commutes) { commutant_basis[*commutant_dim] = Eij; (*commutant_dim)++; }
            else { free(Eij); }
        }
    }
    return 0;
}

/* ================================================================
 * L4: Asymptotic Stability Verification
 * ================================================================ */

int convergence_verify_asymptotic_stability(
    const LyapunovFunction *V, const ControlSystem *cs,
    int n_test_states, StabilityClass *result) {
    if (!V || !cs || !result || n_test_states < 1) return -1;
    int dim = cs->n_levels;
    *result = STABLE_ASYM_EXPONENTIAL;
    int unstable_count = 0;

    for (int s = 0; s < n_test_states; s++) {
        PureState psi;
        pure_state_init(&psi, dim);
        double ns = 0.0;
        for (int i = 0; i < dim; i++) {
            double a = ((double)rand() / RAND_MAX) * M_PI * 2.0;
            double r = ((double)rand() / RAND_MAX);
            psi.coeffs[i] = r * (cos(a) + I * sin(a));
            ns += r * r;
        }
        for (int i = 0; i < dim; i++) psi.coeffs[i] /= sqrt(ns);
        psi.norm = 1.0;

        double *fields = scalloc(cs->n_controls, sizeof(double));
        if (fields) {
            lyapunov_continuous_feedback(V, &psi, cs, fields);
            double dVdt = lyapunov_derivative_pure(V, &psi, cs, fields);
            if (dVdt > 0.0) unstable_count++;
            free(fields);
        }
        pure_state_free(&psi);
    }

    if (unstable_count > n_test_states / 2) *result = UNSTABLE;
    else if (unstable_count > 0) *result = STABLE_LYAPUNOV;
    return 0;
}
""")
print("convergence.c part 1 done")
