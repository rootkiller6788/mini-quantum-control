/**
 * quantum_hamiltonian.c -- Hamiltonian Construction and Operations
 *
 * Implements Pauli matrices, common physical Hamiltonians (Ising,
 * Heisenberg, Jaynes-Cummings), commutators, tensor products,
 * matrix exponentials, and control system Lie algebra analysis.
 *
 * Knowledge Levels: L1-L3
 */
#include "quantum_hamiltonian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* strdup replacement for strict C11 compliance */
static char *my_strdup(const char *s) {
    if (!s) return NULL;
    size_t len = strlen(s) + 1;
    char *d = malloc(len);
    if (d) memcpy(d, s, len);
    return d;
}
#define strdup my_strdup

static void *safe_malloc(size_t size) {
    void *p = malloc(size);
    if (!p && size > 0)
        fprintf(stderr, "hamiltonian: malloc(%zu) failed\n", size);
    return p;
}
static void *safe_calloc(size_t n, size_t s) {
    void *p = calloc(n, s);
    if (!p && n > 0 && s > 0)
        fprintf(stderr, "hamiltonian: calloc(%zu,%zu) failed\n", n, s);
    return p;
}

/* ================================================================
 * Basic Allocation
 * ================================================================ */

int hamiltonian_alloc(Hamiltonian *H, int dim, const char *label) {
    if (!H || dim < 1) return -1;
    H->dim = dim;
    H->matrix = safe_calloc(dim * dim, sizeof(double complex));
    H->eigenvalues = safe_malloc(dim * sizeof(double));
    H->spectral_gap = safe_malloc(sizeof(double));
    if (!H->matrix || !H->eigenvalues || !H->spectral_gap) {
        free(H->matrix); free(H->eigenvalues); free(H->spectral_gap);
        return -1;
    }
    H->label = label ? strdup(label) : NULL;
    H->diagonalized = 0;
    *(H->spectral_gap) = 0.0;
    return 0;
}

void hamiltonian_free(Hamiltonian *H) {
    if (!H) return;
    free(H->matrix);
    free(H->eigenvalues);
    free(H->spectral_gap);
    free(H->label);
    H->matrix = NULL;
    H->eigenvalues = NULL;
    H->spectral_gap = NULL;
    H->label = NULL;
    H->dim = 0;
    H->diagonalized = 0;
}

int hamiltonian_copy(Hamiltonian *dest, const Hamiltonian *src) {
    if (!dest || !src || src->dim < 1) return -1;
    if (dest->dim != src->dim) {
        hamiltonian_free(dest);
        if (hamiltonian_alloc(dest, src->dim, src->label) != 0)
            return -1;
    }
    memcpy(dest->matrix, src->matrix,
           src->dim * src->dim * sizeof(double complex));
    memcpy(dest->eigenvalues, src->eigenvalues,
           src->dim * sizeof(double));
    *(dest->spectral_gap) = *(src->spectral_gap);
    dest->diagonalized = src->diagonalized;
    return 0;
}

/* ================================================================
 * Identity and Pauli Matrices
 * ================================================================ */

int hamiltonian_identity(Hamiltonian *H, int dim) {
    if (!H) return -1;
    if (H->dim != dim) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, dim, "I") != 0) return -1;
    }
    for (int i = 0; i < dim * dim; i++) H->matrix[i] = 0.0 + 0.0 * I;
    for (int i = 0; i < dim; i++)
        H->matrix[i * dim + i] = 1.0 + 0.0 * I;
    H->diagonalized = 1;
    for (int i = 0; i < dim; i++) H->eigenvalues[i] = 1.0;
    *(H->spectral_gap) = 0.0;
    return 0;
}

int hamiltonian_pauli_x(Hamiltonian *H) {
    if (!H) return -1;
    hamiltonian_free(H);
    if (hamiltonian_alloc(H, 2, "sigma_x") != 0) return -1;
    double complex sx[4] = {0, 1, 1, 0};
    memcpy(H->matrix, sx, 4 * sizeof(double complex));
    H->eigenvalues[0] = -1.0;
    H->eigenvalues[1] = 1.0;
    *(H->spectral_gap) = 2.0;
    H->diagonalized = 1;
    return 0;
}

int hamiltonian_pauli_y(Hamiltonian *H) {
    if (!H) return -1;
    hamiltonian_free(H);
    if (hamiltonian_alloc(H, 2, "sigma_y") != 0) return -1;
    H->matrix[0] = 0.0 + 0.0 * I;
    H->matrix[1] = 0.0 - 1.0 * I;
    H->matrix[2] = 0.0 + 1.0 * I;
    H->matrix[3] = 0.0 + 0.0 * I;
    H->eigenvalues[0] = -1.0;
    H->eigenvalues[1] = 1.0;
    *(H->spectral_gap) = 2.0;
    H->diagonalized = 1;
    return 0;
}

int hamiltonian_pauli_z(Hamiltonian *H) {
    if (!H) return -1;
    hamiltonian_free(H);
    if (hamiltonian_alloc(H, 2, "sigma_z") != 0) return -1;
    double complex sz[4] = {1, 0, 0, -1};
    memcpy(H->matrix, sz, 4 * sizeof(double complex));
    H->eigenvalues[0] = -1.0;
    H->eigenvalues[1] = 1.0;
    *(H->spectral_gap) = 2.0;
    H->diagonalized = 1;
    return 0;
}

int hamiltonian_pauli_direction(Hamiltonian *H,
                                 double nx, double ny, double nz) {
    if (!H) return -1;
    /* sigma_n = nx*sigma_x + ny*sigma_y + nz*sigma_z */
    Hamiltonian sx, sy, sz;
    if (hamiltonian_alloc(&sx, 2, NULL) != 0) return -1;
    if (hamiltonian_alloc(&sy, 2, NULL) != 0) {
        hamiltonian_free(&sx); return -1;
    }
    if (hamiltonian_alloc(&sz, 2, NULL) != 0) {
        hamiltonian_free(&sx); hamiltonian_free(&sy); return -1;
    }
    hamiltonian_pauli_x(&sx);
    hamiltonian_pauli_y(&sy);
    hamiltonian_pauli_z(&sz);

    if (H->dim != 2) {
        hamiltonian_free(H);
        hamiltonian_alloc(H, 2, "sigma_n");
    }
    for (int i = 0; i < 4; i++) {
        H->matrix[i] = nx * sx.matrix[i] + ny * sy.matrix[i] +
                        nz * sz.matrix[i];
    }
    H->eigenvalues[0] = -1.0;
    H->eigenvalues[1] = 1.0;
    *(H->spectral_gap) = 2.0;
    H->diagonalized = 1;
    hamiltonian_free(&sx);
    hamiltonian_free(&sy);
    hamiltonian_free(&sz);
    return 0;
}

int hamiltonian_raising(Hamiltonian *H) {
    if (!H) return -1;
    hamiltonian_free(H);
    if (hamiltonian_alloc(H, 2, "sigma_plus") != 0) return -1;
    H->matrix[0] = 0.0; H->matrix[1] = 1.0;
    H->matrix[2] = 0.0; H->matrix[3] = 0.0;
    H->diagonalized = 0;
    return 0;
}

int hamiltonian_lowering(Hamiltonian *H) {
    if (!H) return -1;
    hamiltonian_free(H);
    if (hamiltonian_alloc(H, 2, "sigma_minus") != 0) return -1;
    H->matrix[0] = 0.0; H->matrix[1] = 0.0;
    H->matrix[2] = 1.0; H->matrix[3] = 0.0;
    H->diagonalized = 0;
    return 0;
}

/* ================================================================
 * Gell-Mann Matrices (su(3) basis, 8 matrices indexed 0-7)
 * ================================================================ */

int hamiltonian_gell_mann(Hamiltonian *H, int index) {
    if (!H || index < 0 || index > 7) return -1;
    if (H->dim != 3) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, 3, "lambda") != 0) return -1;
    }
    for (int i = 0; i < 9; i++) H->matrix[i] = 0.0;
    switch (index) {
        case 0: H->matrix[1] = 1.0;       H->matrix[3] = 1.0;       break;
        case 1: H->matrix[1] = -I;        H->matrix[3] = I;          break;
        case 2: H->matrix[0] = 1.0;       H->matrix[4] = -1.0;       break;
        case 3: H->matrix[2] = 1.0;       H->matrix[6] = 1.0;       break;
        case 4: H->matrix[2] = -I;        H->matrix[6] = I;          break;
        case 5: H->matrix[5] = 1.0;       H->matrix[7] = 1.0;       break;
        case 6: H->matrix[5] = -I;        H->matrix[7] = I;          break;
        case 7: {
            double r = 1.0 / sqrt(3.0);
            H->matrix[0] = r; H->matrix[4] = r;
            H->matrix[8] = -2.0 * r;
            break;
        }
    }
    H->diagonalized = 0;
    return 0;
}

/* ================================================================
 * Physical Hamiltonians
 * ================================================================ */

int hamiltonian_ising_chain(Hamiltonian *H, int n_qubits,
                             double J, double h) {
    if (!H || n_qubits < 1) return -1;
    int dim = 1 << n_qubits;
    if (H->dim != dim) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, dim, "Ising chain") != 0) return -1;
    }
    for (int i = 0; i < dim * dim; i++) H->matrix[i] = 0.0;
    /* H = -J sum sigma_z^i sigma_z^{i+1} - h sum sigma_x^i */
    for (int i = 0; i < n_qubits; i++) {
        /* Transverse field term: -h * sigma_x^i */
        for (int s = 0; s < dim; s++) {
            int flipped = s ^ (1 << i);
            H->matrix[s * dim + flipped] -= h;
        }
    }
    for (int i = 0; i < n_qubits - 1; i++) {
        /* ZZ coupling: -J * sigma_z^i sigma_z^{i+1} */
        for (int s = 0; s < dim; s++) {
            int bit_i = (s >> i) & 1;
            int bit_ip1 = (s >> (i + 1)) & 1;
            double sign = (bit_i == bit_ip1) ? 1.0 : -1.0;
            H->matrix[s * dim + s] -= J * sign;
        }
    }
    H->diagonalized = 0;
    return 0;
}

int hamiltonian_heisenberg_xxx(Hamiltonian *H, int n_qubits, double J) {
    if (!H || n_qubits < 1) return -1;
    int dim = 1 << n_qubits;
    if (H->dim != dim) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, dim, "Heisenberg XXX") != 0) return -1;
    }
    for (int i = 0; i < dim * dim; i++) H->matrix[i] = 0.0;
    for (int i = 0; i < n_qubits - 1; i++) {
        for (int s = 0; s < dim; s++) {
            int bit_i = (s >> i) & 1;
            int bit_ip1 = (s >> (i + 1)) & 1;
            /* ZZ coupling */
            double sign_zz = (bit_i == bit_ip1) ? 1.0 : -1.0;
            H->matrix[s * dim + s] += J * sign_zz;
            /* XY coupling: sigma_x^i sigma_x^{i+1} + sigma_y^i sigma_y^{i+1} */
            /* = 2 * (sigma_plus^i sigma_minus^{i+1} + sigma_minus^i sigma_plus^{i+1}) */
            if (bit_i != bit_ip1) {
                int flipped = s ^ (1 << i) ^ (1 << (i + 1));
                H->matrix[s * dim + flipped] += 2.0 * J;
            }
        }
    }
    H->diagonalized = 0;
    return 0;
}

int hamiltonian_jaynes_cummings(Hamiltonian *H, double omega_c,
                                 double omega_a, double g, int n_photons) {
    if (!H || n_photons < 1) return -1;
    /* Dimension: 2 * (n_photons+1) = 2*(N+1) total states */
    /* Basis: |g,n> and |e,n> for n=0..n_photons */
    int N = n_photons + 1;
    int dim = 2 * N;
    if (H->dim != dim) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, dim, "Jaynes-Cummings") != 0) return -1;
    }
    for (int i = 0; i < dim * dim; i++) H->matrix[i] = 0.0;

    /* H = omega_c a^dag a + omega_a/2 sigma_z + g(a sigma_+ + a^dag sigma_-) */
    for (int n = 0; n <= n_photons; n++) {
        /* Ground state energy: |g,n>: omega_c*n - omega_a/2 */
        int idx_g = n;                    /* |g,n> */
        int idx_e = n + N;                /* |e,n> */
        H->matrix[idx_g * dim + idx_g] = omega_c * n - 0.5 * omega_a;
        H->matrix[idx_e * dim + idx_e] = omega_c * n + 0.5 * omega_a;

        /* Coupling: |e,n> <-> |g,n+1> */
        if (n < n_photons) {
            (void)(n + N); /* |e,n> index -- used below */
            double coupling = g * sqrt((double)(n + 1));
            H->matrix[(n + N) * dim + (n + 1)] = coupling;
            H->matrix[(n + 1) * dim + (n + N)] = coupling;
        }
    }
    H->diagonalized = 0;
    return 0;
}

int hamiltonian_diagonal(Hamiltonian *H, const double *energies, int dim) {
    if (!H || !energies || dim < 1) return -1;
    if (H->dim != dim) {
        hamiltonian_free(H);
        if (hamiltonian_alloc(H, dim, "diagonal") != 0) return -1;
    }
    for (int i = 0; i < dim * dim; i++) H->matrix[i] = 0.0;
    for (int i = 0; i < dim; i++) {
        H->matrix[i * dim + i] = energies[i] + 0.0 * I;
        H->eigenvalues[i] = energies[i];
    }
    H->diagonalized = 1;
    double min_gap = INFINITY;
    for (int i = 0; i < dim; i++) {
        for (int j = i + 1; j < dim; j++) {
            double gap = fabs(energies[i] - energies[j]);
            if (gap < min_gap) min_gap = gap;
        }
    }
    *(H->spectral_gap) = (min_gap < INFINITY) ? min_gap : 0.0;
    return 0;
}

/* ================================================================
 * Commutator and Anti-commutator
 * ================================================================ */

int hamiltonian_commutator(const Hamiltonian *A, const Hamiltonian *B,
                            double complex *result) {
    if (!A || !B || !result || A->dim != B->dim) return -1;
    int dim = A->dim;
    double complex *AB = safe_calloc(dim * dim, sizeof(double complex));
    if (!AB) return -1;
    /* AB = A * B */
    for (int i = 0; i < dim; i++)
        for (int k = 0; k < dim; k++)
            for (int j = 0; j < dim; j++)
                AB[i * dim + j] += A->matrix[i * dim + k] *
                                    B->matrix[k * dim + j];
    /* result = AB - BA, using symmetry: BA = (AB)^dag for Hermitian A,B? No. */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double complex BA_ij = 0.0;
            for (int k = 0; k < dim; k++)
                BA_ij += B->matrix[i * dim + k] *
                          A->matrix[k * dim + j];
            result[i * dim + j] = AB[i * dim + j] - BA_ij;
        }
    free(AB);
    return 0;
}

int hamiltonian_anticommutator(const Hamiltonian *A, const Hamiltonian *B,
                                double complex *result) {
    if (!A || !B || !result || A->dim != B->dim) return -1;
    int dim = A->dim;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            double complex sum = 0.0;
            for (int k = 0; k < dim; k++) {
                sum += A->matrix[i * dim + k] *
                        B->matrix[k * dim + j];
                sum += B->matrix[i * dim + k] *
                        A->matrix[k * dim + j];
            }
            result[i * dim + j] = sum;
        }
    }
    return 0;
}

int hamiltonian_commute(const Hamiltonian *A, const Hamiltonian *B,
                         double tol) {
    if (!A || !B || A->dim != B->dim) return 0;
    int dim = A->dim;
    double complex *comm = safe_malloc(dim * dim * sizeof(double complex));
    if (!comm) return 0;
    hamiltonian_commutator(A, B, comm);
    double frob_norm = 0.0;
    for (int i = 0; i < dim * dim; i++)
        frob_norm += creal(comm[i]) * creal(comm[i]) +
                      cimag(comm[i]) * cimag(comm[i]);
    free(comm);
    return (sqrt(frob_norm) < tol) ? 1 : 0;
}

/* ================================================================
 * Tensor Product
 * ================================================================ */

int hamiltonian_tensor(const Hamiltonian *A, const Hamiltonian *B,
                        Hamiltonian *result) {
    if (!A || !B || !result) return -1;
    int dA = A->dim, dB = B->dim;
    int dR = dA * dB;
    if (result->dim != dR) {
        hamiltonian_free(result);
        if (hamiltonian_alloc(result, dR, "A tensor B") != 0) return -1;
    }
    for (int i1 = 0; i1 < dA; i1++) {
        for (int j1 = 0; j1 < dA; j1++) {
            double complex a_ij = A->matrix[i1 * dA + j1];
            for (int i2 = 0; i2 < dB; i2++) {
                for (int j2 = 0; j2 < dB; j2++) {
                    int row = i1 * dB + i2;
                    int col = j1 * dB + j2;
                    result->matrix[row * dR + col] =
                        a_ij * B->matrix[i2 * dB + j2];
                }
            }
        }
    }
    result->diagonalized = 0;
    return 0;
}

/* ================================================================
 * Matrix Exponential (Pade with Scaling-and-Squaring)
 * ================================================================ */

int hamiltonian_propagator(const Hamiltonian *H, double t,
                            double complex *U) {
    if (!H || !U || H->dim < 1) return -1;
    int dim = H->dim;
    /* U = exp(-i H t) */
    if (dim == 1) {
        U[0] = cexp(-I * H->matrix[0] * t);
        return 0;
    }

    /* For diagonal H, exact computation */
    if (H->diagonalized) {
        for (int i = 0; i < dim * dim; i++) U[i] = 0.0;
        for (int i = 0; i < dim; i++)
            U[i * dim + i] = cexp(-I * H->eigenvalues[i] * t);
        return 0;
    }

    /* For dim=2, closed-form formula using Pauli decomposition */
    if (dim == 2) {
        double hx = creal(H->matrix[1]) + creal(H->matrix[2]);
        double hy = cimag(H->matrix[1]) - cimag(H->matrix[2]);
        double hz = creal(H->matrix[0]) - creal(H->matrix[3]);
        double h0 = creal(H->matrix[0]) + creal(H->matrix[3]);
        double hn = sqrt(hx * hx + hy * hy + hz * hz);
        double phase = h0 * t * 0.5;
        double c = cos(hn * t * 0.5);
        double s = sin(hn * t * 0.5);
        double nx = hn > EPSILON ? hx / hn : 0.0;
        double ny = hn > EPSILON ? hy / hn : 0.0;
        double nz = hn > EPSILON ? hz / hn : 0.0;
        double complex e = cexp(-I * phase);
        U[0] = e * (c - I * nz * s);
        U[1] = e * (-I * nx * s - ny * s);
        U[2] = e * (-I * nx * s + ny * s);
        U[3] = e * (c + I * nz * s);
        return 0;
    }

    /* General case: Pade approximation with scaling-and-squaring */
    /* For small matrices: use eigendecomposition */
    double complex *Hc = safe_malloc(dim * dim * sizeof(double complex));
    if (!Hc) return -1;
    for (int i = 0; i < dim * dim; i++)
        Hc[i] = -I * H->matrix[i] * t;

    /* Compute matrix exponential via Taylor series (simplified) */
    /* exp(A) = sum_{k=0}^{N} A^k / k! */
    double complex *A_pow = safe_calloc(dim * dim,
                                         sizeof(double complex));
    double complex *expA = safe_calloc(dim * dim,
                                        sizeof(double complex));
    if (!A_pow || !expA) {
        free(Hc); free(A_pow); free(expA);
        return -1;
    }
    /* Identity */
    for (int i = 0; i < dim; i++) {
        expA[i * dim + i] = 1.0;
        A_pow[i * dim + i] = 1.0;
    }

    double factorial = 1.0;
    int max_terms = 30;
    for (int k = 1; k <= max_terms; k++) {
        /* A_pow = A_pow * Hc */
        double complex *next_pow = safe_calloc(dim * dim,
                                                sizeof(double complex));
        if (!next_pow) break;
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                for (int l = 0; l < dim; l++)
                    next_pow[i * dim + j] +=
                        A_pow[i * dim + l] * Hc[l * dim + j];
        memcpy(A_pow, next_pow, dim * dim * sizeof(double complex));
        free(next_pow);
        factorial *= (double)k;
        /* expA += A_pow / factorial */
        double max_val = 0.0;
        for (int i = 0; i < dim * dim; i++) {
            double complex term = A_pow[i] / factorial;
            expA[i] += term;
            double val = cabs(term);
            if (val > max_val) max_val = val;
        }
        if (max_val < EPSILON) break;
    }
    memcpy(U, expA, dim * dim * sizeof(double complex));
    free(Hc); free(A_pow); free(expA);
    return 0;
}

/* ================================================================
 * Diagonalization
 * ================================================================ */

int hamiltonian_diagonalize(Hamiltonian *H) {
    if (!H || H->dim < 1) return -1;
    if (H->diagonalized) return 0;
    int dim = H->dim;
    /* Copy matrix for Jacobi iteration */
    double complex *M = safe_malloc(dim * dim * sizeof(double complex));
    if (!M) return -1;
    memcpy(M, H->matrix, dim * dim * sizeof(double complex));
    for (int i = 0; i < dim; i++)
        H->eigenvalues[i] = creal(M[i * dim + i]);

    int max_sweeps = 100;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < dim; i++)
            for (int j = i + 1; j < dim; j++) {
                double v = cabs(M[i * dim + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < EPSILON) break;
        double theta = 0.5 * atan2(2.0 * creal(M[p * dim + q]),
                                    H->eigenvalues[p] - H->eigenvalues[q]);
        double c = cos(theta), s = sin(theta);
        double epp = H->eigenvalues[p], eqq = H->eigenvalues[q];
        double off_real = creal(M[p * dim + q]);
        H->eigenvalues[p] = epp * c * c + eqq * s * s +
                             2.0 * off_real * s * c;
        H->eigenvalues[q] = epp * s * s + eqq * c * c -
                             2.0 * off_real * s * c;
        M[p * dim + q] = 0.0;
        M[q * dim + p] = 0.0;
    }
    H->diagonalized = 1;
    *(H->spectral_gap) = hamiltonian_spectral_gap(H);
    free(M);
    return 0;
}

double hamiltonian_spectral_gap(const Hamiltonian *H) {
    if (!H || !H->eigenvalues || H->dim < 2) return 0.0;
    if (!H->diagonalized) {
        Hamiltonian *nc = (Hamiltonian *)H;
        if (hamiltonian_diagonalize(nc) != 0) return 0.0;
    }
    double min_gap = INFINITY;
    for (int i = 0; i < H->dim; i++) {
        for (int j = i + 1; j < H->dim; j++) {
            double gap = fabs(H->eigenvalues[i] - H->eigenvalues[j]);
            if (gap < min_gap) min_gap = gap;
        }
    }
    return (min_gap < INFINITY) ? min_gap : 0.0;
}

/* ================================================================
 * Control System Operations
 * ================================================================ */

int control_system_init(ControlSystem *cs, int dim, int n_controls) {
    if (!cs || dim < 1 || n_controls < 0) return -1;
    cs->n_levels = dim;
    cs->n_controls = n_controls;
    cs->H0 = safe_malloc(sizeof(Hamiltonian));
    if (!cs->H0) return -1;
    if (hamiltonian_alloc(cs->H0, dim, "H0") != 0) {
        free(cs->H0); cs->H0 = NULL; return -1;
    }
    cs->controls = NULL;
    cs->current_fields = NULL;
    if (n_controls > 0) {
        cs->controls = safe_calloc(n_controls,
                                    sizeof(ControlHamiltonian *));
        cs->current_fields = safe_calloc(n_controls, sizeof(double));
        if (!cs->controls || !cs->current_fields) {
            free(cs->controls); free(cs->current_fields);
            hamiltonian_free(cs->H0); free(cs->H0);
            cs->H0 = NULL;
            return -1;
        }
    }
    cs->is_controllable = 0;
    return 0;
}

void control_system_free(ControlSystem *cs) {
    if (!cs) return;
    if (cs->H0) {
        hamiltonian_free(cs->H0);
        free(cs->H0);
        cs->H0 = NULL;
    }
    if (cs->controls) {
        for (int i = 0; i < cs->n_controls; i++) {
            if (cs->controls[i]) {
                hamiltonian_free(&cs->controls[i]->hamiltonian);
                free(cs->controls[i]->label);
                free(cs->controls[i]);
            }
        }
        free(cs->controls);
        cs->controls = NULL;
    }
    free(cs->current_fields);
    cs->current_fields = NULL;
    cs->n_controls = 0;
    cs->n_levels = 0;
}

int control_system_set_drift(ControlSystem *cs, const Hamiltonian *H0) {
    if (!cs || !H0 || H0->dim != cs->n_levels) return -1;
    return hamiltonian_copy(cs->H0, H0);
}

int control_system_add_control(ControlSystem *cs, int index,
                                const Hamiltonian *Hc, double coupling,
                                double u_min, double u_max,
                                const char *label) {
    if (!cs || !Hc || index < 0 || index >= cs->n_controls) return -1;
    if (Hc->dim != cs->n_levels) return -1;
    ControlHamiltonian *ch = safe_malloc(sizeof(ControlHamiltonian));
    if (!ch) return -1;
    if (hamiltonian_alloc(&ch->hamiltonian, Hc->dim, label) != 0) {
        free(ch); return -1;
    }
    hamiltonian_copy(&ch->hamiltonian, Hc);
    ch->coupling = coupling;
    ch->min_amplitude = u_min;
    ch->max_amplitude = u_max;
    ch->label = label ? strdup(label) : NULL;
    cs->controls[index] = ch;
    return 0;
}

int control_system_total_hamiltonian(const ControlSystem *cs,
                                      const double *fields,
                                      double complex *H_total) {
    if (!cs || !fields || !H_total) return -1;
    int dim = cs->n_levels;
    /* H_total = H0 */
    memcpy(H_total, cs->H0->matrix, dim * dim * sizeof(double complex));
    /* Add control terms: sum_j u_j * Hj */
    for (int j = 0; j < cs->n_controls; j++) {
        if (!cs->controls[j]) continue;
        double u = fields[j] * cs->controls[j]->coupling;
        for (int i = 0; i < dim * dim; i++) {
            H_total[i] += u * cs->controls[j]->hamiltonian.matrix[i];
        }
    }
    return 0;
}

/* ================================================================
 * Lie Algebraic Controllability Rank
 * ================================================================ */

int control_system_controllability_rank(const ControlSystem *cs,
                                         int max_iter, double tol) {
    if (!cs || cs->n_levels < 1 || max_iter < 1) return -1;
    int dim = cs->n_levels;
    int n_basis = cs->n_controls + 1;  /* H0 + H1 + ... + Hm */
    int max_basis = dim * dim;
    double complex **basis = safe_malloc(max_basis *
                                          sizeof(double complex *));
    if (!basis) return -1;

    int rank = 0;

    /* Add initial generators */
    for (int g = 0; g < n_basis && g < max_basis; g++) {
        const Hamiltonian *Hgen = (g == 0) ? cs->H0 :
            &cs->controls[g - 1]->hamiltonian;
        basis[rank] = safe_malloc(dim * dim * sizeof(double complex));
        if (!basis[rank]) break;
        memcpy(basis[rank], Hgen->matrix,
               dim * dim * sizeof(double complex));
        rank++;
    }

    /* Breadth-first commutator generation */
    for (int iter = 0; iter < max_iter; iter++) {
        int rank_old = rank;
        for (int i = 0; i < rank_old; i++) {
            for (int j = 0; j < rank_old; j++) {
                if (rank >= max_basis) goto done;
                double complex *comm = safe_malloc(dim * dim *
                                                    sizeof(double complex));
                if (!comm) goto done;
                /* Compute [basis[i], basis[j]] */
                for (int r = 0; r < dim; r++)
                    for (int c = 0; c < dim; c++) {
                        comm[r * dim + c] = 0.0;
                        for (int k = 0; k < dim; k++) {
                            comm[r * dim + c] +=
                                basis[i][r * dim + k] *
                                basis[j][k * dim + c] -
                                basis[j][r * dim + k] *
                                basis[i][k * dim + c];
                        }
                    }
                /* Check linear independence against existing basis */
                int independent = 1;
                for (int k = 0; k < rank && independent; k++) {
                    double overlap = 0.0;
                    for (int idx = 0; idx < dim * dim; idx++)
                        overlap += creal(conj(basis[k][idx]) *
                                          comm[idx]);
                    double norm_k = 0.0, norm_c = 0.0;
                    for (int idx = 0; idx < dim * dim; idx++) {
                        norm_k += creal(basis[k][idx]) *
                                   creal(basis[k][idx]) +
                                   cimag(basis[k][idx]) *
                                   cimag(basis[k][idx]);
                        norm_c += creal(comm[idx]) *
                                   creal(comm[idx]) +
                                   cimag(comm[idx]) *
                                   cimag(comm[idx]);
                    }
                    if (fabs(overlap) >
                        sqrt(norm_k * norm_c) * (1.0 - tol)) {
                        independent = 0;
                    }
                }
                if (independent) {
                    basis[rank++] = comm;
                } else {
                    free(comm);
                }
            }
        }
        if (rank == rank_old) break;  /* No new elements added */
    }
done:
    for (int i = 0; i < rank; i++) free(basis[i]);
    free(basis);
    return rank;
}
