/**
 * quantum_state.c -- Quantum State Implementations
 *
 * Full implementation of quantum state operations: pure states,
 * density matrices, fidelity measures, Bloch sphere conversions,
 * and mathematical utilities for quantum information.
 *
 * Knowledge Levels: L1 (Definitions), L3 (Math Structures)
 */
#include "quantum_state.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Memory Management Helpers
 * ================================================================ */

static void *safe_malloc(size_t size) {
    void *p = malloc(size);
    if (!p && size > 0) {
        fprintf(stderr, "quantum_state: malloc(%zu) failed\n", size);
    }
    return p;
}

static void *safe_calloc(size_t nmemb, size_t size) {
    void *p = calloc(nmemb, size);
    if (!p && nmemb > 0 && size > 0) {
        fprintf(stderr, "quantum_state: calloc(%zu, %zu) failed\n", nmemb, size);
    }
    return p;
}

/* ================================================================
 * Pure State Constructors
 * ================================================================ */

int pure_state_init(PureState *state, int dim) {
    if (!state || dim < 1) return -1;
    state->dim = dim;
    state->coeffs = safe_calloc(dim, sizeof(double complex));
    if (!state->coeffs) return -1;
    state->coeffs[0] = 1.0 + 0.0 * I;  /* |0> = (1,0,0,...) */
    state->norm = 1.0;
    return 0;
}

int pure_state_init_basis(PureState *state, int dim, int k) {
    if (!state || dim < 1 || k < 0 || k >= dim) return -1;
    state->dim = dim;
    state->coeffs = safe_calloc(dim, sizeof(double complex));
    if (!state->coeffs) return -1;
    state->coeffs[k] = 1.0 + 0.0 * I;
    state->norm = 1.0;
    return 0;
}

int pure_state_init_from_array(PureState *state, int dim,
                                const double complex *coeffs) {
    if (!state || dim < 1 || !coeffs) return -1;
    state->dim = dim;
    state->coeffs = safe_malloc(dim * sizeof(double complex));
    if (!state->coeffs) return -1;
    memcpy(state->coeffs, coeffs, dim * sizeof(double complex));
    double n = pure_state_normalize(state);
    if (n < EPSILON) {
        free(state->coeffs);
        state->coeffs = NULL;
        state->dim = 0;
        return -1;
    }
    return 0;
}

void pure_state_free(PureState *state) {
    if (!state) return;
    free(state->coeffs);
    state->coeffs = NULL;
    state->dim = 0;
    state->norm = 0.0;
}

int pure_state_copy(PureState *dest, const PureState *src) {
    if (!dest || !src || src->dim < 1) return -1;
    dest->dim = src->dim;
    dest->coeffs = safe_malloc(dest->dim * sizeof(double complex));
    if (!dest->coeffs) return -1;
    memcpy(dest->coeffs, src->coeffs, dest->dim * sizeof(double complex));
    dest->norm = src->norm;
    return 0;
}

/* ================================================================
 * Normalization
 * ================================================================ */

double pure_state_normalize(PureState *state) {
    if (!state || !state->coeffs || state->dim < 1) return -1.0;
    double norm_sq = 0.0;
    for (int i = 0; i < state->dim; i++) {
        double re = creal(state->coeffs[i]);
        double im = cimag(state->coeffs[i]);
        norm_sq += re * re + im * im;
    }
    double norm = sqrt(norm_sq);
    if (norm < EPSILON) return -1.0;
    double inv_norm = 1.0 / norm;
    for (int i = 0; i < state->dim; i++) {
        state->coeffs[i] *= inv_norm;
    }
    state->norm = 1.0;
    return norm;
}

/* ================================================================
 * Inner and Outer Products
 * ================================================================ */

double complex inner_product(const PureState *bra, const PureState *ket) {
    if (!bra || !ket || bra->dim != ket->dim || bra->dim < 1) {
        return 0.0 + 0.0 * I;
    }
    double complex result = 0.0 + 0.0 * I;
    for (int i = 0; i < bra->dim; i++) {
        result += conj(bra->coeffs[i]) * ket->coeffs[i];
    }
    return result;
}

int outer_product(const PureState *ket, const PureState *bra,
                   DensityMatrix *result) {
    if (!ket || !bra || !result) return -1;
    if (ket->dim != bra->dim || ket->dim != result->dim) return -1;
    for (int i = 0; i < ket->dim; i++) {
        for (int j = 0; j < ket->dim; j++) {
            result->matrix[i * ket->dim + j] =
                ket->coeffs[i] * conj(bra->coeffs[j]);
        }
    }
    return 0;
}

int pure_state_apply_unitary(const double complex *U, PureState *state) {
    if (!U || !state || !state->coeffs || state->dim < 1) return -1;
    int dim = state->dim;
    double complex *new_coeffs = safe_malloc(dim * sizeof(double complex));
    if (!new_coeffs) return -1;
    for (int i = 0; i < dim; i++) {
        new_coeffs[i] = 0.0 + 0.0 * I;
        for (int j = 0; j < dim; j++) {
            new_coeffs[i] += U[i * dim + j] * state->coeffs[j];
        }
    }
    memcpy(state->coeffs, new_coeffs, dim * sizeof(double complex));
    free(new_coeffs);
    state->norm = 1.0;  /* Unitary preserves normalization */
    return 0;
}

/* ================================================================
 * Density Matrix Constructors
 * ================================================================ */

int density_matrix_init(DensityMatrix *rho, int dim) {
    if (!rho || dim < 1) return -1;
    rho->dim = dim;
    rho->matrix = safe_calloc(dim * dim, sizeof(double complex));
    if (!rho->matrix) return -1;
    rho->purity = 0.0;
    return 0;
}

int density_matrix_from_pure(DensityMatrix *rho, const PureState *psi) {
    if (!rho || !psi || psi->dim < 1) return -1;
    int dim = psi->dim;
    if (rho->dim != dim) {
        density_matrix_free(rho);
        rho->dim = dim;
        rho->matrix = safe_malloc(dim * dim * sizeof(double complex));
        if (!rho->matrix) return -1;
    }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            rho->matrix[i * dim + j] =
                psi->coeffs[i] * conj(psi->coeffs[j]);
        }
    }
    rho->purity = 1.0;
    return 0;
}

int density_matrix_maximally_mixed(DensityMatrix *rho, int dim) {
    if (!rho || dim < 1) return -1;
    if (rho->dim != dim) {
        density_matrix_free(rho);
        rho->dim = dim;
        rho->matrix = safe_calloc(dim * dim, sizeof(double complex));
        if (!rho->matrix) return -1;
    }
    double inv_dim = 1.0 / dim;
    for (int i = 0; i < dim; i++) {
        rho->matrix[i * dim + i] = inv_dim + 0.0 * I;
    }
    rho->purity = inv_dim;
    return 0;
}

void density_matrix_free(DensityMatrix *rho) {
    if (!rho) return;
    free(rho->matrix);
    rho->matrix = NULL;
    rho->dim = 0;
    rho->purity = 0.0;
}

int density_matrix_copy(DensityMatrix *dest, const DensityMatrix *src) {
    if (!dest || !src || src->dim < 1) return -1;
    if (dest->dim != src->dim) {
        density_matrix_free(dest);
        dest->dim = src->dim;
        dest->matrix = safe_malloc(src->dim * src->dim *
                                    sizeof(double complex));
        if (!dest->matrix) return -1;
    }
    memcpy(dest->matrix, src->matrix,
           src->dim * src->dim * sizeof(double complex));
    dest->purity = src->purity;
    return 0;
}

/* ================================================================
 * Density Matrix Properties
 * ================================================================ */

double complex density_matrix_trace(const DensityMatrix *rho) {
    if (!rho || !rho->matrix || rho->dim < 1) return 0.0 + 0.0 * I;
    double complex tr = 0.0 + 0.0 * I;
    for (int i = 0; i < rho->dim; i++) {
        tr += rho->matrix[i * rho->dim + i];
    }
    return tr;
}

double density_matrix_purity(const DensityMatrix *rho) {
    if (!rho || !rho->matrix || rho->dim < 1) return -1.0;
    int dim = rho->dim;
    double purity = 0.0;
    /* Tr(rho^2) = sum_{i,j} rho_{i,j} * rho_{j,i} */
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            double complex rij = rho->matrix[i * dim + j];
            double complex rji = rho->matrix[j * dim + i];
            purity += creal(rij * rji);
        }
    }
    return purity;
}

double density_matrix_entropy(const DensityMatrix *rho) {
    if (!rho || !rho->matrix || rho->dim < 1) return -1.0;
    int dim = rho->dim;
    /* Allocate workspace for eigenvalue computation */
    double complex *workspace = safe_malloc(dim * dim *
                                             sizeof(double complex));
    if (!workspace) return -1.0;
    memcpy(workspace, rho->matrix, dim * dim * sizeof(double complex));

    /* Simple Jacobi eigenvalue algorithm for Hermitian matrices */
    /* Since density matrix is small (dim <= 16 typically), Jacobi is fine */
    double *eigenvalues = safe_malloc(dim * sizeof(double));
    if (!eigenvalues) { free(workspace); return -1.0; }

    /* Initialize eigenvalues from diagonal */
    for (int i = 0; i < dim; i++) {
        eigenvalues[i] = creal(workspace[i * dim + i]);
    }

    /* Jacobi rotations (simplified for small matrices) */
    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_offdiag = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < dim; i++) {
            for (int j = i + 1; j < dim; j++) {
                double val = cabs(workspace[i * dim + j]);
                if (val > max_offdiag) {
                    max_offdiag = val;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_offdiag < EPSILON) break;

        double theta = 0.5 * atan2(2.0 * creal(workspace[p * dim + q]),
            eigenvalues[p] - eigenvalues[q]);
        double c = cos(theta);
        double s = sin(theta);

        /* Update eigenvalues */
        double app = eigenvalues[p];
        double aqq = eigenvalues[q];
        eigenvalues[p] = app * c * c + aqq * s * s +
                         2.0 * creal(workspace[p * dim + q]) * s * c;
        eigenvalues[q] = app * s * s + aqq * c * c -
                         2.0 * creal(workspace[p * dim + q]) * s * c;
        workspace[p * dim + q] = 0.0 + 0.0 * I;
        workspace[q * dim + p] = 0.0 + 0.0 * I;

        for (int k = 0; k < dim; k++) {
            if (k != p && k != q) {
                double complex akp = workspace[k * dim + p];
                double complex akq = workspace[k * dim + q];
                workspace[k * dim + p] = c * akp + s * akq;
                workspace[p * dim + k] = conj(workspace[k * dim + p]);
                workspace[k * dim + q] = -s * akp + c * akq;
                workspace[q * dim + k] = conj(workspace[k * dim + q]);
            }
        }
    }

    double entropy = 0.0;
    for (int i = 0; i < dim; i++) {
        if (eigenvalues[i] > EPSILON) {
            entropy -= eigenvalues[i] * log(eigenvalues[i]);
        }
    }
    free(workspace);
    free(eigenvalues);
    return entropy;
}

int density_matrix_apply_unitary(const double complex *U,
                                  DensityMatrix *rho) {
    if (!U || !rho || !rho->matrix || rho->dim < 1) return -1;
    int dim = rho->dim;
    /* rho_new = U * rho * U^dagger */
    /* Step 1: temp = rho * U^dagger */
    double complex *temp = safe_calloc(dim * dim, sizeof(double complex));
    double complex *result = safe_calloc(dim * dim, sizeof(double complex));
    if (!temp || !result) { free(temp); free(result); return -1; }

    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            for (int k = 0; k < dim; k++) {
                temp[i * dim + j] += rho->matrix[i * dim + k] *
                                      conj(U[j * dim + k]);
            }
        }
    }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            for (int k = 0; k < dim; k++) {
                result[i * dim + j] += U[i * dim + k] *
                                        temp[k * dim + j];
            }
        }
    }
    memcpy(rho->matrix, result, dim * dim * sizeof(double complex));
    rho->purity = density_matrix_purity(rho);
    free(temp);
    free(result);
    return 0;
}

double observable_expectation(const double complex *O,
                               const DensityMatrix *rho, int dim) {
    if (!O || !rho || !rho->matrix || dim < 1) return 0.0;
    double expect = 0.0;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            expect += creal(O[j * dim + i] * rho->matrix[i * dim + j]);
        }
    }
    return expect;
}

int density_matrix_validate(const DensityMatrix *rho, double tol) {
    if (!rho || !rho->matrix || rho->dim < 1) return -1;
    int dim = rho->dim;
    int flags = 0;

    /* Check Hermiticity: rho_{ij} = conj(rho_{ji}) */
    for (int i = 0; i < dim; i++) {
        for (int j = i; j < dim; j++) {
            double complex diff = rho->matrix[i * dim + j] -
                                   conj(rho->matrix[j * dim + i]);
            if (cabs(diff) > tol) { flags |= 1; break; }
        }
        if (flags & 1) break;
    }

    /* Check unit trace */
    double tr = creal(density_matrix_trace(rho));
    if (fabs(tr - 1.0) > tol) flags |= 2;

    /* Basic PSD check via diagonal dominance (simplified) */
    /* Full PSD check would require eigenvalue decomposition */
    for (int i = 0; i < dim; i++) {
        if (creal(rho->matrix[i * dim + i]) < -tol) {
            flags |= 4;
            break;
        }
    }

    return flags;
}

/* ================================================================
 * Bloch Sphere Conversions
 * ================================================================ */

int density_matrix_to_bloch(const DensityMatrix *rho, BlochVector *bloch) {
    if (!rho || !bloch || rho->dim != 2) return -1;
    /* r_i = Tr(sigma_i * rho) */
    bloch->x = 2.0 * creal(rho->matrix[0 * 2 + 1]);
    bloch->y = 2.0 * cimag(rho->matrix[1 * 2 + 0]);
    bloch->z = creal(rho->matrix[0 * 2 + 0] - rho->matrix[1 * 2 + 1]);
    bloch->radius = sqrt(bloch->x * bloch->x +
                          bloch->y * bloch->y +
                          bloch->z * bloch->z);
    return 0;
}

int bloch_to_density_matrix(const BlochVector *bloch, DensityMatrix *rho) {
    if (!bloch || !rho || rho->dim != 2) return -1;
    double x = bloch->x, y = bloch->y, z = bloch->z;
    double r = sqrt(x*x + y*y + z*z);
    if (r > 1.0 + EPSILON) return -1;  /* Invalid Bloch vector */
    rho->matrix[0] = 0.5 * (1.0 + z) + 0.0 * I;
    rho->matrix[1] = 0.5 * (x - I * y);
    rho->matrix[2] = 0.5 * (x + I * y);
    rho->matrix[3] = 0.5 * (1.0 - z) + 0.0 * I;
    rho->purity = 0.5 * (1.0 + r * r);
    return 0;
}

/* ================================================================
 * Fidelity and Distance Measures
 * ================================================================ */

double pure_state_fidelity(const PureState *psi, const PureState *phi) {
    if (!psi || !phi || psi->dim != phi->dim) return 0.0;
    double complex overlap = inner_product(psi, phi);
    double f = creal(overlap) * creal(overlap) +
               cimag(overlap) * cimag(overlap);
    return f;
}

double uhlmann_fidelity(const DensityMatrix *rho,
                         const DensityMatrix *sigma) {
    if (!rho || !sigma || rho->dim != sigma->dim) return 0.0;
    int dim = rho->dim;

    /* For pure states, use the simpler formula */
    if (rho->purity > 1.0 - EPSILON && sigma->purity > 1.0 - EPSILON) {
        /* Compute sqrt(rho) * sigma * sqrt(rho) trace */
        /* Since both are pure, this is just overlap of eigenvectors */
        double f = 0.0;
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                f += creal(conj(rho->matrix[i * dim + j]) *
                            sigma->matrix[i * dim + j]);
            }
        }
        return f;
    }

    /* General case: Tr(sqrt(sqrt(rho) * sigma * sqrt(rho))) */
    /* Use eigenvalue approach */
    double complex *M = safe_malloc(dim * dim * sizeof(double complex));
    double *eval = safe_malloc(dim * sizeof(double));
    if (!M || !eval) { free(M); free(eval); return 0.0; }

    /* Compute sqrt(rho) approximately via series for small dim */
    /* For dim <= 4: eigendecompose rho, then compute sqrt */
    double complex *sqrt_rho = safe_malloc(dim * dim *
                                            sizeof(double complex));
    if (!sqrt_rho) { free(M); free(eval); return 0.0; }

    /* Simple case: use rho directly (approximation for small dim) */
    /* Better: compute M = rho * sigma and find its eigenvalues */
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            M[i * dim + j] = 0.0 + 0.0 * I;
            for (int k = 0; k < dim; k++) {
                M[i * dim + j] += rho->matrix[i * dim + k] *
                                   sigma->matrix[k * dim + j];
            }
        }
    }

    /* Use sqrt(rho) from eigendecomposition */
    double complex *eigvecs = safe_malloc(dim * dim *
                                           sizeof(double complex));
    if (!eigvecs) {
        free(M); free(eval); free(sqrt_rho);
        return 0.0;
    }
    /* Copy rho for eigendecomposition */
    for (int i = 0; i < dim * dim; i++) {
        sqrt_rho[i] = rho->matrix[i];
    }
    /* Simple Jacobi for small dim */
    for (int i = 0; i < dim; i++) eval[i] = creal(sqrt_rho[i * dim + i]);
    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < dim; i++)
            for (int j = i + 1; j < dim; j++) {
                double v = cabs(sqrt_rho[i * dim + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < EPSILON) break;
        double theta = 0.5 * atan2(2.0 * creal(sqrt_rho[p * dim + q]),
                                    eval[p] - eval[q]);
        double c = cos(theta), s = sin(theta);
        double epp = eval[p], eqq = eval[q];
        eval[p] = epp * c * c + eqq * s * s +
                  2.0 * creal(sqrt_rho[p * dim + q]) * s * c;
        eval[q] = epp * s * s + eqq * c * c -
                  2.0 * creal(sqrt_rho[p * dim + q]) * s * c;
        sqrt_rho[p * dim + q] = 0.0;
        sqrt_rho[q * dim + p] = 0.0;
    }

    /* Compute Tr(sqrt(M)) via eigenvalues of M */
    /* Simplified: use trace of absolute value via sqrt of eigenvalues */
    /* Approximate: Tr(sqrt(M)) for Hermitian M */
    double fidelity = 0.0;
    for (int i = 0; i < dim; i++) {
        if (eval[i] > EPSILON) fidelity += sqrt(eval[i]);
    }
    fidelity = fidelity * fidelity;

    free(M); free(eval); free(sqrt_rho); free(eigvecs);
    if (fidelity > 1.0) fidelity = 1.0;
    if (fidelity < 0.0) fidelity = 0.0;
    return fidelity;
}

double trace_distance(const DensityMatrix *rho,
                       const DensityMatrix *sigma) {
    if (!rho || !sigma || rho->dim != sigma->dim) return -1.0;
    int dim = rho->dim;
    double complex *diff = safe_malloc(dim * dim * sizeof(double complex));
    if (!diff) return -1.0;
    for (int i = 0; i < dim * dim; i++) {
        diff[i] = rho->matrix[i] - sigma->matrix[i];
    }
    /* ||diff||_1 = Tr(sqrt(diff^dag * diff)) */
    /* For Hermitian diff, this is sum of absolute eigenvalues */
    double *evals = safe_malloc(dim * sizeof(double));
    if (!evals) { free(diff); return -1.0; }
    for (int i = 0; i < dim; i++) evals[i] = creal(diff[i * dim + i]);

    /* Simple Jacobi for eigenvalues */
    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < dim; i++)
            for (int j = i + 1; j < dim; j++) {
                double v = cabs(diff[i * dim + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < EPSILON) break;
        double theta = 0.5 * atan2(2.0 * creal(diff[p * dim + q]),
                                    evals[p] - evals[q]);
        double c = cos(theta), s = sin(theta);
        double epp = evals[p], eqq = evals[q];
        evals[p] = epp * c * c + eqq * s * s +
                   2.0 * creal(diff[p * dim + q]) * s * c;
        evals[q] = epp * s * s + eqq * c * c -
                   2.0 * creal(diff[p * dim + q]) * s * c;
        diff[p * dim + q] = 0.0;
        diff[q * dim + p] = 0.0;
    }
    double trace_dist = 0.0;
    for (int i = 0; i < dim; i++) trace_dist += fabs(evals[i]);
    free(diff); free(evals);
    return 0.5 * trace_dist;
}

double hilbert_schmidt_distance(const DensityMatrix *rho,
                                 const DensityMatrix *sigma) {
    if (!rho || !sigma || rho->dim != sigma->dim) return -1.0;
    int dim = rho->dim;
    double dist_sq = 0.0;
    for (int i = 0; i < dim * dim; i++) {
        double complex d = rho->matrix[i] - sigma->matrix[i];
        dist_sq += creal(d) * creal(d) + cimag(d) * cimag(d);
    }
    return sqrt(dist_sq);
}

double relative_entropy(const DensityMatrix *rho,
                         const DensityMatrix *sigma) {
    if (!rho || !sigma || rho->dim != sigma->dim) return -1.0;
    double S_rho = density_matrix_entropy(rho);
    if (S_rho < 0) return -1.0;

    /* S(rho||sigma) = -S(rho) - Tr(rho log sigma) */
    /* Compute Tr(rho log sigma) */
    int dim = rho->dim;
    /* Diagonalize sigma */
    double complex *sigma_copy = safe_malloc(dim * dim *
                                              sizeof(double complex));
    double *sigma_evals = safe_malloc(dim * sizeof(double));
    if (!sigma_copy || !sigma_evals) {
        free(sigma_copy); free(sigma_evals);
        return -1.0;
    }
    memcpy(sigma_copy, sigma->matrix, dim * dim * sizeof(double complex));
    for (int i = 0; i < dim; i++)
        sigma_evals[i] = creal(sigma_copy[i * dim + i]);

    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0; int p = 0, q = 1;
        for (int i = 0; i < dim; i++)
            for (int j = i + 1; j < dim; j++) {
                double v = cabs(sigma_copy[i * dim + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < EPSILON) break;
        double theta = 0.5 * atan2(2.0 * creal(sigma_copy[p * dim + q]),
                                    sigma_evals[p] - sigma_evals[q]);
        double c = cos(theta), s = sin(theta);
        double epp = sigma_evals[p], eqq = sigma_evals[q];
        sigma_evals[p] = epp * c * c + eqq * s * s +
                         2.0 * creal(sigma_copy[p * dim + q]) * s * c;
        sigma_evals[q] = epp * s * s + eqq * c * c -
                         2.0 * creal(sigma_copy[p * dim + q]) * s * c;
        sigma_copy[p * dim + q] = 0.0;
        sigma_copy[q * dim + p] = 0.0;
    }

    double tr_rho_log_sigma = 0.0;
    for (int i = 0; i < dim; i++) {
        if (sigma_evals[i] > EPSILON) {
            tr_rho_log_sigma += creal(rho->matrix[i * dim + i]) *
                                 log(sigma_evals[i]);
        }
    }
    free(sigma_copy); free(sigma_evals);
    return -S_rho - tr_rho_log_sigma;
}

double state_distance(const DensityMatrix *rho,
                      const DensityMatrix *target,
                      StateDistanceType type) {
    if (!rho || !target) return -1.0;
    switch (type) {
        case DISTANCE_FIDELITY:
            return 1.0 - uhlmann_fidelity(rho, target);
        case DISTANCE_TRACE:
            return trace_distance(rho, target);
        case DISTANCE_HILBERT_SCHMIDT:
            return hilbert_schmidt_distance(rho, target);
        case DISTANCE_RELATIVE_ENTROPY:
            return relative_entropy(rho, target);
        case DISTANCE_BURES: {
            double f = uhlmann_fidelity(rho, target);
            double a = acos(sqrt(f > 0 ? f : 0.0));
            return a * a;
        }
        case DISTANCE_OVERLAP:
        default:
            return 1.0 - uhlmann_fidelity(rho, target);
    }
}

/* ================================================================
 * Bloch Sphere Angle Utilities
 * ================================================================ */

void pure_state_from_bloch_angles(PureState *state,
                                   double theta, double phi) {
    if (!state || state->dim != 2) return;
    state->coeffs[0] = cos(theta / 2.0) + 0.0 * I;
    state->coeffs[1] = cos(phi) * sin(theta / 2.0) +
                        I * sin(phi) * sin(theta / 2.0);
    state->norm = 1.0;
}

int pure_state_to_bloch_angles(const PureState *psi,
                                double *theta, double *phi) {
    if (!psi || psi->dim != 2 || !theta || !phi) return -1;
    double r0 = cabs(psi->coeffs[0]);
    double r1 = cabs(psi->coeffs[1]);
    if (r0 > 1.0) r0 = 1.0;  /* Clamp for numerical stability */
    *theta = 2.0 * acos(r0);
    if (r1 < EPSILON) {
        *phi = 0.0;
    } else {
        *phi = atan2(cimag(psi->coeffs[1]), creal(psi->coeffs[1]));
        /* Adjust for global phase to make c0 real and non-negative */
        double global_phase = atan2(cimag(psi->coeffs[0]),
                                     creal(psi->coeffs[0]));
        *phi -= global_phase;
    }
    return 0;
}

/* ================================================================
 * Partial Trace
 * ================================================================ */

int partial_trace(const DensityMatrix *rho_AB, int dimA, int dimB,
                   DensityMatrix *rho_A) {
    if (!rho_AB || !rho_A || dimA < 1 || dimB < 1) return -1;
    if (rho_AB->dim != dimA * dimB) return -1;
    if (rho_A->dim != dimA) return -1;

    /* rho_A_{i,k} = sum_{j=0}^{dimB-1} rho_AB_{(i,j),(k,j)} */
    for (int i = 0; i < dimA; i++) {
        for (int k = 0; k < dimA; k++) {
            double complex sum = 0.0 + 0.0 * I;
            for (int j = 0; j < dimB; j++) {
                int idx_AB_1 = (i * dimB + j) * (dimA * dimB) + (k * dimB + j);
                sum += rho_AB->matrix[idx_AB_1];
            }
            rho_A->matrix[i * dimA + k] = sum;
        }
    }
    rho_A->purity = density_matrix_purity(rho_A);
    return 0;
}

/* ================================================================
 * Thermal State
 * ================================================================ */

int density_matrix_thermal(DensityMatrix *rho, const double complex *H,
                            int dim, double beta) {
    if (!rho || !H || dim < 1 || beta < 0.0) return -1;
    /* rho = exp(-beta H) / Z */
    /* Compute exp(-beta H) via eigendecomposition */
    double complex *H_copy = safe_malloc(dim * dim * sizeof(double complex));
    double *evals = safe_malloc(dim * sizeof(double));
    if (!H_copy || !evals) { free(H_copy); free(evals); return -1; }

    memcpy(H_copy, H, dim * dim * sizeof(double complex));
    for (int i = 0; i < dim; i++) evals[i] = creal(H_copy[i * dim + i]);

    /* Simple Jacobi */
    int max_sweeps = 50;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0; int p = 0, q = 1;
        for (int i = 0; i < dim; i++)
            for (int j = i + 1; j < dim; j++) {
                double v = cabs(H_copy[i * dim + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        if (max_off < EPSILON) break;
        double theta = 0.5 * atan2(2.0 * creal(H_copy[p * dim + q]),
                                    evals[p] - evals[q]);
        double c = cos(theta), s = sin(theta);
        double epp = evals[p], eqq = evals[q];
        evals[p] = epp * c * c + eqq * s * s +
                   2.0 * creal(H_copy[p * dim + q]) * s * c;
        evals[q] = epp * s * s + eqq * c * c -
                   2.0 * creal(H_copy[p * dim + q]) * s * c;
        H_copy[p * dim + q] = 0.0;
        H_copy[q * dim + p] = 0.0;
    }

    /* Compute Z = sum_i exp(-beta * E_i) */
    double Z = 0.0;
    for (int i = 0; i < dim; i++) Z += exp(-beta * evals[i]);

    /* Construct diagonal density matrix in energy eigenbasis */
    if (rho->dim != dim) {
        density_matrix_free(rho);
        rho->dim = dim;
        rho->matrix = safe_calloc(dim * dim, sizeof(double complex));
        if (!rho->matrix) { free(H_copy); free(evals); return -1; }
    }
    for (int i = 0; i < dim; i++) {
        rho->matrix[i * dim + i] = exp(-beta * evals[i]) / Z + 0.0 * I;
    }
    rho->purity = density_matrix_purity(rho);
    free(H_copy); free(evals);
    return 0;
}
