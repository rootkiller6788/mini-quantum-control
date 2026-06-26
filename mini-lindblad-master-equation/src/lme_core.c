#include "lme_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* lme_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "LME: alloc %zu bytes failed\n", size); abort(); }
    return ptr;
}

static double lme_gauss(void) {
    double u1 = ((double)rand() + 1.0) / ((double)RAND_MAX + 2.0);
    double u2 = ((double)rand() + 1.0) / ((double)RAND_MAX + 2.0);
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * LME_PI * u2);
}

/* ---- Complex Utilities ---- */
double lme_complex_abs(LMEComplex z) {
    return sqrt(creal(z) * creal(z) + cimag(z) * cimag(z));
}
double lme_complex_abs2(LMEComplex z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}
LMEComplex lme_complex_exp(LMEComplex z) {
    double a = creal(z), b = cimag(z);
    return exp(a) * cos(b) + LME_I * exp(a) * sin(b);
}
LMEComplex lme_complex_log(LMEComplex z) {
    double r = lme_complex_abs(z);
    double theta = atan2(cimag(z), creal(z));
    return log(r) + LME_I * theta;
}
double lme_complex_real(LMEComplex z) { return creal(z); }
double lme_complex_imag(LMEComplex z) { return cimag(z); }
double lme_random_uniform(void) { return (double)rand() / (double)RAND_MAX; }
double lme_random_gaussian(void) { return lme_gauss(); }

int lme_rank_revealing(double* svals, int n, double tol) {
    double max_sv = 0.0;
    for (int i = 0; i < n; i++) if (svals[i] > max_sv) max_sv = svals[i];
    double thresh = max_sv * tol; int rank = 0;
    for (int i = 0; i < n; i++) if (svals[i] > thresh) rank++;
    return rank;
}

double lme_frobenius_norm(const double _Complex* mat, int rows, int cols) {
    double sum = 0.0;
    for (int i = 0; i < rows * cols; i++) sum += lme_complex_abs2(mat[i]);
    return sqrt(sum);
}

bool lme_matrix_is_psd(const double _Complex* mat, int n, double tol) {
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            LMEComplex mij = mat[i*n + j], mji = mat[j*n + i];
            if (fabs(creal(mij) - creal(mji)) > tol ||
                fabs(cimag(mij) + cimag(mji)) > tol) return false;
        }
        if (cimag(mat[i*n + i]) > tol) return false;
    }
    return true;
}

/* ===================================================================
 * Density Matrix -- Allocation / Free / Clone
 * =================================================================== */
LMEDensityMatrix* lme_dm_create(int dimension) {
    LMEDensityMatrix* dm = (LMEDensityMatrix*)lme_alloc(sizeof(LMEDensityMatrix));
    dm->data = (double _Complex*)lme_alloc((size_t)dimension * dimension * sizeof(double _Complex));
    dm->dimension = dimension;
    dm->trace = 0.0; dm->purity = 0.0;
    dm->von_neumann_entropy = 0.0;
    dm->purity_class = LME_INVALID_STATE;
    dm->properties_computed = false;
    return dm;
}
void lme_dm_free(LMEDensityMatrix* dm) {
    if (!dm) return;
    free(dm->data); free(dm);
}
LMEDensityMatrix* lme_dm_clone(const LMEDensityMatrix* dm) {
    if (!dm) return NULL;
    LMEDensityMatrix* c = lme_dm_create(dm->dimension);
    int n2 = dm->dimension * dm->dimension;
    for (int i = 0; i < n2; i++) c->data[i] = dm->data[i];
    c->trace = dm->trace; c->purity = dm->purity;
    c->von_neumann_entropy = dm->von_neumann_entropy;
    c->purity_class = dm->purity_class;
    c->properties_computed = dm->properties_computed;
    return c;
}
LMEDensityMatrix* lme_dm_zeros(int dimension) {
    LMEDensityMatrix* dm = lme_dm_create(dimension);
    int n2 = dimension * dimension;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0*I;
    dm->trace = 0.0; dm->purity = 0.0;
    return dm;
}

/* ===================================================================
 * Density Matrix -- Initialization
 * =================================================================== */
void lme_dm_set_pure(LMEDensityMatrix* dm, int state_index) {
    if (!dm || state_index < 0 || state_index >= dm->dimension) return;
    int n = dm->dimension, n2 = n * n;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0*I;
    dm->data[state_index * n + state_index] = 1.0 + 0.0*I;
    dm->trace = 1.0; dm->purity = 1.0;
    dm->purity_class = LME_PURE_STATE;
    dm->properties_computed = true;
}
void lme_dm_set_maximally_mixed(LMEDensityMatrix* dm) {
    if (!dm || dm->dimension == 0) return;
    int n = dm->dimension, n2 = n * n;
    double inv_d = 1.0 / (double)n;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++) dm->data[i*n + i] = inv_d + 0.0*I;
    dm->trace = 1.0; dm->purity = inv_d;
    dm->purity_class = LME_MAXIMALLY_MIXED;
    dm->properties_computed = true;
}
void lme_dm_set_identity_scaled(LMEDensityMatrix* dm) {
    lme_dm_set_maximally_mixed(dm);
}
void lme_dm_set_thermal(LMEDensityMatrix* dm, const LMEHermitianOp* H, double beta) {
    if (!dm || !H || H->dimension != dm->dimension) return;
    int n = dm->dimension;
    LMEHermitianOp* Hc = lme_hop_clone(H);
    lme_hop_eigensolve(Hc);
    double Z = 0.0;
    for (int i = 0; i < n; i++) Z += exp(-beta * Hc->eigenvalues[i]);
    int n2 = n * n;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            LMEComplex sum = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++)
                sum += Hc->eigenvectors[i*n + k] * (exp(-beta*Hc->eigenvalues[k])/Z)
                       * conj(Hc->eigenvectors[j*n + k]);
            dm->data[i*n + j] = sum;
        }
    }
    lme_hop_free(Hc);
    dm->properties_computed = false;
    lme_dm_compute_properties(dm);
}
void lme_dm_set_random(LMEDensityMatrix* dm) {
    if (!dm || dm->dimension == 0) return;
    int n = dm->dimension, n2 = n * n;
    double _Complex* X = (double _Complex*)lme_alloc((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n2; i++) X[i] = lme_gauss() + LME_I * lme_gauss();
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s += X[i*n + k] * conj(X[j*n + k]);
            dm->data[i*n + j] = s;
        }
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += creal(dm->data[i*n + i]);
    for (int i = 0; i < n2; i++) dm->data[i] /= tr;
    free(X);
    dm->properties_computed = false;
    lme_dm_compute_properties(dm);
}

/* ===================================================================
 * Density Matrix -- Property Computation
 * =================================================================== */
void lme_dm_compute_properties(LMEDensityMatrix* dm) {
    if (!dm) return;
    int n = dm->dimension, n2 = n * n;
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += creal(dm->data[i*n + i]);
    dm->trace = tr;
    double pur = 0.0;
    for (int i = 0; i < n2; i++) pur += lme_complex_abs2(dm->data[i]);
    dm->purity = pur;
    double S = 0.0;
    if (n == 1) {
        S = 0.0;
    } else if (n == 2) {
        double a = creal(dm->data[0]), d = creal(dm->data[3]);
        double abs_b2 = lme_complex_abs2(dm->data[1]);
        double disc = sqrt((a-d)*(a-d) + 4.0*abs_b2);
        double e0 = (a + d + disc)/2.0, e1 = (a + d - disc)/2.0;
        if (e0 > 1e-15) S -= e0 * log(e0);
        if (e1 > 1e-15) S -= e1 * log(e1);
    } else {
        double dsum = 0.0;
        for (int i = 0; i < n; i++) dsum += creal(dm->data[i*n + i]);
        if (dsum > 1e-15) {
            double nf = 1.0 / dsum;
            for (int i = 0; i < n; i++) {
                double p = creal(dm->data[i*n + i]) * nf;
                if (p > 1e-15) S -= p * log(p);
            }
        }
    }
    dm->von_neumann_entropy = S;
    if (fabs(tr - 1.0) < 1e-10 && pur >= 1.0 - 1e-10)
        dm->purity_class = LME_PURE_STATE;
    else if (fabs(tr - 1.0) < 1e-10 && fabs(pur - 1.0/n) < 1e-10)
        dm->purity_class = LME_MAXIMALLY_MIXED;
    else if (fabs(tr - 1.0) < 1e-10)
        dm->purity_class = LME_MIXED_STATE;
    else
        dm->purity_class = LME_INVALID_STATE;
    dm->properties_computed = true;
}

double lme_dm_trace(const LMEDensityMatrix* dm) {
    if (!dm) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < dm->dimension; i++) tr += creal(dm->data[i*dm->dimension + i]);
    return tr;
}
double lme_dm_purity(const LMEDensityMatrix* dm) {
    if (!dm) return 0.0;
    double pur = 0.0;
    int n2 = dm->dimension * dm->dimension;
    for (int i = 0; i < n2; i++) pur += lme_complex_abs2(dm->data[i]);
    return pur;
}
double lme_dm_von_neumann_entropy(const LMEDensityMatrix* dm) {
    if (!dm) return 0.0;
    if (!dm->properties_computed) lme_dm_compute_properties((LMEDensityMatrix*)dm);
    return dm->von_neumann_entropy;
}
LMEPurityClass lme_dm_classify(LMEDensityMatrix* dm) {
    if (!dm) return LME_INVALID_STATE;
    if (!dm->properties_computed) lme_dm_compute_properties(dm);
    return dm->purity_class;
}
bool lme_dm_is_valid(const LMEDensityMatrix* dm, double tolerance) {
    if (!dm) return false;
    if (fabs(lme_dm_trace(dm) - 1.0) > tolerance) return false;
    int n = dm->dimension;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            LMEComplex mij = dm->data[i*n + j], mji = dm->data[j*n + i];
            if (fabs(creal(mij)-creal(mji)) > tolerance ||
                fabs(cimag(mij)+cimag(mji)) > tolerance) return false;
        }
    return true;
}

/* ===================================================================
 * Density Matrix -- Distance and Fidelity Measures (L2)
 * =================================================================== */
double lme_dm_fidelity(const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    int n = a->dimension;
    if (n == 1) return creal(a->data[0]) >= 0 && creal(b->data[0]) >= 0 ? 1.0 : 0.0;
    if (n == 2) {
        double tr_rs = 0.0;
        for (int i = 0; i < 4; i++) tr_rs += creal(a->data[i] * conj(b->data[i]));
        double det_a = creal(a->data[0]) * creal(a->data[3]) - lme_complex_abs2(a->data[1]);
        double det_b = creal(b->data[0]) * creal(b->data[3]) - lme_complex_abs2(b->data[1]);
        if (det_a < -1e-15) det_a = 0; if (det_b < -1e-15) det_b = 0;
        if (det_a < 0) det_a = 0; if (det_b < 0) det_b = 0;
        double F = tr_rs + 2.0 * sqrt(det_a * det_b);
        return F < 0 ? 0 : (F > 1 ? 1 : F);
    }
    double tr_rs = 0.0;
    int n2 = n * n;
    for (int i = 0; i < n2; i++) tr_rs += creal(a->data[i] * conj(b->data[i]));
    return tr_rs < 0 ? 0 : (tr_rs > 1 ? 1 : tr_rs);
}

double lme_dm_trace_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 1.0;
    int n = a->dimension;
    if (n == 1) return fabs(creal(a->data[0]) - creal(b->data[0])) / 2.0;
    if (n == 2) {
        double d00 = creal(a->data[0]) - creal(b->data[0]);
        double d11 = creal(a->data[3]) - creal(b->data[3]);
        LMEComplex d01 = a->data[1] - b->data[1];
        double disc = sqrt((d00-d11)*(d00-d11) + 4.0*lme_complex_abs2(d01));
        return (fabs(d00+d11+disc) + fabs(d00+d11-disc)) / 4.0;
    }
    double s = 0.0;
    for (int i = 0; i < n*n; i++) s += lme_complex_abs(a->data[i] - b->data[i]);
    return s / 2.0;
}

double lme_dm_bures_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    double F = lme_dm_fidelity(a, b);
    if (F < 0) F = 0; if (F > 1) F = 1;
    double d2 = 2.0 * (1.0 - sqrt(F));
    return d2 < 0 ? 0 : sqrt(d2);
}

double lme_dm_relative_entropy(const LMEDensityMatrix* rho, const LMEDensityMatrix* sigma) {
    if (!rho || !sigma || rho->dimension != sigma->dimension) return 1e300;
    int n = rho->dimension;
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        double p_i = creal(rho->data[i*n+i]);
        double q_i = creal(sigma->data[i*n+i]);
        if (p_i > 1e-15) {
            if (q_i > 1e-15) s += p_i * (log(p_i) - log(q_i));
            else return 1e300;
        }
    }
    return s;
}

double lme_dm_hilbert_schmidt_distance(const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 1e300;
    double s = 0.0;
    int n2 = a->dimension * a->dimension;
    for (int i = 0; i < n2; i++) s += lme_complex_abs2(a->data[i] - b->data[i]);
    return sqrt(s);
}

/* ===================================================================
 * Density Matrix -- Arithmetic Operations
 * =================================================================== */
void lme_dm_add(LMEDensityMatrix* r, const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    if (!r || !a || !b) return;
    int n2 = r->dimension * r->dimension;
    for (int i = 0; i < n2; i++) r->data[i] = a->data[i] + b->data[i];
    r->properties_computed = false;
}
void lme_dm_sub(LMEDensityMatrix* r, const LMEDensityMatrix* a, const LMEDensityMatrix* b) {
    if (!r || !a || !b) return;
    int n2 = r->dimension * r->dimension;
    for (int i = 0; i < n2; i++) r->data[i] = a->data[i] - b->data[i];
    r->properties_computed = false;
}
void lme_dm_scale(LMEDensityMatrix* r, double scalar) {
    if (!r) return;
    int n2 = r->dimension * r->dimension;
    for (int i = 0; i < n2; i++) r->data[i] *= scalar;
    r->properties_computed = false;
}

/* Commutator [H, rho] = H*rho - rho*H (coherent evolution term) */
void lme_dm_commutator(LMEDensityMatrix* result, const LMEHermitianOp* H,
                        const LMEDensityMatrix* rho) {
    if (!result || !H || !rho) return;
    int n = result->dimension, n2 = n * n;
    double _Complex* tmp = (double _Complex*)lme_alloc((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s += H->data[i*n + k] * rho->data[k*n + j];
            tmp[i*n + j] = s;
        }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s += rho->data[i*n + k] * H->data[k*n + j];
            result->data[i*n + j] = tmp[i*n + j] - s;
        }
    free(tmp);
    result->properties_computed = false;
}

/* Anti-commutator {H, rho} = H*rho + rho*H (appears in dissipator) */
void lme_dm_anticommutator(LMEDensityMatrix* result, const LMEHermitianOp* H,
                            const LMEDensityMatrix* rho) {
    if (!result || !H || !rho) return;
    int n = result->dimension, n2 = n * n;
    double _Complex* tmp = (double _Complex*)lme_alloc((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s += H->data[i*n + k] * rho->data[k*n + j];
            tmp[i*n + j] = s;
        }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++) s += rho->data[i*n + k] * H->data[k*n + j];
            result->data[i*n + j] = tmp[i*n + j] + s;
        }
    free(tmp);
    result->properties_computed = false;
}

void lme_dm_print(const LMEDensityMatrix* dm) { lme_dm_fprint(stdout, dm); }
void lme_dm_fprint(FILE* fp, const LMEDensityMatrix* dm) {
    if (!dm) { fprintf(fp, "NULL\n"); return; }
    int n = dm->dimension;
    fprintf(fp, "DensityMatrix[%d]: tr=%.6f pur=%.6f S=%.6f class=%d\n",
            n, dm->trace, dm->purity, dm->von_neumann_entropy, dm->purity_class);
    for (int i = 0; i < n; i++) {
        fprintf(fp, "  ");
        for (int j = 0; j < n; j++) {
            LMEComplex v = dm->data[i*n + j];
            fprintf(fp, "%+.4f%+.4fi  ", creal(v), cimag(v));
        }
        fprintf(fp, "\n");
    }
}

/* ===================================================================
 * Hermitian Operator -- Allocation and Basic Setup
 * =================================================================== */
LMEHermitianOp* lme_hop_create(int dimension) {
    LMEHermitianOp* op = (LMEHermitianOp*)lme_alloc(sizeof(LMEHermitianOp));
    op->data = (double _Complex*)lme_alloc((size_t)dimension * dimension * sizeof(double _Complex));
    op->dimension = dimension;
    op->eigenvalues = (double*)lme_alloc(dimension * sizeof(double));
    op->eigenvectors = (double _Complex*)lme_alloc(
        (size_t)dimension * dimension * sizeof(double _Complex));
    op->eigensystem_computed = false;
    return op;
}
void lme_hop_free(LMEHermitianOp* op) {
    if (!op) return;
    free(op->data); free(op->eigenvalues); free(op->eigenvectors); free(op);
}
LMEHermitianOp* lme_hop_clone(const LMEHermitianOp* op) {
    if (!op) return NULL;
    LMEHermitianOp* c = lme_hop_create(op->dimension);
    int n2 = op->dimension * op->dimension, n = op->dimension;
    for (int i = 0; i < n2; i++) c->data[i] = op->data[i];
    if (op->eigensystem_computed) {
        for (int i = 0; i < n; i++) c->eigenvalues[i] = op->eigenvalues[i];
        for (int i = 0; i < n2; i++) c->eigenvectors[i] = op->eigenvectors[i];
        c->eigensystem_computed = true;
    }
    return c;
}
void lme_hop_set_zero(LMEHermitianOp* op) {
    if (!op) return;
    int n2 = op->dimension * op->dimension;
    for (int i = 0; i < n2; i++) op->data[i] = 0.0 + 0.0*I;
    op->eigensystem_computed = false;
}
void lme_hop_set_identity(LMEHermitianOp* op) {
    if (!op) return;
    int n = op->dimension, n2 = n * n;
    for (int i = 0; i < n2; i++) op->data[i] = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++) op->data[i*n + i] = 1.0 + 0.0*I;
    op->eigensystem_computed = false;
}

/* Two-level system: H = (omega/2)*sigma_z + Delta*sigma_x */
void lme_hop_set_two_level(LMEHermitianOp* H, double omega, double delta) {
    if (!H || H->dimension != 2) return;
    for (int i = 0; i < 4; i++) H->data[i] = 0.0 + 0.0*I;
    H->data[0] =  omega/2.0 + 0.0*I;
    H->data[1] =  delta + 0.0*I;
    H->data[2] =  delta + 0.0*I;
    H->data[3] = -omega/2.0 + 0.0*I;
    H->eigensystem_computed = false;
}

/* Harmonic oscillator: H = omega*(n + 1/2) */
void lme_hop_set_harmonic_oscillator(LMEHermitianOp* H, double omega, int trunc) {
    if (!H || H->dimension != trunc) return;
    int n = trunc, n2 = n * n;
    for (int i = 0; i < n2; i++) H->data[i] = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++)
        H->data[i*n + i] = omega * ((double)i + 0.5) + 0.0*I;
    H->eigensystem_computed = false;
}

/* Heisenberg XXZ for 2 spins: H = J*(SxSx+SySy+Delta*SzSz) */
void lme_hop_set_heisenberg_xxz(LMEHermitianOp* H, double J, double Delta, int ns) {
    if (!H || ns < 2) return;
    int n = 1 << ns;
    if (H->dimension != n) return;
    int n2 = n * n;
    for (int i = 0; i < n2; i++) H->data[i] = 0.0 + 0.0*I;
    if (ns == 2) {
        H->data[0]  =  J*Delta + 0.0*I;
        H->data[5]  = -J*Delta + 0.0*I;
        H->data[10] = -J*Delta + 0.0*I;
        H->data[15] =  J*Delta + 0.0*I;
        H->data[6]  = 2.0*J + 0.0*I;
        H->data[9]  = 2.0*J + 0.0*I;
    } else {
        for (int i = 0; i < n; i++) {
            int pc = __builtin_popcount(i);
            H->data[i*n + i] = J * Delta * (n - 2*pc) + 0.0*I;
        }
    }
    H->eigensystem_computed = false;
}

/* Jaynes-Cummings: H = wc*a^dag*a + wa*sz/2 + g(a*s_+ + a^dag*s_-) */
void lme_hop_set_jaynes_cummings(LMEHermitianOp* H, double wc, double wa, double g, int N) {
    if (!H) return;
    int n = 2 * N;
    if (H->dimension != n) return;
    int n2 = n * n;
    for (int i = 0; i < n2; i++) H->data[i] = 0.0 + 0.0*I;
    for (int k = 0; k < N; k++) {
        int ie = 2*k, ig = 2*k + 1;
        H->data[ie*n + ie] = (wc*k + wa/2.0) + 0.0*I;
        if (ig < n) H->data[ig*n + ig] = (wc*k - wa/2.0) + 0.0*I;
        if (k < N - 1) {
            double gk = g * sqrt((double)(k+1));
            H->data[ie*n + (2*(k+1)+1)] = gk + 0.0*I;
            H->data[(2*(k+1)+1)*n + ie] = gk + 0.0*I;
        }
    }
    H->eigensystem_computed = false;
}

/* Hermiticity check */
bool lme_hop_is_hermitian(const LMEHermitianOp* op, double tol) {
    if (!op) return false;
    int n = op->dimension;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            LMEComplex aij = op->data[i*n+j], aji = op->data[j*n+i];
            if (fabs(creal(aij)-creal(aji)) > tol || fabs(cimag(aij)+cimag(aji)) > tol)
                return false;
            if (i == j && fabs(cimag(aij)) > tol) return false;
        }
    return true;
}
void lme_hop_add(LMEHermitianOp* r, const LMEHermitianOp* a, const LMEHermitianOp* b) {
    if (!r || !a || !b) return;
    int n2 = r->dimension * r->dimension;
    for (int i = 0; i < n2; i++) r->data[i] = a->data[i] + b->data[i];
    r->eigensystem_computed = false;
}
void lme_hop_scale(LMEHermitianOp* r, double s) {
    if (!r) return;
    int n2 = r->dimension * r->dimension;
    for (int i = 0; i < n2; i++) r->data[i] *= s;
    r->eigensystem_computed = false;
}

/* Jacobi eigenvalue algorithm for Hermitian matrices */
int lme_hop_eigensolve(LMEHermitianOp* op) {
    if (!op) return -1;
    int n = op->dimension;
    if (n == 1) {
        op->eigenvalues[0] = creal(op->data[0]);
        op->eigenvectors[0] = 1.0 + 0.0*I;
        op->eigensystem_computed = true;
        return 0;
    }
    if (n == 2) {
        double a = creal(op->data[0]), d = creal(op->data[3]);
        double absb = lme_complex_abs(op->data[1]);
        double disc = sqrt((a-d)*(a-d) + 4.0*absb*absb);
        op->eigenvalues[0] = (a+d+disc)/2.0;
        op->eigenvalues[1] = (a+d-disc)/2.0;
        if (absb < 1e-15) {
            op->eigenvectors[0] = 1+0*I; op->eigenvectors[1] = 0+0*I;
            op->eigenvectors[2] = 0+0*I; op->eigenvectors[3] = 1+0*I;
        } else {
            double theta = 0.5 * atan2(2.0*creal(op->data[1]), a-d);
            double c = cos(theta), s = sin(theta);
            op->eigenvectors[0] = c+0*I; op->eigenvectors[1] = -s+0*I;
            op->eigenvectors[2] = s+0*I; op->eigenvectors[3] = c+0*I;
        }
        op->eigensystem_computed = true;
        return 0;
    }
    int n2 = n * n;
    double _Complex* A = (double _Complex*)lme_alloc((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n2; i++) A[i] = op->data[i];
    for (int i = 0; i < n2; i++) op->eigenvectors[i] = (i % (n+1) == 0) ? 1.0+0.0*I : 0.0+0.0*I;
    for (int sweep = 0; sweep < 50; sweep++) {
        double maxoff = 0.0; int p = 0, q = 1;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                double ab = lme_complex_abs(A[i*n+j]);
                if (ab > maxoff) { maxoff = ab; p = i; q = j; }
            }
        if (maxoff < 1e-14) break;
        double app = creal(A[p*n+p]), aqq = creal(A[q*n+q]);
        double apq = creal(A[p*n+q]);
        double theta = 0.5 * atan2(2.0*apq, app-aqq);
        double c = cos(theta), s = sin(theta);
        for (int i = 0; i < n; i++) {
            LMEComplex Aip = A[i*n+p], Aiq = A[i*n+q];
            A[i*n+p] = c*Aip + s*Aiq; A[i*n+q] = -s*Aip + c*Aiq;
        }
        for (int j = 0; j < n; j++) {
            LMEComplex Apj = A[p*n+j], Aqj = A[q*n+j];
            A[p*n+j] = c*Apj + s*Aqj; A[q*n+j] = -s*Apj + c*Aqj;
        }
        for (int i = 0; i < n; i++) {
            LMEComplex Vip = op->eigenvectors[i*n+p], Viq = op->eigenvectors[i*n+q];
            op->eigenvectors[i*n+p] = c*Vip + s*Viq;
            op->eigenvectors[i*n+q] = -s*Vip + c*Viq;
        }
    }
    for (int i = 0; i < n; i++) op->eigenvalues[i] = creal(A[i*n+i]);
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++)
            if (op->eigenvalues[i] > op->eigenvalues[j]) {
                double te = op->eigenvalues[i];
                op->eigenvalues[i] = op->eigenvalues[j];
                op->eigenvalues[j] = te;
                for (int k = 0; k < n; k++) {
                    LMEComplex tv = op->eigenvectors[k*n+i];
                    op->eigenvectors[k*n+i] = op->eigenvectors[k*n+j];
                    op->eigenvectors[k*n+j] = tv;
                }
            }
    free(A);
    op->eigensystem_computed = true;
    return 0;
}

double lme_hop_ground_state_energy(const LMEHermitianOp* op) {
    if (!op) return 0.0;
    if (!op->eigensystem_computed) lme_hop_eigensolve((LMEHermitianOp*)op);
    return op->eigenvalues[0];
}

double lme_hop_expectation(const LMEHermitianOp* op, const LMEDensityMatrix* rho) {
    if (!op || !rho || op->dimension != rho->dimension) return 0.0;
    int n = op->dimension;
    LMEComplex sum = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            sum += op->data[i*n+j] * rho->data[j*n+i];
    return creal(sum);
}

void lme_hop_print(const LMEHermitianOp* op) {
    if (!op) { printf("NULL\n"); return; }
    int n = op->dimension;
    printf("HermitianOp[%d]:\n", n);
    for (int i = 0; i < n; i++) {
        printf("  ");
        for (int j = 0; j < n; j++) {
            LMEComplex v = op->data[i*n+j];
            printf("%+.4f%+.4fi  ", creal(v), cimag(v));
        }
        printf("\n");
    }
    if (op->eigensystem_computed) {
        printf("  Evals:");
        for (int i = 0; i < n; i++) printf(" %.6f", op->eigenvalues[i]);
        printf("\n");
    }
}

/* ===================================================================
 * Vectorized Density Matrix
 * =================================================================== */
LMEVectorizedDM* lme_vec_create(int hdim) {
    LMEVectorizedDM* v = (LMEVectorizedDM*)lme_alloc(sizeof(LMEVectorizedDM));
    int ldim = hdim * hdim;
    v->data = (double _Complex*)lme_alloc((size_t)ldim * sizeof(double _Complex));
    v->liouville_dim = ldim;
    v->hilbert_dim = hdim;
    v->norm = 0.0;
    return v;
}
void lme_vec_free(LMEVectorizedDM* v) { if (v) { free(v->data); free(v); } }
void lme_vec_from_dm(LMEVectorizedDM* v, const LMEDensityMatrix* dm) {
    if (!v || !dm || v->hilbert_dim != dm->dimension) return;
    int n = dm->dimension;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            v->data[i + j*n] = dm->data[i*n + j];
    v->norm = lme_vec_norm(v);
}
void lme_vec_to_dm(const LMEVectorizedDM* v, LMEDensityMatrix* dm) {
    if (!v || !dm || v->hilbert_dim != dm->dimension) return;
    int n = dm->dimension;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            dm->data[i*n + j] = v->data[i + j*n];
    dm->properties_computed = false;
}
double lme_vec_norm(const LMEVectorizedDM* v) {
    if (!v) return 0.0;
    double s = 0.0;
    for (int i = 0; i < v->liouville_dim; i++)
        s += lme_complex_abs2(v->data[i]);
    return sqrt(s);
}
void lme_vec_normalize(LMEVectorizedDM* v) {
    if (!v) return;
    double nrm = lme_vec_norm(v);
    if (nrm < 1e-30) return;
    for (int i = 0; i < v->liouville_dim; i++)
        v->data[i] /= nrm;
    v->norm = 1.0;
}
