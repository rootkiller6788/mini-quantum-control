#include "qsm_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

/* Safe memory allocation with null check */
static void* qsm_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QSM: allocation of %zu bytes failed\n", size); abort(); }
    return ptr;
}

/* Box-Muller: generate Gaussian(0,1) */
static double qsm_gauss(void) {
    double u1 = (double)rand() / (double)RAND_MAX;
    double u2 = (double)rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * QSM_PI * u2);
}

/* ============================================================================
 * QSMState Operations
 * ============================================================================ */

QSMState* qsm_state_create(int dimension) {
    QSMState* state = (QSMState*)qsm_alloc(sizeof(QSMState));
    state->amplitudes = (double _Complex*)qsm_alloc(dimension * sizeof(double _Complex));
    state->dimension = dimension;
    state->norm = 0.0;
    state->normalized = false;
    return state;
}

void qsm_state_free(QSMState* state) {
    if (!state) return;
    free(state->amplitudes);
    free(state);
}

QSMState* qsm_state_clone(const QSMState* state) {
    if (!state) return NULL;
    QSMState* clone = qsm_state_create(state->dimension);
    for (int i = 0; i < state->dimension; i++)
        clone->amplitudes[i] = state->amplitudes[i];
    clone->norm = state->norm;
    clone->normalized = state->normalized;
    return clone;
}

void qsm_state_set_computational(QSMState* state, int index) {
    if (!state || index < 0 || index >= state->dimension) return;
    for (int i = 0; i < state->dimension; i++)
        state->amplitudes[i] = (i == index) ? 1.0 + 0.0 * I : 0.0 + 0.0 * I;
    state->norm = 1.0;
    state->normalized = true;
}

void qsm_state_set_uniform(QSMState* state) {
    if (!state || state->dimension == 0) return;
    double _Complex amp = 1.0 / sqrt((double)state->dimension) + 0.0 * I;
    for (int i = 0; i < state->dimension; i++)
        state->amplitudes[i] = amp;
    state->norm = 1.0;
    state->normalized = true;
}

void qsm_state_set_random_pure(QSMState* state) {
    /* Generate random complex amplitudes via Gaussian sampling on real+imag parts.
     * This is Haar-random on the unit sphere in C^n. */
    if (!state || state->dimension == 0) return;
    for (int i = 0; i < state->dimension; i++) {
        double re = qsm_gauss();
        double im = qsm_gauss();
        state->amplitudes[i] = re + im * I;
    }
    qsm_state_normalize(state);
}

void qsm_state_set_zero(QSMState* state) {
    if (!state) return;
    for (int i = 0; i < state->dimension; i++)
        state->amplitudes[i] = 0.0 + 0.0 * I;
    state->norm = 0.0;
    state->normalized = false;
}

double qsm_state_norm(const QSMState* state) {
    if (!state) return 0.0;
    double s = 0.0;
    for (int i = 0; i < state->dimension; i++)
        s += qsm_complex_abs(state->amplitudes[i]) * qsm_complex_abs(state->amplitudes[i]);
    return sqrt(s);
}

void qsm_state_normalize(QSMState* state) {
    if (!state) return;
    double nrm = qsm_state_norm(state);
    if (nrm < 1e-30) return;
    for (int i = 0; i < state->dimension; i++)
        state->amplitudes[i] /= nrm;
    state->norm = 1.0;
    state->normalized = true;
}

QSMComplex qsm_state_amplitude(const QSMState* state, int index) {
    if (!state || index < 0 || index >= state->dimension) return 0.0 + 0.0 * I;
    return state->amplitudes[index];
}

void qsm_state_set_amplitude(QSMState* state, int index, QSMComplex amp) {
    if (!state || index < 0 || index >= state->dimension) return;
    state->amplitudes[index] = amp;
    state->normalized = false;
}

/* ============================================================================
 * Inner Product, Fidelity, Expectation Values
 * ============================================================================ */

QSMComplex qsm_inner_product(const QSMState* a, const QSMState* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0 + 0.0 * I;
    double _Complex sum = 0.0 + 0.0 * I;
    for (int i = 0; i < a->dimension; i++)
        sum += conj(a->amplitudes[i]) * b->amplitudes[i];
    return sum;
}

double qsm_fidelity_pure(const QSMState* a, const QSMState* b) {
    /* F = |⟨a|b⟩|² */
    QSMComplex ip = qsm_inner_product(a, b);
    double abs_ip = qsm_complex_abs(ip);
    return abs_ip * abs_ip;
}

double qsm_overlap(const QSMState* a, const QSMState* b) {
    /* |⟨a|b⟩| */
    return qsm_complex_abs(qsm_inner_product(a, b));
}

QSMComplex qsm_expectation_value(const QSMState* state, const QSMOperator* op) {
    /* ⟨ψ|A|ψ⟩ = Σᵢⱼ ψᵢ* Aᵢⱼ ψⱼ */
    if (!state || !op || state->dimension != op->dimension) return 0.0 + 0.0 * I;
    double _Complex expect = 0.0 + 0.0 * I;
    int dim = state->dimension;
    for (int i = 0; i < dim; i++) {
        double _Complex bra_i = conj(state->amplitudes[i]);
        for (int j = 0; j < dim; j++) {
            expect += bra_i * op->data[i * dim + j] * state->amplitudes[j];
        }
    }
    return expect;
}

/* ============================================================================
 * QSMDensityMatrix Operations
 * ============================================================================ */

QSMDensityMatrix* qsm_dm_create(int dimension) {
    QSMDensityMatrix* dm = (QSMDensityMatrix*)qsm_alloc(sizeof(QSMDensityMatrix));
    dm->data = (double _Complex*)qsm_alloc(dimension * dimension * sizeof(double _Complex));
    dm->dimension = dimension;
    dm->trace = 0.0;
    dm->purity = 0.0;
    dm->class = QSM_INVALID;
    return dm;
}

void qsm_dm_free(QSMDensityMatrix* dm) {
    if (!dm) return;
    free(dm->data);
    free(dm);
}

QSMDensityMatrix* qsm_dm_from_state(const QSMState* state) {
    /* ρ = |ψ⟩⟨ψ|,  ρᵢⱼ = ψᵢ ψⱼ* */
    if (!state) return NULL;
    QSMDensityMatrix* dm = qsm_dm_create(state->dimension);
    for (int i = 0; i < state->dimension; i++)
        for (int j = 0; j < state->dimension; j++)
            dm->data[i * state->dimension + j] =
                state->amplitudes[i] * conj(state->amplitudes[j]);
    dm->trace = qsm_state_norm(state);
    dm->trace = dm->trace * dm->trace;
    dm->purity = 1.0;
    dm->class = QSM_PURE;
    return dm;
}

void qsm_dm_to_state(const QSMDensityMatrix* dm, QSMState* state) {
    /* For pure states: eigenvector with eigenvalue=1 → |ψ⟩.
     * For mixed: largest eigenvector (closest pure approximation). */
    if (!dm || !state || dm->dimension != state->dimension) return;
    QSMOperator* op = qsm_op_create(dm->dimension);
    for (int i = 0; i < dm->dimension * dm->dimension; i++)
        op->data[i] = dm->data[i];
    qsm_op_eigendecompose(op);
    /* Find eigenvalue closest to 1.0 (pure) or largest eigenvalue */
    int best_idx = 0;
    double best_val = 0.0;
    for (int i = 0; i < dm->dimension; i++) {
        if (op->eigenvalues[i] > best_val) {
            best_val = op->eigenvalues[i];
            best_idx = i;
        }
    }
    for (int i = 0; i < dm->dimension; i++)
        state->amplitudes[i] = op->data[i * dm->dimension + best_idx];
    qsm_state_normalize(state);
    qsm_op_free(op);
}

double qsm_dm_trace(QSMDensityMatrix* dm) {
    if (!dm) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < dm->dimension; i++)
        tr += creal(dm->data[i * dm->dimension + i]);
    dm->trace = tr;
    return tr;
}

double qsm_dm_purity(QSMDensityMatrix* dm) {
    /* Tr(ρ²) = Σᵢⱼ ρᵢⱼ ρⱼᵢ */
    if (!dm) return 0.0;
    double _Complex p = 0.0 + 0.0 * I;
    int dim = dm->dimension;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            p += dm->data[i * dim + j] * dm->data[j * dim + i];
    dm->purity = creal(p);
    return dm->purity;
}

QSMPurityClass qsm_dm_classify(QSMDensityMatrix* dm) {
    if (!dm) return QSM_INVALID;
    double tr = qsm_dm_trace(dm);
    double p = qsm_dm_purity(dm);
    if (fabs(tr - 1.0) > 1e-10) { dm->class = QSM_INVALID; return QSM_INVALID; }
    if (fabs(p - 1.0) < 1e-10) { dm->class = QSM_PURE; return QSM_PURE; }
    double max_mixed = 1.0 / dm->dimension;
    if (fabs(p - max_mixed) < 1e-10) { dm->class = QSM_MAXMIXED; return QSM_MAXMIXED; }
    dm->class = QSM_MIXED;
    return QSM_MIXED;
}

bool qsm_dm_is_valid(QSMDensityMatrix* dm) {
    /* ρ valid iff Hermitian (ρ=ρ†), Tr(ρ)=1, and ρ ≥ 0 (all eigenvalues ≥0) */
    if (!dm) return false;
    if (qsm_dm_classify(dm) == QSM_INVALID) return false;
    /* Check Hermiticity */
    for (int i = 0; i < dm->dimension; i++)
        for (int j = i; j < dm->dimension; j++) {
            double _Complex a = dm->data[i * dm->dimension + j];
            double _Complex b = dm->data[j * dm->dimension + i];
            if (fabs(creal(a) - creal(b)) > 1e-10 ||
                fabs(cimag(a) + cimag(b)) > 1e-10) {
                return false;
            }
        }
    /* Check positive semidefiniteness via eigenvalues */
    QSMOperator* tmp = qsm_op_create(dm->dimension);
    for (int i = 0; i < dm->dimension * dm->dimension; i++) tmp->data[i] = dm->data[i];
    qsm_op_eigendecompose(tmp);
    bool psd = true;
    for (int i = 0; i < tmp->dimension; i++)
        if (tmp->eigenvalues[i] < -1e-12) { psd = false; break; }
    qsm_op_free(tmp);
    return psd;
}

double qsm_fidelity_dm(QSMDensityMatrix* a, QSMDensityMatrix* b) {
    /* F(ρ,σ) = [Tr √(√ρ σ √ρ)]²
     * For qubits: simplified formula using Bloch vectors. */
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    if (a->dimension == 2) {
        /* Fidelity for single qubits via Bloch vectors:
         * F(ρ₁,ρ₂) = ½(1 + r₁·r₂ + √((1-|r₁|²)(1-|r₂|²)))
         * For pure states (|r|=1): F = ½(1 + r₁·r₂) = (1 + cos θ)/2 = cos²(θ/2) */
        QSMBlochVector ba, bb;
        qsm_bloch_from_dm(a, &ba);
        qsm_bloch_from_dm(b, &bb);
        double dot = ba.x * bb.x + ba.y * bb.y + ba.z * bb.z;
        double r1_sq = ba.r * ba.r;
        double r2_sq = bb.r * bb.r;
        double F = 0.5 * (1.0 + dot + sqrt((1.0 - r1_sq) * (1.0 - r2_sq)));
        if (F < 0.0) F = 0.0;
        if (F > 1.0) F = 1.0;
        return F;
    }
    /* General case: compute √ρ via eigendecomposition, then trace */
    QSMOperator *sr = qsm_op_create(a->dimension);
    QSMOperator *tmp = qsm_op_create(a->dimension);
    for (int i = 0; i < a->dimension * a->dimension; i++) sr->data[i] = a->data[i];
    qsm_op_eigendecompose(sr);
    /* √ρ = V diag(√λ) V† */
    for (int i = 0; i < sr->dimension; i++) {
        if (sr->eigenvalues[i] < 0) sr->eigenvalues[i] = 0;
        sr->eigenvalues[i] = sqrt(sr->eigenvalues[i]);
    }
    /* Reconstruct sqrtRho from eigendecomposition */
    QSMOperator* sqrt_rho = qsm_op_create(a->dimension);
    for (int i = 0; i < a->dimension; i++)
        for (int j = 0; j < a->dimension; j++) {
            double _Complex s = 0;
            for (int k = 0; k < a->dimension; k++)
                s += sr->data[i * a->dimension + k] *
                     sr->eigenvalues[k] *
                     conj(sr->data[j * a->dimension + k]);
            sqrt_rho->data[i * a->dimension + j] = s;
        }
    /* Compute √ρ σ √ρ */
    QSMOperator* prod = qsm_op_create(a->dimension);
    qsm_op_mul(tmp, sqrt_rho, (QSMOperator*)b);
    qsm_op_mul(prod, tmp, sqrt_rho);
    /* Eigenvalues of product */
    for (int i = 0; i < a->dimension * a->dimension; i++) sr->data[i] = prod->data[i];
    qsm_op_eigendecompose(sr);
    double F_val = 0.0;
    for (int i = 0; i < sr->dimension; i++) {
        if (sr->eigenvalues[i] > 0) F_val += sqrt(sr->eigenvalues[i]);
    }
    F_val = F_val * F_val;
    qsm_op_free(sr); qsm_op_free(tmp);
    qsm_op_free(sqrt_rho); qsm_op_free(prod);
    return F_val;
}

double qsm_von_neumann_entropy(QSMDensityMatrix* dm) {
    /* S(ρ) = -Tr(ρ log ρ) = -Σᵢ λᵢ log λᵢ */
    if (!dm) return 0.0;
    QSMOperator* op = qsm_op_create(dm->dimension);
    for (int i = 0; i < dm->dimension * dm->dimension; i++) op->data[i] = dm->data[i];
    qsm_op_eigendecompose(op);
    double S = 0.0;
    for (int i = 0; i < op->dimension; i++) {
        double lambda = op->eigenvalues[i];
        if (lambda > 1e-30) S -= lambda * log2(lambda);
    }
    qsm_op_free(op);
    return S;
}

double qsm_trace_distance(QSMDensityMatrix* a, QSMDensityMatrix* b) {
    /* D(ρ,σ) = ½ Tr |ρ - σ| = ½ Σᵢ |λᵢ(ρ-σ)| */
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    QSMOperator* diff = qsm_op_create(a->dimension);
    for (int i = 0; i < a->dimension * a->dimension; i++)
        diff->data[i] = a->data[i] - b->data[i];
    qsm_op_eigendecompose(diff);
    double sum = 0.0;
    for (int i = 0; i < diff->dimension; i++)
        sum += fabs(diff->eigenvalues[i]);
    qsm_op_free(diff);
    return 0.5 * sum;
}

QSMDensityMatrix* qsm_partial_trace(QSMDensityMatrix* dm,
                                      int subsys_dim, int keep_subsys) {
    /* Partial trace over subsystem A (subsys_dim) keeping B (keep=1) or A (keep=0).
     * For bipartite system with dim = dA * dB. */
    if (!dm) return NULL;
    int total_dim = dm->dimension;
    int dA = subsys_dim;
    int dB = total_dim / dA;
    if (dA * dB != total_dim) return NULL;
    int keep_dim = (keep_subsys == 0) ? dA : dB;
    QSMDensityMatrix* result = qsm_dm_create(keep_dim);
    if (keep_subsys == 0) { /* Keep A, trace out B */
        for (int i = 0; i < dA; i++)
            for (int j = 0; j < dA; j++) {
                double _Complex sum = 0.0 + 0.0 * I;
                for (int k = 0; k < dB; k++)
                    sum += dm->data[(i * dB + k) * total_dim + (j * dB + k)];
                result->data[i * dA + j] = sum;
            }
    } else { /* Keep B, trace out A */
        for (int i = 0; i < dB; i++)
            for (int j = 0; j < dB; j++) {
                double _Complex sum = 0.0 + 0.0 * I;
                for (int k = 0; k < dA; k++)
                    sum += dm->data[(k * dB + i) * total_dim + (k * dB + j)];
                result->data[i * dB + j] = sum;
            }
    }
    qsm_dm_trace(result);
    qsm_dm_purity(result);
    qsm_dm_classify(result);
    return result;
}

/* ============================================================================
 * QSMOperator Operations
 * ============================================================================ */

QSMOperator* qsm_op_create(int dimension) {
    QSMOperator* op = (QSMOperator*)qsm_alloc(sizeof(QSMOperator));
    op->data = (double _Complex*)qsm_alloc(dimension * dimension * sizeof(double _Complex));
    op->dimension = dimension;
    op->eigenvalues = (double*)qsm_alloc(dimension * sizeof(double));
    op->decomposed = false;
    return op;
}

void qsm_op_free(QSMOperator* op) {
    if (!op) return;
    free(op->data);
    free(op->eigenvalues);
    free(op);
}

QSMOperator* qsm_op_clone(const QSMOperator* op) {
    if (!op) return NULL;
    QSMOperator* c = qsm_op_create(op->dimension);
    for (int i = 0; i < op->dimension * op->dimension; i++) c->data[i] = op->data[i];
    c->decomposed = false;
    return c;
}

void qsm_op_set_identity(QSMOperator* op) {
    if (!op) return;
    for (int i = 0; i < op->dimension * op->dimension; i++)
        op->data[i] = 0.0 + 0.0 * I;
    for (int i = 0; i < op->dimension; i++)
        op->data[i * op->dimension + i] = 1.0 + 0.0 * I;
    op->decomposed = false;
}

void qsm_op_set_zero(QSMOperator* op) {
    if (!op) return;
    for (int i = 0; i < op->dimension * op->dimension; i++)
        op->data[i] = 0.0 + 0.0 * I;
    op->decomposed = false;
}

bool qsm_op_is_hermitian(const QSMOperator* op) {
    if (!op) return false;
    for (int i = 0; i < op->dimension; i++)
        for (int j = i; j < op->dimension; j++) {
            double _Complex a = op->data[i * op->dimension + j];
            double _Complex b = op->data[j * op->dimension + i];
            if (fabs(creal(a) - creal(b)) > 1e-10 ||
                fabs(cimag(a) + cimag(b)) > 1e-10)
                return false;
        }
    return true;
}

bool qsm_op_is_unitary(const QSMOperator* op) {
    /* UU† = I. Compute A = UU†, check A ≈ I */
    if (!op) return false;
    QSMOperator* adj = qsm_op_create(op->dimension);
    qsm_op_adjoint(adj, op);
    QSMOperator* prod = qsm_op_create(op->dimension);
    qsm_op_mul(prod, op, adj);
    bool result = true;
    for (int i = 0; i < op->dimension; i++) {
        for (int j = 0; j < op->dimension; j++) {
            double _Complex val = prod->data[i * op->dimension + j];
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(creal(val) - expected) > 1e-10 || fabs(cimag(val)) > 1e-10) {
                result = false;
                goto cleanup;
            }
        }
    }
cleanup:
    qsm_op_free(adj);
    qsm_op_free(prod);
    return result;
}

void qsm_op_add(QSMOperator* result, const QSMOperator* a, const QSMOperator* b) {
    if (!result || !a || !b || a->dimension != b->dimension) return;
    int n2 = a->dimension * a->dimension;
    for (int i = 0; i < n2; i++)
        result->data[i] = a->data[i] + b->data[i];
    result->decomposed = false;
}

void qsm_op_scale(QSMOperator* result, QSMComplex scalar) {
    if (!result) return;
    int n2 = result->dimension * result->dimension;
    for (int i = 0; i < n2; i++)
        result->data[i] *= scalar;
    result->decomposed = false;
}

void qsm_op_mul(QSMOperator* result, const QSMOperator* a, const QSMOperator* b) {
    /* C = A · B */
    if (!result || !a || !b || a->dimension != b->dimension) return;
    int n = a->dimension;
    QSMOperator* tmp = qsm_op_create(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double _Complex sum = 0.0 + 0.0 * I;
            for (int k = 0; k < n; k++)
                sum += a->data[i * n + k] * b->data[k * n + j];
            tmp->data[i * n + j] = sum;
        }
    for (int i = 0; i < n * n; i++)
        result->data[i] = tmp->data[i];
    result->decomposed = false;
    qsm_op_free(tmp);
}

QSMComplex qsm_op_trace(const QSMOperator* op) {
    if (!op) return 0.0 + 0.0 * I;
    double _Complex tr = 0.0 + 0.0 * I;
    for (int i = 0; i < op->dimension; i++)
        tr += op->data[i * op->dimension + i];
    return tr;
}

void qsm_op_commutator(QSMOperator* result, const QSMOperator* a, const QSMOperator* b) {
    /* [A, B] = AB - BA */
    if (!result || !a || !b || a->dimension != b->dimension) return;
    int n = a->dimension;
    QSMOperator* ab = qsm_op_create(n);
    QSMOperator* ba = qsm_op_create(n);
    qsm_op_mul(ab, a, b);
    qsm_op_mul(ba, b, a);
    for (int i = 0; i < n * n; i++)
        result->data[i] = ab->data[i] - ba->data[i];
    result->decomposed = false;
    qsm_op_free(ab);
    qsm_op_free(ba);
}

void qsm_op_adjoint(QSMOperator* result, const QSMOperator* op) {
    /* A†: (A†)ᵢⱼ = Aⱼᵢ* */
    if (!result || !op || result->dimension != op->dimension) return;
    for (int i = 0; i < op->dimension; i++)
        for (int j = 0; j < op->dimension; j++)
            result->data[i * op->dimension + j] = conj(op->data[j * op->dimension + i]);
    result->decomposed = false;
}

/* ============================================================================
 * Eigenvalue Decomposition (Hermitian matrices, Jacobi algorithm)
 * ============================================================================ */

/* Jacobi eigenvalue algorithm for Hermitian matrices.
 * Returns the eigenvectors in op->data (column-major) and eigenvalues in op->eigenvalues.
 * O(n³) complexity. */
int qsm_op_eigendecompose(QSMOperator* op) {
    if (!op || op->dimension < 1) return 0;
    int n = op->dimension;
    /* Start with identity eigenvectors */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            op->data[i * n + j] = op->data[i * n + j]; /* keep input matrix in separate storage */
    /* Copy to working matrix. We use op->data for eigenvectors, and work in a temp matrix. */
    double* work = (double*)qsm_alloc(2 * n * n * sizeof(double));
    /* work stored as [real part | imag part] in row-major */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            work[i * n + j] = creal(op->data[i * n + j]);           /* real in first half */
            work[n * n + i * n + j] = cimag(op->data[i * n + j]);  /* imag in second half */
        }
    /* Initialize eigenvectors to identity */
    double* evecs = (double*)qsm_alloc(2 * n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        evecs[i * n + i] = 1.0;  /* real part of identity */
    /* Jacobi iterations */
    for (int iter = 0; iter < 100; iter++) {
        /* Find largest off-diagonal element */
        double max_val = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                double re = work[i * n + j];
                double im = work[n * n + i * n + j];
                double mag = sqrt(re * re + im * im);
                if (mag > max_val) {
                    max_val = mag;
                    p = i; q = j;
                }
            }
        if (max_val < 1e-14) break;
        /* Compute rotation for 2x2 submatrix */
        double app = work[p * n + p];
        double aqq = work[q * n + q];
        double apq_re = work[p * n + q];
        double apq_im = work[n * n + p * n + q];
        double theta = 0.5 * atan2(2.0 * sqrt(apq_re * apq_re + apq_im * apq_im),
                                     aqq - app);
        double c = cos(theta);
        double s = sin(theta);
        /* Apply rotation to matrix column p and q (real symmetric approximation) */
        for (int i = 0; i < n; i++) {
            if (i == p || i == q) continue;
            double rip_re = work[i * n + p];
            double rip_im = work[n * n + i * n + p];
            double riq_re = work[i * n + q];
            double riq_im = work[n * n + i * n + q];
            double rpi_re = c * rip_re + s * riq_re;
            double rpi_im = c * rip_im + s * riq_im;
            double rqi_re = c * riq_re - s * rip_re;
            double rqi_im = c * riq_im - s * rip_im;
            work[i * n + p] = rpi_re; work[n * n + i * n + p] = rpi_im;
            work[i * n + q] = rqi_re; work[n * n + i * n + q] = rqi_im;
            work[p * n + i] = rpi_re; work[n * n + p * n + i] = -rpi_im;
            work[q * n + i] = rqi_re; work[n * n + q * n + i] = -rqi_im;
        }
        /* Update p,p and q,q entries */
        double apq_mag = sqrt(apq_re * apq_re + apq_im * apq_im);
        (void)apq_mag;
        work[p * n + p] = app * c * c + aqq * s * s - 2.0 * c * s * apq_mag;
        work[q * n + q] = app * s * s + aqq * c * c + 2.0 * c * s * apq_mag;
        work[p * n + q] = 0.0;
        work[n * n + p * n + q] = 0.0;
        work[q * n + p] = 0.0;
        work[n * n + q * n + p] = 0.0;
        /* Update eigenvectors */
        for (int i = 0; i < n; i++) {
            double ei_p_re = evecs[i * n + p];
            double ei_p_im = evecs[n * n + i * n + p];
            double ei_q_re = evecs[i * n + q];
            double ei_q_im = evecs[n * n + i * n + q];
            evecs[i * n + p] = c * ei_p_re + s * ei_q_re;
            evecs[n * n + i * n + p] = c * ei_p_im + s * ei_q_im;
            evecs[i * n + q] = c * ei_q_re - s * ei_p_re;
            evecs[n * n + i * n + q] = c * ei_q_im - s * ei_p_im;
        }
    }
    /* Extract eigenvalues from diagonal */
    for (int i = 0; i < n; i++)
        op->eigenvalues[i] = work[i * n + i];
    /* Copy eigenvectors to op->data column-major */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            op->data[i * n + j] = evecs[i * n + j] + evecs[n * n + i * n + j] * I;
        }
    op->decomposed = true;
    free(work);
    free(evecs);
    return n;
}

void qsm_op_matrix_function(QSMOperator* result, const QSMOperator* op,
                             double _Complex (*fn)(double _Complex)) {
    /* f(A) = V f(Λ) V†, where A = V Λ V† */
    if (!result || !op || !fn) return;
    QSMOperator* copy = qsm_op_clone(op);
    qsm_op_eigendecompose(copy);
    /* copy->data = eigenvectors V, copy->eigenvalues = λ */
    int n = copy->dimension;
    /* Compute f(Λ) */
    double _Complex* f_lambda = (double _Complex*)qsm_alloc(n * sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        f_lambda[i] = fn(copy->eigenvalues[i] + 0.0 * I);
    /* result = V * diag(f(λ)) * V† */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double _Complex sum = 0.0 + 0.0 * I;
            for (int k = 0; k < n; k++)
                sum += copy->data[i * n + k] * f_lambda[k] *
                       conj(copy->data[j * n + k]);
            result->data[i * n + j] = sum;
        }
    result->decomposed = false;
    free(f_lambda);
    qsm_op_free(copy);
}

/* ============================================================================
 * Pauli Matrices & Bloch Sphere
 * ============================================================================ */

QSMPauliSet* qsm_pauli_create(void) {
    QSMPauliSet* p = (QSMPauliSet*)qsm_alloc(sizeof(QSMPauliSet));
    /* σ_x = [[0,1],[1,0]] */
    p->sigma_x[0] = 0.0 + 0.0 * I; p->sigma_x[1] = 1.0 + 0.0 * I;
    p->sigma_x[2] = 1.0 + 0.0 * I; p->sigma_x[3] = 0.0 + 0.0 * I;
    /* σ_y = [[0,-i],[i,0]] */
    p->sigma_y[0] = 0.0 + 0.0 * I; p->sigma_y[1] = 0.0 - 1.0 * I;
    p->sigma_y[2] = 0.0 + 1.0 * I; p->sigma_y[3] = 0.0 + 0.0 * I;
    /* σ_z = [[1,0],[0,-1]] */
    p->sigma_z[0] = 1.0 + 0.0 * I; p->sigma_z[1] = 0.0 + 0.0 * I;
    p->sigma_z[2] = 0.0 + 0.0 * I; p->sigma_z[3] = -1.0 + 0.0 * I;
    /* I₂ = [[1,0],[0,1]] */
    p->identity[0] = 1.0 + 0.0 * I; p->identity[1] = 0.0 + 0.0 * I;
    p->identity[2] = 0.0 + 0.0 * I; p->identity[3] = 1.0 + 0.0 * I;
    return p;
}

void qsm_pauli_free(QSMPauliSet* pauli) { free(pauli); }

QSMOperator* qsm_pauli_to_operator(const QSMPauliSet* pauli, int which) {
    QSMOperator* op = qsm_op_create(2);
    const double _Complex* src = NULL;
    switch (which) {
        case 0: src = pauli->identity; break;
        case 1: src = pauli->sigma_x; break;
        case 2: src = pauli->sigma_y; break;
        case 3: src = pauli->sigma_z; break;
        default: return op;
    }
    for (int i = 0; i < 4; i++) op->data[i] = src[i];
    return op;
}

void qsm_bloch_from_dm(const QSMDensityMatrix* dm, QSMBlochVector* bv) {
    /* rᵢ = Tr(ρ σᵢ) */
    if (!dm || !bv || dm->dimension != 2) { bv->x = bv->y = bv->z = bv->r = 0; return; }
    bv->x = 2.0 * creal(dm->data[0 * 2 + 1]);
    bv->y = 2.0 * cimag(dm->data[1 * 2 + 0]);
    bv->z = creal(dm->data[0 * 2 + 0] - dm->data[1 * 2 + 1]);
    bv->r = sqrt(bv->x * bv->x + bv->y * bv->y + bv->z * bv->z);
}

QSMDensityMatrix* qsm_bloch_to_dm(const QSMBlochVector* bv) {
    /* ρ = ½(I + r·σ) */
    QSMDensityMatrix* dm = qsm_dm_create(2);
    dm->data[0] = 0.5 * (1.0 + bv->z) + 0.0 * I;
    dm->data[1] = 0.5 * (bv->x - bv->y * I);
    dm->data[2] = 0.5 * (bv->x + bv->y * I);
    dm->data[3] = 0.5 * (1.0 - bv->z) + 0.0 * I;
    dm->trace = 1.0;
    dm->purity = 0.5 * (1.0 + bv->r * bv->r);
    dm->class = (bv->r >= 1.0 - 1e-10) ? QSM_PURE : QSM_MIXED;
    return dm;
}

bool qsm_bloch_is_physical(const QSMBlochVector* bv) {
    return bv->r <= 1.0 + 1e-12;
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

double qsm_complex_abs(QSMComplex z) {
    return sqrt(creal(z) * creal(z) + cimag(z) * cimag(z));
}

double _Complex qsm_complex_exp(QSMComplex z) {
    double re = creal(z), im = cimag(z);
    double e_r = exp(re);
    return e_r * cos(im) + e_r * sin(im) * I;
}

double qsm_random_uniform(void) {
    return (double)rand() / (double)RAND_MAX;
}

double qsm_random_gaussian(void) {
    return qsm_gauss();
}

void qsm_print_state(const QSMState* state) {
    if (!state) return;
    printf("State |ψ⟩ (dim=%d, norm=%.6f, %s):\n", state->dimension, qsm_state_norm(state),
           state->normalized ? "normalized" : "un-normalized");
    for (int i = 0; i < state->dimension; i++) {
        double re = creal(state->amplitudes[i]);
        double im = cimag(state->amplitudes[i]);
        printf("  a[%d] = %+.6f %+.6f i  (|a|²=%.6f)\n", i, re, im,
               re * re + im * im);
    }
}

void qsm_print_dm(QSMDensityMatrix* dm) {
    if (!dm) return;
    printf("Density Matrix ρ (dim=%d, Tr=%.6f, Purity=%.6f, class=%d):\n",
           dm->dimension, qsm_dm_trace(dm), qsm_dm_purity(dm), qsm_dm_classify(dm));
    for (int i = 0; i < dm->dimension; i++) {
        printf("  ");
        for (int j = 0; j < dm->dimension; j++) {
            double re = creal(dm->data[i * dm->dimension + j]);
            double im = cimag(dm->data[i * dm->dimension + j]);
            printf("%+.4f%+.4fi  ", re, im);
        }
        printf("\n");
    }
}

void qsm_print_op(const QSMOperator* op) {
    if (!op) return;
    printf("Operator (dim=%d, hermitian=%s):\n",
           op->dimension, qsm_op_is_hermitian(op) ? "yes" : "no");
    for (int i = 0; i < op->dimension; i++) {
        printf("  ");
        for (int j = 0; j < op->dimension; j++) {
            double re = creal(op->data[i * op->dimension + j]);
            double im = cimag(op->data[i * op->dimension + j]);
            printf("%+.4f%+.4fi  ", re, im);
        }
        printf("\n");
    }
    if (op->decomposed) {
        printf("  Eigenvalues: [");
        for (int i = 0; i < op->dimension; i++)
            printf("%.6f%s", op->eigenvalues[i], i < op->dimension - 1 ? ", " : "");
        printf("]\n");
    }
}
