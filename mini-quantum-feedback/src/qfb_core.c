#include "qfb_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "qfb_noise.h"

qfb_complex_t qfb_complex_make(double re, double im) {
    qfb_complex_t c = {re, im};
    return c;
}

qfb_complex_t qfb_complex_add(qfb_complex_t a, qfb_complex_t b) {
    qfb_complex_t c = {a.re + b.re, a.im + b.im};
    return c;
}

qfb_complex_t qfb_complex_sub(qfb_complex_t a, qfb_complex_t b) {
    qfb_complex_t c = {a.re - b.re, a.im - b.im};
    return c;
}

qfb_complex_t qfb_complex_mul(qfb_complex_t a, qfb_complex_t b) {
    qfb_complex_t c = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return c;
}

qfb_complex_t qfb_complex_conj(qfb_complex_t a) {
    qfb_complex_t c = {a.re, -a.im};
    return c;
}

qfb_complex_t qfb_complex_div(qfb_complex_t a, qfb_complex_t b) {
    double denom = b.re * b.re + b.im * b.im;
    if (denom < QFB_EPS) { return a; }
    qfb_complex_t c = {(a.re * b.re + a.im * b.im) / denom, (a.im * b.re - a.re * b.im) / denom};
    return c;
}

qfb_complex_t qfb_complex_scale(qfb_complex_t a, double s) {
    qfb_complex_t c = {a.re * s, a.im * s};
    return c;
}

double qfb_complex_abs(qfb_complex_t a) {
    return sqrt(a.re * a.re + a.im * a.im);
}

double qfb_complex_abs2(qfb_complex_t a) {
    return a.re * a.re + a.im * a.im;
}

double qfb_complex_arg(qfb_complex_t a) {
    return atan2(a.im, a.re);
}

qfb_complex_t qfb_complex_exp(qfb_complex_t a) {
    double exp_re = exp(a.re);
    qfb_complex_t c = {exp_re * cos(a.im), exp_re * sin(a.im)};
    return c;
}

qfb_vector_t *qfb_vector_alloc(int64_t size) {
    if (size <= 0) return NULL;
    qfb_vector_t *v = (qfb_vector_t *)malloc(sizeof(qfb_vector_t));
    if (!v) return NULL;
    v->data = (double *)calloc((size_t)size, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    v->size = size;
    return v;
}

void qfb_vector_free(qfb_vector_t *v) {
    if (!v) return;
    free(v->data);
    free(v);
}

double qfb_vector_dot(const qfb_vector_t *a, const qfb_vector_t *b) {
    if (!a || !b || a->size != b->size) return 0.0;
    double sum = 0.0;
    for (int64_t i = 0; i < a->size; i++) sum += a->data[i] * b->data[i];
    return sum;
}

double qfb_vector_norm(const qfb_vector_t *v) {
    if (!v) return 0.0;
    return sqrt(qfb_vector_dot(v, v));
}

void qfb_vector_normalize(qfb_vector_t *v) {
    if (!v) return;
    double n = qfb_vector_norm(v);
    if (n < QFB_EPS) return;
    for (int64_t i = 0; i < v->size; i++) v->data[i] /= n;
}

qfb_cvector_t *qfb_cvector_alloc(int64_t size) {
    if (size <= 0) return NULL;
    qfb_cvector_t *v = (qfb_cvector_t *)malloc(sizeof(qfb_cvector_t));
    if (!v) return NULL;
    v->data = (qfb_complex_t *)calloc((size_t)size, sizeof(qfb_complex_t));
    if (!v->data) { free(v); return NULL; }
    v->size = size;
    return v;
}

void qfb_cvector_free(qfb_cvector_t *v) {
    if (!v) return;
    free(v->data);
    free(v);
}

qfb_complex_t qfb_cvector_inner(const qfb_cvector_t *a, const qfb_cvector_t *b) {
    qfb_complex_t result = {0.0, 0.0};
    if (!a || !b || a->size != b->size) return result;
    for (int64_t i = 0; i < a->size; i++) {
        qfb_complex_t conj_a = qfb_complex_conj(a->data[i]);
        qfb_complex_t prod = qfb_complex_mul(conj_a, b->data[i]);
        result.re += prod.re; result.im += prod.im;
    }
    return result;
}

double qfb_cvector_norm(const qfb_cvector_t *v) {
    if (!v) return 0.0;
    qfb_complex_t inner = qfb_cvector_inner(v, v);
    return sqrt(inner.re);
}

void qfb_cvector_normalize(qfb_cvector_t *v) {
    if (!v) return;
    double n = qfb_cvector_norm(v);
    if (n < QFB_EPS) return;
    for (int64_t i = 0; i < v->size; i++) {
        v->data[i].re /= n;
        v->data[i].im /= n;
    }
}

void qfb_cvector_scale(qfb_cvector_t *v, qfb_complex_t s) {
    if (!v) return;
    for (int64_t i = 0; i < v->size; i++) {
        v->data[i] = qfb_complex_mul(v->data[i], s);
    }
}

qfb_cvector_t *qfb_cvector_clone(const qfb_cvector_t *v) {
    if (!v) return NULL;
    qfb_cvector_t *out = qfb_cvector_alloc(v->size);
    if (!out) return NULL;
    memcpy(out->data, v->data, (size_t)v->size * sizeof(qfb_complex_t));
    return out;
}

qfb_matrix_t *qfb_matrix_alloc(int64_t rows, int64_t cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    qfb_matrix_t *m = (qfb_matrix_t *)malloc(sizeof(qfb_matrix_t));
    if (!m) return NULL;
    m->data = (qfb_complex_t *)calloc((size_t)(rows * cols), sizeof(qfb_complex_t));
    if (!m->data) { free(m); return NULL; }
    m->rows = rows; m->cols = cols;
    return m;
}

void qfb_matrix_free(qfb_matrix_t *m) {
    if (!m) return;
    free(m->data);
    free(m);
}

void qfb_matrix_set(qfb_matrix_t *m, int64_t i, int64_t j, qfb_complex_t v) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return;
    m->data[i * m->cols + j] = v;
}

qfb_complex_t qfb_matrix_get(const qfb_matrix_t *m, int64_t i, int64_t j) {
    qfb_complex_t zero = {0.0, 0.0};
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return zero;
    return m->data[i * m->cols + j];
}

void qfb_matrix_set_identity(qfb_matrix_t *m) {
    if (!m || m->rows != m->cols) return;
    memset(m->data, 0, (size_t)(m->rows * m->cols) * sizeof(qfb_complex_t));
    for (int64_t i = 0; i < m->rows; i++) {
        m->data[i * m->cols + i] = qfb_complex_make(1.0, 0.0);
    }
}

qfb_matrix_t *qfb_matrix_clone(const qfb_matrix_t *m) {
    if (!m) return NULL;
    qfb_matrix_t *out = qfb_matrix_alloc(m->rows, m->cols);
    if (!out) return NULL;
    memcpy(out->data, m->data, (size_t)(m->rows * m->cols) * sizeof(qfb_complex_t));
    return out;
}

void qfb_matrix_mul(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out) {
    if (!a || !b || !out) return;
    if (a->cols != b->rows || out->rows != a->rows || out->cols != b->cols) return;
    memset(out->data, 0, (size_t)(out->rows * out->cols) * sizeof(qfb_complex_t));
    for (int64_t i = 0; i < a->rows; i++) {
        for (int64_t k = 0; k < a->cols; k++) {
            qfb_complex_t aik = a->data[i * a->cols + k];
            double aik_abs2 = aik.re * aik.re + aik.im * aik.im;
            if (aik_abs2 < QFB_EPS * QFB_EPS) continue;
            for (int64_t j = 0; j < b->cols; j++) {
                qfb_complex_t prod = qfb_complex_mul(aik, b->data[k * b->cols + j]);
                int64_t idx = i * out->cols + j;
                out->data[idx] = qfb_complex_add(out->data[idx], prod);
            }
        }
    }
}

qfb_matrix_t *qfb_matrix_dagger(const qfb_matrix_t *m) {
    if (!m) return NULL;
    qfb_matrix_t *out = qfb_matrix_alloc(m->cols, m->rows);
    if (!out) return NULL;
    for (int64_t i = 0; i < m->rows; i++) {
        for (int64_t j = 0; j < m->cols; j++) {
            out->data[j * out->cols + i] = qfb_complex_conj(m->data[i * m->cols + j]);
        }
    }
    return out;
}

int qfb_matrix_is_hermitian(const qfb_matrix_t *m, double tol) {
    if (!m || m->rows != m->cols) return 0;
    for (int64_t i = 0; i < m->rows; i++) {
        for (int64_t j = 0; j < m->cols; j++) {
            qfb_complex_t a = m->data[i * m->cols + j];
            qfb_complex_t b_conj = qfb_complex_conj(m->data[j * m->cols + i]);
            double diff_re = a.re - b_conj.re;
            double diff_im = a.im - b_conj.im;
            if (diff_re * diff_re + diff_im * diff_im > tol * tol) return 0;
        }
    }
    return 1;
}

double qfb_matrix_trace(const qfb_matrix_t *m) {
    if (!m || m->rows != m->cols) return 0.0;
    double tr = 0.0;
    for (int64_t i = 0; i < m->rows; i++) {
        tr += m->data[i * m->cols + i].re;
    }
    return tr;
}

void qfb_matrix_add(qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out) {
    if (!a || !b || !out) return;
    if (a->rows != b->rows || a->cols != b->cols) return;
    if (out->rows != a->rows || out->cols != a->cols) return;
    for (int64_t i = 0; i < a->rows * a->cols; i++) {
        out->data[i] = qfb_complex_add(a->data[i], b->data[i]);
    }
}

void qfb_matrix_sub(qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out) {
    if (!a || !b || !out) return;
    if (a->rows != b->rows || a->cols != b->cols) return;
    if (out->rows != a->rows || out->cols != a->cols) return;
    for (int64_t i = 0; i < a->rows * a->cols; i++) {
        out->data[i] = qfb_complex_sub(a->data[i], b->data[i]);
    }
}

void qfb_matrix_scale(qfb_matrix_t *m, qfb_complex_t s) {
    if (!m) return;
    for (int64_t i = 0; i < m->rows * m->cols; i++) {
        m->data[i] = qfb_complex_mul(m->data[i], s);
    }
}

void qfb_matrix_commutator(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out) {
    if (!a || !b || !out) return;
    int64_t n = a->rows;
    qfb_matrix_t *ab = qfb_matrix_alloc(n, n);
    qfb_matrix_t *ba = qfb_matrix_alloc(n, n);
    if (!ab || !ba) { qfb_matrix_free(ab); qfb_matrix_free(ba); return; }
    qfb_matrix_mul(a, b, ab);
    qfb_matrix_mul(b, a, ba);
    qfb_matrix_sub(ab, ba, out);
    qfb_matrix_free(ab);
    qfb_matrix_free(ba);
}

void qfb_matrix_anticommutator(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out) {
    if (!a || !b || !out) return;
    int64_t n = a->rows;
    qfb_matrix_t *ab = qfb_matrix_alloc(n, n);
    qfb_matrix_t *ba = qfb_matrix_alloc(n, n);
    if (!ab || !ba) { qfb_matrix_free(ab); qfb_matrix_free(ba); return; }
    qfb_matrix_mul(a, b, ab);
    qfb_matrix_mul(b, a, ba);
    qfb_matrix_add(ab, ba, out);
    qfb_matrix_free(ab);
    qfb_matrix_free(ba);
}

void qfb_pauli_matrix(qfb_pauli_t p, qfb_matrix_t *out) {
    if (!out || out->rows != 2 || out->cols != 2) return;
    memset(out->data, 0, 4 * sizeof(qfb_complex_t));
    switch (p) {
        case QFB_PAULI_I:
            out->data[0] = qfb_complex_make(1.0, 0.0);
            out->data[3] = qfb_complex_make(1.0, 0.0);
            break;
        case QFB_PAULI_X:
            out->data[1] = qfb_complex_make(1.0, 0.0);
            out->data[2] = qfb_complex_make(1.0, 0.0);
            break;
        case QFB_PAULI_Y:
            out->data[1] = qfb_complex_make(0.0, -1.0);
            out->data[2] = qfb_complex_make(0.0, 1.0);
            break;
        case QFB_PAULI_Z:
            out->data[0] = qfb_complex_make(1.0, 0.0);
            out->data[3] = qfb_complex_make(-1.0, 0.0);
            break;
    }
}

void qfb_pauli_decompose(const qfb_matrix_t *rho, qfb_bloch_vector_t *out) {
    if (!rho || !out || rho->rows != 2 || rho->cols != 2) return;
    out->x = 2.0 * rho->data[1].re;
    out->y = 2.0 * rho->data[2].im;
    out->z = rho->data[0].re - rho->data[3].re;
}

qfb_density_matrix_t *qfb_dm_alloc(int64_t dimension) {
    if (dimension <= 0) return NULL;
    qfb_density_matrix_t *dm = (qfb_density_matrix_t *)malloc(sizeof(qfb_density_matrix_t));
    if (!dm) return NULL;
    dm->mat.data = (qfb_complex_t *)calloc((size_t)(dimension * dimension), sizeof(qfb_complex_t));
    if (!dm->mat.data) { free(dm); return NULL; }
    dm->mat.rows = dimension; dm->mat.cols = dimension;
    dm->trace = 0.0; dm->purity = 0.0; dm->dimension = dimension;
    return dm;
}

void qfb_dm_free(qfb_density_matrix_t *dm) {
    if (!dm) return;
    free(dm->mat.data);
    free(dm);
}

void qfb_dm_from_pure(const qfb_pure_state_t *psi, qfb_density_matrix_t *out) {
    if (!psi || !out || psi->dimension != out->dimension) return;
    int64_t d = psi->dimension;
    for (int64_t i = 0; i < d; i++) {
        for (int64_t j = 0; j < d; j++) {
            qfb_complex_t bra_i = qfb_complex_conj(psi->amplitudes.data[i]);
            qfb_complex_t ket_j = psi->amplitudes.data[j];
            out->mat.data[i * d + j] = qfb_complex_mul(ket_j, bra_i);
        }
    }
    out->trace = 1.0;
    out->purity = 1.0;
}

void qfb_dm_from_bloch(const qfb_bloch_vector_t *r, qfb_density_matrix_t *out) {
    if (!out || out->dimension != 2) return;
    double nr2 = r->x * r->x + r->y * r->y + r->z * r->z;
    double nr = sqrt(nr2);
    double rx = r->x, ry = r->y, rz = r->z;
    if (nr > 1.0 + QFB_EPS) {
        double s = 1.0 / nr;
        rx *= s; ry *= s; rz *= s;
        nr2 = 1.0;
    }
    out->mat.data[0] = qfb_complex_make(0.5 * (1.0 + rz), 0.0);
    out->mat.data[1] = qfb_complex_make(0.5 * rx, -0.5 * ry);
    out->mat.data[2] = qfb_complex_make(0.5 * rx, 0.5 * ry);
    out->mat.data[3] = qfb_complex_make(0.5 * (1.0 - rz), 0.0);
    out->trace = 1.0;
    out->purity = 0.5 * (1.0 + nr2);
}

void qfb_dm_to_bloch(const qfb_density_matrix_t *dm, qfb_bloch_vector_t *out) {
    if (!dm || !out || dm->dimension != 2) return;
    out->x = 2.0 * dm->mat.data[1].re;
    out->y = 2.0 * dm->mat.data[2].im;
    out->z = dm->mat.data[0].re - dm->mat.data[3].re;
}

int qfb_dm_validate(const qfb_density_matrix_t *dm, double tol) {
    if (!dm) return 0;
    if (!qfb_matrix_is_hermitian(&dm->mat, tol)) return 0;
    double tr = qfb_matrix_trace(&dm->mat);
    if (fabs(tr - 1.0) > tol) return 0;
    double p = qfb_dm_purity(dm);
    if (p > 1.0 + tol) return 0;
    if (p < 1.0 / dm->dimension - tol) return 0;
    return 1;
}

double qfb_dm_purity(const qfb_density_matrix_t *dm) {
    if (!dm) return 0.0;
    double sum = 0.0;
    int64_t d = dm->dimension;
    for (int64_t i = 0; i < d; i++) {
        for (int64_t j = 0; j < d; j++) {
            qfb_complex_t v = dm->mat.data[i * d + j];
            sum += v.re * v.re + v.im * v.im;
        }
    }
    return sum;
}

qfb_purity_class_t qfb_dm_classify(const qfb_density_matrix_t *dm, double tol) {
    if (!dm) return QFB_MIXED_STATE;
    double p = qfb_dm_purity(dm);
    if (fabs(p - 1.0) < tol) return QFB_PURE_STATE;
    if (fabs(p - 1.0 / dm->dimension) < tol) return QFB_MAXIMALLY_MIXED;
    return QFB_MIXED_STATE;
}

double qfb_dm_fidelity(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    int64_t d = a->dimension;
    double tr_a = qfb_matrix_trace(&a->mat);
    double tr_b = qfb_matrix_trace(&b->mat);
    if (fabs(tr_a - 1.0) > 0.01 || fabs(tr_b - 1.0) > 0.01) return 0.0;
    if (d == 2) {
        qfb_bloch_vector_t ra, rb;
        qfb_dm_to_bloch(a, &ra);
        qfb_dm_to_bloch(b, &rb);
        double dot = ra.x * rb.x + ra.y * rb.y + ra.z * rb.z;
        double na2 = ra.x*ra.x + ra.y*ra.y + ra.z*ra.z;
        double nb2 = rb.x*rb.x + rb.y*rb.y + rb.z*rb.z;
        double f = 0.5 * (1.0 + dot + sqrt((1.0 - na2) * (1.0 - nb2)));
        if (f > 1.0) f = 1.0;
        if (f < 0.0) f = 0.0;
        return f;
    }
    double sum = 0.0;
    for (int64_t i = 0; i < d; i++) {
        for (int64_t j = 0; j < d; j++) {
            qfb_complex_t aij = a->mat.data[i * d + j];
            qfb_complex_t bij = b->mat.data[i * d + j];
            sum += aij.re * bij.re + aij.im * bij.im;
        }
    }
    if (sum > 1.0) sum = 1.0;
    if (sum < 0.0) sum = 0.0;
    return sum;
}

double qfb_dm_trace_distance(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b) {
    if (!a || !b || a->dimension != b->dimension) return 1.0;
    int64_t d = a->dimension;
    double sum_abs = 0.0;
    for (int64_t i = 0; i < d; i++) {
        for (int64_t j = 0; j < d; j++) {
            double dr = a->mat.data[i*d+j].re - b->mat.data[i*d+j].re;
            double di = a->mat.data[i*d+j].im - b->mat.data[i*d+j].im;
            sum_abs += sqrt(dr * dr + di * di);
        }
    }
    return 0.5 * sum_abs;
}

double qfb_dm_von_neumann_entropy(const qfb_density_matrix_t *dm) {
    if (!dm) return 0.0;
    int64_t d = dm->dimension;
    if (d == 2) {
        qfb_bloch_vector_t r;
        qfb_dm_to_bloch(dm, &r);
        double nr = sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
        if (nr < QFB_EPS) return log(2.0);
        double p1 = 0.5 * (1.0 + nr);
        double p2 = 0.5 * (1.0 - nr);
        double S = 0.0;
        if (p1 > QFB_EPS) S -= p1 * log(p1);
        if (p2 > QFB_EPS) S -= p2 * log(p2);
        return S;
    }
    double p = qfb_dm_purity(dm);
    if (p > 1.0 - QFB_EPS) return 0.0;
    double nd = (double)d;
    if (p < 1.0/nd + QFB_EPS) return log(nd);
    double approx = -log(p) * (1.0 - 1.0/nd) / (1.0 - p);
    return approx > 0 ? approx : 0.0;
}

qfb_pure_state_t *qfb_ps_alloc(int64_t dimension) {
    if (dimension <= 0) return NULL;
    qfb_pure_state_t *ps = (qfb_pure_state_t *)malloc(sizeof(qfb_pure_state_t));
    if (!ps) return NULL;
    ps->amplitudes.data = (qfb_complex_t *)calloc((size_t)dimension, sizeof(qfb_complex_t));
    if (!ps->amplitudes.data) { free(ps); return NULL; }
    ps->amplitudes.size = dimension;
    ps->norm = 0.0;
    ps->dimension = dimension;
    return ps;
}

void qfb_ps_free(qfb_pure_state_t *ps) {
    if (!ps) return;
    free(ps->amplitudes.data);
    free(ps);
}

void qfb_ps_set_computational(qfb_pure_state_t *ps, int64_t index) {
    if (!ps || index < 0 || index >= ps->dimension) return;
    memset(ps->amplitudes.data, 0, (size_t)ps->dimension * sizeof(qfb_complex_t));
    ps->amplitudes.data[index] = qfb_complex_make(1.0, 0.0);
    ps->norm = 1.0;
}

void qfb_ps_set_superposition(qfb_pure_state_t *ps, const double *real_parts,
                               const double *imag_parts, int64_t len) {
    if (!ps || !real_parts || len > ps->dimension) return;
    double n2 = 0.0;
    for (int64_t i = 0; i < len; i++) {
        double im = (imag_parts) ? imag_parts[i] : 0.0;
        ps->amplitudes.data[i] = qfb_complex_make(real_parts[i], im);
        n2 += real_parts[i] * real_parts[i] + im * im;
    }
    ps->norm = sqrt(n2);
    if (ps->norm > QFB_EPS) {
        for (int64_t i = 0; i < len; i++) {
            ps->amplitudes.data[i].re /= ps->norm;
            ps->amplitudes.data[i].im /= ps->norm;
        }
        ps->norm = 1.0;
    }
}

void qfb_ps_set_random(qfb_pure_state_t *ps, uint64_t seed) {
    if (!ps) return;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, seed, 1);
    double n2 = 0.0;
    int64_t d = ps->dimension;
    for (int64_t i = 0; i < d; i++) {
        double re = qfb_pcg_next_double(&rng) - 0.5;
        double im = qfb_pcg_next_double(&rng) - 0.5;
        ps->amplitudes.data[i] = qfb_complex_make(re, im);
        n2 += re * re + im * im;
    }
    ps->norm = sqrt(n2);
    if (ps->norm > QFB_EPS) {
        for (int64_t i = 0; i < d; i++) {
            ps->amplitudes.data[i].re /= ps->norm;
            ps->amplitudes.data[i].im /= ps->norm;
        }
        ps->norm = 1.0;
    }
}

double qfb_ps_fidelity(const qfb_pure_state_t *a, const qfb_pure_state_t *b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    qfb_complex_t inner = {0.0, 0.0};
    for (int64_t i = 0; i < a->dimension; i++) {
        qfb_complex_t conj_a = qfb_complex_conj(a->amplitudes.data[i]);
        qfb_complex_t prod = qfb_complex_mul(conj_a, b->amplitudes.data[i]);
        inner.re += prod.re; inner.im += prod.im;
    }
    return inner.re * inner.re + inner.im * inner.im;
}

qfb_quantum_channel_t *qfb_channel_alloc(int64_t num_kraus, int64_t dimension) {
    if (num_kraus <= 0 || dimension <= 0) return NULL;
    qfb_quantum_channel_t *ch = (qfb_quantum_channel_t *)malloc(sizeof(qfb_quantum_channel_t));
    if (!ch) return NULL;
    ch->kraus_operators = (qfb_kraus_op_t *)calloc((size_t)num_kraus, sizeof(qfb_kraus_op_t));
    if (!ch->kraus_operators) { free(ch); return NULL; }
    for (int64_t k = 0; k < num_kraus; k++) {
        ch->kraus_operators[k].operator_matrix.data =
            (qfb_complex_t *)calloc((size_t)(dimension * dimension), sizeof(qfb_complex_t));
        if (!ch->kraus_operators[k].operator_matrix.data) {
            for (int64_t j = 0; j < k; j++)
                free(ch->kraus_operators[j].operator_matrix.data);
            free(ch->kraus_operators); free(ch);
            return NULL;
        }
        ch->kraus_operators[k].operator_matrix.rows = dimension;
        ch->kraus_operators[k].operator_matrix.cols = dimension;
        ch->kraus_operators[k].dim_in = dimension;
        ch->kraus_operators[k].dim_out = dimension;
    }
    ch->num_operators = num_kraus;
    ch->dimension = dimension;
    return ch;
}

void qfb_channel_free(qfb_quantum_channel_t *ch) {
    if (!ch) return;
    for (int64_t k = 0; k < ch->num_operators; k++)
        free(ch->kraus_operators[k].operator_matrix.data);
    free(ch->kraus_operators);
    free(ch);
}

int qfb_channel_validate(const qfb_quantum_channel_t *ch, double tol) {
    if (!ch) return 0;
    int64_t d = ch->dimension;
    qfb_matrix_t *sum = qfb_matrix_alloc(d, d);
    qfb_matrix_t *KdK = qfb_matrix_alloc(d, d);
    if (!sum || !KdK) { qfb_matrix_free(sum); qfb_matrix_free(KdK); return 0; }
    memset(sum->data, 0, (size_t)(d * d) * sizeof(qfb_complex_t));
    for (int64_t k = 0; k < ch->num_operators; k++) {
        qfb_matrix_t *Kdt = qfb_matrix_dagger(&ch->kraus_operators[k].operator_matrix);
        if (Kdt) {
            qfb_matrix_mul(Kdt, &ch->kraus_operators[k].operator_matrix, KdK);
            qfb_matrix_add(sum, KdK, sum);
            qfb_matrix_free(Kdt);
        }
    }
    qfb_matrix_t *ident = qfb_matrix_alloc(d, d);
    qfb_matrix_set_identity(ident);
    int valid = 1;
    for (int64_t i = 0; i < d && valid; i++)
        for (int64_t j = 0; j < d && valid; j++) {
            qfb_complex_t diff = qfb_complex_sub(sum->data[i*d+j], ident->data[i*d+j]);
            if (diff.re*diff.re + diff.im*diff.im > tol*tol) valid = 0;
        }
    qfb_matrix_free(sum); qfb_matrix_free(KdK); qfb_matrix_free(ident);
    return valid;
}

void qfb_channel_apply(const qfb_quantum_channel_t *ch, const qfb_density_matrix_t *in, qfb_density_matrix_t *out) {
    if (!ch || !in || !out || ch->dimension != in->dimension) return;
    int64_t d = ch->dimension;
    memset(out->mat.data, 0, (size_t)(d * d) * sizeof(qfb_complex_t));
    qfb_matrix_t *t1 = qfb_matrix_alloc(d, d);
    qfb_matrix_t *t2 = qfb_matrix_alloc(d, d);
    if (!t1 || !t2) { qfb_matrix_free(t1); qfb_matrix_free(t2); return; }
    for (int64_t k = 0; k < ch->num_operators; k++) {
        qfb_matrix_t *Kd = qfb_matrix_dagger(&ch->kraus_operators[k].operator_matrix);
        qfb_matrix_mul(&ch->kraus_operators[k].operator_matrix, &in->mat, t1);
        qfb_matrix_mul(t1, Kd, t2);
        qfb_matrix_add(&out->mat, t2, &out->mat);
        qfb_matrix_free(Kd);
    }
    out->trace = qfb_matrix_trace(&out->mat);
    out->purity = qfb_dm_purity(out);
    qfb_matrix_free(t1); qfb_matrix_free(t2);
}

qfb_matrix_t *qfb_tensor_product(const qfb_matrix_t *a, const qfb_matrix_t *b) {
    if (!a || !b) return NULL;
    int64_t rows = a->rows * b->rows;
    int64_t cols = a->cols * b->cols;
    qfb_matrix_t *out = qfb_matrix_alloc(rows, cols);
    if (!out) return NULL;
    for (int64_t i = 0; i < a->rows; i++)
        for (int64_t j = 0; j < a->cols; j++) {
            qfb_complex_t aij = a->data[i * a->cols + j];
            for (int64_t k = 0; k < b->rows; k++)
                for (int64_t l = 0; l < b->cols; l++)
                    out->data[(i*b->rows+k)*cols + (j*b->cols+l)] =
                        qfb_complex_mul(aij, b->data[k*b->cols+l]);
        }
    return out;
}

qfb_density_matrix_t *qfb_dm_tensor_product(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b) {
    if (!a || !b) return NULL;
    int64_t dim = a->dimension * b->dimension;
    qfb_density_matrix_t *out = qfb_dm_alloc(dim);
    if (!out) return NULL;
    qfb_matrix_t *tp = qfb_tensor_product(&a->mat, &b->mat);
    if (tp) {
        memcpy(out->mat.data, tp->data, (size_t)(dim * dim) * sizeof(qfb_complex_t));
        out->trace = a->trace * b->trace;
        out->purity = a->purity * b->purity;
        qfb_matrix_free(tp);
    }
    return out;
}

void qfb_partial_trace(const qfb_density_matrix_t *dm_ab, int64_t dim_a, int64_t dim_b,
                        qfb_density_matrix_t *out, int trace_out_system) {
    if (!dm_ab || !out || dim_a * dim_b != dm_ab->dimension) return;
    int64_t dd = dm_ab->dimension;
    memset(out->mat.data, 0, (size_t)(out->dimension * out->dimension) * sizeof(qfb_complex_t));
    if (trace_out_system == 0) {
        for (int64_t i = 0; i < dim_a; i++)
            for (int64_t j = 0; j < dim_a; j++) {
                qfb_complex_t sum = {0.0, 0.0};
                for (int64_t k = 0; k < dim_b; k++)
                    sum = qfb_complex_add(sum, dm_ab->mat.data[(i*dim_b+k)*dd + (j*dim_b+k)]);
                out->mat.data[i*dim_a+j] = sum;
            }
    } else {
        for (int64_t i = 0; i < dim_b; i++)
            for (int64_t j = 0; j < dim_b; j++) {
                qfb_complex_t sum = {0.0, 0.0};
                for (int64_t k = 0; k < dim_a; k++)
                    sum = qfb_complex_add(sum, dm_ab->mat.data[(k*dim_b+i)*dd + (k*dim_b+j)]);
                out->mat.data[i*dim_b+j] = sum;
            }
    }
    out->trace = qfb_matrix_trace(&out->mat);
    out->purity = qfb_dm_purity(out);
}

double qfb_expectation_value(const qfb_density_matrix_t *rho, const qfb_matrix_t *observable) {
    if (!rho || !observable || rho->dimension != observable->rows) return 0.0;
    int64_t d = rho->dimension;
    qfb_matrix_t *temp = qfb_matrix_alloc(d, d);
    if (!temp) return 0.0;
    qfb_matrix_mul(observable, &rho->mat, temp);
    double ev = qfb_matrix_trace(temp);
    qfb_matrix_free(temp);
    return ev;
}

double qfb_variance(const qfb_density_matrix_t *rho, const qfb_matrix_t *observable) {
    if (!rho || !observable) return 0.0;
    double ev = qfb_expectation_value(rho, observable);
    int64_t d = rho->dimension;
    qfb_matrix_t *O2 = qfb_matrix_alloc(d, d);
    qfb_matrix_t *temp = qfb_matrix_alloc(d, d);
    if (!O2 || !temp) { qfb_matrix_free(O2); qfb_matrix_free(temp); return 0.0; }
    qfb_matrix_mul(observable, observable, O2);
    qfb_matrix_mul(O2, &rho->mat, temp);
    double ev2 = qfb_matrix_trace(temp);
    qfb_matrix_free(O2); qfb_matrix_free(temp);
    return ev2 - ev * ev;
}

void qfb_liouville_derivative(const qfb_matrix_t *hamiltonian,
                               const qfb_density_matrix_t *rho,
                               qfb_matrix_t *drho_dt) {
    if (!hamiltonian || !rho || !drho_dt) return;
    qfb_matrix_commutator(hamiltonian, &rho->mat, drho_dt);
    for (int64_t idx = 0; idx < drho_dt->rows * drho_dt->cols; idx++) {
        double a = drho_dt->data[idx].re;
        double b = drho_dt->data[idx].im;
        drho_dt->data[idx].re = b;
        drho_dt->data[idx].im = -a;
    }
}

void qfb_lindblad_dissipator(const qfb_matrix_t *lindblad_op,
                              const qfb_density_matrix_t *rho,
                              qfb_matrix_t *out) {
    if (!lindblad_op || !rho || !out) return;
    int64_t n = rho->dimension;
    qfb_matrix_t *Ld = qfb_matrix_dagger(lindblad_op);
    qfb_matrix_t *Lrho = qfb_matrix_alloc(n, n);
    qfb_matrix_t *LrhoLd = qfb_matrix_alloc(n, n);
    qfb_matrix_t *LdL = qfb_matrix_alloc(n, n);
    qfb_matrix_t *acomm = qfb_matrix_alloc(n, n);
    qfb_matrix_t *half = qfb_matrix_alloc(n, n);
    if (!Ld || !Lrho || !LrhoLd || !LdL || !acomm || !half) goto cl;
    qfb_matrix_mul(lindblad_op, &rho->mat, Lrho);
    qfb_matrix_mul(Lrho, Ld, LrhoLd);
    qfb_matrix_mul(Ld, lindblad_op, LdL);
    qfb_matrix_mul(LdL, &rho->mat, acomm);
    qfb_matrix_mul(&rho->mat, LdL, half);
    qfb_matrix_add(acomm, half, acomm);
    qfb_matrix_scale(acomm, qfb_complex_make(0.5, 0.0));
    qfb_matrix_sub(LrhoLd, acomm, out);
cl:
    qfb_matrix_free(Ld); qfb_matrix_free(Lrho); qfb_matrix_free(LrhoLd);
    qfb_matrix_free(LdL); qfb_matrix_free(acomm); qfb_matrix_free(half);
}
