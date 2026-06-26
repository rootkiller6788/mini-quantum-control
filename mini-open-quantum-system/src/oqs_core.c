#include "oqs_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Open Quantum Systems - Core Implementation
 * Density matrix algebra, operator algebra, Liouvillian construction.
 * Uses C11 complex numbers and Jacobi eigenvalue algorithm.
 */

static void* oqs_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "OQS: alloc %zu bytes failed\n", size); abort(); }
    return ptr;
}

static double oqs_gauss(void) {
    double u1 = (double)rand() / (double)RAND_MAX;
    double u2 = (double)rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * OQS_PI * u2);
}
/* ============================================================================
 * DensityMatrix - Memory Management
 * ============================================================================ */

OQSDensityMatrix* oqs_dm_create(int dimension) {
    OQSDensityMatrix* dm = (OQSDensityMatrix*)oqs_alloc(sizeof(OQSDensityMatrix));
    dm->data = (double _Complex*)oqs_alloc(dimension * dimension * sizeof(double _Complex));
    dm->dimension = dimension; dm->trace = 0.0; dm->purity = 0.0;
    dm->entropy_vn = 0.0; dm->is_physical = false;
    return dm;
}

void oqs_dm_free(OQSDensityMatrix* dm) { if (dm) { free(dm->data); free(dm); } }

OQSDensityMatrix* oqs_dm_clone(const OQSDensityMatrix* dm) {
    if (!dm) return NULL;
    OQSDensityMatrix* c = oqs_dm_create(dm->dimension);
    int n2 = dm->dimension * dm->dimension;
    for (int i = 0; i < n2; i++) c->data[i] = dm->data[i];
    c->trace = dm->trace; c->purity = dm->purity;
    c->entropy_vn = dm->entropy_vn; c->is_physical = dm->is_physical;
    return c;
}

void oqs_dm_set_zero(OQSDensityMatrix* dm) {
    if (!dm) return;
    int n2 = dm->dimension * dm->dimension;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0 * I;
    dm->trace = 0.0; dm->purity = 0.0; dm->entropy_vn = 0.0; dm->is_physical = false;
}

void oqs_dm_set_identity(OQSDensityMatrix* dm) {
    if (!dm) return;
    int d = dm->dimension, n2 = d * d;
    for (int i = 0; i < n2; i++) dm->data[i] = 0.0 + 0.0 * I;
    for (int i = 0; i < d; i++) dm->data[i * d + i] = 1.0 + 0.0 * I;
    dm->trace = (double)d; dm->purity = (double)d; dm->is_physical = false;
}

void oqs_dm_set_pure(OQSDensityMatrix* dm, int state_index) {
    if (!dm || state_index < 0 || state_index >= dm->dimension) return;
    int d = dm->dimension;
    for (int j = 0; j < d; j++)
        for (int k = 0; k < d; k++)
            dm->data[j * d + k] = (j == state_index && k == state_index) ? (1.0 + 0.0 * I) : 0;
    dm->trace = 1.0; dm->purity = 1.0; dm->entropy_vn = 0.0; dm->is_physical = true;
}

void oqs_dm_set_max_mixed(OQSDensityMatrix* dm) {
    if (!dm) return;
    int d = dm->dimension; double inv_d = 1.0 / d;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            dm->data[i * d + j] = (i == j) ? (inv_d + 0.0 * I) : 0;
    dm->trace = 1.0; dm->purity = inv_d; dm->entropy_vn = log2((double)d); dm->is_physical = true;
}

void oqs_dm_from_bloch(const OQSBlochVector* bv, OQSDensityMatrix* dm) {
    if (!bv || !dm || dm->dimension != 2) return;
    dm->data[0] = 0.5 * (1.0 + bv->z) + 0.0 * I;
    dm->data[1] = 0.5 * (bv->x - bv->y * I);
    dm->data[2] = 0.5 * (bv->x + bv->y * I);
    dm->data[3] = 0.5 * (1.0 - bv->z) + 0.0 * I;
    dm->trace = 1.0; dm->purity = 0.5 * (1.0 + bv->r * bv->r);
    dm->is_physical = (bv->r <= 1.0 + 1e-12); dm->entropy_vn = 0.0;
}

void oqs_dm_to_bloch(const OQSDensityMatrix* dm, OQSBlochVector* bv) {
    if (!dm || !bv || dm->dimension != 2) { bv->x=bv->y=bv->z=bv->r=0; return; }
    bv->x = 2.0 * creal(dm->data[1]);
    bv->y = 2.0 * cimag(dm->data[2]);
    bv->z = creal(dm->data[0] - dm->data[3]);
    bv->r = sqrt(bv->x*bv->x + bv->y*bv->y + bv->z*bv->z);
}

double oqs_dm_trace(const OQSDensityMatrix* dm) {
    if (!dm) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < dm->dimension; i++) tr += creal(dm->data[i * dm->dimension + i]);
    return tr;
}

double oqs_dm_purity(const OQSDensityMatrix* dm) {
    if (!dm) return 0.0;
    double _Complex p = 0; int d = dm->dimension;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            p += dm->data[i * d + j] * dm->data[j * d + i];
    return creal(p);
}

double oqs_dm_vn_entropy(OQSDensityMatrix* dm) {
    if (!dm) return 0.0;
    OQSOperator* op = oqs_op_create(dm->dimension);
    int d2 = dm->dimension * dm->dimension;
    for (int i = 0; i < d2; i++) op->data[i] = dm->data[i];
    oqs_op_eigendecompose(op);
    double S = 0.0;
    for (int i = 0; i < op->dimension; i++) {
        double lambda = op->eigenvalues[i];
        if (lambda > 1e-30) S -= lambda * log2(lambda);
    }
    oqs_op_free(op);
    dm->entropy_vn = S;
    return S;
}

bool oqs_dm_is_hermitian(const OQSDensityMatrix* dm) {
    if (!dm) return false;
    int d = dm->dimension;
    for (int i = 0; i < d; i++)
        for (int j = i; j < d; j++) {
            double _Complex a = dm->data[i * d + j], b = dm->data[j * d + i];
            if (fabs(creal(a) - creal(b)) > 1e-10 || fabs(cimag(a) + cimag(b)) > 1e-10)
                return false;
        }
    return true;
}

bool oqs_dm_is_positive(const OQSDensityMatrix* dm) {
    if (!dm) return false;
    OQSOperator* op = oqs_op_create(dm->dimension);
    for (int i = 0; i < dm->dimension * dm->dimension; i++) op->data[i] = dm->data[i];
    oqs_op_eigendecompose(op);
    bool psd = true;
    for (int i = 0; i < op->dimension; i++)
        if (op->eigenvalues[i] < -1e-12) { psd = false; break; }
    oqs_op_free(op);
    return psd;
}

bool oqs_dm_is_valid(const OQSDensityMatrix* dm) {
    if (!dm) return false;
    if (fabs(oqs_dm_trace(dm) - 1.0) > 1e-10) return false;
    if (!oqs_dm_is_hermitian(dm)) return false;
    if (!oqs_dm_is_positive(dm)) return false;
    return true;
}

void oqs_dm_add(OQSDensityMatrix* res, const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!res || !a || !b || a->dimension != b->dimension || res->dimension != a->dimension) return;
    int n2 = a->dimension * a->dimension;
    for (int i = 0; i < n2; i++) res->data[i] = a->data[i] + b->data[i];
    res->is_physical = false;
}

void oqs_dm_scale(OQSDensityMatrix* dm, double scalar) {
    if (!dm) return;
    int n2 = dm->dimension * dm->dimension;
    for (int i = 0; i < n2; i++) dm->data[i] *= scalar;
    dm->trace *= scalar; dm->purity *= scalar*scalar; dm->is_physical = false;
}

OQSDensityMatrix* oqs_partial_trace(const OQSDensityMatrix* dm, int subsys_A_dim, int keep_subsys) {
    if (!dm) return NULL;
    int total = dm->dimension, dA = subsys_A_dim, dB = total / dA;
    if (dA * dB != total) return NULL;
    int keep_dim = (keep_subsys == 0) ? dA : dB;
    OQSDensityMatrix* result = oqs_dm_create(keep_dim);
    if (keep_subsys == 0) {
        for (int i = 0; i < dA; i++)
            for (int j = 0; j < dA; j++) {
                double _Complex s = 0;
                for (int k = 0; k < dB; k++)
                    s += dm->data[(i*dB + k) * total + (j*dB + k)];
                result->data[i * dA + j] = s;
            }
    } else {
        for (int i = 0; i < dB; i++)
            for (int j = 0; j < dB; j++) {
                double _Complex s = 0;
                for (int k = 0; k < dA; k++)
                    s += dm->data[(k*dB + i) * total + (k*dB + j)];
                result->data[i * dB + j] = s;
            }
    }
    result->trace = oqs_dm_trace(result); result->purity = oqs_dm_purity(result);
    result->is_physical = oqs_dm_is_valid(result);
    return result;
}

void oqs_dm_tensor_product(OQSDensityMatrix* res, const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!res || !a || !b) return;
    int dA = a->dimension, dB = b->dimension, dAB = dA * dB;
    if (res->dimension != dAB) return;
    for (int i = 0; i < dA; i++)
        for (int j = 0; j < dA; j++)
            for (int ip = 0; ip < dB; ip++)
                for (int jp = 0; jp < dB; jp++)
                    res->data[(i*dB + ip) * dAB + (j*dB + jp)] =
                        a->data[i * dA + j] * b->data[ip * dB + jp];
    res->trace = a->trace * b->trace; res->purity = a->purity * b->purity;
}

double oqs_fidelity(const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    if (a->dimension == 2) {
        OQSBlochVector ba, bb;
        oqs_dm_to_bloch(a, &ba); oqs_dm_to_bloch(b, &bb);
        double dot = ba.x*bb.x + ba.y*bb.y + ba.z*bb.z;
        double F = 0.5 * (1.0 + dot + sqrt((1.0 - ba.r*ba.r)*(1.0 - bb.r*bb.r)));
        if (F < 0.0) F = 0.0; if (F > 1.0) F = 1.0;
        return F;
    }
    int d = a->dimension;
    OQSOperator *oa = oqs_op_create(d);
    for (int i = 0; i < d*d; i++) oa->data[i] = a->data[i];
    oqs_op_eigendecompose(oa);
    double F_val = 0.0;
    for (int k = 0; k < d; k++) {
        double sq = oa->eigenvalues[k] > 0 ? sqrt(oa->eigenvalues[k]) : 0.0;
        if (sq > 0) {
            double contrib = 0.0;
            for (int i = 0; i < d; i++)
                for (int j = 0; j < d; j++)
                    contrib += creal(conj(oa->data[i*d+k]) * b->data[i*d+j] * oa->data[j*d+k]);
            F_val += sq * sqrt(contrib > 0 ? contrib : 0.0);
        }
    }
    F_val *= F_val;
    if (F_val > 1.0) F_val = 1.0; if (F_val < 0.0) F_val = 0.0;
    oqs_op_free(oa);
    return F_val;
}

double oqs_trace_distance(const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    int d = a->dimension;
    OQSOperator* diff = oqs_op_create(d);
    for (int i = 0; i < d*d; i++) diff->data[i] = a->data[i] - b->data[i];
    oqs_op_eigendecompose(diff);
    double sum = 0.0;
    for (int i = 0; i < d; i++) sum += fabs(diff->eigenvalues[i]);
    oqs_op_free(diff);
    return 0.5 * sum;
}

double oqs_hilbert_schmidt_dist(const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    double s = 0.0; int d = a->dimension;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double _Complex diff = a->data[i*d+j] - b->data[i*d+j];
            s += creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
        }
    return sqrt(s);
}

double oqs_bures_distance(const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    double F = oqs_fidelity(a, b);
    return sqrt(2.0 - 2.0 * sqrt(F > 0 ? F : 0.0));
}

double oqs_relative_entropy(const OQSDensityMatrix* a, const OQSDensityMatrix* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0;
    int d = a->dimension;
    OQSOperator *oa = oqs_op_create(d), *ob = oqs_op_create(d);
    for (int i = 0; i < d*d; i++) { oa->data[i] = a->data[i]; ob->data[i] = b->data[i]; }
    oqs_op_eigendecompose(oa); oqs_op_eigendecompose(ob);
    double S_rel = 0.0;
    for (int i = 0; i < d; i++) {
        double p = oa->eigenvalues[i], q = ob->eigenvalues[i];
        if (p > 1e-30 && q > 1e-30) S_rel += p * (log2(p) - log2(q));
        else if (p > 1e-30) S_rel = 1e10;
    }
    oqs_op_free(oa); oqs_op_free(ob);
    return S_rel;
}

/* ============================================================================
 * Operator - Memory Management
 * ============================================================================ */

OQSOperator* oqs_op_create(int dimension) {
    OQSOperator* op = (OQSOperator*)oqs_alloc(sizeof(OQSOperator));
    op->data = (double _Complex*)oqs_alloc(dimension * dimension * sizeof(double _Complex));
    op->dimension = dimension;
    op->eigenvalues = (double*)oqs_alloc(dimension * sizeof(double));
    op->decomposed = false;
    return op;
}

void oqs_op_free(OQSOperator* op) {
    if (!op) return; free(op->data); free(op->eigenvalues); free(op);
}

OQSOperator* oqs_op_clone(const OQSOperator* op) {
    if (!op) return NULL;
    OQSOperator* c = oqs_op_create(op->dimension);
    for (int i = 0; i < op->dimension * op->dimension; i++) c->data[i] = op->data[i];
    c->decomposed = false; return c;
}

void oqs_op_set_identity(OQSOperator* op) {
    if (!op) return; int d = op->dimension;
    for (int i=0; i<d*d; i++) op->data[i]=0;
    for (int i=0; i<d; i++) op->data[i*d+i]=1.0+0.0*I;
    op->decomposed=false;
}

void oqs_op_set_zero(OQSOperator* op) {
    if (!op) return;
    for (int i=0; i<op->dimension*op->dimension; i++) op->data[i]=0;
    op->decomposed=false;
}

void oqs_op_set_pauli(OQSOperator* op, int which) {
    if (!op || op->dimension != 2) return; oqs_op_set_zero(op);
    switch(which) {
        case 0: op->data[0]=1.0+0.0*I; op->data[3]=1.0+0.0*I; break;
        case 1: op->data[1]=1.0+0.0*I; op->data[2]=1.0+0.0*I; break;
        case 2: op->data[1]=0.0-1.0*I; op->data[2]=0.0+1.0*I; break;
        case 3: op->data[0]=1.0+0.0*I; op->data[3]=-1.0+0.0*I; break;
    }
}

void oqs_op_set_hadamard(OQSOperator* op) {
    if (!op || op->dimension != 2) return;
    double is2 = 1.0/sqrt(2.0);
    op->data[0]=is2+0.0*I; op->data[1]=is2+0.0*I;
    op->data[2]=is2+0.0*I; op->data[3]=-is2+0.0*I;
    op->decomposed=false;
}

bool oqs_op_is_hermitian(const OQSOperator* op) {
    if (!op) return false; int d=op->dimension;
    for (int i=0; i<d; i++)
        for (int j=i; j<d; j++) {
            double _Complex a=op->data[i*d+j], b=op->data[j*d+i];
            if (fabs(creal(a)-creal(b))>1e-10 || fabs(cimag(a)+cimag(b))>1e-10) return false;
        }
    return true;
}

bool oqs_op_is_unitary(const OQSOperator* op) {
    if (!op) return false; int d=op->dimension;
    OQSOperator *adj=oqs_op_create(d), *prod=oqs_op_create(d);
    oqs_op_adjoint(adj,op); oqs_op_mul(prod,op,adj);
    bool is_u=true;
    for (int i=0; i<d && is_u; i++)
        for (int j=0; j<d && is_u; j++) {
            double _Complex v=prod->data[i*d+j];
            double exp = (i==j)?1.0:0.0;
            if (fabs(creal(v)-exp)>1e-10 || fabs(cimag(v))>1e-10) is_u=false;
        }
    oqs_op_free(adj); oqs_op_free(prod); return is_u;
}

void oqs_op_add(OQSOperator* res, const OQSOperator* a, const OQSOperator* b) {
    if (!res||!a||!b||a->dimension!=b->dimension) return;
    for (int i=0; i<a->dimension*a->dimension; i++) res->data[i]=a->data[i]+b->data[i];
    res->decomposed=false;
}

void oqs_op_sub(OQSOperator* res, const OQSOperator* a, const OQSOperator* b) {
    if (!res||!a||!b||a->dimension!=b->dimension) return;
    for (int i=0; i<a->dimension*a->dimension; i++) res->data[i]=a->data[i]-b->data[i];
    res->decomposed=false;
}

void oqs_op_mul(OQSOperator* res, const OQSOperator* a, const OQSOperator* b) {
    if (!res||!a||!b||a->dimension!=b->dimension) return; int n=a->dimension;
    OQSOperator* tmp=oqs_op_create(n);
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++) {
            double _Complex s=0;
            for (int k=0; k<n; k++) s += a->data[i*n+k]*b->data[k*n+j];
            tmp->data[i*n+j]=s;
        }
    for (int i=0; i<n*n; i++) res->data[i]=tmp->data[i];
    res->decomposed=false; oqs_op_free(tmp);
}

void oqs_op_scale(OQSOperator* op, OQSComplex scalar) {
    if (!op) return;
    for (int i=0; i<op->dimension*op->dimension; i++) op->data[i]*=scalar;
    op->decomposed=false;
}

void oqs_op_adjoint(OQSOperator* res, const OQSOperator* op) {
    if (!res||!op||res->dimension!=op->dimension) return; int d=op->dimension;
    for (int i=0; i<d; i++)
        for (int j=0; j<d; j++) res->data[i*d+j]=conj(op->data[j*d+i]);
    res->decomposed=false;
}

void oqs_op_commutator(OQSOperator* res, const OQSOperator* a, const OQSOperator* b) {
    if (!res||!a||!b||a->dimension!=b->dimension) return; int n=a->dimension;
    OQSOperator *ab=oqs_op_create(n), *ba=oqs_op_create(n);
    oqs_op_mul(ab,a,b); oqs_op_mul(ba,b,a);
    for (int i=0; i<n*n; i++) res->data[i]=ab->data[i]-ba->data[i];
    res->decomposed=false; oqs_op_free(ab); oqs_op_free(ba);
}

void oqs_op_anticommutator(OQSOperator* res, const OQSOperator* a, const OQSOperator* b) {
    if (!res||!a||!b||a->dimension!=b->dimension) return; int n=a->dimension;
    OQSOperator *ab=oqs_op_create(n), *ba=oqs_op_create(n);
    oqs_op_mul(ab,a,b); oqs_op_mul(ba,b,a);
    for (int i=0; i<n*n; i++) res->data[i]=ab->data[i]+ba->data[i];
    res->decomposed=false; oqs_op_free(ab); oqs_op_free(ba);
}

OQSComplex oqs_op_trace(const OQSOperator* op) {
    if (!op) return 0.0+0.0*I; double _Complex tr=0;
    for (int i=0; i<op->dimension; i++) tr+=op->data[i*op->dimension+i];
    return tr;
}

double oqs_op_operator_norm(const OQSOperator* op) {
    if (!op) return 0.0; double n2=0.0; int d=op->dimension;
    for (int i=0; i<d*d; i++) { double re=creal(op->data[i]), im=cimag(op->data[i]); n2+=re*re+im*im; }
    return sqrt(n2);
}

/* Jacobi eigenvalue algorithm for Hermitian matrices.
 * Returns eigenvectors in op->data columns and eigenvalues in op->eigenvalues.
 * O(n^3) complexity, ~100 sweeps max. */
int oqs_op_eigendecompose(OQSOperator* op) {
    if (!op || op->dimension < 1) return 0;
    int n = op->dimension;
    double *wr = (double*)oqs_alloc(n*n*sizeof(double));
    double *wi = (double*)oqs_alloc(n*n*sizeof(double));
    double *er = (double*)oqs_alloc(n*n*sizeof(double));
    double *ei = (double*)oqs_alloc(n*n*sizeof(double));
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++) { wr[i*n+j]=creal(op->data[i*n+j]); wi[i*n+j]=cimag(op->data[i*n+j]); }
    for (int i=0; i<n; i++) er[i*n+i]=1.0;
    for (int iter=0; iter<100; iter++) {
        double mv=0.0; int p=0, q=1;
        for (int i=0; i<n; i++)
            for (int j=i+1; j<n; j++) {
                double m=sqrt(wr[i*n+j]*wr[i*n+j]+wi[i*n+j]*wi[i*n+j]);
                if (m>mv) { mv=m; p=i; q=j; }
            }
        if (mv<1e-14) break;
        double app=wr[p*n+p], aqq=wr[q*n+q];
        double apq_re=wr[p*n+q], apq_im=wi[p*n+q];
        double theta=0.5*atan2(2.0*sqrt(apq_re*apq_re+apq_im*apq_im), aqq-app);
        double c=cos(theta), s=sin(theta);
        for (int i=0; i<n; i++) {
            if (i==p||i==q) continue;
            double rip_re=wr[i*n+p], rip_im=wi[i*n+p];
            double riq_re=wr[i*n+q], riq_im=wi[i*n+q];
            wr[i*n+p]=c*rip_re+s*riq_re; wi[i*n+p]=c*rip_im+s*riq_im;
            wr[i*n+q]=c*riq_re-s*rip_re; wi[i*n+q]=c*riq_im-s*rip_im;
            wr[p*n+i]=wr[i*n+p]; wi[p*n+i]=-wi[i*n+p];
            wr[q*n+i]=wr[i*n+q]; wi[q*n+i]=-wi[i*n+q];
        }
        double am=sqrt(apq_re*apq_re+apq_im*apq_im);
        wr[p*n+p]=app*c*c+aqq*s*s-2.0*c*s*am;
        wr[q*n+q]=app*s*s+aqq*c*c+2.0*c*s*am;
        wr[p*n+q]=0; wi[p*n+q]=0; wr[q*n+p]=0; wi[q*n+p]=0;
        for (int i=0; i<n; i++) {
            double epr=er[i*n+p], epi=ei[i*n+p];
            double eqr=er[i*n+q], eqi=ei[i*n+q];
            er[i*n+p]=c*epr+s*eqr; ei[i*n+p]=c*epi+s*eqi;
            er[i*n+q]=c*eqr-s*epr; ei[i*n+q]=c*eqi-s*epi;
        }
    }
    for (int i=0; i<n; i++) op->eigenvalues[i]=wr[i*n+i];
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++) op->data[i*n+j]=er[i*n+j]+ei[i*n+j]*I;
    op->decomposed=true;
    free(wr); free(wi); free(er); free(ei);
    return n;
}

void oqs_op_matrix_function(OQSOperator* res, const OQSOperator* op,
                             double _Complex (*fn)(double _Complex)) {
    if (!res||!op||!fn) return; int n=op->dimension;
    OQSOperator* copy=oqs_op_clone(op); oqs_op_eigendecompose(copy);
    double _Complex* fl=(double _Complex*)oqs_alloc(n*sizeof(double _Complex));
    for (int i=0; i<n; i++) fl[i]=fn(copy->eigenvalues[i]+0.0*I);
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++) {
            double _Complex s=0;
            for (int k=0; k<n; k++) s+=copy->data[i*n+k]*fl[k]*conj(copy->data[j*n+k]);
            res->data[i*n+j]=s;
        }
    res->decomposed=false; free(fl); oqs_op_free(copy);
}

/* ============================================================================
 * Liouvillian Superoperator
 * ============================================================================ */

OQSLiouvillian* oqs_liouvillian_create(int system_dim) {
    OQSLiouvillian* L=(OQSLiouvillian*)oqs_alloc(sizeof(OQSLiouvillian));
    L->system_dim=system_dim; L->super_dim=system_dim*system_dim;
    L->data=(double _Complex*)oqs_alloc(L->super_dim*L->super_dim*sizeof(double _Complex));
    L->is_gkls=false; return L;
}

void oqs_liouvillian_free(OQSLiouvillian* L) { if(L){free(L->data); free(L);} }

static inline int oqs_si(int i, int j, int d) { return i*d+j; }

void oqs_liouvillian_from_hamiltonian(OQSLiouvillian* L, const OQSOperator* H) {
    /* L_unitary: vec(sigma) = -i (I x H^T - H x I) vec(rho)
     * In index form: L_{ab,cd} = -i(H_{ac} delta_{bd} - delta_{ac} H_{db}) */
    if (!L||!H||L->system_dim!=H->dimension) return;
    int d=L->system_dim, sd=L->super_dim;
    for (int i=0; i<sd*sd; i++) L->data[i]=0;
    for (int a=0; a<d; a++)
        for (int b=0; b<d; b++)
            for (int c=0; c<d; c++)
                for (int dd_val=0; dd_val<d; dd_val++) {
                    int row=oqs_si(a,b,d), col=oqs_si(c,dd_val,d);
                    double _Complex t1=(b==dd_val)?(-I*H->data[a*d+c]):0;
                    double _Complex t2=(a==c)?(I*H->data[dd_val*d+b]):0;
                    L->data[row*sd+col]=t1+t2;
                }
}

void oqs_liouvillian_add_dissipator(OQSLiouvillian* L,
                                     const OQSOperator* lindblad_op, double gamma) {
    /* D[L]rho = L rho L^dag - 1/2{L^dag L, rho}
     * vec: D = L^* x L - 1/2(I x L^dag L + (L^dag L)^T x I) */
    if (!L||!lindblad_op||L->system_dim!=lindblad_op->dimension) return;
    int d=L->system_dim, sd=L->super_dim;
    OQSOperator *Ldag=oqs_op_create(d), *LdagL=oqs_op_create(d);
    oqs_op_adjoint(Ldag,lindblad_op); oqs_op_mul(LdagL,Ldag,lindblad_op);
    for (int a=0; a<d; a++)
        for (int b=0; b<d; b++)
            for (int c=0; c<d; c++)
                for (int dd_val=0; dd_val<d; dd_val++) {
                    int row=oqs_si(a,b,d), col=oqs_si(c,dd_val,d);
                    double _Complex t1=gamma*conj(lindblad_op->data[a*d+c])*lindblad_op->data[dd_val*d+b];
                    double _Complex t2=(a==c)?(-0.5*gamma*LdagL->data[dd_val*d+b]):0;
                    double _Complex t3=(b==dd_val)?(-0.5*gamma*LdagL->data[c*d+a]):0;
                    L->data[row*sd+col]+=t1+t2+t3;
                }
    oqs_op_free(Ldag); oqs_op_free(LdagL);
}

void oqs_liouvillian_apply(const OQSLiouvillian* L,
                            const OQSDensityMatrix* rho, OQSDensityMatrix* result) {
    if (!L||!rho||!result||L->system_dim!=rho->dimension) return;
    int d=L->system_dim, sd=L->super_dim;
    for (int a=0; a<d; a++)
        for (int b=0; b<d; b++) {
            double _Complex sab=0; int row=oqs_si(a,b,d);
            for (int c=0; c<d; c++)
                for (int dd_val=0; dd_val<d; dd_val++)
                    sab+=L->data[row*sd+oqs_si(c,dd_val,d)]*rho->data[c*d+dd_val];
            result->data[a*d+b]=sab;
        }
}

bool oqs_liouvillian_check_gkls(const OQSLiouvillian* L) {
    if (!L) return false;
    return L->is_gkls;
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

double oqs_complex_abs(OQSComplex z) { return sqrt(creal(z)*creal(z)+cimag(z)*cimag(z)); }

OQSComplex oqs_complex_exp(OQSComplex z) {
    double re=creal(z), im=cimag(z), er=exp(re);
    return er*cos(im)+er*sin(im)*I;
}

double oqs_random_uniform(void) { return (double)rand()/(double)RAND_MAX; }

double oqs_random_gaussian(void) { return oqs_gauss(); }

void oqs_dm_print(const OQSDensityMatrix* dm) {
    if (!dm) return;
    printf("Density Matrix (dim=%d, Tr=%.6f, Purity=%.6f, S_vn=%.6f, valid=%s):\n",
           dm->dimension, oqs_dm_trace(dm), oqs_dm_purity(dm),
           dm->entropy_vn, dm->is_physical?"yes":"no");
    for (int i=0; i<dm->dimension; i++) {
        printf("  ");
        for (int j=0; j<dm->dimension; j++)
            printf("%+.4f%+.4fi  ", creal(dm->data[i*dm->dimension+j]), cimag(dm->data[i*dm->dimension+j]));
        printf("\n");
    }
}

void oqs_op_print(const OQSOperator* op) {
    if (!op) return;
    printf("Operator (dim=%d, hermitian=%s):\n", op->dimension, oqs_op_is_hermitian(op)?"yes":"no");
    for (int i=0; i<op->dimension; i++) {
        printf("  ");
        for (int j=0; j<op->dimension; j++)
            printf("%+.4f%+.4fi  ", creal(op->data[i*op->dimension+j]), cimag(op->data[i*op->dimension+j]));
        printf("\n");
    }
    if (op->decomposed) {
        printf("  Eigenvalues: [");
        for (int i=0; i<op->dimension; i++) printf("%.6f%s", op->eigenvalues[i], i<op->dimension-1?", ":"");
        printf("]\n");
    }
}
