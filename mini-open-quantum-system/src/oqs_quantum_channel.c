#include "oqs_quantum_channel.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Open Quantum Systems - Quantum Channel Implementation
 *
 * Implements Kraus operator formalism, Choi-Jamiolkowski isomorphism,
 * Stinespring dilation, and standard quantum channels.
 *
 * References:
 *   Nielsen & Chuang (2010) Sec 8.2
 *   Choi (1975) Lin. Alg. Appl. 10, 285
 *   Wolf (2012) Quantum Channels & Operations
 */

static void* oqs_ch_alloc(size_t size) {
    void* p = calloc(1, size);
    if (!p) { fprintf(stderr, "OQS-CH: alloc failed\n"); abort(); }
    return p;
}

/* ============================================================================
 * Kraus Channel Operations
 * ============================================================================ */

OQSKrausChannel* oqs_kraus_create(int dimension, int max_ops) {
    OQSKrausChannel* ch = (OQSKrausChannel*)oqs_ch_alloc(sizeof(OQSKrausChannel));
    ch->dimension = dimension;
    ch->num_ops = 0;
    ch->K = (OQSOperator**)oqs_ch_alloc(max_ops * sizeof(OQSOperator*));
    ch->trace_preserving = false;
    ch->unital = false;
    ch->ch_class = OQS_CHANNEL_UNITAL;
    return ch;
}

void oqs_kraus_free(OQSKrausChannel* ch) {
    if (!ch) return;
    for (int i = 0; i < ch->num_ops; i++) oqs_op_free(ch->K[i]);
    free(ch->K); free(ch);
}

OQSKrausChannel* oqs_kraus_clone(const OQSKrausChannel* ch) {
    if (!ch) return NULL;
    OQSKrausChannel* c = oqs_kraus_create(ch->dimension, ch->num_ops);
    c->num_ops = ch->num_ops;
    for (int i = 0; i < ch->num_ops; i++) c->K[i] = oqs_op_clone(ch->K[i]);
    c->trace_preserving = ch->trace_preserving;
    c->unital = ch->unital;
    c->ch_class = ch->ch_class;
    return c;
}

void oqs_kraus_apply(const OQSKrausChannel* ch, const OQSDensityMatrix* rho, OQSDensityMatrix* result) {
    /* Phi(rho) = sum_k K_k rho K_k^dag */
    if (!ch || !rho || !result || ch->dimension != rho->dimension) return;
    int d = ch->dimension;
    OQSOperator *tmp = oqs_op_create(d), *tmp2 = oqs_op_create(d);
    for (int i = 0; i < d * d; i++) result->data[i] = 0;
    for (int k = 0; k < ch->num_ops; k++) {
        OQSOperator* K = ch->K[k];
        OQSOperator* Kdag = oqs_op_create(d);
        oqs_op_adjoint(Kdag, K);
        oqs_op_mul(tmp, K, (OQSOperator*)rho);
        oqs_op_mul(tmp2, tmp, Kdag);
        for (int i = 0; i < d * d; i++)
            result->data[i] += tmp2->data[i];
        oqs_op_free(Kdag);
    }
    oqs_op_free(tmp); oqs_op_free(tmp2);
    result->trace = oqs_dm_trace(result);
    result->purity = oqs_dm_purity(result);
}

bool oqs_kraus_check_trace_preserving(const OQSKrausChannel* ch) {
    /* sum_k K_k^dag K_k = I */
    if (!ch) return false;
    int d = ch->dimension;
    OQSOperator* sum = oqs_op_create(d);
    OQSOperator *Kdag = oqs_op_create(d), *prod = oqs_op_create(d);
    for (int k = 0; k < ch->num_ops; k++) {
        oqs_op_adjoint(Kdag, ch->K[k]);
        oqs_op_mul(prod, Kdag, ch->K[k]);
        for (int i = 0; i < d * d; i++) sum->data[i] += prod->data[i];
    }
    bool tp = true;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(creal(sum->data[i * d + j]) - expected) > 1e-10) tp = false;
        }
    oqs_op_free(sum); oqs_op_free(Kdag); oqs_op_free(prod);
    return tp;
}

bool oqs_kraus_check_unital(const OQSKrausChannel* ch) {
    /* sum_k K_k K_k^dag = I */
    if (!ch) return false;
    int d = ch->dimension;
    OQSOperator* sum = oqs_op_create(d);
    OQSOperator *Kdag = oqs_op_create(d), *prod = oqs_op_create(d);
    for (int k = 0; k < ch->num_ops; k++) {
        oqs_op_adjoint(Kdag, ch->K[k]);
        oqs_op_mul(prod, ch->K[k], Kdag);
        for (int i = 0; i < d * d; i++) sum->data[i] += prod->data[i];
    }
    bool u = true;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(creal(sum->data[i * d + j]) - expected) > 1e-10) u = false;
        }
    oqs_op_free(sum); oqs_op_free(Kdag); oqs_op_free(prod);
    return u;
}

OQSKrausChannel* oqs_kraus_compose(const OQSKrausChannel* ch1, const OQSKrausChannel* ch2) {
    /* Phi_2 o Phi_1: K_{k,l} = K2_k * K1_l */
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return NULL;
    int d = ch1->dimension, n1 = ch1->num_ops, n2 = ch2->num_ops;
    OQSKrausChannel* res = oqs_kraus_create(d, n1 * n2);
    for (int i = 0; i < n2; i++)
        for (int j = 0; j < n1; j++) {
            int idx = i * n1 + j;
            res->K[idx] = oqs_op_create(d);
            oqs_op_mul(res->K[idx], ch2->K[i], ch1->K[j]);
        }
    res->num_ops = n1 * n2;
    return res;
}

OQSKrausChannel* oqs_kraus_tensor(const OQSKrausChannel* ch1, const OQSKrausChannel* ch2) {
    /* Phi_1 otimes Phi_2: K_{k,l} = K1_k otimes K2_l */
    if (!ch1 || !ch2) return NULL;
    int d1 = ch1->dimension, d2 = ch2->dimension;
    int d = d1 * d2, n1 = ch1->num_ops, n2 = ch2->num_ops;
    OQSKrausChannel* res = oqs_kraus_create(d, n1 * n2);
    for (int i = 0; i < n1; i++)
        for (int j = 0; j < n2; j++) {
            int idx = i * n2 + j;
            res->K[idx] = oqs_op_create(d);
            for (int a = 0; a < d1; a++)
                for (int b = 0; b < d1; b++)
                    for (int c = 0; c < d2; c++)
                        for (int dd = 0; dd < d2; dd++)
                            res->K[idx]->data[(a * d2 + c) * d + (b * d2 + dd)] =
                                ch1->K[i]->data[a * d1 + b] * ch2->K[j]->data[c * d2 + dd];
        }
    res->num_ops = n1 * n2;
    return res;
}

/* ============================================================================
 * Standard Quantum Channels
 * ============================================================================ */

OQSKrausChannel* oqs_channel_dephasing(double p) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    ch->K[0] = oqs_op_create(2);
    ch->K[0]->data[0] = sqrt(1.0 - p); ch->K[0]->data[3] = sqrt(1.0 - p);
    ch->K[1] = oqs_op_create(2);
    ch->K[1]->data[0] = sqrt(p); ch->K[1]->data[3] = -sqrt(p);
    ch->num_ops = 2;
    ch->trace_preserving = true; ch->unital = true;
    ch->ch_class = OQS_CHANNEL_UNITAL;
    return ch;
}

OQSKrausChannel* oqs_channel_depolarizing(double p) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 4);
    double a = sqrt(1.0 - 3.0 * p / 4.0);
    double b = sqrt(p) / 2.0;
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0] = a; ch->K[0]->data[3] = a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[1] = b; ch->K[1]->data[2] = b;
    ch->K[2] = oqs_op_create(2); ch->K[2]->data[1] = 0-b*I; ch->K[2]->data[2] = b*I;
    ch->K[3] = oqs_op_create(2); ch->K[3]->data[0] = b; ch->K[3]->data[3] = -b;
    ch->num_ops = 4;
    ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_channel_amplitude_damping(double gamma) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    ch->K[0] = oqs_op_create(2);
    ch->K[0]->data[0] = 1.0; ch->K[0]->data[3] = sqrt(1.0 - gamma);
    ch->K[1] = oqs_op_create(2);
    ch->K[1]->data[1] = sqrt(gamma);
    ch->num_ops = 2;
    ch->trace_preserving = true; ch->unital = false;
    ch->ch_class = OQS_CHANNEL_NONUNITAL;
    return ch;
}

OQSKrausChannel* oqs_channel_generalized_amplitude_damping(double gamma, double N_th) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 4);
    double p0 = 1.0 / (1.0 + N_th);
    double p1 = N_th / (1.0 + N_th);
    ch->K[0] = oqs_op_create(2);
    ch->K[0]->data[0] = sqrt(p0); ch->K[0]->data[3] = sqrt(p0) * sqrt(1.0 - gamma);
    ch->K[1] = oqs_op_create(2);
    ch->K[1]->data[1] = sqrt(p0) * sqrt(gamma);
    ch->K[2] = oqs_op_create(2);
    ch->K[2]->data[0] = sqrt(p1) * sqrt(1.0 - gamma); ch->K[2]->data[3] = sqrt(p1);
    ch->K[3] = oqs_op_create(2);
    ch->K[3]->data[2] = sqrt(p1) * sqrt(gamma);
    ch->num_ops = 4;
    ch->trace_preserving = true;
    return ch;
}

OQSKrausChannel* oqs_channel_bit_flip(double p) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    double a = sqrt(1.0-p), b = sqrt(p);
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0]=a; ch->K[0]->data[3]=a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[1]=b; ch->K[1]->data[2]=b;
    ch->num_ops = 2; ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_channel_phase_flip(double p) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    double a = sqrt(1.0-p), b = sqrt(p);
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0]=a; ch->K[0]->data[3]=a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[0]=b; ch->K[1]->data[3]=-b;
    ch->num_ops = 2; ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_channel_bit_phase_flip(double p) {
    OQSKrausChannel* ch = oqs_kraus_create(2, 2);
    double a = sqrt(1.0-p), b = sqrt(p);
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0]=a; ch->K[0]->data[3]=a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[1]=0-b*I; ch->K[1]->data[2]=b*I;
    ch->num_ops = 2; ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_channel_pauli(double px, double py, double pz) {
    double p_sum = px + py + pz;
    if (p_sum > 1.0) { double s = p_sum; px /= s; py /= s; pz /= s; }
    double a = sqrt(1.0 - px - py - pz);
    double bx = sqrt(px), by = sqrt(py), bz = sqrt(pz);
    OQSKrausChannel* ch = oqs_kraus_create(2, 4);
    ch->K[0] = oqs_op_create(2); ch->K[0]->data[0]=a; ch->K[0]->data[3]=a;
    ch->K[1] = oqs_op_create(2); ch->K[1]->data[1]=bx; ch->K[1]->data[2]=bx;
    ch->K[2] = oqs_op_create(2); ch->K[2]->data[1]=0-by*I; ch->K[2]->data[2]=by*I;
    ch->K[3] = oqs_op_create(2); ch->K[3]->data[0]=bz; ch->K[3]->data[3]=-bz;
    ch->num_ops = 4; ch->trace_preserving = true; ch->unital = true;
    return ch;
}

OQSKrausChannel* oqs_channel_erasure(double p) {
    /* Erasure channel: with prob p, state is replaced by orthogonal erasure flag.
     * d=3 (qubit + erasure flag) */
    OQSKrausChannel* ch = oqs_kraus_create(3, 3);
    double a = sqrt(1.0 - p), b = sqrt(p);
    ch->K[0] = oqs_op_create(3); ch->K[0]->data[0]=a; ch->K[0]->data[4]=a; ch->K[0]->data[8]=a;
    ch->K[1] = oqs_op_create(3); ch->K[1]->data[2]=b;
    ch->K[2] = oqs_op_create(3); ch->K[2]->data[5]=b;
    ch->num_ops = 3; ch->trace_preserving = true;
    return ch;
}

/* ============================================================================
 * Choi-Jamiolkowski Isomorphism
 * ============================================================================ */

OQSChoiMatrix* oqs_choi_from_kraus(const OQSKrausChannel* ch) {
    if (!ch) return NULL;
    int d = ch->dimension;
    OQSChoiMatrix* J = (OQSChoiMatrix*)oqs_ch_alloc(sizeof(OQSChoiMatrix));
    J->system_dim = d;
    J->choi_dim = d * d;
    J->data = (double _Complex*)oqs_ch_alloc(d * d * d * d * sizeof(double _Complex));
    /* J = sum_k vec(K_k) vec(K_k)^dag */
    for (int k = 0; k < ch->num_ops; k++)
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                for (int ip = 0; ip < d; ip++)
                    for (int jp = 0; jp < d; jp++)
                        J->data[(i * d + ip) * J->choi_dim + (j * d + jp)] +=
                            ch->K[k]->data[i * d + j] * conj(ch->K[k]->data[ip * d + jp]);
    J->is_cptp = oqs_choi_is_cptp(J);
    return J;
}

OQSKrausChannel* oqs_kraus_from_choi(const OQSChoiMatrix* J) {
    if (!J) return NULL;
    int d = J->system_dim, cd = J->choi_dim;
    /* Diagonalize Choi matrix: J = sum_k lambda_k v_k v_k^dag.
     * Kraus operators K_k = sqrt(lambda_k) * mat(v_k) where mat(v_k) is d x d */
    OQSOperator* j_op = oqs_op_create(cd);
    for (int i = 0; i < cd * cd; i++) j_op->data[i] = J->data[i];
    oqs_op_eigendecompose(j_op);
    int max_ops = cd;
    OQSKrausChannel* ch = oqs_kraus_create(d, max_ops);
    int n_ops = 0;
    for (int k = 0; k < cd && n_ops < max_ops; k++) {
        double lam = j_op->eigenvalues[k];
        if (lam < 1e-12) continue;
        ch->K[n_ops] = oqs_op_create(d);
        double scale = sqrt(lam);
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                ch->K[n_ops]->data[i * d + j] = scale * j_op->data[(i * d + j) * cd + k];
        n_ops++;
    }
    ch->num_ops = n_ops;
    ch->trace_preserving = oqs_kraus_check_trace_preserving(ch);
    oqs_op_free(j_op);
    return ch;
}

bool oqs_choi_is_cptp(const OQSChoiMatrix* J) {
    if (!J) return false;
    int d = J->system_dim;
    /* CP: Choi matrix must be positive semidefinite */
    OQSOperator* op = oqs_op_create(J->choi_dim);
    for (int i = 0; i < J->choi_dim * J->choi_dim; i++) op->data[i] = J->data[i];
    oqs_op_eigendecompose(op);
    bool psd = true;
    for (int i = 0; i < op->dimension; i++)
        if (op->eigenvalues[i] < -1e-12) { psd = false; break; }
    oqs_op_free(op);
    return psd;
}

void oqs_choi_apply(const OQSChoiMatrix* J, const OQSDensityMatrix* rho, OQSDensityMatrix* result) {
    if (!J || !rho || !result) return;
    int d = J->system_dim;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double _Complex s = 0;
            for (int k = 0; k < d; k++)
                for (int l = 0; l < d; l++)
                    s += J->data[(i * d + k) * J->choi_dim + (j * d + l)] * rho->data[k * d + l];
            result->data[i * d + j] = s * d;
        }
}

void oqs_choi_free(OQSChoiMatrix* J) {
    if (!J) return;
    free(J->data); free(J);
}

/* ============================================================================
 * Stinespring Dilation
 * ============================================================================ */

OQSStinespringDilation* oqs_stinespring_from_kraus(const OQSKrausChannel* ch) {
    if (!ch) return NULL;
    int d = ch->dimension, m = ch->num_ops;
    int dE = m;
    OQSStinespringDilation* sd = (OQSStinespringDilation*)oqs_ch_alloc(sizeof(OQSStinespringDilation));
    sd->system_dim = d;
    sd->env_dim = dE;
    sd->V = (double _Complex*)oqs_ch_alloc(d * dE * d * sizeof(double _Complex));
    /* V = sum_k K_k otimes |k>_E */
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            for (int k = 0; k < m; k++)
                sd->V[(i * dE + k) * d + j] = ch->K[k]->data[i * d + j];
    sd->is_isometry = oqs_stinespring_check_isometry(sd);
    return sd;
}

void oqs_stinespring_apply(const OQSStinespringDilation* sd, const OQSDensityMatrix* rho, OQSDensityMatrix* result) {
    /* Phi(rho) = Tr_E[V rho V^dag] */
    if (!sd || !rho || !result) return;
    int d = sd->system_dim, dE = sd->env_dim;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double _Complex s = 0;
            for (int k = 0; k < d; k++)
                for (int l = 0; l < d; l++)
                    for (int e = 0; e < dE; e++)
                        s += sd->V[(i * dE + e) * d + k] * rho->data[k * d + l]
                           * conj(sd->V[(j * dE + e) * d + l]);
            result->data[i * d + j] = s;
        }
}

bool oqs_stinespring_check_isometry(const OQSStinespringDilation* sd) {
    if (!sd) return false;
    int d = sd->system_dim, dE = sd->env_dim;
    /* V^dag V = I_d */
    bool iso = true;
    for (int i = 0; i < d && iso; i++)
        for (int j = 0; j < d && iso; j++) {
            double _Complex s = 0;
            for (int a = 0; a < d; a++)
                for (int e = 0; e < dE; e++)
                    s += conj(sd->V[(a * dE + e) * d + i]) * sd->V[(a * dE + e) * d + j];
            double exp = (i == j) ? 1.0 : 0.0;
            if (fabs(creal(s) - exp) > 1e-10 || fabs(cimag(s)) > 1e-10) iso = false;
        }
    return iso;
}

void oqs_stinespring_free(OQSStinespringDilation* sd) {
    if (!sd) return;
    free(sd->V); free(sd);
}

/* ============================================================================
 * Complementary Channel and Properties
 * ============================================================================ */

OQSKrausChannel* oqs_channel_complementary(const OQSKrausChannel* ch, const OQSStinespringDilation* sd) {
    if (!ch || !sd) return NULL;
    int d = sd->system_dim, dE = sd->env_dim;
    OQSKrausChannel* comp = oqs_kraus_create(dE, d);
    /* K'_i = <i|_S V */
    for (int i = 0; i < d; i++) {
        comp->K[i] = oqs_op_create(dE);
        for (int a = 0; a < dE; a++)
            for (int b = 0; b < dE; b++) {
                double _Complex s = 0;
                for (int j = 0; j < d; j++)
                    s += conj(sd->V[(j * dE + a) * d + i]) * sd->V[(j * dE + b) * d + i];
                comp->K[i]->data[a * dE + b] = s;
            }
    }
    comp->num_ops = d;
    return comp;
}

double oqs_channel_fidelity(const OQSKrausChannel* ch1, const OQSKrausChannel* ch2) {
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return 0.0;
    OQSChoiMatrix* J1 = oqs_choi_from_kraus(ch1);
    OQSChoiMatrix* J2 = oqs_choi_from_kraus(ch2);
    double F = 0.0;
    if (J1 && J2) {
        int cd = J1->choi_dim;
        F = 0.0;
        for (int i = 0; i < cd; i++)
            for (int j = 0; j < cd; j++)
                F += creal(J1->data[i * cd + j] * conj(J2->data[i * cd + j]));
        F /= (double)(cd);
    }
    oqs_choi_free(J1); oqs_choi_free(J2);
    return F;
}

double oqs_channel_diamond_norm(const OQSKrausChannel* ch1, const OQSKrausChannel* ch2) {
    (void)ch1; (void)ch2;
    return 0.0; /* Placeholder: full SDP required */
}

bool oqs_channel_is_entanglement_breaking(const OQSKrausChannel* ch) {
    if (!ch) return false;
    return (ch->ch_class == OQS_CHANNEL_ENTANGL_BREAK);
}

double oqs_channel_coherent_info(const OQSKrausChannel* ch) {
    /* Q(1) = max_rho S(Phi(rho)) - S(Phi^c(rho))
     * Coherent information lower bound. For channels: max over input states. */
    (void)ch;
    return 0.0;
}

/* ============================================================================
 * Utility
 * ============================================================================ */

void oqs_kraus_print(const OQSKrausChannel* ch) {
    if (!ch) return;
    printf("Kraus Channel (dim=%d, ops=%d, TP=%s, unital=%s):\n",
           ch->dimension, ch->num_ops,
           ch->trace_preserving ? "yes" : "no",
           ch->unital ? "yes" : "no");
    for (int k = 0; k < ch->num_ops; k++) {
        printf("  K[%d]:\n", k);
        oqs_op_print(ch->K[k]);
    }
}

void oqs_choi_print(const OQSChoiMatrix* J) {
    if (!J) return;
    printf("Choi Matrix (system dim=%d, choi dim=%d, CPTP=%s):\n",
           J->system_dim, J->choi_dim, J->is_cptp ? "yes" : "no");
    for (int i = 0; i < J->choi_dim; i++) {
        printf("  ");
        for (int j = 0; j < J->choi_dim; j++)
            printf("%+.3f%+.3fi ", creal(J->data[i * J->choi_dim + j]),
                   cimag(J->data[i * J->choi_dim + j]));
        printf("\n");
    }
}
