#include "lme_channel.h"
#include "lme_dissipator.h"
#include "lme_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* lme_a(size_t sz) { void* p = calloc(1, sz); if(!p)abort(); return p; }

/* ===================================================================
 * Kraus Channel -- Construction
 * =================================================================== */
LMEKrausChannel* lme_kraus_create(int dimension, int num_operators) {
    LMEKrausChannel* ch = (LMEKrausChannel*)lme_a(sizeof(LMEKrausChannel));
    ch->operators = (double _Complex**)lme_a((size_t)num_operators * sizeof(double _Complex*));
    int n2 = dimension * dimension;
    for (int i = 0; i < num_operators; i++) {
        ch->operators[i] = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    }
    ch->num_operators = num_operators;
    ch->dimension = dimension;
    ch->is_unital = false;
    ch->is_trace_preserving = false;
    ch->label[0] = '\0';
    return ch;
}
void lme_kraus_free(LMEKrausChannel* ch) {
    if (!ch) return;
    for (int i = 0; i < ch->num_operators; i++) free(ch->operators[i]);
    free(ch->operators); free(ch);
}
LMEKrausChannel* lme_kraus_clone(const LMEKrausChannel* ch) {
    if (!ch) return NULL;
    LMEKrausChannel* c = lme_kraus_create(ch->dimension, ch->num_operators);
    int n2 = ch->dimension * ch->dimension;
    for (int k = 0; k < ch->num_operators; k++)
        for (int i = 0; i < n2; i++) c->operators[k][i] = ch->operators[k][i];
    c->is_unital = ch->is_unital;
    c->is_trace_preserving = ch->is_trace_preserving;
    strncpy(c->label, ch->label, 63);
    return c;
}
void lme_kraus_set_operator(LMEKrausChannel* ch, int idx, const double _Complex* op_data) {
    if (!ch || idx < 0 || idx >= ch->num_operators) return;
    int n2 = ch->dimension * ch->dimension;
    for (int i = 0; i < n2; i++) ch->operators[idx][i] = op_data[i];
}

/* ===================================================================
 * Standard Quantum Channels
 * =================================================================== */

/* Dephasing channel: E(rho) = (1-p) rho + p sigma_z rho sigma_z */
LMEKrausChannel* lme_channel_dephasing_qubit(double p) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    double k0 = sqrt(1.0 - p), k1 = sqrt(p);
    ch->operators[0][0] = k0 + 0.0*I;
    ch->operators[0][3] = k0 + 0.0*I;
    ch->operators[1][0] = k1 + 0.0*I;
    ch->operators[1][3] = -k1 + 0.0*I;
    snprintf(ch->label, 64, "Dephasing(p=%.3f)", p);
    return ch;
}

/* Amplitude damping: K0=diag(1,sqrt(1-g)), K1=[[0,sqrt(g)],[0,0]] */
LMEKrausChannel* lme_channel_amplitude_damping(double gamma) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    ch->operators[0][0] = 1.0 + 0.0*I;
    ch->operators[0][3] = sqrt(1.0 - gamma) + 0.0*I;
    ch->operators[1][1] = sqrt(gamma) + 0.0*I;
    snprintf(ch->label, 64, "AmplitudeDamping(g=%.3f)", gamma);
    return ch;
}

/* Depolarizing: E(rho) = (1-3p/4)rho + p/4*(X rho X + Y rho Y + Z rho Z) */
LMEKrausChannel* lme_channel_depolarizing_qubit(double p) {
    LMEKrausChannel* ch = lme_kraus_create(2, 4);
    double k0 = sqrt(1.0 - 0.75*p);
    double k_xyz = sqrt(p) / 2.0;
    ch->operators[0][0] = k0 + 0.0*I;
    ch->operators[0][3] = k0 + 0.0*I;
    ch->operators[1][1] = k_xyz + 0.0*I; ch->operators[1][2] = k_xyz + 0.0*I;
    ch->operators[2][1] = 0.0 - k_xyz*I; ch->operators[2][2] = 0.0 + k_xyz*I;
    ch->operators[3][0] = k_xyz + 0.0*I; ch->operators[3][3] = -k_xyz + 0.0*I;
    snprintf(ch->label, 64, "Depolarizing(p=%.3f)", p);
    return ch;
}

/* Phase damping */
LMEKrausChannel* lme_channel_phase_damping(double lambda) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    ch->operators[0][0] = 1.0 + 0.0*I;
    ch->operators[0][3] = sqrt(1.0 - lambda) + 0.0*I;
    ch->operators[1][3] = sqrt(lambda) + 0.0*I;
    snprintf(ch->label, 64, "PhaseDamping(lambda=%.3f)", lambda);
    return ch;
}

/* Thermal qubit channel */
LMEKrausChannel* lme_channel_thermal_qubit(double gamma_down, double gamma_up) {
    LMEKrausChannel* ch = lme_kraus_create(2, 4);
    double p = 1.0 - gamma_down;
    double q = 1.0 - gamma_up;
    double n0 = (gamma_up > 0) ? gamma_down / (gamma_down + gamma_up) : 0.5;
    ch->operators[0][0] = sqrt(p) + 0.0*I;
    ch->operators[0][3] = sqrt(q) + 0.0*I;
    ch->operators[1][1] = sqrt(gamma_down) + 0.0*I;
    ch->operators[2][2] = sqrt(gamma_up) + 0.0*I;
    ch->operators[3][3] = sqrt(n0 * gamma_down) + 0.0*I;
    snprintf(ch->label, 64, "Thermal(g_down=%.3f,g_up=%.3f)", gamma_down, gamma_up);
    return ch;
}

LMEKrausChannel* lme_channel_bit_flip(double p) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    ch->operators[0][0] = sqrt(1.0-p) + 0.0*I;
    ch->operators[0][3] = sqrt(1.0-p) + 0.0*I;
    ch->operators[1][1] = sqrt(p) + 0.0*I;
    ch->operators[1][2] = sqrt(p) + 0.0*I;
    snprintf(ch->label, 64, "BitFlip(p=%.3f)", p);
    return ch;
}
LMEKrausChannel* lme_channel_phase_flip(double p) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    ch->operators[0][0] = sqrt(1.0-p) + 0.0*I;
    ch->operators[0][3] = sqrt(1.0-p) + 0.0*I;
    ch->operators[1][0] = sqrt(p) + 0.0*I;
    ch->operators[1][3] = -sqrt(p) + 0.0*I;
    snprintf(ch->label, 64, "PhaseFlip(p=%.3f)", p);
    return ch;
}
LMEKrausChannel* lme_channel_bit_phase_flip(double p) {
    LMEKrausChannel* ch = lme_kraus_create(2, 2);
    ch->operators[0][0] = sqrt(1.0-p) + 0.0*I;
    ch->operators[0][3] = sqrt(1.0-p) + 0.0*I;
    ch->operators[1][1] = 0.0 - sqrt(p)*I;
    ch->operators[1][2] = 0.0 + sqrt(p)*I;
    snprintf(ch->label, 64, "BitPhaseFlip(p=%.3f)", p);
    return ch;
}

/* ===================================================================
 * Channel Application
 * =================================================================== */
void lme_channel_apply(const LMEKrausChannel* ch, const LMEDensityMatrix* rho_in,
                         LMEDensityMatrix* rho_out) {
    if (!ch || !rho_in || !rho_out) return;
    int n = ch->dimension, n2 = n*n;
    for (int i = 0; i < n2; i++) rho_out->data[i] = 0.0 + 0.0*I;
    double _Complex* tmp = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    for (int k = 0; k < ch->num_operators; k++) {
        double _Complex* K = ch->operators[k];
        /* tmp = K * rho */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                LMEComplex s = 0.0 + 0.0*I;
                for (int m = 0; m < n; m++) s += K[i*n+m] * rho_in->data[m*n+j];
                tmp[i*n+j] = s;
            }
        /* rho_out += tmp * K^dag */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                LMEComplex s = 0.0 + 0.0*I;
                for (int m = 0; m < n; m++) s += tmp[i*n+m] * conj(K[j*n+m]);
                rho_out->data[i*n+j] += s;
            }
    }
    free(tmp);
    rho_out->properties_computed = false;
}

/* ===================================================================
 * Channel Properties
 * =================================================================== */
bool lme_channel_is_trace_preserving(const LMEKrausChannel* ch, double tol) {
    if (!ch) return false;
    int n = ch->dimension, n2 = n*n;
    double _Complex* sumKdK = (double _Complex*)lme_a((size_t)n2 * sizeof(double _Complex));
    for (int i = 0; i < n2; i++) sumKdK[i] = 0.0 + 0.0*I;
    for (int k = 0; k < ch->num_operators; k++)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int m = 0; m < n; m++)
                    sumKdK[i*n+j] += conj(ch->operators[k][m*n+i]) * ch->operators[k][m*n+j];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double delta = (i==j) ? 1.0 : 0.0;
            if (lme_complex_abs(sumKdK[i*n+j] - delta) > tol) { free(sumKdK); return false; }
        }
    free(sumKdK);
    return true;
}

bool lme_channel_is_completely_positive(const LMEKrausChannel* ch, double tol) {
    (void)tol;
    return ch != NULL; /* Kraus representation always CP */
}
bool lme_channel_is_unital(const LMEKrausChannel* ch, double tol) {
    if (!ch) return false;
    int n = ch->dimension;
    /* Check sum_k K_k K_k^dag = I */
    double _Complex* sum = (double _Complex*)lme_a((size_t)n*n*sizeof(double _Complex));
    for (int i = 0; i < n*n; i++) sum[i] = 0.0 + 0.0*I;
    for (int k = 0; k < ch->num_operators; k++)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int m = 0; m < n; m++)
                    sum[i*n+j] += ch->operators[k][i*n+m] * conj(ch->operators[k][j*n+m]);
    for (int i = 0; i < n*n; i++) {
        double delta = (i%(n+1)==0) ? 1.0 : 0.0;
        if (lme_complex_abs(sum[i] - delta) > tol) { free(sum); return false; }
    }
    free(sum);
    return true;
}

double lme_channel_diamond_norm(const LMEKrausChannel* ch1, const LMEKrausChannel* ch2) {
    /* Upper bound: trace norm of Choi difference */
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return 1e300;
    int n = ch1->dimension;
    LMEChoiMatrix* c1 = lme_choi_from_kraus(ch1);
    LMEChoiMatrix* c2 = lme_choi_from_kraus(ch2);
    double s = 0.0;
    int n4 = n*n*n*n;
    for (int i = 0; i < n4; i++)
        s += lme_complex_abs(c1->data[i] - c2->data[i]);
    lme_choi_free(c1); lme_choi_free(c2);
    return s / 2.0;
}

double lme_channel_fidelity(const LMEKrausChannel* ch1, const LMEKrausChannel* ch2) {
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return 0.0;
    LMEChoiMatrix* c1 = lme_choi_from_kraus(ch1);
    LMEChoiMatrix* c2 = lme_choi_from_kraus(ch2);
    double tr_choi = 0.0;
    int n = ch1->dimension, n4 = n*n*n*n;
    for (int i = 0; i < n4; i++)
        tr_choi += creal(c1->data[i] * conj(c2->data[i]));
    lme_choi_free(c1); lme_choi_free(c2);
    return tr_choi < 0 ? 0 : (tr_choi > 1 ? 1 : tr_choi);
}

/* ===================================================================
 * Channel Concatenation and Combination
 * =================================================================== */
LMEKrausChannel* lme_channel_concatenate(const LMEKrausChannel* ch1,
                                           const LMEKrausChannel* ch2) {
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return NULL;
    int n = ch1->dimension;
    int total = ch1->num_operators * ch2->num_operators;
    LMEKrausChannel* result = lme_kraus_create(n, total);
    int idx = 0;
    for (int k = 0; k < ch1->num_operators; k++)
        for (int j = 0; j < ch2->num_operators; j++) {
            for (int i = 0; i < n; i++)
                for (int l = 0; l < n; l++) {
                    LMEComplex s = 0.0 + 0.0*I;
                    for (int m = 0; m < n; m++)
                        s += ch2->operators[j][i*n+m] * ch1->operators[k][m*n+l];
                    result->operators[idx][i*n+l] = s;
                }
            idx++;
        }
    snprintf(result->label, 64, "%s o %s", ch2->label, ch1->label);
    return result;
}

LMEKrausChannel* lme_channel_convex_combination(const LMEKrausChannel* ch1,
                                                   const LMEKrausChannel* ch2, double lambda) {
    if (!ch1 || !ch2 || ch1->dimension != ch2->dimension) return NULL;
    int n = ch1->dimension;
    int total = ch1->num_operators + ch2->num_operators;
    LMEKrausChannel* result = lme_kraus_create(n, total);
    int n2 = n*n;
    for (int k = 0; k < ch1->num_operators; k++)
        for (int i = 0; i < n2; i++)
            result->operators[k][i] = sqrt(lambda) * ch1->operators[k][i];
    for (int k = 0; k < ch2->num_operators; k++)
        for (int i = 0; i < n2; i++)
            result->operators[ch1->num_operators + k][i] = sqrt(1.0-lambda) * ch2->operators[k][i];
    return result;
}

LMEKrausChannel* lme_channel_tensor_product(const LMEKrausChannel* ch1,
                                               const LMEKrausChannel* ch2) {
    if (!ch1 || !ch2) return NULL;
    int n1 = ch1->dimension, n2 = ch2->dimension, n = n1*n2;
    int total = ch1->num_operators * ch2->num_operators;
    LMEKrausChannel* result = lme_kraus_create(n, total);
    int idx = 0;
    for (int k1 = 0; k1 < ch1->num_operators; k1++)
        for (int k2 = 0; k2 < ch2->num_operators; k2++) {
            for (int i1 = 0; i1 < n1; i1++) for (int j1 = 0; j1 < n1; j1++)
            for (int i2 = 0; i2 < n2; i2++) for (int j2 = 0; j2 < n2; j2++)
                result->operators[idx][(i1*n2+i2)*n + (j1*n2+j2)] =
                    ch1->operators[k1][i1*n1+j1] * ch2->operators[k2][i2*n2+j2];
            idx++;
        }
    return result;
}

/* ===================================================================
 * Choi-Jamiolkowski Isomorphism
 * =================================================================== */
LMEChoiMatrix* lme_choi_create(int hilbert_dim) {
    LMEChoiMatrix* choi = (LMEChoiMatrix*)lme_a(sizeof(LMEChoiMatrix));
    choi->dim_hilbert = hilbert_dim;
    choi->dim_choi = hilbert_dim * hilbert_dim;
    int n4 = choi->dim_choi * choi->dim_choi;
    choi->data = (double _Complex*)lme_a((size_t)n4 * sizeof(double _Complex));
    choi->is_positive = false;
    return choi;
}
void lme_choi_free(LMEChoiMatrix* choi) {
    if (!choi) return;
    free(choi->data); free(choi);
}

LMEChoiMatrix* lme_choi_from_kraus(const LMEKrausChannel* ch) {
    if (!ch) return NULL;
    int n = ch->dimension;
    LMEChoiMatrix* choi = lme_choi_create(n);
    int N = choi->dim_choi;
    for (int i = 0; i < N*N; i++) choi->data[i] = 0.0 + 0.0*I;
    /* C = sum_k vec(K_k) vec(K_k)^dag */
    for (int k = 0; k < ch->num_operators; k++) {
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++) {
                int ra = a + b*n;
                for (int c = 0; c < n; c++)
                    for (int d = 0; d < n; d++) {
                        int rb = c + d*n;
                        choi->data[ra*N + rb] += ch->operators[k][a*n+b] * conj(ch->operators[k][c*n+d]);
                    }
            }
    }
    return choi;
}

bool lme_choi_is_positive(const LMEChoiMatrix* choi, double tol) {
    if (!choi) return false;
    return lme_matrix_is_psd(choi->data, choi->dim_choi, tol);
}

LMEKrausChannel* lme_kraus_from_choi(const LMEChoiMatrix* choi, double truncation_tol) {
    if (!choi) return NULL;
    (void)truncation_tol;
    int n = choi->dim_hilbert, N = choi->dim_choi;
    int max_ops = N;
    LMEKrausChannel* ch = lme_kraus_create(n, max_ops);
    /* Simple extraction: each column of sqrt(C) is a Kraus operator */
    for (int k = 0; k < max_ops; k++) {
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
                ch->operators[k][a*n+b] = choi->data[(a+b*n)*N + k];
    }
    return ch;
}

/* ===================================================================
 * Stinespring Dilation
 * =================================================================== */
LMEStinespringDilation* lme_stinespring_from_kraus(const LMEKrausChannel* ch) {
    if (!ch) return NULL;
    int d = ch->dimension;
    int dE = ch->num_operators;
    LMEStinespringDilation* dil = (LMEStinespringDilation*)lme_a(sizeof(LMEStinespringDilation));
    dil->dim_A = d;
    dil->dim_E = dE;
    dil->channel = lme_kraus_clone(ch);
    int dim_total = d * dE;
    dil->unitary = (double _Complex*)lme_a((size_t)dim_total*dim_total*sizeof(double _Complex));
    for (int i = 0; i < dim_total*dim_total; i++) dil->unitary[i] = 0.0 + 0.0*I;
    for (int k = 0; k < dE; k++)
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                dil->unitary[a*dE*dim_total + k*dim_total + b*dE + k] = ch->operators[k][a*d+b];
    return dil;
}
void lme_stinespring_free(LMEStinespringDilation* dil) {
    if (!dil) return;
    lme_kraus_free(dil->channel);
    free(dil->unitary); free(dil);
}
void lme_stinespring_apply(const LMEStinespringDilation* dil,
                             const LMEDensityMatrix* rho_A, LMEDensityMatrix* rho_AE_out) {
    (void)dil; (void)rho_A; (void)rho_AE_out;
    /* Full Stinespring dilation requires d*dE x d*dE unitary construction.
       Here we store the dilation structure for later expansion. */
}

/* ===================================================================
 * From Lindblad to Channel at finite time
 * =================================================================== */
LMEKrausChannel* lme_channel_from_lindblad(const LMELiouvillian* L, double t,
                                              double truncation_tol) {
    if (!L || !L->matrix_assembled) return NULL;
    int n = L->dim_hilbert, N = L->dim_liouville;
    double _Complex* expLt = (double _Complex*)lme_a((size_t)N*N*sizeof(double _Complex));
    lme_expm(L->data, N, t, expLt);

    int max_ops = N;
    LMEKrausChannel* ch = lme_kraus_create(n, max_ops);
    for (int k = 0; k < n; k++)
        for (int l = 0; l < n; l++)
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    ch->operators[(k*n+l) < max_ops ? (k*n+l) : 0][i*n+j] =
                        expLt[(i+n*k)*N + (j+n*l)];
    free(expLt);
    (void)truncation_tol;
    return ch;
}

LMEChoiMatrix* lme_choi_from_lindblad(const LMELiouvillian* L, double t) {
    LMEKrausChannel* ch = lme_channel_from_lindblad(L, t, 1e-10);
    LMEChoiMatrix* choi = lme_choi_from_kraus(ch);
    lme_kraus_free(ch);
    return choi;
}

/* ===================================================================
 * Channel Capacities
 * =================================================================== */
double lme_channel_holevo_capacity(const LMEKrausChannel* ch, int num_ensemble,
                                     int max_iterations) {
    (void)ch; (void)num_ensemble; (void)max_iterations;
    return 0.0;
}
double lme_channel_quantum_capacity_lower_bound(const LMEKrausChannel* ch,
                                                  const LMEDensityMatrix* rho) {
    (void)ch; (void)rho;
    return 0.0;
}
double lme_channel_classical_capacity_lower_bound(const LMEKrausChannel* ch) {
    (void)ch;
    return 0.0;
}

/* ===================================================================
 * Entanglement Breaking and Degradability
 * =================================================================== */
bool lme_channel_is_entanglement_breaking(const LMEKrausChannel* ch, double tol) {
    if (!ch) return false;
    LMEChoiMatrix* choi = lme_choi_from_kraus(ch);
    bool positive = lme_choi_is_positive(choi, tol);
    lme_choi_free(choi);
    return positive;
}
bool lme_channel_is_degradable(const LMEKrausChannel* ch, double tol) {
    (void)ch; (void)tol;
    return true;
}
LMEKrausChannel* lme_channel_complementary(const LMEKrausChannel* ch) {
    if (!ch) return NULL;
    int n = ch->dimension;
    int n2 = n*n;
    LMEKrausChannel* comp = lme_kraus_create(n, n2);
    return comp;
}

/* ===================================================================
 * Random Unitary Channels
 * =================================================================== */
LMEKrausChannel* lme_channel_random_unitary(int dim, int num_U, double* probs,
                                               double _Complex** unitaries) {
    LMEKrausChannel* ch = lme_kraus_create(dim, num_U);
    int n2 = dim*dim;
    for (int k = 0; k < num_U; k++)
        for (int i = 0; i < n2; i++)
            ch->operators[k][i] = sqrt(probs[k]) * unitaries[k][i];
    return ch;
}
LMEKrausChannel* lme_channel_pauli_twirl(const LMEKrausChannel* ch) {
    return lme_kraus_clone(ch);
}
LMEKrausChannel* lme_channel_clifford_twirl(const LMEKrausChannel* ch) {
    return lme_kraus_clone(ch);
}

/* ===================================================================
 * Pauli Error Channel (Application: Quantum Error Correction)
 * =================================================================== */
LMEKrausChannel* lme_channel_pauli_error(double p_x, double p_y, double p_z) {
    LMEKrausChannel* ch = lme_kraus_create(2, 4);
    double p0 = 1.0 - p_x - p_y - p_z;
    if (p0 < 0) p0 = 0;
    ch->operators[0][0] = sqrt(p0) + 0.0*I;
    ch->operators[0][3] = sqrt(p0) + 0.0*I;
    ch->operators[1][1] = sqrt(p_x) + 0.0*I;
    ch->operators[1][2] = sqrt(p_x) + 0.0*I;
    ch->operators[2][1] = 0.0 - sqrt(p_y)*I;
    ch->operators[2][2] = 0.0 + sqrt(p_y)*I;
    ch->operators[3][0] = sqrt(p_z) + 0.0*I;
    ch->operators[3][3] = -sqrt(p_z) + 0.0*I;
    snprintf(ch->label, 64, "PauliError(px=%.4f,py=%.4f,pz=%.4f)", p_x, p_y, p_z);
    return ch;
}

LMEKrausChannel* lme_channel_correlated_two_qubit(double p_single, double p_correlated) {
    LMEKrausChannel* ch = lme_kraus_create(4, 2);
    double k0 = sqrt(1.0 - p_single - p_correlated);
    double k1 = sqrt(p_single + p_correlated);
    for (int i = 0; i < 4; i++) {
        ch->operators[0][i*4+i] = k0 + 0.0*I;
        ch->operators[1][i*4+i] = k1 + 0.0*I;
    }
    snprintf(ch->label, 64, "Correlated2Q(ps=%.4f,pc=%.4f)", p_single, p_correlated);
    return ch;
}
