#include "lme_dissipator.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* lme_a(size_t sz) {
    void* p = calloc(1, sz);
    if (!p) { fprintf(stderr, "LME alloc failed\n"); abort(); }
    return p;
}

/* ===================================================================
 * Jump Operator -- Creation
 * =================================================================== */
LMEJumpOperator* lme_jo_create(int dimension) {
    LMEJumpOperator* jo = (LMEJumpOperator*)lme_a(sizeof(LMEJumpOperator));
    jo->data = (double _Complex*)lme_a((size_t)dimension * dimension * sizeof(double _Complex));
    jo->dimension = dimension;
    jo->rate = 1.0;
    jo->label[0] = '\0';
    jo->is_hermitian = false;
    jo->ldl_adj = (double _Complex*)lme_a((size_t)dimension * dimension * sizeof(double _Complex));
    jo->ldl_computed = false;
    return jo;
}
void lme_jo_free(LMEJumpOperator* jo) {
    if (!jo) return;
    free(jo->data); free(jo->ldl_adj); free(jo);
}
LMEJumpOperator* lme_jo_clone(const LMEJumpOperator* jo) {
    if (!jo) return NULL;
    LMEJumpOperator* c = lme_jo_create(jo->dimension);
    int n2 = jo->dimension * jo->dimension;
    for (int i = 0; i < n2; i++) c->data[i] = jo->data[i];
    c->rate = jo->rate;
    strncpy(c->label, jo->label, 31);
    c->is_hermitian = jo->is_hermitian;
    if (jo->ldl_computed) {
        for (int i = 0; i < n2; i++) c->ldl_adj[i] = jo->ldl_adj[i];
        c->ldl_computed = true;
    }
    return c;
}

/* Standard lowering operator: L = |from><to| */
LMEJumpOperator* lme_jo_create_lowering(int dimension, int level_from, int level_to,
                                          double rate, const char* label) {
    LMEJumpOperator* jo = lme_jo_create(dimension);
    int n = dimension;
    jo->data[level_to * n + level_from] = 1.0 + 0.0*I;
    jo->rate = rate;
    if (label) strncpy(jo->label, label, 31);
    jo->is_hermitian = false;
    return jo;
}

/* Standard raising operator: L = |to><from| */
LMEJumpOperator* lme_jo_create_raising(int dimension, int level_from, int level_to,
                                         double rate, const char* label) {
    LMEJumpOperator* jo = lme_jo_create(dimension);
    int n = dimension;
    jo->data[level_from * n + level_to] = 1.0 + 0.0*I;
    jo->rate = rate;
    if (label) strncpy(jo->label, label, 31);
    jo->is_hermitian = false;
    return jo;
}

LMEJumpOperator* lme_jo_create_projector(int dimension, int level, double rate,
                                           const char* label) {
    LMEJumpOperator* jo = lme_jo_create(dimension);
    jo->data[level * dimension + level] = 1.0 + 0.0*I;
    jo->rate = rate;
    if (label) strncpy(jo->label, label, 31);
    jo->is_hermitian = true;
    return jo;
}

LMEJumpOperator* lme_jo_create_sigma_z(double rate) {
    LMEJumpOperator* jo = lme_jo_create(2);
    jo->data[0] = 1.0 + 0.0*I;
    jo->data[3] = -1.0 + 0.0*I;
    jo->rate = rate;
    strncpy(jo->label, "sigma_z", 31);
    jo->is_hermitian = true;
    return jo;
}

LMEJumpOperator* lme_jo_create_sigma_x(double rate) {
    LMEJumpOperator* jo = lme_jo_create(2);
    jo->data[1] = 1.0 + 0.0*I;
    jo->data[2] = 1.0 + 0.0*I;
    jo->rate = rate;
    strncpy(jo->label, "sigma_x", 31);
    jo->is_hermitian = true;
    return jo;
}

LMEJumpOperator* lme_jo_create_sigma_y(double rate) {
    LMEJumpOperator* jo = lme_jo_create(2);
    jo->data[1] = 0.0 - 1.0*I;
    jo->data[2] = 0.0 + 1.0*I;
    jo->rate = rate;
    strncpy(jo->label, "sigma_y", 31);
    jo->is_hermitian = true;
    return jo;
}

/* Annihilation operator a for harmonic oscillator: a|n> = sqrt(n)|n-1> */
LMEJumpOperator* lme_jo_create_annihilation(int fock_dim, double rate) {
    LMEJumpOperator* jo = lme_jo_create(fock_dim);
    for (int n = 1; n < fock_dim; n++)
        jo->data[(n-1) * fock_dim + n] = sqrt((double)n) + 0.0*I;
    jo->rate = rate;
    strncpy(jo->label, "a", 31);
    jo->is_hermitian = false;
    return jo;
}

/* Creation operator a^dag for harmonic oscillator: a^dag|n> = sqrt(n+1)|n+1> */
LMEJumpOperator* lme_jo_create_creation(int fock_dim, double rate) {
    LMEJumpOperator* jo = lme_jo_create(fock_dim);
    for (int n = 0; n < fock_dim - 1; n++)
        jo->data[(n+1) * fock_dim + n] = sqrt((double)(n + 1)) + 0.0*I;
    jo->rate = rate;
    strncpy(jo->label, "a^dag", 31);
    jo->is_hermitian = false;
    return jo;
}

/* Number operator n = a^dag a */
LMEJumpOperator* lme_jo_create_number(int fock_dim, double rate) {
    LMEJumpOperator* jo = lme_jo_create(fock_dim);
    for (int n = 0; n < fock_dim; n++)
        jo->data[n * fock_dim + n] = (double)n + 0.0*I;
    jo->rate = rate;
    strncpy(jo->label, "n", 31);
    jo->is_hermitian = true;
    return jo;
}

LMEJumpOperator* lme_jo_create_collective_lowering(int num_spins, double rate) {
    /* S_- = sum_j sigma_-^(j), dimension = 2^num_spins */
    int dim = 1 << num_spins;
    LMEJumpOperator* jo = lme_jo_create(dim);
    for (int i = 0; i < dim; i++) {
        for (int bit = 0; bit < num_spins; bit++) {
            if (i & (1 << bit)) {
                int j = i ^ (1 << bit);
                jo->data[j * dim + i] += 1.0 + 0.0*I;
            }
        }
    }
    jo->rate = rate;
    strncpy(jo->label, "S_- collective", 31);
    return jo;
}

LMEJumpOperator* lme_jo_create_custom(int dimension, const double _Complex* matrix_data,
                                        double rate, const char* label) {
    LMEJumpOperator* jo = lme_jo_create(dimension);
    int n2 = dimension * dimension;
    for (int i = 0; i < n2; i++) jo->data[i] = matrix_data[i];
    jo->rate = rate;
    if (label) strncpy(jo->label, label, 31);
    return jo;
}

/* ===================================================================
 * Jump Operator -- Properties
 * =================================================================== */
void lme_jo_compute_ldl(LMEJumpOperator* jo) {
    if (!jo) return;
    int n = jo->dimension;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex sum = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++)
                sum += conj(jo->data[k*n + i]) * jo->data[k*n + j];
            jo->ldl_adj[i*n + j] = sum;
        }
    jo->ldl_computed = true;
}

bool lme_jo_is_normal(const LMEJumpOperator* jo, double tol) {
    if (!jo) return false;
    int n = jo->dimension, n2 = n*n;
    if (!jo->ldl_computed) lme_jo_compute_ldl((LMEJumpOperator*)jo);
    double _Complex* LLd = (double _Complex*)lme_a((size_t)n2*sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s = 0.0 + 0.0*I;
            for (int k = 0; k < n; k++)
                s += jo->data[i*n + k] * conj(jo->data[j*n + k]);
            LLd[i*n + j] = s;
        }
    bool normal = true;
    for (int i = 0; i < n2 && normal; i++)
        if (lme_complex_abs(LLd[i] - jo->ldl_adj[i]) > tol) normal = false;
    free(LLd);
    return normal;
}

double lme_jo_operator_norm(const LMEJumpOperator* jo) {
    if (!jo) return 0.0;
    double max_sv = 0.0;
    /* Power iteration for largest singular value */
    int n = jo->dimension;
    double _Complex* v = (double _Complex*)lme_a(n * sizeof(double _Complex));
    double _Complex* w = (double _Complex*)lme_a(n * sizeof(double _Complex));
    for (int i = 0; i < n; i++) v[i] = 1.0 + 0.0*I;
    for (int iter = 0; iter < 20; iter++) {
        for (int i = 0; i < n; i++) {
            w[i] = 0.0 + 0.0*I;
            for (int j = 0; j < n; j++) w[i] += jo->data[i*n + j] * v[j];
        }
        for (int i = 0; i < n; i++) {
            v[i] = 0.0 + 0.0*I;
            for (int j = 0; j < n; j++) v[i] += conj(jo->data[j*n + i]) * w[j];
        }
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += lme_complex_abs2(v[i]);
        nrm = sqrt(nrm);
        if (nrm > 1e-15) { for (int i = 0; i < n; i++) v[i] /= nrm; }
    }
    for (int i = 0; i < n; i++) {
        w[i] = 0.0 + 0.0*I;
        for (int j = 0; j < n; j++) w[i] += jo->data[i*n + j] * v[j];
    }
    double sigma = 0.0;
    for (int i = 0; i < n; i++) sigma += lme_complex_abs2(w[i]);
    max_sv = sqrt(sigma);
    free(v); free(w);
    return max_sv;
}

double lme_jo_hilbert_schmidt_norm(const LMEJumpOperator* jo) {
    if (!jo) return 0.0;
    double s = 0.0;
    int n2 = jo->dimension * jo->dimension;
    for (int i = 0; i < n2; i++)
        s += lme_complex_abs2(jo->data[i]);
    return sqrt(s);
}

int lme_jo_singular_values(const LMEJumpOperator* jo, double* svals, int max_svals) {
    if (!jo || !svals || max_svals < 1) return 0;
    if (jo->dimension == 1) {
        svals[0] = lme_complex_abs(jo->data[0]);
        return 1;
    }
    if (jo->dimension == 2 && max_svals >= 2) {
        double a = lme_complex_abs2(jo->data[0]), b = lme_complex_abs2(jo->data[1]);
        double c = lme_complex_abs2(jo->data[2]), d = lme_complex_abs2(jo->data[3]);
        double tr = a + b + c + d;
        double det = a*d + b*c - 2.0 * sqrt(a*d*b*c);
        double disc = sqrt(fabs(tr*tr - 4.0*det));
        svals[0] = sqrt(fabs((tr + disc) / 2.0));
        svals[1] = sqrt(fabs((tr - disc) / 2.0));
        return 2;
    }
    svals[0] = lme_jo_operator_norm(jo);
    return 1;
}

/* ===================================================================
 * Dissipator -- Superoperator Construction
 * =================================================================== */
LMEDissipator* lme_dissipator_create(LMEJumpOperator* jo) {
    LMEDissipator* diss = (LMEDissipator*)lme_a(sizeof(LMEDissipator));
    diss->jump_op = jo;
    diss->dimension = jo->dimension;
    diss->liouville_dim = jo->dimension * jo->dimension;
    diss->matrix = (double _Complex*)lme_a(
        (size_t)diss->liouville_dim * diss->liouville_dim * sizeof(double _Complex));
    diss->liouville_matrix_computed = false;
    return diss;
}
void lme_dissipator_free(LMEDissipator* diss) {
    if (!diss) return;
    free(diss->matrix);
    free(diss);
}

/* Build Liouville matrix for dissipator: D = L⊗L* - 1/2(L^dag L⊗I + I⊗(L^dag L)^T) */
void lme_dissipator_build_liouville_matrix(LMEDissipator* diss) {
    if (!diss || !diss->jump_op) return;
    int n = diss->dimension, N = diss->liouville_dim;
    LMEJumpOperator* L = diss->jump_op;
    if (!L->ldl_computed) lme_jo_compute_ldl(L);
    for (int i = 0; i < N*N; i++) diss->matrix[i] = 0.0 + 0.0*I;
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            for (int c = 0; c < n; c++)
                for (int d = 0; d < n; d++) {
                    int row = a + b*n, col = c + d*n;
                    LMEComplex term = L->data[a*n + c] * conj(L->data[b*n + d]);
                    double delta_bd = (b == d) ? 1.0 : 0.0;
                    double delta_ac = (a == c) ? 1.0 : 0.0;
                    LMEComplex anti = 0.5 * (L->ldl_adj[a*n + c] * delta_bd
                                            + delta_ac * L->ldl_adj[d*n + b]);
                    diss->matrix[row*N + col] += L->rate * (term - anti);
                }
    diss->liouville_matrix_computed = true;
}

/* Apply dissipator in matrix form: rho_out = D[L](rho_in) */
void lme_dissipator_apply(const LMEDissipator* diss,
                           const LMEDensityMatrix* rho_in, LMEDensityMatrix* rho_out) {
    if (!diss || !rho_in || !rho_out) return;
    int n = diss->dimension;
    LMEJumpOperator* L = diss->jump_op;
    if (!L->ldl_computed) lme_jo_compute_ldl(L);
    /* rho_out = gamma*(L*rho_in*L^dag - 0.5*(L^dag*L*rho_in + rho_in*L^dag*L)) */
    double _Complex* Lrho = (double _Complex*)lme_a((size_t)n*n*sizeof(double _Complex));
    double _Complex* ldl_rho = (double _Complex*)lme_a((size_t)n*n*sizeof(double _Complex));
    double _Complex* rho_ldl = (double _Complex*)lme_a((size_t)n*n*sizeof(double _Complex));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex s1=0+0*I, s2=0+0*I, s3=0+0*I;
            for (int k = 0; k < n; k++) {
                s1 += L->data[i*n+k] * rho_in->data[k*n+j];
                s2 += L->ldl_adj[i*n+k] * rho_in->data[k*n+j];
                s3 += rho_in->data[i*n+k] * L->ldl_adj[k*n+j];
            }
            Lrho[i*n+j] = s1;
            ldl_rho[i*n+j] = s2;
            rho_ldl[i*n+j] = s3;
        }
    double gamma = L->rate;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            LMEComplex LrhoLd = 0+0*I;
            for (int k = 0; k < n; k++)
                LrhoLd += Lrho[i*n+k] * conj(L->data[j*n+k]);
            rho_out->data[i*n+j] = gamma * (LrhoLd - 0.5*(ldl_rho[i*n+j] + rho_ldl[i*n+j]));
        }
    free(Lrho); free(ldl_rho); free(rho_ldl);
    rho_out->properties_computed = false;
}

void lme_dissipator_apply_vec(const LMEDissipator* diss,
                                const LMEVectorizedDM* vec_in, LMEVectorizedDM* vec_out) {
    if (!diss || !vec_in || !vec_out || !diss->liouville_matrix_computed) return;
    int N = diss->liouville_dim;
    for (int i = 0; i < N; i++) {
        vec_out->data[i] = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++)
            vec_out->data[i] += diss->matrix[i*N + j] * vec_in->data[j];
    }
}

/* ===================================================================
 * Liouvillian -- Full Generator
 * =================================================================== */
LMELiouvillian* lme_liouvillian_create(int hilbert_dim) {
    LMELiouvillian* L = (LMELiouvillian*)lme_a(sizeof(LMELiouvillian));
    L->dim_liouville = hilbert_dim * hilbert_dim;
    L->dim_hilbert = hilbert_dim;
    L->data = (double _Complex*)lme_a(
        (size_t)L->dim_liouville * L->dim_liouville * sizeof(double _Complex));
    L->hamiltonian = NULL;
    L->jump_ops = NULL;
    L->num_jump_ops = 0;
    L->matrix_assembled = false;
    return L;
}

void lme_liouvillian_free(LMELiouvillian* L) {
    if (!L) return;
    free(L->data);
    if (L->jump_ops) free(L->jump_ops);
    free(L);
}

void lme_liouvillian_set_hamiltonian(LMELiouvillian* L, LMEHermitianOp* H) {
    if (!L || !H) return;
    L->hamiltonian = H;
    L->matrix_assembled = false;
}

void lme_liouvillian_add_jump_operator(LMELiouvillian* L, LMEJumpOperator* jo) {
    if (!L || !jo) return;
    int idx = L->num_jump_ops;
    L->jump_ops = (LMEJumpOperator**)realloc(L->jump_ops,
        (size_t)(idx + 1) * sizeof(LMEJumpOperator*));
    L->jump_ops[idx] = jo;
    L->num_jump_ops++;
    L->matrix_assembled = false;
}

/* Assemble full Liouvillian: L = -i(H⊗I - I⊗H^T) + sum_k D[L_k] */
void lme_liouvillian_assemble(LMELiouvillian* L) {
    if (!L) return;
    int n = L->dim_hilbert, N = L->dim_liouville;
    for (int i = 0; i < N*N; i++) L->data[i] = 0.0 + 0.0*I;

    /* Coherent part: -i(H⊗I - I⊗H^T) */
    if (L->hamiltonian) {
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
                for (int c = 0; c < n; c++)
                    for (int d = 0; d < n; d++) {
                        int row = a + b*n, col = c + d*n;
                        LMEComplex H_ac = L->hamiltonian->data[a*n + c];
                        LMEComplex H_db = L->hamiltonian->data[d*n + b];
                        double delta_bd = (b == d) ? 1.0 : 0.0;
                        double delta_ac = (a == c) ? 1.0 : 0.0;
                        LMEComplex term = H_ac * delta_bd - delta_ac * H_db;
                        L->data[row*N + col] += -LME_I * term;
                    }
    }

    /* Dissipative part */
    for (int k = 0; k < L->num_jump_ops; k++) {
        LMEJumpOperator* Lk = L->jump_ops[k];
        if (!Lk->ldl_computed) lme_jo_compute_ldl(Lk);
        double gamma = Lk->rate;
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
                for (int c = 0; c < n; c++)
                    for (int d = 0; d < n; d++) {
                        int row = a + b*n, col = c + d*n;
                        LMEComplex term = Lk->data[a*n + c] * conj(Lk->data[b*n + d]);
                        double delta_bd = (b == d) ? 1.0 : 0.0;
                        double delta_ac = (a == c) ? 1.0 : 0.0;
                        LMEComplex anti = 0.5 * (Lk->ldl_adj[a*n + c] * delta_bd
                                                 + delta_ac * Lk->ldl_adj[d*n + b]);
                        L->data[row*N + col] += gamma * (term - anti);
                    }
    }
    L->matrix_assembled = true;
}

bool lme_liouvillian_is_cptp(const LMELiouvillian* L) {
    if (!L || !L->matrix_assembled) return false;
    /* Check that trace of output is 0 for any input:
       Tr(L[rho]) = 0 for all rho. This is equivalent to sum over rows
       corresponding to diagonal elements being 0. */
    int n = L->dim_hilbert, N = L->dim_liouville;
    for (int c = 0; c < n; c++)
        for (int d = 0; d < n; d++) {
            LMEComplex sum = 0.0 + 0.0*I;
            for (int a = 0; a < n; a++) {
                int row = a + a*n;
                sum += L->data[row*N + (c + d*n)];
            }
            if (lme_complex_abs(sum) > 1e-10) return false;
        }
    return true;
}

void lme_liouvillian_apply_vec(const LMELiouvillian* L,
                                 const LMEVectorizedDM* vec_in, LMEVectorizedDM* vec_out) {
    if (!L || !vec_in || !vec_out || !L->matrix_assembled) return;
    int N = L->dim_liouville;
    for (int i = 0; i < N; i++) {
        vec_out->data[i] = 0.0 + 0.0*I;
        for (int j = 0; j < N; j++)
            vec_out->data[i] += L->data[i*N + j] * vec_in->data[j];
    }
}

void lme_liouvillian_apply(const LMELiouvillian* L,
                             const LMEDensityMatrix* rho_in, LMEDensityMatrix* rho_out) {
    /* Apply in matrix form: coherent + dissipative parts directly */
    if (!L || !rho_in || !rho_out) return;
    int n = L->dim_hilbert, n2 = n*n;
    /* Start with zero */
    for (int i = 0; i < n2; i++) rho_out->data[i] = 0.0 + 0.0*I;
    /* Coherent part: -i[H, rho] */
    if (L->hamiltonian) {
        LMEDensityMatrix* comm = lme_dm_create(n);
        lme_dm_commutator(comm, L->hamiltonian, rho_in);
        for (int i = 0; i < n2; i++)
            rho_out->data[i] += -LME_I * comm->data[i];
        lme_dm_free(comm);
    }
    /* Dissipative part */
    for (int k = 0; k < L->num_jump_ops; k++) {
        LMEJumpOperator* Lk = L->jump_ops[k];
        LMEDensityMatrix* diss_out = lme_dm_create(n);
        LMEDissipator diss = { .jump_op = Lk, .dimension = n, .liouville_dim = n2,
                               .matrix = NULL, .liouville_matrix_computed = false };
        lme_dissipator_apply(&diss, rho_in, diss_out);
        for (int i = 0; i < n2; i++)
            rho_out->data[i] += diss_out->data[i];
        lme_dm_free(diss_out);
    }
    rho_out->properties_computed = false;
}

/* Kronecker product: C = A ⊗ B */
void lme_kron(const double _Complex* A, int ma, int na,
               const double _Complex* B, int mb, int nb, double _Complex* C) {
    for (int i = 0; i < ma; i++)
        for (int j = 0; j < na; j++)
            for (int k = 0; k < mb; k++)
                for (int l = 0; l < nb; l++)
                    C[(i*mb + k)*(na*nb) + (j*nb + l)] = A[i*na + j] * B[k*nb + l];
}

LMEComplex lme_trace_product(const double _Complex* A, const double _Complex* B, int n) {
    LMEComplex tr = 0.0 + 0.0*I;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            tr += A[i*n + j] * B[j*n + i];
    return tr;
}

/* ===================================================================
 * Standard Dissipator Sets
 * =================================================================== */
LMEStandardDissipators* lme_std_create_dephasing(int N, double gamma) {
    LMEStandardDissipators* sd = (LMEStandardDissipators*)lme_a(sizeof(LMEStandardDissipators));
    sd->num_ops = N;
    sd->jump_ops = (LMEJumpOperator**)lme_a((size_t)N * sizeof(LMEJumpOperator*));
    for (int k = 0; k < N; k++) {
        char lbl[32]; snprintf(lbl, 32, "Pi_%d", k);
        sd->jump_ops[k] = lme_jo_create_projector(N, k, gamma, lbl);
    }
    return sd;
}

LMEStandardDissipators* lme_std_create_amplitude_damping(int N, double gamma) {
    LMEStandardDissipators* sd = (LMEStandardDissipators*)lme_a(sizeof(LMEStandardDissipators));
    sd->num_ops = N - 1;
    sd->jump_ops = (LMEJumpOperator**)lme_a((size_t)(N-1) * sizeof(LMEJumpOperator*));
    for (int k = 1; k < N; k++) {
        char lbl[32]; snprintf(lbl, 32, "L_%d->%d", k, k-1);
        sd->jump_ops[k-1] = lme_jo_create_lowering(N, k, k-1, gamma, lbl);
    }
    return sd;
}

LMEStandardDissipators* lme_std_create_thermal(int N, double gamma_down, double gamma_up,
                                                  double temperature, double level_spacing) {
    LMEStandardDissipators* sd = (LMEStandardDissipators*)lme_a(sizeof(LMEStandardDissipators));
    sd->num_ops = 2 * (N - 1);
    sd->jump_ops = (LMEJumpOperator**)lme_a((size_t)sd->num_ops * sizeof(LMEJumpOperator*));
    for (int k = 1; k < N; k++) {
        double beta = 1.0 / (LME_K_B * temperature);
        double E_diff = level_spacing;
        double n_th = 1.0 / (exp(beta * E_diff) - 1.0);
        double g_down = gamma_down * (n_th + 1.0);
        double g_up = gamma_up * n_th;
        char lbl_d[32], lbl_u[32];
        snprintf(lbl_d, 32, "L_down_%d->%d", k, k-1);
        snprintf(lbl_u, 32, "L_up_%d->%d", k-1, k);
        sd->jump_ops[2*(k-1)]   = lme_jo_create_lowering(N, k, k-1, g_down, lbl_d);
        sd->jump_ops[2*(k-1)+1] = lme_jo_create_raising(N, k-1, k, g_up, lbl_u);
    }
    return sd;
}

LMEStandardDissipators* lme_std_create_depolarizing(int N, double gamma) {
    LMEStandardDissipators* sd = (LMEStandardDissipators*)lme_a(sizeof(LMEStandardDissipators));
    sd->num_ops = N * N - 1;
    sd->jump_ops = (LMEJumpOperator**)lme_a((size_t)sd->num_ops * sizeof(LMEJumpOperator*));
    int idx = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (i == j) continue;
            char lbl[32]; snprintf(lbl, 32, "U_%d%d", i, j);
            sd->jump_ops[idx] = lme_jo_create(N);
            sd->jump_ops[idx]->data[i*N + j] = 1.0 + 0.0*I;
            sd->jump_ops[idx]->rate = gamma / (double)(N*N - 1);
            snprintf(sd->jump_ops[idx]->label, 31, "%s", lbl);
            idx++;
        }
    }
    return sd;
}

void lme_std_free(LMEStandardDissipators* sd) {
    if (!sd) return;
    for (int i = 0; i < sd->num_ops; i++) lme_jo_free(sd->jump_ops[i]);
    free(sd->jump_ops);
    free(sd);
}

void lme_liouvillian_add_standard_set(LMELiouvillian* L,
                                        const LMEStandardDissipators* sd) {
    if (!L || !sd) return;
    for (int i = 0; i < sd->num_ops; i++)
        lme_liouvillian_add_jump_operator(L, sd->jump_ops[i]);
}

/* ===================================================================
 * Time-Dependent Jump Operators
 * =================================================================== */
LMETimeDependentJO* lme_tdjo_create(LMEJumpOperator* base,
                                      double (*fn)(double t, void* p),
                                      void* params, const char* desc) {
    LMETimeDependentJO* tdjo = (LMETimeDependentJO*)lme_a(sizeof(LMETimeDependentJO));
    tdjo->base_op = base;
    tdjo->amplitude_fn = fn;
    tdjo->params = params;
    if (desc) strncpy(tdjo->param_desc, desc, 63);
    return tdjo;
}
void lme_tdjo_free(LMETimeDependentJO* tdjo) { if (tdjo) free(tdjo); }
void lme_tdjo_evaluate(const LMETimeDependentJO* tdjo, double t, LMEJumpOperator* result) {
    if (!tdjo || !result) return;
    double amp = tdjo->amplitude_fn(t, tdjo->params);
    int n2 = tdjo->base_op->dimension * tdjo->base_op->dimension;
    for (int i = 0; i < n2; i++)
        result->data[i] = tdjo->base_op->data[i] * amp;
    result->rate = tdjo->base_op->rate * amp * amp;
}

double lme_amplitude_constant(double t, void* params) { (void)t; return *(double*)params; }
double lme_amplitude_gaussian(double t, void* params) {
    double* p = (double*)params;
    double mu = p[0], sigma = p[1], amp = p[2];
    return amp * exp(-(t-mu)*(t-mu)/(2.0*sigma*sigma));
}
double lme_amplitude_exponential_decay(double t, void* params) {
    double* p = (double*)params;
    return p[0] * exp(-p[1] * t);
}
double lme_amplitude_sinusoidal(double t, void* params) {
    double* p = (double*)params;
    return p[0] * sin(p[1] * t + p[2]);
}
double lme_amplitude_lorentzian(double t, void* params) {
    double* p = (double*)params;
    return p[0] / (1.0 + ((t-p[1])*(t-p[1]))/(p[2]*p[2]));
}

/* ===================================================================
 * TCL (Time-Convolutionless) Generator
 * =================================================================== */
LMETCLGenerator* lme_tcl_create(int max_ops) {
    LMETCLGenerator* tcl = (LMETCLGenerator*)lme_a(sizeof(LMETCLGenerator));
    tcl->jump_ops = (LMEJumpOperator**)lme_a((size_t)max_ops * sizeof(LMEJumpOperator*));
    tcl->rates = (double*)lme_a((size_t)max_ops * sizeof(double));
    for (int i = 0; i < max_ops && i < 16; i++)
        tcl->rate_fns[i] = NULL;
    tcl->num_ops = 0;
    return tcl;
}
void lme_tcl_free(LMETCLGenerator* tcl) {
    if (!tcl) return;
    free(tcl->jump_ops); free(tcl->rates); free(tcl);
}
void lme_tcl_set_rate_function(LMETCLGenerator* tcl, int idx,
                                 double (*fn)(double t, void* p), void* p) {
    if (!tcl || idx < 0 || idx >= 16) return;
    tcl->rate_fns[idx] = fn;
    tcl->rate_params[idx] = p;
}
void lme_tcl_evaluate_rates(LMETCLGenerator* tcl, double t) {
    if (!tcl) return;
    for (int i = 0; i < tcl->num_ops && i < 16; i++)
        if (tcl->rate_fns[i])
            tcl->rates[i] = tcl->rate_fns[i](t, tcl->rate_params[i]);
}
void lme_tcl_apply_to_dm(const LMETCLGenerator* tcl,
                           const LMEDensityMatrix* rho_in, LMEDensityMatrix* rho_out,
                           const LMEHermitianOp* H) {
    if (!tcl || !rho_in || !rho_out) return;
    int n = rho_in->dimension, n2 = n*n;
    for (int i = 0; i < n2; i++) rho_out->data[i] = 0.0 + 0.0*I;
    if (H) {
        LMEDensityMatrix* comm = lme_dm_create(n);
        lme_dm_commutator(comm, H, rho_in);
        for (int i = 0; i < n2; i++) rho_out->data[i] += -LME_I * comm->data[i];
        lme_dm_free(comm);
    }
    for (int k = 0; k < tcl->num_ops; k++) {
        LMEJumpOperator* Lk = tcl->jump_ops[k];
        double gk = tcl->rates[k];
        Lk->rate = gk;
        LMEDensityMatrix* diss_out = lme_dm_create(n);
        LMEDissipator diss = { .jump_op = Lk, .dimension = n, .liouville_dim = n2,
                               .matrix = NULL, .liouville_matrix_computed = false };
        lme_dissipator_apply(&diss, rho_in, diss_out);
        for (int i = 0; i < n2; i++) rho_out->data[i] += diss_out->data[i];
        lme_dm_free(diss_out);
    }
}
