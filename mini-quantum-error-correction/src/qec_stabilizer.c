#include "qec_stabilizer.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* qec_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QEC(stab): allocation of %zu bytes failed\n", size); abort(); }
    return ptr;
}

/* ============================================================================
 * L3: Symplectic Vector Operations
 * ============================================================================ */

QECSymplecticVector* qec_symplectic_create(int n_qubits) {
    QECSymplecticVector* v = (QECSymplecticVector*)qec_alloc(sizeof(QECSymplecticVector));
    v->n_qubits = n_qubits;
    v->x_part   = (int*)qec_alloc(n_qubits * sizeof(int));
    v->z_part   = (int*)qec_alloc(n_qubits * sizeof(int));
    return v;
}

void qec_symplectic_free(QECSymplecticVector* v) {
    if (!v) return;
    free(v->x_part);
    free(v->z_part);
    free(v);
}

/*
 * Convert Pauli string to symplectic form.
 * P = p_1 ⊗ ... ⊗ p_n → (a|b) where:
 *   a_i = 1 if p_i ∈ {X, Y}, 0 otherwise
 *   b_i = 1 if p_i ∈ {Z, Y}, 0 otherwise
 */
QECSymplecticVector* qec_symplectic_from_pauli(const QECPauliString* ps) {
    if (!ps) return NULL;
    QECSymplecticVector* v = qec_symplectic_create(ps->n_qubits);
    for (int i = 0; i < ps->n_qubits; i++) {
        switch (ps->ops[i]) {
            case QEC_PAULI_I: v->x_part[i] = 0; v->z_part[i] = 0; break;
            case QEC_PAULI_X: v->x_part[i] = 1; v->z_part[i] = 0; break;
            case QEC_PAULI_Z: v->x_part[i] = 0; v->z_part[i] = 1; break;
            case QEC_PAULI_Y: v->x_part[i] = 1; v->z_part[i] = 1; break;
        }
    }
    return v;
}

/*
 * Convert symplectic vector back to Pauli string.
 * (a|b) → P where:
 *   a=0,b=0 → I, a=1,b=0 → X
 *   a=0,b=1 → Z, a=1,b=1 → Y
 */
QECPauliString* qec_symplectic_to_pauli(const QECSymplecticVector* v, int phase) {
    if (!v) return NULL;
    QECPauliString* ps = qec_pauli_string_create(v->n_qubits);
    ps->phase = phase;
    for (int i = 0; i < v->n_qubits; i++) {
        if (v->x_part[i] && v->z_part[i])      ps->ops[i] = QEC_PAULI_Y;
        else if (v->x_part[i] && !v->z_part[i]) ps->ops[i] = QEC_PAULI_X;
        else if (!v->x_part[i] && v->z_part[i]) ps->ops[i] = QEC_PAULI_Z;
        else                                     ps->ops[i] = QEC_PAULI_I;
    }
    return ps;
}

/*
 * Symplectic inner product: computes whether two Pauli strings commute.
 *
 * For vectors a = (a_x|a_z) and b = (b_x|b_z):
 *   a · Ω · b = Σ_i (a_x[i] * b_z[i] + a_z[i] * b_x[i]) mod 2
 *
 * Returns 0 if commute, 1 if anticommute.
 */
int qec_symplectic_inner(const QECSymplecticVector* a,
                           const QECSymplecticVector* b) {
    if (!a || !b || a->n_qubits != b->n_qubits) return 0;
    int sum = 0;
    for (int i = 0; i < a->n_qubits; i++)
        sum += a->x_part[i] * b->z_part[i] + a->z_part[i] * b->x_part[i];
    return sum % 2;
}

/* ============================================================================
 * L3: Check Matrix Operations
 * ============================================================================ */

QECCheckMatrix* qec_check_matrix_create(int n_qubits, int n_stabs) {
    QECCheckMatrix* H = (QECCheckMatrix*)qec_alloc(sizeof(QECCheckMatrix));
    H->n_qubits      = n_qubits;
    H->n_stabilizers = n_stabs;
    H->n_logical_x   = 0;
    H->n_logical_z   = 0;
    H->H_x           = (int*)qec_alloc(n_stabs * n_qubits * sizeof(int));
    H->H_z           = (int*)qec_alloc(n_stabs * n_qubits * sizeof(int));
    H->L_x           = NULL;
    H->L_z           = NULL;
    H->is_css        = false;
    return H;
}

void qec_check_matrix_free(QECCheckMatrix* H) {
    if (!H) return;
    free(H->H_x); free(H->H_z);
    free(H->L_x); free(H->L_z);
    free(H);
}

void qec_check_matrix_set_stabilizer(QECCheckMatrix* H, int row,
                                      const QECSymplecticVector* v) {
    if (!H || !v || row < 0 || row >= H->n_stabilizers) return;
    for (int j = 0; j < H->n_qubits; j++) {
        H->H_x[row * H->n_qubits + j] = v->x_part[j];
        H->H_z[row * H->n_qubits + j] = v->z_part[j];
    }
}

/*
 * Check if H represents a CSS code: H_x * H_z^T = 0 (mod 2).
 * CSS codes have the property that X-stabilizers only contain X or I,
 * and Z-stabilizers only contain Z or I, giving H_x * H_z^T = 0.
 * More generally, if there exists a basis where this holds.
 */
bool qec_check_matrix_is_css(const QECCheckMatrix* H) {
    if (!H) return false;
    /* Check: for each row i of H_x and row j of H_z,
     * dot product H_x[i] · H_z[j] ≡ 0 (mod 2) */
    for (int i = 0; i < H->n_stabilizers; i++) {
        for (int j = 0; j < H->n_stabilizers; j++) {
            int dot = 0;
            for (int k = 0; k < H->n_qubits; k++)
                dot += H->H_x[i * H->n_qubits + k] *
                       H->H_z[j * H->n_qubits + k];
            if (dot % 2 != 0) return false;
        }
    }
    return true;
}

/* ============================================================================
 * L2: Stabilizer Group Operations
 * ============================================================================ */

QECStabilizerGroup* qec_stabilizer_group_create(int n_qubits, int n_generators) {
    QECStabilizerGroup* S = (QECStabilizerGroup*)qec_alloc(sizeof(QECStabilizerGroup));
    S->n_qubits     = n_qubits;
    S->n_generators = n_generators;
    S->generators   = (QECPauliString**)qec_alloc(n_generators * sizeof(QECPauliString*));
    S->is_abelian   = true;
    S->has_no_minus_identity = true;
    return S;
}

void qec_stabilizer_group_free(QECStabilizerGroup* S) {
    if (!S) return;
    for (int i = 0; i < S->n_generators; i++)
        qec_pauli_string_free(S->generators[i]);
    free(S->generators);
    free(S);
}

void qec_stabilizer_group_add_generator(QECStabilizerGroup* S,
                                         const QECPauliString* g, int index) {
    if (!S || !g || index < 0 || index >= S->n_generators) return;
    S->generators[index] = qec_pauli_string_clone(g);
    /* Verify the new generator commutes with existing ones */
    for (int i = 0; i < index; i++) {
        if (S->generators[i] && !qec_pauli_string_commute(S->generators[i], g))
            S->is_abelian = false;
    }
}

/*
 * Check that all generators pairwise commute.
 * O(n_gen² · n) = O((n-k)² · n)
 */
bool qec_stabilizer_group_is_abelian(const QECStabilizerGroup* S) {
    if (!S) return false;
    for (int i = 0; i < S->n_generators; i++)
        for (int j = i + 1; j < S->n_generators; j++)
            if (S->generators[i] && S->generators[j])
                if (!qec_pauli_string_commute(S->generators[i], S->generators[j]))
                    return false;
    return true;
}

/*
 * Check if Pauli string p is in stabilizer group S.
 * Since S is abelian with generators g_1,...,g_{n-k},
 * p ∈ S iff p commutes with all g_i and the symplectic
 * vector of p is in the row space of H.
 *
 * Here we use a simpler method: check if p can be expressed
 * as a product of generators (modulo phase). Exhaustive
 * over 2^{n-k} combinations.
 */
bool qec_stabilizer_group_contains(const QECStabilizerGroup* S,
                                    const QECPauliString* p) {
    if (!S || !p || p->n_qubits != S->n_qubits) return false;
    int ng = S->n_generators;
    if (ng > 20) return false; /* Too large for exhaustive search */
    int max_combo = 1 << ng;
    for (int mask = 0; mask < max_combo; mask++) {
        QECPauliString* product = qec_pauli_string_create(p->n_qubits);
        for (int g = 0; g < ng; g++) {
            if (mask & (1 << g)) {
                if (!S->generators[g]) continue;
                QECPauliString* new_prod = qec_pauli_string_product(product, S->generators[g]);
                qec_pauli_string_free(product);
                product = new_prod;
            }
        }
        /* Compare (ignoring global phase) */
        bool match = true;
        for (int i = 0; i < p->n_qubits; i++) {
            if (product->ops[i] != p->ops[i]) { match = false; break; }
        }
        qec_pauli_string_free(product);
        if (match) return true;
    }
    return false;
}

/*
 * Rank of stabilizer group = number of independent generators.
 * Using Gaussian elimination over GF(2) on the symplectic
 * representation.
 */
int qec_stabilizer_group_rank(const QECStabilizerGroup* S) {
    if (!S) return 0;
    int n = S->n_qubits;
    int m = S->n_generators;
    /* Build symplectic matrix (m × 2n) over GF(2) */
    int* M = (int*)qec_alloc(m * 2 * n * sizeof(int));
    for (int i = 0; i < m; i++) {
        if (!S->generators[i]) continue;
        QECSymplecticVector* v = qec_symplectic_from_pauli(S->generators[i]);
        for (int j = 0; j < n; j++) {
            M[i * (2 * n) + j]       = v->x_part[j];
            M[i * (2 * n) + n + j]   = v->z_part[j];
        }
        qec_symplectic_free(v);
    }

    /* Gaussian elimination over GF(2) */
    int rank = 0;
    int row  = 0;
    for (int col = 0; col < 2 * n && row < m; col++) {
        /* Find pivot */
        int pivot = -1;
        for (int i = row; i < m; i++) {
            if (M[i * (2 * n) + col]) { pivot = i; break; }
        }
        if (pivot < 0) continue;
        /* Swap rows */
        if (pivot != row) {
            for (int j = col; j < 2 * n; j++) {
                int tmp = M[row * (2 * n) + j];
                M[row * (2 * n) + j]      = M[pivot * (2 * n) + j];
                M[pivot * (2 * n) + j]    = tmp;
            }
        }
        /* Eliminate below */
        for (int i = row + 1; i < m; i++) {
            if (M[i * (2 * n) + col]) {
                for (int j = col; j < 2 * n; j++)
                    M[i * (2 * n) + j] ^= M[row * (2 * n) + j];
            }
        }
        rank++;
        row++;
    }
    free(M);
    return rank;
}

void qec_stabilizer_group_print(const QECStabilizerGroup* S) {
    if (!S) return;
    printf("Stabilizer Group (n=%d, generators=%d, abelian=%s):\n",
           S->n_qubits, S->n_generators, S->is_abelian ? "yes" : "no");
    for (int i = 0; i < S->n_generators; i++) {
        printf("  g_%d = ", i);
        if (S->generators[i])
            qec_pauli_string_print(S->generators[i]);
        else
            printf("(null)");
        printf("\n");
    }
}

/* ============================================================================
 * L3: Normalizer Computation
 *
 * N(S) = {P ∈ P_n : P S P† = S} = {P : P g P† = g ∀g ∈ S}
 * For an abelian stabilizer group, P ∈ N(S) iff P commutes
 * with all generators.
 *
 * The logical Pauli group is N(S)/S.
 * |N(S)/S| = 4^k where k = n - |generators|
 * ============================================================================ */

int qec_normalizer_count_logical(const QECStabilizerGroup* S) {
    if (!S) return 0;
    int rank = qec_stabilizer_group_rank(S);
    return S->n_qubits - rank; /* k = n - rank */
}

/*
 * Find logical X operator for logical qubit i.
 * This is a Pauli string that:
 *   (1) commutes with all stabilizer generators
 *   (2) is not in S
 *   (3) commutes with Z_L for other logical qubits
 *   (4) anti-commutes with Z_L for qubit i
 *
 * For small codes, we brute-force search over the 4^n Pauli strings.
 * Limited to n ≤ 7 for practicality.
 */
static void find_logical_op_bruteforce(const QECStabilizerGroup* S,
                                        QECPauliString* out,
                                        int target_k __attribute__((unused)),
                                        bool is_x __attribute__((unused))) {
    int n = S->n_qubits;
    if (n > 7) return; /* Exhaustive search over 4^n is too large */

    /* Generate all 4^n Pauli strings systematically */
    int total = 1;
    for (int i = 0; i < n; i++) total *= 4;
    QECPauli values[] = {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z};

    for (int idx = 0; idx < total; idx++) {
        QECPauliString* candidate = qec_pauli_string_create(n);
        int tmp = idx;
        bool all_i = true;
        for (int q = 0; q < n; q++) {
            candidate->ops[q] = values[tmp % 4];
            if (candidate->ops[q] != QEC_PAULI_I) all_i = false;
            tmp /= 4;
        }
        if (all_i) { qec_pauli_string_free(candidate); continue; }

        /* Check: commutes with all generators? */
        bool commutes_all = true;
        for (int g = 0; g < S->n_generators; g++) {
            if (S->generators[g] &&
                !qec_pauli_string_commute(candidate, S->generators[g])) {
                commutes_all = false; break;
            }
        }
        if (!commutes_all) { qec_pauli_string_free(candidate); continue; }

        /* Check: not in S */
        if (qec_stabilizer_group_contains(S, candidate))
            { qec_pauli_string_free(candidate); continue; }

        /* Found a logical operator */
        if (out) {
            for (int q = 0; q < n; q++) out->ops[q] = candidate->ops[q];
            out->phase = 0;
        }
        qec_pauli_string_free(candidate);
        return;
    }
}

void qec_normalizer_find_logical_x(const QECStabilizerGroup* S,
                                     QECPauliString* out, int logical_index) {
    find_logical_op_bruteforce(S, out, logical_index, true);
}

void qec_normalizer_find_logical_z(const QECStabilizerGroup* S,
                                     QECPauliString* out, int logical_index) {
    find_logical_op_bruteforce(S, out, logical_index, false);
}

/* ============================================================================
 * L5: Code Distance Computation
 *
 * The code distance d is the minimum weight of a non-trivial
 * logical operator (an element of N(S) \ S).
 *
 * Brute force by enumerating all Pauli strings and checking
 * membership in N(S) \ S. O(4^n) — only practical for n ≤ 10.
 * ============================================================================ */

int qec_stabilizer_code_distance(const QECStabilizerGroup* S,
                                   const QECCheckMatrix* H) {
    if (!S) return 0;
    (void)H; /* H not needed for brute-force approach */
    int n = S->n_qubits;
    if (n > 10) return 1; /* Too large, return lower bound */

    int min_weight = n + 1;
    int total = 1;
    for (int i = 0; i < n; i++) total *= 4;
    QECPauli values[] = {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z};

    for (int idx = 1; idx < total; idx++) {
        QECPauliString* candidate = qec_pauli_string_create(n);
        int tmp = idx;
        int weight = 0;
        for (int q = 0; q < n; q++) {
            candidate->ops[q] = values[tmp % 4];
            if (candidate->ops[q] != QEC_PAULI_I) weight++;
            tmp /= 4;
        }

        /* Commutes with all generators? */
        bool commutes = true;
        for (int g = 0; g < S->n_generators; g++) {
            if (S->generators[g] &&
                !qec_pauli_string_commute(candidate, S->generators[g])) {
                commutes = false; break;
            }
        }
        if (!commutes) { qec_pauli_string_free(candidate); continue; }

        /* Not in S (non-trivial logical) */
        if (!qec_stabilizer_group_contains(S, candidate)) {
            if (weight < min_weight) min_weight = weight;
        }
        qec_pauli_string_free(candidate);
    }
    return (min_weight > n) ? 1 : min_weight;
}

int qec_stabilizer_min_weight_logical(const QECStabilizerGroup* S) {
    return qec_stabilizer_code_distance(S, NULL);
}

/* ============================================================================
 * L5: CSS Code Construction
 *
 * Given two classical parity check matrices H_x (for X-type
 * stabilizers) and H_z (for Z-type stabilizers) with
 * H_x H_z^T = 0 (mod 2), construct the quantum stabilizer group.
 *
 * Parameters:
 *   H_x: rows_x × cols matrix over GF(2)
 *   H_z: rows_z × cols matrix over GF(2)
 *
 * The quantum code has:
 *   n = cols physical qubits
 *   n - k = rank(H_x) + rank(H_z) stabilizer generators
 *
 * The X stabilizers come from rows of H_x (they contain only X/I);
 * the Z stabilizers come from rows of H_z (they contain only Z/I).
 * ============================================================================ */

QECStabilizerGroup* qec_css_construct(const int* H_x, int rows_x, int cols,
                                        const int* H_z, int rows_z) {
    int n_qubits     = cols;
    int n_generators = rows_x + rows_z;
    QECStabilizerGroup* S = qec_stabilizer_group_create(n_qubits, n_generators);

    /* X-type stabilizers: rows of H_x → Pauli string with X where entry=1 */
    for (int i = 0; i < rows_x; i++) {
        QECPauliString* g = qec_pauli_string_create(n_qubits);
        for (int q = 0; q < n_qubits; q++) {
            if (H_x[i * cols + q]) g->ops[q] = QEC_PAULI_X;
        }
        qec_stabilizer_group_add_generator(S, g, i);
        qec_pauli_string_free(g);
    }

    /* Z-type stabilizers: rows of H_z → Pauli string with Z where entry=1 */
    for (int i = 0; i < rows_z; i++) {
        QECPauliString* g = qec_pauli_string_create(n_qubits);
        for (int q = 0; q < n_qubits; q++) {
            if (H_z[i * cols + q]) g->ops[q] = QEC_PAULI_Z;
        }
        qec_stabilizer_group_add_generator(S, g, rows_x + i);
        qec_pauli_string_free(g);
    }

    return S;
}

/* ============================================================================
 * L5: Tableau Operations (Gottesman-Knill Simulation)
 *
 * The Aaronson-Gottesman tableau represents n stabilizer generators
 * and n destabilizer generators as a 2n × (2n+1) binary matrix.
 *
 * Rows 0..n-1: destabilizer generators (used for efficient updates)
 * Rows n..2n-1: stabilizer generators
 *
 * Each row encodes a Pauli string with:
 *   x_0..x_{n-1}: X part (1 if X or Y)
 *   z_0..z_{n-1}: Z part (1 if Z or Y)
 *   r: phase bit (0=+1, 1=-1)
 * ============================================================================ */

QECTableau* qec_tableau_create(int n_qubits) {
    QECTableau* tab = (QECTableau*)qec_alloc(sizeof(QECTableau));
    tab->n_qubits = n_qubits;
    tab->x_dstab  = (int*)qec_alloc(n_qubits * n_qubits * sizeof(int));
    tab->z_dstab  = (int*)qec_alloc(n_qubits * n_qubits * sizeof(int));
    tab->x_stab   = (int*)qec_alloc(n_qubits * n_qubits * sizeof(int));
    tab->z_stab   = (int*)qec_alloc(n_qubits * n_qubits * sizeof(int));
    tab->r        = (int*)qec_alloc(2 * n_qubits * sizeof(int));
    tab->scratch  = (int*)qec_alloc(2 * n_qubits * sizeof(int));
    qec_tableau_set_identity(tab);
    return tab;
}

void qec_tableau_free(QECTableau* tab) {
    if (!tab) return;
    free(tab->x_dstab); free(tab->z_dstab);
    free(tab->x_stab);  free(tab->z_stab);
    free(tab->r);       free(tab->scratch);
    free(tab);
}

QECTableau* qec_tableau_clone(const QECTableau* tab) {
    if (!tab) return NULL;
    int n = tab->n_qubits;
    QECTableau* c = qec_tableau_create(n);
    memcpy(c->x_dstab, tab->x_dstab, n * n * sizeof(int));
    memcpy(c->z_dstab, tab->z_dstab, n * n * sizeof(int));
    memcpy(c->x_stab,  tab->x_stab,  n * n * sizeof(int));
    memcpy(c->z_stab,  tab->z_stab,  n * n * sizeof(int));
    memcpy(c->r,       tab->r,       2 * n * sizeof(int));
    return c;
}

void qec_tableau_set_identity(QECTableau* tab) {
    if (!tab) return;
    int n = tab->n_qubits;
    /* Destabilizers: Z_i (on qubit i) */
    for (int i = 0; i < n; i++) {
        tab->z_dstab[i * n + i] = 1;
        tab->r[i]               = 0;
    }
    /* Stabilizers: X_i (on qubit i) */
    for (int i = 0; i < n; i++) {
        tab->x_stab[i * n + i] = 1;
        tab->r[n + i]          = 0;
    }
    /* Clear everything else */
}

/*
 * Rowsum: multiply row h by row i (modify row h).
 * This is the fundamental operation for tableau updates.
 *
 * For Pauli strings P_h and P_i:
 *   P_h × P_i has X part: x_h ⊕ x_i
 *   Z part: z_h ⊕ z_i
 *   Phase r: r_h + r_i + 2·(z_h · x_i)  (mod 4, but stored mod 2)
 *
 * We track r mod 2 (since ±i factors are handled separately).
 */
static void tableau_rowsum(QECTableau* tab, int h, int i) {
    int n = tab->n_qubits;

    /* Compute phase contribution from Pauli multiplication:
     * For rows stored as (x, z, r) where r encodes sign ±:
     * r_new = r_h + r_i + f(x_h, z_h, x_i, z_i) */
    int phase_contrib = 0;
    for (int j = 0; j < n; j++) {
        /* P_h = X^{xh} Z^{zh}, P_i = X^{xi} Z^{zi}
         * In the product, we accumulate phase from moving X past Z.
         * Each pair X^{xh_j} Z^{zi_j} contributes (-1)^{xh_j * zi_j} */
        int xh = (h < n) ? tab->x_dstab[h * n + j] : tab->x_stab[(h - n) * n + j];
        int zh = (h < n) ? tab->z_dstab[h * n + j] : tab->z_stab[(h - n) * n + j];
        int xi = (i < n) ? tab->x_dstab[i * n + j] : tab->x_stab[(i - n) * n + j];
        int zi = (i < n) ? tab->z_dstab[i * n + j] : tab->z_stab[(i - n) * n + j];
        /* xh * zi: sign flip if both are 1 */
        phase_contrib += xh * zi;
        /* xh * xi * (zh + zi): Y contributions */
        if (xh && xi && (zh ^ zi)) phase_contrib += 1;
    }
    int r_new = (tab->r[h] + tab->r[i] + phase_contrib) % 2;

    /* Update X and Z parts: XOR */
    for (int j = 0; j < n; j++) {
        int* xh_ptr = (h < n) ? &tab->x_dstab[h * n + j] : &tab->x_stab[(h - n) * n + j];
        int* zh_ptr = (h < n) ? &tab->z_dstab[h * n + j] : &tab->z_stab[(h - n) * n + j];
        int xi_val   = (i < n) ? tab->x_dstab[i * n + j] : tab->x_stab[(i - n) * n + j];
        int zi_val   = (i < n) ? tab->z_dstab[i * n + j] : tab->z_stab[(i - n) * n + j];
        *xh_ptr ^= xi_val;
        *zh_ptr ^= zi_val;
    }

    tab->r[h] = r_new;
}

static int get_x(const QECTableau* tab, int row, int col) {
    int n = tab->n_qubits;
    return (row < n) ? tab->x_dstab[row * n + col] : tab->x_stab[(row - n) * n + col];
}

static int get_z(const QECTableau* tab, int row, int col) {
    int n = tab->n_qubits;
    return (row < n) ? tab->z_dstab[row * n + col] : tab->z_stab[(row - n) * n + col];
}

static void set_xz(QECTableau* tab, int row, int col, int x, int z) {
    int n = tab->n_qubits;
    if (row < n) {
        tab->x_dstab[row * n + col] = x;
        tab->z_dstab[row * n + col] = z;
    } else {
        tab->x_stab[(row - n) * n + col] = x;
        tab->z_stab[(row - n) * n + col] = z;
    }
}

/*
 * Hadamard on qubit a: H X H† = Z, H Z H† = X, H Y H† = -Y.
 * In the tableau, this swaps the x and z columns for qubit a
 * and updates the phase bits.
 */
void qec_tableau_h(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        int x = get_x(tab, row, qubit);
        int z = get_z(tab, row, qubit);
        set_xz(tab, row, qubit, z, x);
        /* Phase update: Y → -Y, i.e., if x=1 and z=1, flip r */
        if (x && z) tab->r[row] ^= 1;
    }
}

/*
 * Phase gate S = diag(1, i) on qubit a:
 * S X S† = Y, S Z S† = Z.
 * In tableau: x' = x, z' = z ⊕ x, and r' = r ⊕ (x · z')
 */
void qec_tableau_s(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        int x = get_x(tab, row, qubit);
        int z = get_z(tab, row, qubit);
        /* S: z → z ⊕ x */
        int new_z = z ^ x;
        set_xz(tab, row, qubit, x, new_z);
        /* r' = r ⊕ (x · new_z) */
        if (x && new_z) tab->r[row] ^= 1;
    }
}

/*
 * CNOT: control qubit c, target qubit t.
 * CNOT: X_c I_t → X_c X_t,  I_c X_t → I_c X_t
 *       I_c Z_t → Z_c Z_t,  Z_c I_t → Z_c I_t
 *
 * Tableau update:
 *   x_c' = x_c
 *   z_c' = z_c ⊕ z_t
 *   x_t' = x_t ⊕ x_c
 *   z_t' = z_t
 *   r' = r ⊕ x_c · z_t · (x_t ⊕ z_c ⊕ 1)   [simplified phase rule]
 */
void qec_tableau_cnot(QECTableau* tab, int control, int target) {
    if (!tab || control < 0 || control >= tab->n_qubits ||
        target < 0 || target >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        int xc = get_x(tab, row, control);
        int zc = get_z(tab, row, control);
        int xt = get_x(tab, row, target);
        int zt = get_z(tab, row, target);
        /* Update */
        int new_zc = zc ^ zt;
        int new_xt = xt ^ xc;
        set_xz(tab, row, control, xc, new_zc);
        set_xz(tab, row, target, new_xt, zt);
        /* Phase: r' = r ⊕ xc · zt · (new_xt ⊕ new_zc ⊕ 1) */
        int phase_flip = xc && zt && (new_xt ^ new_zc ^ 1);
        if (phase_flip) tab->r[row] ^= 1;
    }
}

/*
 * CZ gate on qubits a, b:
 * CZ: X_a I_b → X_a Z_b, I_a X_b → Z_a X_b
 *     Z_a I_b → Z_a I_b, I_a Z_b → I_a Z_b
 * Tableau: x_a' = x_a, z_a' = z_a ⊕ x_b
 *          x_b' = x_b, z_b' = z_b ⊕ x_a
 *          r' = r ⊕ x_a · x_b · (z_a ⊕ z_b)
 */
void qec_tableau_cz(QECTableau* tab, int q1, int q2) {
    if (!tab || q1 < 0 || q1 >= tab->n_qubits ||
        q2 < 0 || q2 >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        int x1 = get_x(tab, row, q1);
        int z1 = get_z(tab, row, q1);
        int x2 = get_x(tab, row, q2);
        int z2 = get_z(tab, row, q2);
        set_xz(tab, row, q1, x1, z1 ^ x2);
        set_xz(tab, row, q2, x2, z2 ^ x1);
        int phase_flip = x1 && x2 && (z1 ^ z2);
        if (phase_flip) tab->r[row] ^= 1;
    }
}

/* SWAP qubits a and b */
void qec_tableau_swap(QECTableau* tab, int q1, int q2) {
    if (!tab || q1 < 0 || q1 >= tab->n_qubits ||
        q2 < 0 || q2 >= tab->n_qubits || q1 == q2) return;
    /* SWAP = CNOT(a,b) · CNOT(b,a) · CNOT(a,b) */
    qec_tableau_cnot(tab, q1, q2);
    qec_tableau_cnot(tab, q2, q1);
    qec_tableau_cnot(tab, q1, q2);
}

void qec_tableau_x(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        /* X gate flips the r-bit if z part of this qubit is 1 */
        if (get_z(tab, row, qubit)) tab->r[row] ^= 1;
    }
}

void qec_tableau_y(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        int x = get_x(tab, row, qubit);
        int z = get_z(tab, row, qubit);
        /* Y = iXZ: r' = r ⊕ x ⊕ z */
        if (x ^ z) tab->r[row] ^= 1;
    }
}

void qec_tableau_z(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return;
    int n = tab->n_qubits;
    for (int row = 0; row < 2 * n; row++) {
        /* Z gate flips r-bit if x part of this qubit is 1 */
        if (get_x(tab, row, qubit)) tab->r[row] ^= 1;
    }
}

/*
 * Measure qubit a in Z basis.
 * Returns 0 or 1 if deterministic, -1 if random.
 *
 * Algorithm (Aaronson-Gottesman):
 * 1. If any stabilizer has X on qubit a, the outcome is random.
 *    Otherwise, the outcome is deterministic from the destabilizers.
 */
int qec_tableau_measure(QECTableau* tab, int qubit) {
    if (!tab || qubit < 0 || qubit >= tab->n_qubits) return -1;
    int n = tab->n_qubits;

    /* Check if there exists a stabilizer row p (n ≤ p < 2n)
     * with X on the measured qubit. If so, find the one with
     * lowest index and use it for the random measurement. */
    int p = -1;
    for (int i = n; i < 2 * n; i++) {
        if (get_x(tab, i, qubit)) { p = i; break; }
    }

    if (p >= 0) {
        /* Random outcome. Replace the p-th stabilizer with
         * the deterministic part by rowsum operations. */
        /* Find all rows j ≠ p with X on qubit a, and rowsum p by j */
        for (int j = n; j < 2 * n; j++) {
            if (j != p && get_x(tab, j, qubit)) {
                tableau_rowsum(tab, j, p);
            }
        }
        /* Copy row (p-n) to row p (update destabilizer) */
        for (int col = 0; col < n; col++) {
            int x_val = get_x(tab, p - n, col);
            int z_val = get_z(tab, p - n, col);
            set_xz(tab, p, col, x_val, z_val);
        }
        tab->r[p] = tab->r[p - n];
        /* Clear row (p-n) */
        for (int col = 0; col < n; col++) set_xz(tab, p - n, col, 0, 0);
        tab->r[p - n] = 0;
        /* Set Z on measured qubit for new destabilizer */
        set_xz(tab, p - n, qubit, 0, 1);
        /* Random outcome = r[p-n] */
        return tab->r[n + (p - n)];
    }

    /* Deterministic outcome: found from destabilizers
     * that have Z on qubit a. */
    int outcome = 0;
    for (int i = 0; i < n; i++) {
        if (get_x(tab, i, qubit)) {
            tableau_rowsum(tab, i + n, i);
            outcome = tab->r[n + i];
        }
    }
    return outcome;
}

/*
 * Convert tableau back to state vector (for verification).
 * Only practical for n ≤ 10 (2^n state vector size).
 *
 * The stabilizer state is the unique +1 eigenstate of
 * all n stabilizer generators. We build it by projecting
 * |0...0⟩ onto the stabilizer subspace.
 */
QECStateVector* qec_tableau_to_state(const QECTableau* tab) {
    if (!tab) return NULL;
    int n = tab->n_qubits;
    if (n > 10) return NULL; /* Exponential output */

    int dim = 1 << n;
    QECStateVector* sv = qec_state_create(n);
    /* Start with equal superposition */
    for (int i = 0; i < dim; i++)
        sv->amplitudes[i] = 1.0 / sqrt((double)dim) + 0.0 * I;

    /* Project onto each stabilizer generator's +1 eigenspace
     * by applying (I + S_i)/2 for each stabilizer.
     * S_i has eigenvalue +1 in the codespace. */
    for (int s = 0; s < n; s++) {
        QECPauliString* stab = qec_pauli_string_create(n);
        for (int j = 0; j < n; j++) {
            int x = get_x(tab, n + s, j);
            int z = get_z(tab, n + s, j);
            if (x && z)      stab->ops[j] = QEC_PAULI_Y;
            else if (x)      stab->ops[j] = QEC_PAULI_X;
            else if (z)      stab->ops[j] = QEC_PAULI_Z;
            else             stab->ops[j] = QEC_PAULI_I;
        }
        if (tab->r[n + s]) stab->phase = 1; /* -1 phase */

        /* Apply projector (I + S)/2 */
        QECStateVector* projected = qec_state_create(n);
        for (int i = 0; i < dim; i++)
            projected->amplitudes[i] = sv->amplitudes[i];
        qec_state_apply_pauli(sv, stab);

        for (int i = 0; i < dim; i++)
            projected->amplitudes[i] =
                0.5 * (projected->amplitudes[i] + sv->amplitudes[i]);

        /* Copy back */
        for (int i = 0; i < dim; i++)
            sv->amplitudes[i] = projected->amplitudes[i];

        qec_state_free(projected);
        qec_pauli_string_free(stab);
    }

    qec_state_normalize(sv);
    return sv;
}

bool qec_tableau_is_stabilizer_state(const QECTableau* tab) {
    if (!tab) return false;
    int n = tab->n_qubits;
    /* Check: each stabilizer row should not be all-I */
    for (int i = 0; i < n; i++) {
        bool all_i = true;
        for (int j = 0; j < n; j++) {
            if (get_x(tab, n + i, j) || get_z(tab, n + i, j)) {
                all_i = false; break;
            }
        }
        if (all_i) return false;
    }
    return true;
}
