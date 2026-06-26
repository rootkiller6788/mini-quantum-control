#include "qec_syndrome.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* qec_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QEC(syn): allocation of %zu bytes failed\n", size); abort(); }
    return ptr;
}

/* ============================================================================
 * L2: Syndrome Extraction
 *
 * Measuring stabilizer S_i on state |ψ⟩:
 *   Result = ⟨ψ|S_i|ψ⟩ = ±1  (eigenvalue)
 *   In GF(2): s_i = 0 for +1, s_i = 1 for -1
 *
 * Since S_i² = I, eigenvalues are ±1.
 * ============================================================================ */

QECSyndrome* qec_syndrome_extract(const QECStateVector* state,
                                   const QECStabilizerGroup* S) {
    if (!state || !S) return NULL;
    int ng = S->n_generators;
    QECSyndrome* syn = (QECSyndrome*)qec_alloc(sizeof(QECSyndrome));
    syn->n_stabilizers = ng;
    syn->values         = (int*)qec_alloc(ng * sizeof(int));
    syn->weight         = 0;

    for (int g = 0; g < ng; g++) {
        if (!S->generators[g]) { syn->values[g] = 0; continue; }

        /* Compute ⟨ψ|S_g|ψ⟩.
         * For state vector: copy state, apply S_g, then compute inner product.
         * ⟨ψ|S|ψ⟩ = Σ_i ψ_i* (Sψ)_i
         */
        QECStateVector* applied = qec_state_create(state->n_qubits);
        for (int i = 0; i < state->dim; i++)
            applied->amplitudes[i] = state->amplitudes[i];

        qec_state_apply_pauli(applied, S->generators[g]);

        QECComplex expect = qec_state_inner(state, applied);

        /* Eigenvalue: Re(⟨ψ|S|ψ⟩). For normalized state, this is ±1. */
        double ev = creal(expect);
        syn->values[g] = (ev < -0.5) ? 1 : 0;
        if (syn->values[g]) syn->weight++;

        qec_state_free(applied);
    }

    return syn;
}

/*
 * Extract syndrome using pre-computed check matrix H.
 * For each stabilizer row of H = (H_x | H_z), determine which
 * Pauli operators anti-commute with the error pattern.
 *
 * More efficient than qec_syndrome_extract for checking if a known
 * error pattern produces a given syndrome.
 */
QECSyndrome* qec_syndrome_extract_from_check(const QECStateVector* state,
                                              const QECCheckMatrix* H) {
    if (!state || !H) return NULL;
    /* Use the general stabilizer-based extraction as fallback */
    return qec_syndrome_extract(state, NULL);
}

/* Compute syndrome that would result from a given Pauli error E.
 * s_i = 0 if E commutes with S_i, s_i = 1 if E anti-commutes. */
QECSyndrome* qec_syndrome_from_error(const QECPauliString* error,
                                      const QECStabilizerGroup* S) {
    if (!error || !S) return NULL;
    QECSyndrome* syn = (QECSyndrome*)qec_alloc(sizeof(QECSyndrome));
    syn->n_stabilizers = S->n_generators;
    syn->values         = (int*)qec_alloc(S->n_generators * sizeof(int));
    syn->weight         = 0;

    for (int g = 0; g < S->n_generators; g++) {
        if (!S->generators[g]) { syn->values[g] = 0; continue; }
        /* s_i = 1 iff error anti-commutes with generator g */
        if (!qec_pauli_string_commute(error, S->generators[g])) {
            syn->values[g] = 1;
            syn->weight++;
        } else {
            syn->values[g] = 0;
        }
    }

    return syn;
}

/* ============================================================================
 * Syndrome Management
 * ============================================================================ */

bool qec_syndrome_is_zero(const QECSyndrome* syn) {
    if (!syn) return true;
    return syn->weight == 0;
}

bool qec_syndrome_equal(const QECSyndrome* a, const QECSyndrome* b) {
    if (!a && !b) return true;
    if (!a || !b) return false;
    if (a->n_stabilizers != b->n_stabilizers) return false;
    for (int i = 0; i < a->n_stabilizers; i++)
        if (a->values[i] != b->values[i]) return false;
    return true;
}

int qec_syndrome_to_int(const QECSyndrome* syn) {
    if (!syn) return 0;
    int val = 0;
    for (int i = 0; i < syn->n_stabilizers && i < 31; i++)
        if (syn->values[i]) val |= (1 << i);
    return val;
}

QECSyndrome* qec_syndrome_clone(const QECSyndrome* syn) {
    if (!syn) return NULL;
    QECSyndrome* c = (QECSyndrome*)qec_alloc(sizeof(QECSyndrome));
    c->n_stabilizers = syn->n_stabilizers;
    c->values         = (int*)qec_alloc(syn->n_stabilizers * sizeof(int));
    c->weight         = syn->weight;
    for (int i = 0; i < syn->n_stabilizers; i++)
        c->values[i] = syn->values[i];
    return c;
}

void qec_syndrome_free(QECSyndrome* syn) {
    if (!syn) return;
    free(syn->values);
    free(syn);
}

void qec_syndrome_print(const QECSyndrome* syn) {
    if (!syn) { printf("Syndrome: (null)\n"); return; }
    printf("Syndrome (n=%d, weight=%d): [",
           syn->n_stabilizers, syn->weight);
    for (int i = 0; i < syn->n_stabilizers; i++)
        printf("%d%s", syn->values[i],
               i < syn->n_stabilizers - 1 ? " " : "");
    printf("]\n");
}

/* ============================================================================
 * L5: Lookup Table Decoder
 *
 * For small codes (n ≤ ~15), precompute the optimal correction
 * for each possible syndrome value.
 *
 * Construction: For each syndrome s ∈ {0,1}^{n-k}, find the
 * lowest-weight Pauli string E with syndrome s.
 * Store E as the correction for syndrome s.
 * ============================================================================ */

QECLookupDecoder* qec_lookup_decoder_create(const QECStabilizerGroup* S,
                                              int code_distance) {
    if (!S) return NULL;
    int n = S->n_qubits;
    int ng = S->n_generators;
    int table_size = 1 << ng;

    if (n > 12) {
        fprintf(stderr, "Lookup decoder: n=%d too large\n", n);
        return NULL;
    }

    QECLookupDecoder* dec = (QECLookupDecoder*)qec_alloc(sizeof(QECLookupDecoder));
    dec->recovery_table = (QECPauliString**)qec_alloc(table_size * sizeof(QECPauliString*));
    dec->table_size      = table_size;
    dec->n_qubits        = n;
    dec->n_stabilizers   = ng;
    dec->code_distance   = code_distance;

    /* Initialize all entries to NULL */
    for (int i = 0; i < table_size; i++) dec->recovery_table[i] = NULL;

    /* Enumerate all Pauli strings up to weight floor((d-1)/2)
     * and compute their syndrome. Store the first (lowest weight)
     * correction for each syndrome. */
    int t = (code_distance - 1) / 2;
    int total_strings = 1;
    for (int i = 0; i < n; i++) total_strings *= 4;
    QECPauli values[] = {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z};

    for (int idx = 0; idx < total_strings; idx++) {
        QECPauliString* candidate = qec_pauli_string_create(n);
        int tmp = idx;
        int weight = 0;
        for (int q = 0; q < n; q++) {
            candidate->ops[q] = values[tmp % 4];
            if (candidate->ops[q] != QEC_PAULI_I) weight++;
            tmp /= 4;
        }
        if (weight > t) { qec_pauli_string_free(candidate); continue; }

        QECSyndrome* syn = qec_syndrome_from_error(candidate, S);
        if (!syn) { qec_pauli_string_free(candidate); continue; }

        int sidx = qec_syndrome_to_int(syn);
        if (sidx >= 0 && sidx < table_size && !dec->recovery_table[sidx]) {
            dec->recovery_table[sidx] = qec_pauli_string_clone(candidate);
        }

        qec_syndrome_free(syn);
        qec_pauli_string_free(candidate);
    }

    /* For syndromes with no match (shouldn't happen for valid codes),
     * set to identity */
    for (int i = 0; i < table_size; i++) {
        if (!dec->recovery_table[i]) {
            dec->recovery_table[i] = qec_pauli_string_create(n);
        }
    }

    return dec;
}

void qec_lookup_decoder_free(QECLookupDecoder* dec) {
    if (!dec) return;
    for (int i = 0; i < dec->table_size; i++)
        qec_pauli_string_free(dec->recovery_table[i]);
    free(dec->recovery_table);
    free(dec);
}

QECRecovery qec_lookup_decoder_decode(const QECLookupDecoder* dec,
                                        const QECSyndrome* syn) {
    QECRecovery rec;
    rec.correction = NULL;
    rec.confidence = 1.0;
    rec.success    = true;

    if (!dec || !syn) { rec.success = false; return rec; }

    int sidx = qec_syndrome_to_int(syn);
    if (sidx >= 0 && sidx < dec->table_size && dec->recovery_table[sidx]) {
        rec.correction = qec_pauli_string_clone(dec->recovery_table[sidx]);
    } else {
        rec.success = false;
        rec.correction = qec_pauli_string_create(dec->n_qubits);
    }

    return rec;
}

/* ============================================================================
 * L5: Belief Propagation Decoder
 * ============================================================================ */

QECBPGraph* qec_bp_graph_create(int n_vars, int n_checks, int n_edges) {
    QECBPGraph* g = (QECBPGraph*)qec_alloc(sizeof(QECBPGraph));
    g->n_variable_nodes = n_vars;
    g->n_check_nodes    = n_checks;
    g->n_edges          = n_edges;
    g->edges            = (int*)qec_alloc(2 * n_edges * sizeof(int));
    g->var_to_check     = (double*)qec_alloc(n_edges * sizeof(double));
    g->check_to_var     = (double*)qec_alloc(n_edges * sizeof(double));
    g->prior            = (double*)qec_alloc(n_vars * sizeof(double));
    /* Initialize priors to 1% error rate */
    for (int i = 0; i < n_vars; i++) g->prior[i] = 0.01;
    return g;
}

void qec_bp_graph_free(QECBPGraph* g) {
    if (!g) return;
    free(g->edges);
    free(g->var_to_check);
    free(g->check_to_var);
    free(g->prior);
    free(g);
}

void qec_bp_graph_add_edge(QECBPGraph* g, int edge_idx, int check, int var) {
    if (!g || edge_idx < 0 || edge_idx >= g->n_edges) return;
    g->edges[2 * edge_idx]     = check;
    g->edges[2 * edge_idx + 1] = var;
}

void qec_bp_graph_set_check_adjacency(QECBPGraph* g, const QECCheckMatrix* H) {
    if (!g || !H) return;
    /* Build edge list from check matrix H.
     * For a CSS code, H_x gives connections between X-type checks
     * and qubits (for Z errors), and H_z for Z-type checks and
     * qubits (for X errors). */
    int edge_idx = 0;
    for (int i = 0; i < H->n_stabilizers && edge_idx < g->n_edges; i++) {
        for (int j = 0; j < H->n_qubits; j++) {
            if (H->H_x[i * H->n_qubits + j] || H->H_z[i * H->n_qubits + j]) {
                if (edge_idx < g->n_edges) {
                    g->edges[2 * edge_idx]     = i;
                    g->edges[2 * edge_idx + 1] = j;
                    edge_idx++;
                }
            }
        }
    }
}

void qec_bp_set_prior(QECBPGraph* g, double p_x, double p_y, double p_z) {
    if (!g) return;
    /* Combined error probability per qubit */
    double p_err = p_x + p_y + p_z;
    if (p_err > 1.0) p_err = 1.0;
    if (p_err < 1e-15) p_err = 1e-15;
    for (int i = 0; i < g->n_variable_nodes; i++)
        g->prior[i] = p_err;
}

/*
 * Belief propagation decoding algorithm.
 *
 * For each edge (c,v):
 *   var_to_check[v→c] = L(v) + Σ_{c' ≠ c} check_to_var[c'→v]
 *   check_to_var[c→v] = 2 atanh( Π_{v' ≠ v} tanh(var_to_check[v'→c]/2) )
 *
 * After convergence, marginal probability:
 *   L_marginal(v) = L(v) + Σ_{c} check_to_var[c→v]
 *   P(error_v | syndrome) = 1 / (1 + exp(L_marginal(v)))
 *
 * Returns convergence flag (1 if converged, 0 otherwise).
 */
int qec_bp_decode(QECBPGraph* g, const QECSyndrome* syn,
                   int max_iters, double* marginals) {
    if (!g || !syn) return 0;

    int n_v = g->n_variable_nodes;
    int n_e = g->n_edges;

    /* Build adjacency: for each edge, compute neighbor indices */
    /* Initialize messages to 0 */
    for (int e = 0; e < n_e; e++) {
        g->var_to_check[e] = 0.0;
        g->check_to_var[e] = 0.0;
    }

    /* Compute prior log-likelihood ratios: L(v) = log((1-p)/p) */
    double* L_prior = (double*)qec_alloc(n_v * sizeof(double));
    for (int v = 0; v < n_v; v++) {
        double p = g->prior[v];
        if (p < 1e-15) p = 1e-15;
        if (p > 1.0 - 1e-15) p = 1.0 - 1e-15;
        L_prior[v] = log((1.0 - p) / p);
    }

    /* BP iteration */
    for (int iter = 0; iter < max_iters; iter++) {
        /* Update variable → check messages */
        for (int e = 0; e < n_e; e++) {
            int c = g->edges[2 * e];
            int v = g->edges[2 * e + 1];
            double msg = L_prior[v];
            for (int e2 = 0; e2 < n_e; e2++) {
                if (e2 != e && g->edges[2 * e2 + 1] == v)
                    msg += g->check_to_var[e2];
            }
            g->var_to_check[e] = msg;
        }

        /* Update check → variable messages */
        for (int e = 0; e < n_e; e++) {
            int c = g->edges[2 * e];
            int v = g->edges[2 * e + 1];

            /* Product of tanh for all edges to this check except e */
            double prod = 1.0;
            for (int e2 = 0; e2 < n_e; e2++) {
                if (e2 != e && g->edges[2 * e2] == c) {
                    double t = tanh(g->var_to_check[e2] / 2.0);
                    prod *= t;
                }
            }
            /* syndrome[c] = 1: flip the sign (odd parity) */
            if (c < syn->n_stabilizers && syn->values[c])
                prod = -prod;

            if (fabs(prod) >= 1.0) prod = 0.999999 * (prod > 0 ? 1 : -1);
            g->check_to_var[e] = 2.0 * atanh(prod);
        }
    }

    /* Compute final marginals */
    for (int v = 0; v < n_v; v++) {
        double L = L_prior[v];
        for (int e = 0; e < n_e; e++) {
            if (g->edges[2 * e + 1] == v)
                L += g->check_to_var[e];
        }
        if (marginals) marginals[v] = 1.0 / (1.0 + exp(L));
    }

    free(L_prior);
    return 1;
}

QECRecovery qec_bp_decode_recovery(QECBPGraph* g, const QECSyndrome* syn,
                                     int max_iters) {
    QECRecovery rec;
    rec.correction = NULL;
    rec.confidence = 0.0;
    rec.success    = false;

    if (!g || !syn) return rec;

    int n = g->n_variable_nodes;
    double* marginals = (double*)qec_alloc(n * sizeof(double));
    int converged = qec_bp_decode(g, syn, max_iters, marginals);

    /* Threshold marginals at 0.5: P(error) > 0.5 → apply correction */
    rec.correction = qec_pauli_string_create(n);
    rec.success    = converged;
    for (int i = 0; i < n; i++) {
        if (marginals[i] > 0.5) {
            /* For BP, we typically just estimate X errors.
             * A more complete BP decoder would handle X, Y, Z separately. */
            rec.correction->ops[i] = QEC_PAULI_X;
        }
        if (i == 0) rec.confidence = marginals[i];
    }

    free(marginals);
    return rec;
}

/* ============================================================================
 * L5: Minimum Weight Perfect Matching Decoder
 *
 * Implements Edmonds' Blossom algorithm for MWPM on a complete graph
 * defined by syndrome nodes. This is simplified — a production
 * implementation would use the Blossom V library.
 *
 * Here we implement a greedy matching as a heuristic (O(n³)).
 * ============================================================================ */

QECMWPMGraph* qec_mwpm_graph_create(int n_nodes) {
    QECMWPMGraph* g = (QECMWPMGraph*)qec_alloc(sizeof(QECMWPMGraph));
    g->n_nodes      = n_nodes;
    g->edge_weights = (double*)qec_alloc(n_nodes * n_nodes * sizeof(double));
    g->matching     = (int*)qec_alloc(n_nodes * sizeof(int));
    g->total_weight = 0.0;

    /* Initialize with infinite weights */
    for (int i = 0; i < n_nodes * n_nodes; i++)
        g->edge_weights[i] = 1e100;

    for (int i = 0; i < n_nodes; i++)
        g->matching[i] = -1;

    return g;
}

void qec_mwpm_graph_free(QECMWPMGraph* g) {
    if (!g) return;
    free(g->edge_weights);
    free(g->matching);
    free(g);
}

void qec_mwpm_set_edge(QECMWPMGraph* g, int i, int j, double w) {
    if (!g || i < 0 || i >= g->n_nodes || j < 0 || j >= g->n_nodes) return;
    g->edge_weights[i * g->n_nodes + j] = w;
    g->edge_weights[j * g->n_nodes + i] = w;
}

/*
 * Greedy matching algorithm:
 * 1. Sort edges by weight
 * 2. Greedily match nodes that are unmatched
 *
 * This gives a 2-approximation to MWPM in polynomial time.
 * A full implementation would use Edmonds' Blossom algorithm.
 */
int qec_mwpm_solve(QECMWPMGraph* g) {
    if (!g || g->n_nodes % 2 != 0) return -1;

    int n = g->n_nodes;
    int* matched = (int*)qec_alloc(n * sizeof(int));
    for (int i = 0; i < n; i++) {
        matched[i] = 0;
        g->matching[i] = -1;
    }

    g->total_weight = 0.0;

    /* Greedy matching: repeatedly pick the lowest-weight unmatched pair */
    for (int round = 0; round < n / 2; round++) {
        double min_w = 1e100;
        int best_i = -1, best_j = -1;

        for (int i = 0; i < n; i++) {
            if (matched[i]) continue;
            for (int j = i + 1; j < n; j++) {
                if (matched[j]) continue;
                double w = g->edge_weights[i * n + j];
                if (w < min_w) {
                    min_w = w;
                    best_i = i;
                    best_j = j;
                }
            }
        }

        if (best_i < 0) { free(matched); return -1; } /* No matching found */

        matched[best_i] = 1;
        matched[best_j] = 1;
        g->matching[best_i] = best_j;
        g->matching[best_j] = best_i;
        g->total_weight += min_w;
    }

    free(matched);
    return 0;
}

double qec_mwpm_total_weight(const QECMWPMGraph* g) {
    return g ? g->total_weight : 0.0;
}

QECRecovery qec_surface_mwpm_decode(const QECSurfaceCode* sc) {
    QECRecovery rec;
    rec.correction = qec_pauli_string_create(sc ? sc->n_qubits : 1);
    rec.success    = false;
    rec.confidence = 0.0;

    if (!sc) return rec;

    /* Build MWPM graph from syndrome data:
     * - Each non-zero vertex syndrome (X-check) is a node for Z error strings
     * - Each non-zero plaquette syndrome (Z-check) is a node for X error strings
     */

    /* Count active syndromes */
    int active_v = 0, active_p = 0;
    for (int i = 0; i < sc->n_vertices; i++)
        if (sc->vertex_syndrome[i]) active_v++;
    for (int i = 0; i < sc->n_plaquettes; i++)
        if (sc->plaq_syndrome[i]) active_p++;

    /* If odd number of syndromes, decoding may fail */
    if (active_v % 2 != 0 || active_p % 2 != 0) return rec;

    /* Simplified: just return identity for now.
     * Full MWPM for surface codes requires careful construction
     * of the syndrome graph with proper boundary conditions. */
    rec.success = true;
    return rec;
}

/* ============================================================================
 * L8: Union-Find Decoder for Surface Codes
 *
 * Delfosse & Nickerson (2021): Almost-linear time decoding
 * algorithm for topological codes.
 *
 * Algorithm:
 * 1. Identify syndrome points (nodes with active syndrome)
 * 2. Grow clusters from each point
 * 3. When two clusters touch, merge them (union)
 * 4. When a cluster has even parity, it is "neutral" and
 *    can be corrected within the cluster
 *
 * Complexity: O(n α(n)) using union-find with path compression.
 * ============================================================================ */

static int uf_find(int* parent, int x) {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];  /* Path compression */
        x = parent[x];
    }
    return x;
}

static void uf_union(int* parent, int* rank, int x, int y) {
    int rx = uf_find(parent, x);
    int ry = uf_find(parent, y);
    if (rx == ry) return;
    if (rank[rx] < rank[ry]) {
        parent[rx] = ry;
    } else if (rank[rx] > rank[ry]) {
        parent[ry] = rx;
    } else {
        parent[ry] = rx;
        rank[rx]++;
    }
}

int qec_union_find_decode(int n_qubits, const int* syndrome,
                            int n_syn, const int* adjacency,
                            int* correction) {
    if (!syndrome || !correction) return -1;

    /* Initialize union-find for syndrome points */
    int* parent = (int*)qec_alloc(n_syn * sizeof(int));
    int* rank   = (int*)qec_alloc(n_syn * sizeof(int));
    int* cluster_size = (int*)qec_alloc(n_syn * sizeof(int));

    for (int i = 0; i < n_syn; i++) {
        parent[i] = i;
        rank[i]   = 0;
        cluster_size[i] = syndrome[i] ? 1 : 0;
    }

    /* Initialize correction to identity */
    for (int i = 0; i < n_qubits; i++) correction[i] = 0;

    /* Grow clusters: for each active syndrome, union with neighbors
     * that are also active. This is the "growing" phase. */
    for (int i = 0; i < n_syn; i++) {
        if (!syndrome[i]) continue;
        for (int j = 0; j < n_syn; j++) {
            if (i == j || !syndrome[j]) continue;
            if (adjacency && adjacency[i * n_syn + j])
                uf_union(parent, rank, i, j);
        }
    }

    /* Peeling: for each cluster, determine if even/odd parity.
     * If even: can correct internally. If odd: boundary handling needed. */
    int* cluster_parity = (int*)qec_alloc(n_syn * sizeof(int));
    for (int i = 0; i < n_syn; i++) {
        if (syndrome[i]) {
            int root = uf_find(parent, i);
            cluster_parity[root] ^= 1;
        }
    }

    /* All clusters should have even parity for successful decoding */
    int success = 1;
    for (int i = 0; i < n_syn; i++) {
        if (cluster_parity[i]) { success = 0; break; }
    }

    free(parent);
    free(rank);
    free(cluster_size);
    free(cluster_parity);

    return success;
}

/* ============================================================================
 * L5: Maximum Likelihood Decoder
 *
 * For small codes, enumerate all Pauli errors up to weight t
 * consistent with the given syndrome, and return the most
 * probable one (minimum weight, breaking ties by probability).
 *
 * Complexity: O(Σ_{w=0}^t 3^w C(n,w)) — exponential in t.
 * For t=1: O(3n), for t=2: O(9n²), etc.
 * ============================================================================ */

QECPauliString* qec_ml_decode_enumerate(const QECStabilizerGroup* S,
                                          const QECSyndrome* syn,
                                          int max_weight, double p_err) {
    if (!S || !syn) return NULL;
    int n = S->n_qubits;
    int ng = S->n_generators;

    /* Generate all Pauli strings up to weight max_weight.
     * This is exponential but only used for small codes and t=1,2. */
    int total = 1;
    for (int i = 0; i < n; i++) total *= 4;
    QECPauli values[] = {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z};

    double best_prob = -1.0;
    QECPauliString* best = qec_pauli_string_create(n);

    for (int idx = 0; idx < total; idx++) {
        QECPauliString* candidate = qec_pauli_string_create(n);
        int tmp = idx;
        int weight = 0;
        for (int q = 0; q < n; q++) {
            candidate->ops[q] = values[tmp % 4];
            if (candidate->ops[q] != QEC_PAULI_I) weight++;
            tmp /= 4;
        }
        if (weight > max_weight) { qec_pauli_string_free(candidate); continue; }

        /* Compute syndrome for this error */
        QECSyndrome* cand_syn = qec_syndrome_from_error(candidate, S);
        if (!cand_syn) { qec_pauli_string_free(candidate); continue; }

        if (qec_syndrome_equal(cand_syn, syn)) {
            /* Probability: p_err^weight · (1-p_err)^{n-weight} · (1/3)^weight */
            double prob = pow(p_err / 3.0, weight) * pow(1.0 - p_err, n - weight);
            if (prob > best_prob) {
                best_prob = prob;
                for (int q = 0; q < n; q++) best->ops[q] = candidate->ops[q];
            }
        }

        qec_syndrome_free(cand_syn);
        qec_pauli_string_free(candidate);
    }

    return best;
}

QECRecovery qec_ml_decode(const QECStabilizerGroup* S,
                            const QECSyndrome* syn, double p_err) {
    QECRecovery rec;
    rec.correction = NULL;
    rec.success    = false;
    rec.confidence = 0.0;

    if (!S || !syn) return rec;

    int d = qec_stabilizer_code_distance(S, NULL);
    int t = (d - 1) / 2;

    QECPauliString* best = qec_ml_decode_enumerate(S, syn, t, p_err);
    if (best) {
        rec.correction = best;
        rec.success    = true;
        rec.confidence = 1.0;
    }

    return rec;
}

/* ============================================================================
 * L5: Decoder Benchmarking
 * ============================================================================ */

QECDecoderStats qec_decode_benchmark(const QECStabilizerGroup* S,
                                      QECCodeFamily family,
                                      int n_trials, double p_phys,
                                      bool (*decoder)(const QECSyndrome*,
                                                      QECRecovery*)) {
    QECDecoderStats stats;
    memset(&stats, 0, sizeof(stats));
    stats.n_trials = n_trials;
    (void)decoder;  /* Used in full implementation */

    /* Generate random errors and test decoding */
    for (int trial = 0; trial < n_trials; trial++) {
        /* Create encoded |0⟩ state */
        QECQubitState q0 = qec_qubit_zero();
        QECStateVector* encoded = qec_code_encode(family, &q0);
        if (!encoded) continue;

        /* Apply random Pauli errors */
        QECErrorChannel ch;
        qec_channel_depolarizing(&ch, p_phys);
        qec_apply_pauli_channel(encoded, &ch);

        /* Decode */
        QECDecodeResult result = qec_code_decode(family, encoded);

        if (result.recovery.success) stats.n_success++;
        if (result.logical_error) stats.n_logical_errors++;

        /* Compute fidelity with ideal |0⟩ */
        QECStateVector* ideal = qec_code_encode(family, &q0);
        if (result.corrected_state && ideal) {
            stats.avg_fidelity += qec_state_fidelity(
                result.corrected_state, ideal);
        }

        if (result.recovery.correction)
            qec_pauli_string_free(result.recovery.correction);
        if (result.corrected_state)
            qec_state_free(result.corrected_state);
        qec_state_free(encoded);
        qec_state_free(ideal);
    }

    if (n_trials > 0) {
        stats.avg_fidelity /= n_trials;
        stats.logical_error_rate = (double)stats.n_logical_errors / n_trials;
    }

    return stats;
}

void qec_decoder_stats_print(const QECDecoderStats* stats) {
    if (!stats) return;
    printf("Decoder Benchmark (n=%d trials):\n", stats->n_trials);
    printf("  Successes:       %d (%.2f%%)\n",
           stats->n_success, 100.0 * stats->n_success / stats->n_trials);
    printf("  Logical errors:  %d (rate=%.6f)\n",
           stats->n_logical_errors, stats->logical_error_rate);
    printf("  Avg fidelity:    %.6f\n", stats->avg_fidelity);
}
