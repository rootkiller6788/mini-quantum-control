#ifndef QEC_SYNDROME_H
#define QEC_SYNDROME_H

#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"

/* ============================================================================
 * Syndrome Extraction and Decoding — L2/L5
 *
 * Syndrome measurement is the process of measuring stabilizer
 * generators without disturbing the encoded logical state.
 * The syndrome vector s ∈ {0,1}^{n-k} reveals which errors
 * occurred, enabling correction.
 *
 * Key References:
 *   Dennis et al. (2002): Topological quantum memory
 *   Fowler et al. (2012): Surface codes (Section XIV: Decoding)
 *   Duclos-Cianci & Poulin (2010): Fast decoders for topological codes
 *   Delfosse & Nickerson (2021): Almost-linear time decoding algorithm
 *     for topological codes
 * ============================================================================ */

/* ============================================================================
 * L2: Syndrome Measurement
 *
 * Measuring a stabilizer S_i projects the state onto the +1 or -1
 * eigenspace of S_i. The result is a bit s_i ∈ {0,1}.
 *
 * In error correction: s_i = 0 means no detectable error affecting S_i,
 * s_i = 1 means an error anti-commuting with S_i occurred.
 * ============================================================================ */

typedef struct {
    QECSyndrome* syndrome;
    double       measurement_fidelity;  /* How accurately we measured */
    int          measurement_time;     /* Ancilla qubit interaction steps */
} QECSyndromeResult;

/* Extract syndrome from a physical state given stabilizer group */
QECSyndrome* qec_syndrome_extract(const QECStateVector* state,
                                   const QECStabilizerGroup* S);
QECSyndrome* qec_syndrome_extract_from_check(const QECStateVector* state,
                                              const QECCheckMatrix* H);

/* Compute the error syndrome from a known error pattern */
QECSyndrome* qec_syndrome_from_error(const QECPauliString* error,
                                      const QECStabilizerGroup* S);

/* Syndrome arithmetic (compare, difference, union) */
bool         qec_syndrome_is_zero(const QECSyndrome* syn);
bool         qec_syndrome_equal(const QECSyndrome* a, const QECSyndrome* b);
int          qec_syndrome_to_int(const QECSyndrome* syn);
QECSyndrome* qec_syndrome_clone(const QECSyndrome* syn);
void         qec_syndrome_free(QECSyndrome* syn);
void         qec_syndrome_print(const QECSyndrome* syn);

/* ============================================================================
 * L5: Lookup Table Decoder
 *
 * For small codes (n ≤ ~15), precompute the mapping from syndrome
 * to most likely error. Each syndrome corresponds to a coset of
 * correctable errors.
 * ============================================================================ */

typedef struct {
    QECPauliString** recovery_table;  /* Indexed by syndrome integer */
    int              table_size;      /* 2^{n-k} */
    int              n_qubits;
    int              n_stabilizers;
    int              code_distance;
} QECLookupDecoder;

QECLookupDecoder* qec_lookup_decoder_create(const QECStabilizerGroup* S,
                                              int code_distance);
void              qec_lookup_decoder_free(QECLookupDecoder* dec);
QECRecovery       qec_lookup_decoder_decode(const QECLookupDecoder* dec,
                                              const QECSyndrome* syn);

/* ============================================================================
 * L5: Belief Propagation (BP) Decoder
 *
 * For LDPC quantum codes, belief propagation on the Tanner graph
 * performs approximate maximum-likelihood decoding.
 *
 * Complexity: O(n_edges × max_iterations)
 * ============================================================================ */

typedef struct {
    int n_variable_nodes;    /* Number of qubits */
    int n_check_nodes;       /* Number of stabilizer checks */
    int* edges;              /* (check_id, var_id) pairs, length 2*n_edges */
    int n_edges;

    /* Belief messages (log-likelihood ratios) */
    double* var_to_check;    /* n_edges messages from variables to checks */
    double* check_to_var;    /* n_edges messages from checks to variables */
    double* prior;           /* Prior error probabilities per qubit */
} QECBPGraph;

QECBPGraph* qec_bp_graph_create(int n_vars, int n_checks, int n_edges);
void        qec_bp_graph_free(QECBPGraph* g);
void        qec_bp_graph_add_edge(QECBPGraph* g, int edge_idx,
                                   int check, int var);
void        qec_bp_graph_set_check_adjacency(QECBPGraph* g,
                                              const QECCheckMatrix* H);
void        qec_bp_set_prior(QECBPGraph* g, double p_x, double p_y, double p_z);
int         qec_bp_decode(QECBPGraph* g, const QECSyndrome* syn,
                            int max_iters, double* marginals);
QECRecovery qec_bp_decode_recovery(QECBPGraph* g, const QECSyndrome* syn,
                                     int max_iters);

/* ============================================================================
 * L5: Minimum Weight Perfect Matching (MWPM) Decoder
 *
 * For surface codes, the decoding problem maps to minimum weight
 * matching on a graph where syndrome endpoints must be paired.
 * Uses Blossom algorithm (Edmonds 1965).
 *
 * Complexity: O(n³) for general graphs, O(n) heuristic for surface codes
 * ============================================================================ */

/* Graph for MWPM: nodes are syndrome bits (=1),
 * edges connect all pairs with weight = Manhattan distance */
typedef struct {
    int    n_nodes;          /* Number of syndrome nodes */
    double* edge_weights;    /* n_nodes × n_nodes, upper triangular */
    int*    matching;        /* Output: perfect matching, length n_nodes */
    double  total_weight;    /* Total matching weight */
} QECMWPMGraph;

QECMWPMGraph* qec_mwpm_graph_create(int n_nodes);
void          qec_mwpm_graph_free(QECMWPMGraph* g);
void          qec_mwpm_set_edge(QECMWPMGraph* g, int i, int j, double w);
int           qec_mwpm_solve(QECMWPMGraph* g);  /* Returns 0 on success */
double        qec_mwpm_total_weight(const QECMWPMGraph* g);

/* Surface code MWPM decoder */
QECRecovery qec_surface_mwpm_decode(const QECSurfaceCode* sc);

/* ============================================================================
 * L8: Union-Find Decoder for Surface Codes
 *
 * Delfosse & Nickerson (2021): Almost-linear time decoding algorithm
 * for topological codes. Clusters syndrome points by growing
 * regions until they connect.
 *
 * Complexity: O(n α(n)) where α is inverse Ackermann
 * ============================================================================ */

int         qec_union_find_decode(int n_qubits, const int* syndrome,
                                   int n_syn, const int* adjacency,
                                   int* correction);

/* ============================================================================
 * L5: Maximum Likelihood Decoder
 *
 * For arbitrary stabilizer codes, find the most probable error
 * consistent with the syndrome. In general NP-hard (Iyer & Poulin 2015),
 * but optimal for small codes.
 * ============================================================================ */

/* Enumerate all Pauli errors of weight ≤ t consistent with syndrome */
QECPauliString* qec_ml_decode_enumerate(const QECStabilizerGroup* S,
                                          const QECSyndrome* syn,
                                          int max_weight, double p_err);
QECRecovery     qec_ml_decode(const QECStabilizerGroup* S,
                                const QECSyndrome* syn, double p_err);

/* ============================================================================
 * L5: Decoder Benchmarking Interface
 * ============================================================================ */

typedef struct {
    int    n_trials;
    int    n_success;
    int    n_logical_errors;
    double avg_fidelity;
    double logical_error_rate;
    double wall_time_ms;
} QECDecoderStats;

QECDecoderStats qec_decode_benchmark(const QECStabilizerGroup* S,
                                      QECCodeFamily family,
                                      int n_trials, double p_phys,
                                      bool (*decoder)(const QECSyndrome*, QECRecovery*));
void            qec_decoder_stats_print(const QECDecoderStats* stats);

#endif /* QEC_SYNDROME_H */
