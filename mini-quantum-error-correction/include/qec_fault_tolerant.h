#ifndef QEC_FAULT_TOLERANT_H
#define QEC_FAULT_TOLERANT_H

#include "qec_core.h"
#include "qec_stabilizer.h"
#include "qec_codes.h"

/* ============================================================================
 * Fault-Tolerant Quantum Computation — L7/L8
 *
 * Fault tolerance ensures that a quantum circuit works correctly
 * even when each component has a small probability of error.
 * The key idea: encode logical qubits in a QEC code and perform
 * gates on encoded qubits without propagating errors.
 *
 * Central result (Threshold Theorem):
 * If the physical error rate p is below the threshold p_th, then
 * arbitrarily long quantum computation is possible with
 * polylogarithmic overhead.
 *
 * Key References:
 *   Shor (1996): Fault-tolerant quantum computation
 *   Aharonov & Ben-Or (1997): Fault-tolerant quantum computation
 *     with constant error rate
 *   Kitaev (1997): Quantum computations: algorithms and error correction
 *   Knill, Laflamme & Zurek (1998): Resilient quantum computation
 *   Aliferis, Gottesman & Preskill (2006): Quantum accuracy threshold
 *     for concatenated distance-3 codes
 *   Eastin & Knill (2009): Restrictions on transversal encoded gate sets
 * ============================================================================ */

/* ============================================================================
 * L7: Fault-Tolerant Gate Constructions
 * ============================================================================ */

typedef enum {
    QEC_FT_H     = 0,   /* Fault-tolerant Hadamard */
    QEC_FT_S     = 1,   /* Fault-tolerant Phase (S) gate */
    QEC_FT_T     = 2,   /* Fault-tolerant π/8 (T) gate */
    QEC_FT_CNOT  = 3,   /* Fault-tolerant CNOT */
    QEC_FT_MEASURE = 4, /* Fault-tolerant Z-basis measurement */
    QEC_FT_INIT_ZERO = 5, /* Fault-tolerant |0⟩ preparation */
    QEC_FT_INIT_PLUS = 6  /* Fault-tolerant |+⟩ preparation */
} QECFaultTolerantOp;

/* FT gate on a single code block */
typedef struct {
    bool      is_transversal;  /* True if gate can be done transversally */
    int       ancillary_cost;  /* Number of ancillary qubits needed */
    int       circuit_depth;   /* Number of time steps */
    double    error_suppression; /* Error rate scaling: ε → O(ε²) etc. */
} QECFTGateInfo;

/* ============================================================================
 * L7: Transversal Gates
 *
 * A gate is transversal if it acts on each physical qubit
 * individually (no interaction between qubits in the same block).
 * Transversal gates are inherently fault-tolerant.
 *
 * Eastin-Knill Theorem: No QEC code can have a universal set of
 * transversal gates. At least one gate must be non-transversal.
 * ============================================================================ */

/* Check if a gate is transversal for a given code */
bool qec_is_transversal(const QECStabilizerGroup* S,
                         QECFaultTolerantOp gate);

/* Apply transversal Hadamard on Steane [[7,1,3]] code */
void qec_ft_steane_hadamard(QECStateVector* state);

/* Apply transversal CNOT between two code blocks */
void qec_ft_transversal_cnot(QECStateVector* control, QECStateVector* target,
                               const QECStabilizerGroup* S);

/* ============================================================================
 * L7: Fault-Tolerant Syndrome Measurement
 *
 * Shor's method: use "cat state" ancilla to measure each stabilizer
 * in a fault-tolerant manner.
 *
 * Steane's method: use verified encoded |+⟩ ancilla blocks for
 * fault-tolerant syndrome extraction.
 * ============================================================================ */

/* Cat state preparation |0...0⟩ + |1...1⟩ */
QECStateVector* qec_ft_cat_state_create(int n_qubits);
bool            qec_ft_cat_state_verify(const QECStateVector* cat);

/* Fault-tolerant stabilizer measurement (Shor method) */
QECSyndrome* qec_ft_measure_stabilizers_shor(const QECStateVector* data,
                                               const QECStabilizerGroup* S);

/* Fault-tolerant syndrome extraction (Steane method, for CSS codes) */
QECSyndrome* qec_ft_measure_stabilizers_steane(const QECStateVector* data,
                                                 const QECStabilizerGroup* S);

/* ============================================================================
 * L8: Magic State Distillation (Bravyi-Kitaev 2005)
 *
 * The T gate cannot be transversal in many codes. Magic state
 * distillation creates high-fidelity |T⟩ = (|0⟩+e^{iπ/4}|1⟩)/√2
 * states from noisy ones using only Clifford operations.
 *
 * Protocol: 15-to-1 Reed-Muller distillation.
 * Input: 15 |T⟩ states with error ε
 * Output: 1 |T⟩ state with error ≈ 35 ε³
 * ============================================================================ */

typedef struct {
    int    input_count;       /* Number of noisy input states */
    int    output_count;      /* Number of high-fidelity output states */
    double input_error_rate;
    double output_error_rate; /* ε_out ≈ ε_in^d / scaling */
    int    distillation_round;
} QECMagicStateDistillation;

/* Create a noisy magic state |T̃⟩ = |T⟩ with coherent error θ */
QECStateVector* qec_magic_state_noisy(double error_angle);

/* 15-to-1 Bravyi-Kitaev distillation */
QECStateVector* qec_magic_state_distill_15to1(const QECStateVector** noisy_states,
                                                int n_input);
QECMagicStateDistillation qec_magic_state_estimate(int input_count,
                                                     double input_error_rate);

/* ============================================================================
 * L8: Concatenated Codes
 *
 * Concatenation: encode each physical qubit of one code block
 * using another layer of encoding. Levels of concatenation L
 * yields effective logical error rate:
 *   p_L = (p/p_th)^{2^L} · p_th
 *
 * Overhead: n^L physical qubits per logical qubit.
 * ============================================================================ */

typedef struct {
    int             n_levels;         /* Concatenation depth */
    QECCodeFamily   inner_code;       /* Code used at each level */
    QECStateVector* state;            /* Current encoded state */
    int             total_qubits;     /* = n_inner^{n_levels} */
} QECConcatenatedCode;

QECConcatenatedCode* qec_concat_code_create(int n_levels,
                                              QECCodeFamily inner_code);
void                 qec_concat_code_free(QECConcatenatedCode* cc);
double               qec_concat_logical_error_rate(int n_levels,
                                                     double p_phys,
                                                     double p_threshold);
int                  qec_concat_qubit_overhead(int n_levels, int n_inner);

/* ============================================================================
 * L8: Threshold Theorem Analysis
 *
 * The threshold theorem states that there exists a threshold error
 * rate p_th such that for any p < p_th, arbitrarily long quantum
 * computation is possible. The analysis uses concatenated codes
 * and recursive error probability bounds.
 *
 * p_th ≈ 10^{-4} to 10^{-2} depending on code, noise model, and
 * decoder. Surface code threshold ≈ 1% (Fowler et al. 2012).
 * ============================================================================ */

typedef struct {
    double threshold;          /* Estimated threshold probability */
    double overhead_factor;    /* log(N) factor in qubit overhead */
    int    min_code_distance;  /* Minimum distance for below-threshold */
} QECThresholdAnalysis;

/* Analyze threshold for a given code family and noise model */
QECThresholdAnalysis qec_threshold_analyze(QECCodeFamily family,
                                              QECErrorType noise,
                                              int max_concat_levels,
                                              double p_initial);

/* Recursive bound: p_{L+1} ≤ A · (p_L / p_th)^k for some A, k */
double qec_threshold_recursion(double p_level, double A, double k);

/* ============================================================================
 * L7: Fault-Tolerant Circuit Construction
 * ============================================================================ */

typedef struct {
    int            n_qubits;       /* Logical qubits */
    QECFaultTolerantOp* gates;   /* Sequence of FT operations */
    int            n_gates;
    int            n_ancillae;     /* Ancillary qubits used */
    QECStateVector** states;       /* Encoded state blocks */
    int            n_blocks;
} QECFTCircuit;

/* Build and run FT circuits */
QECFTCircuit* qec_ft_circuit_create(int n_blocks);
void          qec_ft_circuit_free(QECFTCircuit* c);
void          qec_ft_circuit_add_gate(QECFTCircuit* c, QECFaultTolerantOp gate,
                                        int target);
int           qec_ft_circuit_run(QECFTCircuit* c, double p_err);

/* ============================================================================
 * L8: FT State Preparation (Steane's method)
 * ============================================================================ */

QECStateVector* qec_ft_prepare_zero(const QECStabilizerGroup* S);
QECStateVector* qec_ft_prepare_plus(const QECStabilizerGroup* S);
bool            qec_ft_verify_preparation(const QECStateVector* state,
                                            const QECStabilizerGroup* S);

/* ============================================================================
 * L4: Eastin-Knill Theorem Implementation
 *
 * For a given stabilizer code, determine which transversal
 * gates are possible. A gate G is transversal (in block form
 * G = U^{⊗ n}) if G maps the codespace to itself.
 * ============================================================================ */

bool qec_eastin_knill_check_transversal(const QECStabilizerGroup* S,
                                          QECFaultTolerantOp gate,
                                          bool* result);

#endif /* QEC_FAULT_TOLERANT_H */
