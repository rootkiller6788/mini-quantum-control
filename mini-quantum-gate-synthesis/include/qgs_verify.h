#ifndef QGS_VERIFY_H
#define QGS_VERIFY_H

#include "qgs_core.h"

/* ============================================================================
 * Quantum Gate Synthesis Verification
 *
 * Verification ensures that synthesized circuits correctly implement
 * the target unitary. This involves:
 *   1. Computing the global unitary of the circuit
 *   2. Comparing against the target using appropriate metrics
 *   3. Checking that error bounds are satisfied
 *   4. Validating circuit properties (connectivity, resource limits)
 *
 * Key metrics:
 *   - Fidelity: F(U,V) = |Tr(U?V)|? / d?  (average gate fidelity)
 *   - Diamond norm: ||U - V||_? (worst-case with ancillae)
 *   - Hilbert-Schmidt distance: ||U - V||_HS
 *   - Operator norm: ||U - V||_op
 *
 * Key References:
 *   Nielsen (2002) PLA: Simple formula for average gate fidelity
 *   Gilchrist et al. (2005) PRA: Distance measures for quantum processes
 *   Watrous (2018): Theory of Quantum Information
 * ============================================================================ */

/* ============================================================================
 * Circuit-to-Unitary Compilation API
 * ============================================================================ */

/* Compile a circuit into its global unitary matrix.
 * Multiplies gate matrices in circuit order, handling qubit
 * expansion via Kronecker products with identities.
 *
 * Let circuit = G_{k-1} ??? G_1 G_0 acting on n qubits.
 * U_circuit = ?_{i=0}^{k-1} (G_i ? I_{other qubits})
 *
 * Complexity: O(g ? 4?) for g gates on n qubits
 * Reference: straightforward matrix multiplication */
QGSMatrix* qgs_verify_compile_unitary(const QGSCircuit* circuit);

/* Compile unitary in chunks for large circuits (>8 qubits).
 * Uses tensor network contraction to avoid full 4? matrices.
 * Complexity: O(g ? 2? ? ??) where ? is bond dimension
 * Reference: Markov & Shi (2008) SIAM J. Comp. */
QGSMatrix* qgs_verify_compile_unitary_chunked(const QGSCircuit* circuit,
                                                int chunk_size);

/* ============================================================================
 * Fidelity and Distance Computation API
 * ============================================================================ */

/* Compute the entanglement fidelity F_e(U, V):
 *   F_e = |Tr(U?V)|? / d?
 * This equals the probability that state |?? survives the
 * channel VU? averaged over all pure states.
 * Complexity: O(d?) for d?d matrices
 * Reference: Nielsen (2002) PLA eq. (5) */
double qgs_verify_entanglement_fidelity(const QGSMatrix* U,
                                         const QGSMatrix* V);

/* Compute average gate fidelity:
 *   F_avg(U,V) = (d ? F_e(U,V) + 1) / (d + 1)
 * This is the standard fidelity metric in quantum control.
 * Complexity: O(d?)
 * Reference: Nielsen (2002) PLA eq. (10) */
double qgs_verify_average_fidelity(const QGSMatrix* U,
                                    const QGSMatrix* V);

/* Compute the diamond norm distance between two channels.
 * ||? - ?||_? = sup_? ||(??I)(?) - (??I)(?)||_1
 * For unitary channels: ||U - V||_? = 2?(1 - F_avg(U,V))
 * Complexity: O(1) given fidelity
 * Reference: Watrous (2018) Theorem 3.55 */
double qgs_verify_diamond_norm(const QGSMatrix* U, const QGSMatrix* V);

/* Compute Hilbert-Schmidt (Frobenius) distance:
 *   ||U - V||_HS = ?(Tr[(U-V)?(U-V)])
 * Complexity: O(d?)
 * Reference: standard matrix analysis */
double qgs_verify_hs_distance(const QGSMatrix* U, const QGSMatrix* V);

/* Compute operator norm distance:
 *   ||U - V||_op = max_{|??} ||(U-V)|??||
 * Equivalently: largest singular value of (U-V).
 * Complexity: O(d?)
 * Reference: standard matrix analysis */
double qgs_verify_operator_distance(const QGSMatrix* U, const QGSMatrix* V);

/* ============================================================================
 * Circuit Equivalence Checking API
 * ============================================================================ */

/* Check if two circuits are equivalent up to global phase.
 * Two circuits implement the same unitary if U??U? = e^{i?}I.
 * Complexity: O(4?) for n qubits
 * Reference: standard */
bool qgs_verify_circuits_equivalent(const QGSCircuit* a,
                                     const QGSCircuit* b,
                                     double tolerance);

/* Check equivalence using random state testing.
 * Probabilistic verification: sample random states |?? and
 * check if U?|?? ? U?|??. False positive rate ? (1/?)^m
 * where ? = 1/(1-?)?.
 * Complexity: O(m ? 2?)
 * Reference: ArXiv verification of quantum circuits */
bool qgs_verify_randomized_equivalence(const QGSCircuit* a,
                                        const QGSCircuit* b,
                                        int num_samples, double tolerance);

/* ============================================================================
 * Error Bound Verification API
 * ============================================================================ */

/* Verify that a synthesis result meets its promised error bound.
 * Checks: achieved_error ? error_bound ? (1 + slack)
 * Complexity: O(d?)
 * Returns: true if bound satisfied */
bool qgs_verify_error_bound(const QGSSynthesisResult* result, double slack);

/* Compute the actual worst-case error over all input states.
 * Uses eigen-decomposition of (U_target - U_actual)?(U_target - U_actual).
 * Complexity: O(d?)
 * Reference: standard */
double qgs_verify_worst_case_error(const QGSMatrix* target,
                                     const QGSMatrix* actual);

/* ============================================================================
 * Circuit Property Validation API
 * ============================================================================ */

/* Validate that a circuit respects hardware constraints:
 *   - Gate arity ? max gate arity supported
 *   - Two-qubit gates only on connected physical qubits
 *   - No qubit index exceeds register size
 * Complexity: O(g ? a) where a is max arity
 * Returns: number of violations found (0 = valid) */
int qgs_validate_circuit_hardware(const QGSCircuit* circuit,
                                   const int connectivity[64][64],
                                   int num_physical);

/* Validate gate set constraints:
 *   - All gates in circuit belong to the allowed gate set
 *   - No forbidden gate types
 * Complexity: O(g)
 * Returns: number of forbidden gates found */
int qgs_validate_gate_set(const QGSCircuit* circuit,
                           const QGSGateSet* allowed);

/* Validate circuit resource limits:
 *   - Gate count ? max_gates
 *   - Circuit depth ? max_depth
 *   - T count ? max_t_count
 * Complexity: O(g)
 * Returns: number of limit violations */
int qgs_validate_resources(const QGSCircuit* circuit,
                            int max_gates, int max_depth, int max_t);

/* ============================================================================
 * Synthesis Quality Assessment API
 * ============================================================================ */

/* Comprehensive quality report for a synthesis result.
 * Computes all metrics and prints a summary.
 * Complexity: O(d?) */
void qgs_assess_synthesis(const QGSSynthesisResult* result);

/* Compare multiple synthesis methods on the same target.
 * Runs each method, collects statistics, ranks results.
 * Complexity: O(m ? d?) for m methods */
void qgs_benchmark_methods(const QGSMatrix* target,
                            QGSSynthesisConfig** configs,
                            int num_configs,
                            QGSSynthesisResult** results_out);

#endif /* QGS_VERIFY_H */
