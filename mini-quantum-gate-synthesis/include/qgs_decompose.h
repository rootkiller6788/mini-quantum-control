#ifndef QGS_DECOMPOSE_H
#define QGS_DECOMPOSE_H

#include "qgs_core.h"

/* ============================================================================
 * Quantum Gate Decomposition Algorithms
 *
 * Core decomposition methods for breaking down arbitrary unitary matrices
 * into sequences of elementary gates. Covers both exact decompositions
 * (where the target is in a finite generated group) and approximate
 * decompositions (where we aim for ?U - V? ? ?).
 *
 * Key decompositions:
 *   1. Euler/ZYZ decomposition ? single-qubit arbitrary ? R_z(?)R_y(?)R_z(?)
 *   2. Cosine-Sine Decomposition (CSD) ? block-diagonalize unitaries
 *   3. Quantum Shannon Decomposition (QSD) ? recursive n-qubit synthesis
 *   4. Gray-code synthesis ? multiplexed gates via Gray code
 *   5. Toffoli decomposition ? Toffoli ? Clifford+T
 *   6. Multiplexed-RX ? general controlled rotations
 *
 * Key References:
 *   Barenco et al. (1995) PRA: Elementary gates for quantum computation
 *   Shende, Bullock & Markov (2006) IEEE TCAD: Synthesis of quantum logic
 *   De Vos & De Baerdemacker (2016): Block-ZXZ synthesis
 *   Miller et al. (2000) PRA: Simplifying quantum circuits
 * ============================================================================ */

/* ============================================================================
 * Single-Qubit Decomposition API
 * ============================================================================ */

/* ZYZ decomposition: U = e^{i?} R_z(?) R_y(?) R_z(?)
 * Input: arbitrary U ? U(2)
 * Output: (?, ?, ?, ?) parameters
 * Theorem: Every U ? SU(2) can be written as R_z(?)R_y(?)R_z(?)
 *          Every U ? U(2) = e^{i?} ? SU(2) element
 * Complexity: O(1) ? closed-form from matrix entries
 * Reference: Nielsen & Chuang ?4.2 */
void qgs_decompose_ZYZ(const QGSMatrix* U, double* alpha,
                       double* beta, double* gamma, double* delta);

/* ZXZ decomposition: U = e^{i?} R_z(?) R_x(?) R_z(?)
 * Alternative Euler angle decomposition used in NMR quantum computing.
 * Complexity: O(1)
 * Reference: Vatan & Williams (2004) PRA */
void qgs_decompose_ZXZ(const QGSMatrix* U, double* alpha,
                       double* beta, double* gamma, double* delta);

/* XY X rotation decomposition: U = R_x(??)R_y(??)R_x(??)
 * Useful when native gates are R_x, R_y.
 * Complexity: O(1) */
void qgs_decompose_XYX(const QGSMatrix* U, double* theta1,
                       double* theta2, double* theta3);

/* Build a circuit from single-qubit ZYZ decomposition
 * Returns a circuit: [R_z(?), R_y(?), R_z(?)] (global phase ? dropped)
 * Complexity: O(1)
 * Reference: Barenco et al. (1995) PRA Lemma 4.1 */
QGSCircuit* qgs_build_ZYZ_circuit(double beta, double gamma, double delta);

/* ============================================================================
 * Cosine-Sine Decomposition (CSD) API
 * ============================================================================ */

/* CSD of a unitary matrix:
 *   U = [U?  0 ] [ C   -S ] [ V?  0 ]
 *       [0   U?] [ S    C ] [ 0   V?]
 * where C = diag(cos ??), S = diag(sin ??)
 *
 * This is the fundamental block-diagonalization used in recursive synthesis.
 * Complexity: O(n?) for n?n matrix
 * Reference: Paige & Wei (1994) LAA; Shende et al. (2006) IEEE TCAD */
int qgs_csd_decompose(const QGSMatrix* U, QGSMatrix** U1, QGSMatrix** U2,
                      double* theta, int* num_thetas,
                      QGSMatrix** V1, QGSMatrix** V2);

/* CSD-based synthesis: recursively decompose until reaching 2?2 blocks,
 * then use single-qubit decomposition on each block.
 * Complexity: O(4?) for n qubits
 * Reference: Shende et al. (2006) ? B.2 CSD Synthesis */
QGSCircuit* qgs_csd_synthesis(const QGSMatrix* U, QGSSynthesisConfig* config);

/* ============================================================================
 * Quantum Shannon Decomposition (QSD) API
 * ============================================================================ */

/* QSD: the asymptotically optimal generic decomposition.
 * Recursively halves the number of qubits at each level.
 * Produces O(4?) CNOT gates (within factor 2 of lower bound).
 *
 * Algorithm:
 *   1. Apply CSD to get 4 blocks of half-size
 *   2. Demultiplex each block
 *   3. Recurse on each (n-1)-qubit block
 *   4. Multiplexing via Gray code structure
 *
 * Complexity: O(4?)
 * Reference: Shende, Bullock & Markov (2006) IEEE TCAD */
QGSCircuit* qgs_qsd_synthesis(const QGSMatrix* U, QGSSynthesisConfig* config);

/* ============================================================================
 * Gray Code Synthesis API
 * ============================================================================ */

/* Synthesize a multiplexed rotation gate:
 *   U = ?_{k=0}^{2^{m}-1} |k??k| ? R_z(?_k)
 *
 * Uses Gray code ordering to minimize CNOT count.
 * Each increment in Gray code changes exactly 1 bit ? 1 CNOT.
 *
 * Complexity: O(m ? 2^m) for m control qubits
 * Reference: Vartiainen et al. (2004) PRL */
QGSCircuit* qgs_gray_synthesis(const double* angles, int num_angles,
                                int num_controls);

/* ============================================================================
 * Toffoli Decomposition API
 * ============================================================================ */

/* Decompose Toffoli (CCNOT) gate into Clifford+T gates.
 * Standard decomposition: 6 CNOT + 7 T + 2 H + 1 S
 * Complexity: O(1)
 * Reference: Nielsen & Chuang (2000) ?4.3 */
QGSCircuit* qgs_decompose_toffoli(void);

/* Decompose controlled-U for arbitrary U.
 * If U = e^{i?} R_z(?) R_y(?) R_z(?), use 2 CNOT + single-qubit gates.
 * General method: decompose U ? A X B X C with ABC = I.
 * Complexity: O(1) for known U decomposition
 * Reference: Barenco et al. (1995) PRA Lemma 5.1, 5.2 */
QGSCircuit* qgs_decompose_controlled_U(const QGSMatrix* U);

/* Decompose n-controlled NOT (C?NOT) gate into Toffoli and ancilla.
 * Uses O(n) Toffoli gates with ?n-2? ancilla qubits.
 * Without ancillae: O(n?) gates.
 * Complexity: O(n) with ancilla, O(n?) without
 * Reference: Barenco et al. (1995) PRA ?6 */
QGSCircuit* qgs_decompose_MCT(int num_controls);

/* ============================================================================
 * Multiplexed Decomposition API
 * ============================================================================ */

/* Decompose a uniformly-controlled rotation (multiplexed-R_z).
 * U = ?_k |k??k| ? R_z(?_k), requires at most 2^{m} CNOTs.
 * Using Gray code optimization reduces to exactly 2^{m} CNOTs.
 * Complexity: O(2^m)
 * Reference: M?tt?nen et al. (2004) PRL */
QGSCircuit* qgs_decompose_ucr(const double* thetas, int num_controls,
                               int target_qubit);

/* Decompose arbitrary diagonal unitary as sequence of multiplexed R_z.
 * Diagonal unitaries can be synthesized with ? 2^{n+1} - 3 CNOT gates.
 * Complexity: O(2^n)
 * Reference: Bullock & Markov (2004) QIC */
QGSCircuit* qgs_decompose_diagonal(const QGSMatrix* U);

/* ============================================================================
 * Reed-Muller / PPRM Synthesis API
 * ============================================================================ */

/* Synthesize a unitary specified by truth-table pattern.
 * Uses positive-polarity Reed-Muller (PPRM) expansion.
 * Especially efficient for Boolean-like transformations.
 * Complexity: O(n ? 2^n)
 * Reference: Miller et al. (2000) PRA */
QGSCircuit* qgs_reed_muller_synthesis(const bool* truth_table,
                                       int num_inputs);

/* ============================================================================
 * Utility Decomposition Functions
 * ============================================================================ */

/* Compute the Kronecker product of two circuits.
 * Useful for building larger circuits from components.
 * Complexity: O(g? ? g?) */
QGSCircuit* qgs_circuit_kronecker(const QGSCircuit* a, const QGSCircuit* b);

/* Check if a matrix is in the Clifford group.
 * A matrix is Clifford if U P U? ? Pauli group for all Paulis P.
 * Complexity: O(n? ? 4^n)
 * Reference: Gottesman-Knill Theorem context */
bool qgs_is_clifford_matrix(const QGSMatrix* U);

#endif /* QGS_DECOMPOSE_H */
