#ifndef QGS_OPTIMIZE_H
#define QGS_OPTIMIZE_H

#include "qgs_core.h"

/* ============================================================================
 * Quantum Circuit Optimization
 *
 * Post-synthesis optimization to reduce gate count, depth, and
 * fault-tolerant resources. Key techniques:
 *   1. Gate cancellation (adjacent inverse pairs)
 *   2. Commutation-based rescheduling (move gates that commute)
 *   3. T-count reduction (using ancillary measurement + feedback)
 *   4. Template matching (replace subcircuits with known optimals)
 *   5. Depth parallelization (schedule independent gates together)
 *
 * Key References:
 *   Nam et al. (2018) npj QI: Automated optimization of large quantum circuits
 *   Amy, Maslov & Mosca (2014) IEEE TCAD: Polynomial-time T-depth optimization
 *   Maslov et al. (2008) IEEE TCAD: Quantum circuit simplification
 *   Miller et al. (2014): Reducing T-count with matroid partitioning
 * ============================================================================ */

/* ============================================================================
 * Gate Cancellation API
 * ============================================================================ */

/* Cancel adjacent gate-inverse pairs.
 * Identifies consecutive gates G G? ? remove both.
 * Also handles: H H = I, X X = I, Z Z = I, CNOT CNOT = I on same qubits.
 * Single pass, O(g) for g gates.
 * Returns: number of gates removed */
int qgs_optimize_cancel_adjacent(QGSCircuit* circuit);

/* Cancel gates that can be commuted adjacent then cancelled.
 * Extended cancellation: identify gate pairs that become adjacent
 * after commuting through other gates.
 * Complexity: O(g?) where g = gate count
 * Reference: Nam et al. (2018) */
int qgs_optimize_cancel_commuted(QGSCircuit* circuit);

/* Merge adjacent rotation gates on the same axis.
 * R_z(??) R_z(??) ? R_z(?? + ??)  (similarly for R_x, R_y)
 * Single pass, O(g).
 * Returns: number of merges performed */
int qgs_optimize_merge_rotations(QGSCircuit* circuit);

/* ============================================================================
 * Commutation-based Optimization API
 * ============================================================================ */

/* Commutation rules database entry */
typedef struct {
    QGSGateType gate_a;
    QGSGateType gate_b;
    bool commute;           /* Do they commute? */
    QGSGateType result;     /* If they can be merged, result type */
    bool can_merge;         /* Can they be merged into one gate? */
} QGSCommutationRule;

/* Check if two gates commute.
 * Uses known commutation relations:
 *   - R_z(?) commutes with R_z(?) (same axis)
 *   - CNOT commutes with Z on control, X on target
 *   - T commutes with CNOT
 *   - S commutes with CNOT
 * Complexity: O(1) table lookup
 * Reference: Nam et al. (2018) supplementary Table I */
bool qgs_gates_commute(const QGSGate* a, const QGSGate* b);

/* Reschedule gates to maximize cancellation opportunities.
 * Uses commutation relations to slide gates through the circuit,
 * bringing cancellable pairs together.
 * Complexity: O(g?)
 * Reference: Maslov et al. (2008) */
int qgs_optimize_reschedule(QGSCircuit* circuit);

/* Move single-qubit gates past CNOT gates where possible.
 * Standard identities:
 *   CNOT?(I?X) = (I?X)?CNOT
 *   CNOT?(X?I) = (X?X)?CNOT
 *   CNOT?(Z?I) = (Z?I)?CNOT
 *   CNOT?(I?Z) = (Z?Z)?CNOT
 * Complexity: O(g)
 * Reference: Nam et al. (2018) */
int qgs_optimize_push_singles(QGSCircuit* circuit);

/* ============================================================================
 * T-Count Optimization API
 * ============================================================================ */

/* Reduce T-count using matroid partitioning.
 * A set of T gates can be reduced if their phase polynomial
 * can be partially implemented by Clifford gates.
 *
 * Algorithm: build phase polynomial, compute linear dependencies,
 * replace dependent T gates with Clifford equivalents.
 *
 * Complexity: O(g?) for g gates
 * Reference: Amy, Maslov & Mosca (2014) IEEE TCAD */
int qgs_optimize_t_count_matroid(QGSCircuit* circuit);

/* Reduce T-depth by parallelizing independent T gates.
 * Two T gates can be executed in parallel if they act on
 * different qubits and no gate between them has a dependency.
 *
 * Complexity: O(g?)
 * Reference: Amy, Maslov & Mosca (2014) */
int qgs_optimize_t_depth(QGSCircuit* circuit, int* t_depth_out);

/* Replace T gates with ancilla-assisted measurement when possible.
 * Using the "T gadget": |T? state + Clifford correction.
 * Converts T gates to offline preparation + classical feedback.
 * Complexity: O(g)
 * Reference: Bravyi & Kitaev (2005) PRA */
int qgs_optimize_t_to_ancilla(QGSCircuit* circuit, int num_ancilla);

/* ============================================================================
 * Template Matching API
 * ============================================================================ */

/* Template: a known subcircuit pattern that can be replaced by
 * a shorter equivalent circuit. */
typedef struct {
    QGSGateType* pattern;     /* Gate sequence to match */
    int pattern_len;          /* Length of pattern */
    QGSGateType* replacement; /* Replacement gate sequence */
    int replacement_len;      /* Length of replacement */
    int qubits_required;      /* Number of qubits needed */
    const char* name;         /* Template name */
} QGSTemplate;

/* Apply template matching optimization.
 * Scans circuit for known subcircuit patterns and replaces them
 * with shorter equivalents.
 *
 * Built-in templates include:
 *   - H T H ? R_x(?/4) (saves 1 gate)
 *   - CNOT H CNOT ? controlled-R_x(?) (reduction to single-qubit)
 *   - SWAP decomposition ? optimal for given topology
 *   - Toffoli variations ? optimal for given library
 *
 * Complexity: O(g ? ?_i pattern_len_i)
 * Reference: Nam et al. (2018); Maslov et al. (2008) */
int qgs_optimize_templates(QGSCircuit* circuit);

/* Register a custom template for pattern matching.
 * Complexity: O(1) */
void qgs_template_register(QGSTemplate* tmpl);

/* ============================================================================
 * Depth Optimization API
 * ============================================================================ */

/* Compute the critical path depth of a circuit.
 * Depth = longest sequence of dependent gates.
 * Uses topological sorting of the gate DAG.
 * Complexity: O(g?)
 * Reference: Moore & Nilsson (2001) JACM */
int qgs_optimize_compute_depth(const QGSCircuit* circuit);

/* Schedule gates for minimum depth using greedy as-soon-as-possible
 * (ASAP) scheduling respecting qubit dependencies.
 * Complexity: O(g?)
 * Reference: Nam et al. (2018) */
int qgs_optimize_asap_schedule(QGSCircuit* circuit);

/* ============================================================================
 * Topology-Aware Optimization API
 * ============================================================================ */

/* Insert SWAP gates to respect hardware connectivity constraints.
 * Maps logical qubits to physical qubits, adding SWAPs when
 * two-qubit gates require non-adjacent physical qubits.
 *
 * Uses a greedy nearest-neighbor routing algorithm.
 * Complexity: O(g ? n) for g gates on n qubits
 * Reference: Siraichi et al. (2018) CGO; Li et al. (2019) ASPLOS */
int qgs_optimize_qubit_routing(QGSCircuit* circuit,
                                const int connectivity[64][64],
                                int num_physical);

/* ============================================================================
 * Full Optimization Pipeline API
 * ============================================================================ */

/* Run the complete optimization pipeline on a circuit:
 *   1. Cancel adjacent inverses
 *   2. Merge rotations
 *   3. Push single-qubit gates
 *   4. Reschedule via commutation
 *   5. Cancel commuted pairs
 *   6. Optimize T-count
 *   7. Template matching
 *   8. Repeat until convergence
 *
 * Complexity: O(k ? g?) where k iterations until fixed point
 * Reference: Nam et al. (2018) Algorithm 1 */
int qgs_optimize_full_pipeline(QGSCircuit* circuit);

/* Optimize with specific cost objective.
 * Complexity: O(k ? g?) */
int qgs_optimize_for_cost(QGSCircuit* circuit, QGSCostMetric cost,
                           QGSGateCost* before, QGSGateCost* after);

#endif /* QGS_OPTIMIZE_H */
