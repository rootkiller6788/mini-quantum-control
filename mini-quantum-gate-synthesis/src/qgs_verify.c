/* qgs_verify.c ? Gate Synthesis Verification
 * ============================================================================
 * Verification of synthesized quantum circuits:
 *   1. Circuit-to-unitary compilation
 *   2. Fidelity computation (average gate fidelity, entanglement fidelity)
 *   3. Distance metrics (diamond norm, Hilbert-Schmidt, operator norm)
 *   4. Circuit equivalence checking
 *   5. Error bound validation
 *   6. Hardware constraint validation
 *   7. Resource limit checking
 *
 * Key References:
 *   Nielsen (2002) PLA 303:249 ? Average gate fidelity
 *   Gilchrist et al. (2005) PRA 71:062310 ? Distance measures
 *   Watrous (2018): Theory of Quantum Information
 *   Markov & Shi (2008) SIAM J.Comp. 38(3):963-981
 * ============================================================================ */

#include "qgs_verify.h"
#include "qgs_core.h"
#include "qgs_decompose.h"
#include "qgs_solovay.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* qa(size_t sz) { void* p=calloc(1,sz); if(!p)abort(); return p; }

/* ============================================================================
 * Circuit-to-Unitary Compilation
 * ============================================================================ */

QGSMatrix* qgs_verify_compile_unitary(const QGSCircuit* circuit) {
    /* Reuse circuit_unitary from core */
    return qgs_circuit_unitary(circuit);
}

QGSMatrix* qgs_verify_compile_unitary_chunked(const QGSCircuit* circuit,
                                                int chunk_size) {
    if (!circuit || circuit->num_qubits <= 0) return NULL;
    /* For large circuits, use tensor network contraction.
     * This implementation provides a simplified chunked approach
     * that processes gates in blocks. */
    int d = 1 << circuit->num_qubits;
    QGSMatrix* U = qgs_matrix_create_identity(d);
    QGSMatrix* temp = qgs_matrix_create(d);

    int chunk_count = (circuit->num_gates + chunk_size - 1) / chunk_size;
    for (int c = 0; c < chunk_count; c++) {
        int start = c * chunk_size;
        int end = (c + 1) * chunk_size;
        if (end > circuit->num_gates) end = circuit->num_gates;

        /* Compile this chunk */
        QGSMatrix* chunkU = qgs_matrix_create_identity(d);
        for (int g = start; g < end; g++) {
            QGSGate* gate = circuit->gates[g];
            QGSMatrix* expanded = qgs_matrix_create(d);
            qgs_matrix_expand(expanded, gate->matrix, &gate->qubits,
                              circuit->num_qubits);
            qgs_matrix_mul(temp, chunkU, expanded);
            for (int i = 0; i < d * d; i++) chunkU->data[i] = temp->data[i];
            qgs_matrix_free(expanded);
        }
        /* Multiply chunk into global U */
        qgs_matrix_mul(temp, U, chunkU);
        for (int i = 0; i < d * d; i++) U->data[i] = temp->data[i];
        qgs_matrix_free(chunkU);
    }
    qgs_matrix_free(temp);
    U->is_unitary = true;
    return U;
}

/* ============================================================================
 * Fidelity and Distance Computation
 * ============================================================================ */

double qgs_verify_entanglement_fidelity(const QGSMatrix* U,
                                         const QGSMatrix* V) {
    /* Entanglement fidelity: F_e(U,V) = |Tr(U?V)|? / d?
     * This is the probability that a maximally entangled state
     * survives the process. */
    if (!U || !V || U->dimension != V->dimension) return 0.0;
    int d = U->dimension;
    QGSComplex tr = 0.0 + 0.0 * I;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            tr = qgs_complex_add(tr,
                qgs_complex_mul(qgs_complex_conj(U->data[j*d+i]),
                                V->data[j*d+i]));
    double abs_sq = creal(tr)*creal(tr) + cimag(tr)*cimag(tr);
    return abs_sq / ((double)d * (double)d);
}

double qgs_verify_average_fidelity(const QGSMatrix* U,
                                    const QGSMatrix* V) {
    /* Average gate fidelity:
     * F_avg(U,V) = (d ? F_e(U,V) + 1) / (d + 1)
     * where F_e is the entanglement fidelity.
     * Reference: Nielsen (2002) eq. (10) */
    double Fe = qgs_verify_entanglement_fidelity(U, V);
    int d = U ? U->dimension : 2;
    return (d * Fe + 1.0) / (d + 1.0);
}

double qgs_verify_diamond_norm(const QGSMatrix* U, const QGSMatrix* V) {
    /* Diamond norm distance between unitary channels:
     * ||U - V||_? = 2 ?(1 - F_e(U,V))
     * This is the exact diamond norm for unitary differences.
     * Reference: Watrous (2018) Theorem 3.55 */
    double Fe = qgs_verify_entanglement_fidelity(U, V);
    double val = 1.0 - Fe;
    if (val < 0.0) val = 0.0;
    return 2.0 * sqrt(val);
}

double qgs_verify_hs_distance(const QGSMatrix* U, const QGSMatrix* V) {
    /* Hilbert-Schmidt (Frobenius) distance:
     * ||U - V||_HS = ?(Tr[(U-V)?(U-V)]) */
    if (!U || !V || U->dimension != V->dimension) return 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < U->dimension * U->dimension; i++) {
        QGSComplex diff = qgs_complex_sub(U->data[i], V->data[i]);
        double a = qgs_complex_abs(diff);
        sum_sq += a * a;
    }
    return sqrt(sum_sq);
}

double qgs_verify_operator_distance(const QGSMatrix* U, const QGSMatrix* V) {
    /* Operator norm distance:
     * ||U - V||_op = ?_max(U - V), the largest singular value */
    if (!U || !V || U->dimension != V->dimension) return 0.0;
    int d = U->dimension;
    QGSMatrix* diff = qgs_matrix_create(d);
    for (int i = 0; i < d * d; i++)
        diff->data[i] = qgs_complex_sub(U->data[i], V->data[i]);
    double norm = qgs_matrix_operator_norm(diff);
    qgs_matrix_free(diff);
    return norm;
}

/* ============================================================================
 * Circuit Equivalence Checking
 * ============================================================================ */

bool qgs_verify_circuits_equivalent(const QGSCircuit* a,
                                     const QGSCircuit* b,
                                     double tolerance) {
    if (!a || !b) return false;
    /* Compile both to unitaries and compare */
    QGSMatrix* Ua = qgs_circuit_unitary(a);
    QGSMatrix* Ub = qgs_circuit_unitary(b);
    if (!Ua || !Ub) {
        if (Ua) qgs_matrix_free(Ua);
        if (Ub) qgs_matrix_free(Ub);
        return false;
    }
    bool eq = qgs_is_equivalent(Ua, Ub, tolerance);
    qgs_matrix_free(Ua);
    qgs_matrix_free(Ub);
    return eq;
}

bool qgs_verify_randomized_equivalence(const QGSCircuit* a,
                                        const QGSCircuit* b,
                                        int num_samples, double tolerance) {
    if (!a || !b) return false;
    /* Probabilistic verification using random states.
     * Generate random pure states, evolve through both circuits,
     * compare output states. */
    int d = 1 << ((a->num_qubits > b->num_qubits) ? a->num_qubits : b->num_qubits);
    QGSMatrix* Ua = qgs_circuit_unitary(a);
    QGSMatrix* Ub = qgs_circuit_unitary(b);

    if (!Ua || !Ub) {
        if (Ua) qgs_matrix_free(Ua);
        if (Ub) qgs_matrix_free(Ub);
        return false;
    }

    for (int s = 0; s < num_samples; s++) {
        /* Generate random state vector */
        QGSComplex* psi = (QGSComplex*)qa(d * sizeof(QGSComplex));
        double norm_sq = 0.0;
        for (int i = 0; i < d; i++) {
            double re = (double)rand()/(double)RAND_MAX - 0.5;
            double im = (double)rand()/(double)RAND_MAX - 0.5;
            psi[i] = re + im * I;
            norm_sq += re*re + im*im;
        }
        double inv_norm = 1.0 / sqrt(norm_sq);
        for (int i = 0; i < d; i++) psi[i] = qgs_complex_from_polar(
            qgs_complex_abs(psi[i]) * inv_norm,
            atan2(cimag(psi[i]), creal(psi[i])));

        /* Evolve: psi_a = Ua |??, psi_b = Ub |?? */
        QGSComplex* psi_a = (QGSComplex*)qa(d * sizeof(QGSComplex));
        QGSComplex* psi_b = (QGSComplex*)qa(d * sizeof(QGSComplex));
        for (int i = 0; i < d; i++) {
            QGSComplex sum_a = 0.0 + 0.0 * I;
            QGSComplex sum_b = 0.0 + 0.0 * I;
            for (int j = 0; j < d; j++) {
                sum_a = qgs_complex_add(sum_a,
                    qgs_complex_mul(Ua->data[i*d+j], psi[j]));
                sum_b = qgs_complex_add(sum_b,
                    qgs_complex_mul(Ub->data[i*d+j], psi[j]));
            }
            psi_a[i] = sum_a; psi_b[i] = sum_b;
        }

        /* Compute overlap |??_a|?_b?|? */
        QGSComplex overlap = 0.0 + 0.0 * I;
        for (int i = 0; i < d; i++)
            overlap = qgs_complex_add(overlap,
                qgs_complex_mul(qgs_complex_conj(psi_a[i]), psi_b[i]));
        double fidelity = creal(overlap)*creal(overlap) +
                         cimag(overlap)*cimag(overlap);
        if (fidelity < 1.0 - tolerance) {
            free(psi); free(psi_a); free(psi_b);
            qgs_matrix_free(Ua); qgs_matrix_free(Ub);
            return false;
        }
        free(psi); free(psi_a); free(psi_b);
    }
    qgs_matrix_free(Ua); qgs_matrix_free(Ub);
    return true;
}

/* ============================================================================
 * Error Bound Verification
 * ============================================================================ */

bool qgs_verify_error_bound(const QGSSynthesisResult* result, double slack) {
    if (!result) return false;
    /* Check: achieved_error ? error_bound ? (1 + slack) */
    double allowed = result->error_bound * (1.0 + slack);
    return result->achieved_error <= allowed;
}

double qgs_verify_worst_case_error(const QGSMatrix* target,
                                     const QGSMatrix* actual) {
    /* Worst-case error over all input states:
     * max_{|??} ||U_target|?? - U_actual|??|| = ||U_target - U_actual||_op */
    return qgs_verify_operator_distance(target, actual);
}

/* ============================================================================
 * Circuit Property Validation
 * ============================================================================ */

int qgs_validate_circuit_hardware(const QGSCircuit* circuit,
                                   const int connectivity[64][64],
                                   int num_physical) {
    if (!circuit || !connectivity) return -1;
    int violations = 0;
    for (int g = 0; g < circuit->num_gates; g++) {
        QGSGate* gate = circuit->gates[g];
        /* Check qubit index bounds */
        for (int q = 0; q < gate->qubits.num_qubits; q++) {
            if (gate->qubits.indices[q] >= num_physical) {
                violations++;
                break;
            }
        }
        /* Check two-qubit gate connectivity */
        if (gate->qubits.num_qubits == 2) {
            int q0 = gate->qubits.indices[0];
            int q1 = gate->qubits.indices[1];
            if (q0 < num_physical && q1 < num_physical &&
                !connectivity[q0][q1]) {
                violations++;
            }
        }
    }
    return violations;
}

int qgs_validate_gate_set(const QGSCircuit* circuit,
                           const QGSGateSet* allowed) {
    if (!circuit || !allowed) return -1;
    int forbidden = 0;
    for (int g = 0; g < circuit->num_gates; g++) {
        if (!qgs_gateset_contains(allowed, circuit->gates[g]->type)) {
            forbidden++;
        }
    }
    return forbidden;
}

int qgs_validate_resources(const QGSCircuit* circuit,
                            int max_gates, int max_depth, int max_t) {
    if (!circuit) return -1;
    int violations = 0;
    QGSGateCost cost;
    qgs_circuit_cost(circuit, &cost);
    if (cost.gate_count > max_gates) violations++;
    if (cost.circuit_depth > max_depth) violations++;
    if (cost.t_count > max_t) violations++;
    return violations;
}

/* ============================================================================
 * Synthesis Quality Assessment
 * ============================================================================ */

void qgs_assess_synthesis(const QGSSynthesisResult* result) {
    if (!result) { printf("No result to assess\n"); return; }
    printf("======== Synthesis Quality Assessment ========\n");
    printf("Method: %d  Exact: %s  Iterations: %d\n",
           (int)result->method, result->exact ? "YES" : "no", result->iterations);
    printf("\n-- Fidelity Metrics --\n");
    printf("  Average Fidelity:     %.10f\n", result->fidelity);
    printf("  Error Bound (target): %.2e\n", result->error_bound);
    printf("  Achieved Error:       %.2e\n", result->achieved_error);
    printf("  Meets Threshold (1e-6): %s\n",
           qgs_result_meets_threshold(result, 1e-6) ? "YES" : "NO");

    if (result->target && result->actual) {
        double Fe = qgs_verify_entanglement_fidelity(result->target, result->actual);
        double Dd = qgs_verify_diamond_norm(result->target, result->actual);
        double Dhs = qgs_verify_hs_distance(result->target, result->actual);
        printf("\n-- Detailed Distances --\n");
        printf("  Entanglement Fidelity: %.10f\n", Fe);
        printf("  Diamond Norm:          %.2e\n", Dd);
        printf("  Hilbert-Schmidt Dist:  %.2e\n", Dhs);
    }

    if (result->circuit) {
        printf("\n-- Circuit Statistics --\n");
        printf("  Qubits: %d  Gates: %d\n",
               result->circuit->num_qubits, result->circuit->num_gates);
        QGSGateCost cost;
        qgs_circuit_cost(result->circuit, &cost);
        printf("  T-count: %d  CNOT-count: %d  Single-qubit: %d\n",
               cost.t_count, cost.cnot_count, cost.single_count);
        printf("  Depth: %d  Composite cost: %.1f\n",
               cost.circuit_depth, cost.composite_cost);
    }

    /* Quality rating */
    printf("\n-- Quality Rating --\n");
    if (result->fidelity > 0.9999999999) printf("  ?????  EXCELLENT (fidelity > 1-1e-10)\n");
    else if (result->fidelity > 0.999999) printf("  ?????  VERY GOOD (fidelity > 1-1e-6)\n");
    else if (result->fidelity > 0.999) printf("  ?????  GOOD (fidelity > 1-1e-3)\n");
    else if (result->fidelity > 0.99) printf("  ?????  FAIR (fidelity > 0.99)\n");
    else printf("  ?????  POOR (fidelity < 0.99)\n");
    printf("================================================\n");
}

void qgs_benchmark_methods(const QGSMatrix* target,
                            QGSSynthesisConfig** configs,
                            int num_configs,
                            QGSSynthesisResult** results_out) {
    if (!target || !configs || !results_out || num_configs <= 0) return;
    printf("=== Benchmark: %d synthesis methods on %dx%d target ===\n",
           num_configs, target->dimension, target->dimension);

    for (int i = 0; i < num_configs; i++) {
        printf("\n-- Method %d: type=%d, cost=%d --\n",
               i, (int)configs[i]->method, (int)configs[i]->cost_metric);

        /* Select synthesis method */
        QGSSynthesisResult* r = NULL;
        switch (configs[i]->method) {
            case QGS_METHOD_SOLOVAY_KITAEV:
                r = qgs_solovay_kitaev(target, configs[i]); break;
            case QGS_METHOD_CSD:
                r = qgs_result_create();
                r->target = qgs_matrix_clone(target);
                r->circuit = qgs_csd_synthesis(target, configs[i]);
                if (r->circuit) {
                    r->actual = qgs_circuit_unitary(r->circuit);
                    r->fidelity = qgs_fidelity_average(target, r->actual);
                }
                r->method = QGS_METHOD_CSD;
                break;
            case QGS_METHOD_QSD:
                r = qgs_result_create();
                r->target = qgs_matrix_clone(target);
                r->circuit = qgs_qsd_synthesis(target, configs[i]);
                if (r->circuit) {
                    r->actual = qgs_circuit_unitary(r->circuit);
                    r->fidelity = qgs_fidelity_average(target, r->actual);
                }
                r->method = QGS_METHOD_QSD;
                break;
            default:
                r = qgs_result_create();
                r->target = qgs_matrix_clone(target);
                r->circuit = qgs_circuit_create(qgs_log2(target->dimension), 1);
                r->method = (QGSSynthesisMethod)configs[i]->method;
                break;
        }
        results_out[i] = r;
        qgs_result_print(r);
    }
    printf("\n=== Benchmark Complete ===\n");
}

