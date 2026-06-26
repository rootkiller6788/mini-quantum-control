#ifndef QGS_CORE_H
#define QGS_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>

#ifndef I
#define I _Complex_I
#endif

/* ============================================================================
 * Quantum Gate Synthesis ? Core Types and Utilities
 *
 * Quantum gate synthesis decomposes arbitrary unitary operations U ? U(2?)
 * into sequences of elementary gates from a universal gate set.
 *
 * Key References:
 *   Nielsen & Chuang (2010): Quantum Computation and Quantum Information
 *   Dawson & Nielsen (2006): Solovay-Kitaev Algorithm
 *   Shende, Bullock & Markov (2006): Synthesis of Quantum Logic Circuits
 * ============================================================================ */

#define QGS_PI    3.14159265358979323846
#define QGS_PI_2  1.57079632679489661923
#define QGS_PI_4  0.78539816339744830962
#define QGS_SQRT2 1.41421356237309504880
#define QGS_INV_SQRT2 0.70710678118654752440
#define QGS_EPS   1e-12

typedef double _Complex QGSComplex;

/* ============================================================================
 * Gate Taxonomy
 * ============================================================================ */

typedef enum {
    QGS_GATE_SINGLE   = 0,
    QGS_GATE_TWO      = 1,
    QGS_GATE_THREE    = 2,
    QGS_GATE_MULTI    = 3
} QGSGateArity;

typedef enum {
    QGS_FAMILY_PAULI      = 0,
    QGS_FAMILY_CLIFFORD   = 1,
    QGS_FAMILY_ROTATION   = 2,
    QGS_FAMILY_PHASE      = 3,
    QGS_FAMILY_CONTROLLED = 4,
    QGS_FAMILY_SWAP       = 5,
    QGS_FAMILY_SPECIAL    = 6
} QGSGateFamily;

typedef enum {
    QGS_GATE_I       = 0,  QGS_GATE_X       = 1,
    QGS_GATE_Y       = 2,  QGS_GATE_Z       = 3,
    QGS_GATE_H       = 4,  QGS_GATE_S       = 5,
    QGS_GATE_SDG     = 6,  QGS_GATE_T       = 7,
    QGS_GATE_TDG     = 8,  QGS_GATE_RX      = 9,
    QGS_GATE_RY      = 10, QGS_GATE_RZ      = 11,
    QGS_GATE_CNOT    = 12, QGS_GATE_CZ      = 13,
    QGS_GATE_SWAP    = 14, QGS_GATE_ISWAP   = 15,
    QGS_GATE_TOFFOLI = 16, QGS_GATE_FREDKIN = 17,
    QGS_GATE_U1      = 18, QGS_GATE_U2      = 19,
    QGS_GATE_U3      = 20, QGS_GATE_CUSTOM  = 21
} QGSGateType;

typedef enum {
    QGS_METHOD_EXACT           = 0,
    QGS_METHOD_SOLOVAY_KITAEV  = 1,
    QGS_METHOD_CSD             = 2,
    QGS_METHOD_QSD             = 3,
    QGS_METHOD_GRAY            = 4,
    QGS_METHOD_MEET_MIDDLE     = 5,
    QGS_METHOD_REED_MULLER     = 6,
    QGS_METHOD_MULTIPLEXED     = 7
} QGSSynthesisMethod;

typedef enum {
    QGS_COST_GATE_COUNT  = 0,
    QGS_COST_T_COUNT     = 1,
    QGS_COST_T_DEPTH     = 2,
    QGS_COST_CNOT_COUNT  = 3,
    QGS_COST_CIRC_DEPTH  = 4,
    QGS_COST_COMPOSITE   = 5
} QGSCostMetric;

typedef enum {
    QGS_LIB_CLIFFORD        = 0,
    QGS_LIB_CLIFFORD_T      = 1,
    QGS_LIB_CLIFFORD_T_SQRTX = 2,
    QGS_LIB_V               = 3,
    QGS_LIB_PAULI_ROT       = 4,
    QGS_LIB_IBM             = 5,
    QGS_LIB_CUSTOM          = 6
} QGSLibrary;

/* ============================================================================
 * Core Mathematical Structures
 * ============================================================================ */

typedef struct {
    int* indices;
    int num_qubits;
} QGSQubitSet;

typedef struct {
    QGSComplex* data;
    int dimension;
    int num_qubits;
    bool is_unitary;
} QGSMatrix;

typedef struct {
    QGSGateType type;
    QGSGateFamily family;
    QGSGateArity arity;
    QGSMatrix* matrix;
    QGSQubitSet qubits;
    double* params;
    int num_params;
    char* name;
} QGSGate;

typedef struct {
    QGSGate** gates;
    int num_gates;
    QGSLibrary library;
    bool is_universal;
    int max_arity;
} QGSGateSet;

typedef struct {
    QGSGate** gates;
    int num_gates;
    int capacity;
    int num_qubits;
    QGSCostMetric cost_metric;
} QGSCircuit;

typedef struct {
    QGSCircuit* circuit;
    QGSMatrix* target;
    QGSMatrix* actual;
    double fidelity;
    double error_bound;
    double achieved_error;
    QGSSynthesisMethod method;
    int iterations;
    bool exact;
} QGSSynthesisResult;

typedef struct {
    int gate_count;
    int t_count;
    int t_depth;
    int cnot_count;
    int single_count;
    int circuit_depth;
    int swap_count;
    double composite_cost;
} QGSGateCost;

typedef struct {
    QGSLibrary library;
    QGSSynthesisMethod method;
    QGSCostMetric cost_metric;
    double epsilon;
    int max_depth;
    int max_gates;
    bool ancilla_allowed;
    bool optimize_t_count;
    bool topology_aware;
    int connectivity_graph[64][64];
    int num_physical_qubits;
} QGSSynthesisConfig;

/* ============================================================================
 * Core API: Gate Creation
 * ============================================================================ */

QGSGate* qgs_gate_create(QGSGateType type, int num_qubits);
void qgs_gate_free(QGSGate* gate);
QGSGate* qgs_gate_clone(const QGSGate* gate);
const char* qgs_gate_name(QGSGateType type);

QGSGate* qgs_gate_I(void);
QGSGate* qgs_gate_X(void);
QGSGate* qgs_gate_Y(void);
QGSGate* qgs_gate_Z(void);
QGSGate* qgs_gate_H(void);
QGSGate* qgs_gate_S(void);
QGSGate* qgs_gate_Sdg(void);
QGSGate* qgs_gate_T(void);
QGSGate* qgs_gate_Tdg(void);
QGSGate* qgs_gate_RX(double theta);
QGSGate* qgs_gate_RY(double theta);
QGSGate* qgs_gate_RZ(double theta);
QGSGate* qgs_gate_U1(double lambda);
QGSGate* qgs_gate_U2(double phi, double lambda);
QGSGate* qgs_gate_U3(double theta, double phi, double lambda);

QGSGate* qgs_gate_CNOT(void);
QGSGate* qgs_gate_CZ(void);
QGSGate* qgs_gate_SWAP(void);
QGSGate* qgs_gate_iSWAP(void);
QGSGate* qgs_gate_controlled(const QGSGate* base);

QGSGate* qgs_gate_Toffoli(void);
QGSGate* qgs_gate_Fredkin(void);

QGSGate* qgs_gate_custom(const QGSMatrix* matrix);

QGSGateArity qgs_gate_arity(QGSGateType type);
double qgs_gate_cost(const QGSGate* gate, QGSCostMetric metric);
bool qgs_gate_is_clifford(const QGSGate* gate);
bool qgs_gate_is_pauli(const QGSGate* gate);
void qgs_gate_print(const QGSGate* gate);

/* ============================================================================
 * Core API: Matrix Operations
 * ============================================================================ */

QGSMatrix* qgs_matrix_create(int dimension);
QGSMatrix* qgs_matrix_create_identity(int dimension);
void qgs_matrix_free(QGSMatrix* mat);
QGSMatrix* qgs_matrix_clone(const QGSMatrix* mat);
void qgs_matrix_set_element(QGSMatrix* mat, int row, int col, QGSComplex val);
QGSComplex qgs_matrix_get_element(const QGSMatrix* mat, int row, int col);
void qgs_matrix_mul(QGSMatrix* result, const QGSMatrix* a, const QGSMatrix* b);
void qgs_matrix_kron(QGSMatrix* result, const QGSMatrix* a, const QGSMatrix* b);
void qgs_matrix_adjoint(QGSMatrix* result, const QGSMatrix* mat);
QGSComplex qgs_matrix_trace(const QGSMatrix* mat);
bool qgs_matrix_is_unitary(const QGSMatrix* mat, double tol);
bool qgs_matrix_is_hermitian(const QGSMatrix* mat, double tol);
double qgs_matrix_frobenius_norm(const QGSMatrix* mat);
double qgs_matrix_operator_norm(const QGSMatrix* mat);
void qgs_matrix_expand(QGSMatrix* result, const QGSMatrix* small,
                        const QGSQubitSet* qubits, int total_qubits);
void qgs_matrix_print(const QGSMatrix* mat);

/* ============================================================================
 * Core API: Circuit Operations
 * ============================================================================ */

QGSCircuit* qgs_circuit_create(int num_qubits, int initial_capacity);
void qgs_circuit_free(QGSCircuit* circuit);
void qgs_circuit_append(QGSCircuit* circuit, const QGSGate* gate);
void qgs_circuit_insert(QGSCircuit* circuit, int position, const QGSGate* gate);
void qgs_circuit_remove(QGSCircuit* circuit, int position);
QGSCircuit* qgs_circuit_clone(const QGSCircuit* circuit);
QGSCircuit* qgs_circuit_concat(const QGSCircuit* a, const QGSCircuit* b);
QGSCircuit* qgs_circuit_inverse(const QGSCircuit* circuit);
QGSMatrix* qgs_circuit_unitary(const QGSCircuit* circuit);
void qgs_circuit_cost(const QGSCircuit* circuit, QGSGateCost* cost);
void qgs_circuit_print(const QGSCircuit* circuit);

/* ============================================================================
 * Core API: Gate Set Management
 * ============================================================================ */

QGSGateSet* qgs_gateset_create(QGSLibrary library);
void qgs_gateset_free(QGSGateSet* gs);
void qgs_gateset_add_gate(QGSGateSet* gs, const QGSGate* gate);
bool qgs_gateset_contains(const QGSGateSet* gs, QGSGateType type);
bool qgs_gateset_is_universal(const QGSGateSet* gs);
int qgs_gateset_rank(const QGSGateSet* gs);
void qgs_gateset_print(const QGSGateSet* gs);

/* ============================================================================
 * Core API: Synthesis Configuration
 * ============================================================================ */

QGSSynthesisConfig* qgs_config_create(void);
void qgs_config_free(QGSSynthesisConfig* config);
void qgs_config_set_defaults(QGSSynthesisConfig* config);
void qgs_config_print(const QGSSynthesisConfig* config);

/* ============================================================================
 * Core API: Fidelity and Distance
 * ============================================================================ */

double qgs_fidelity_average(const QGSMatrix* U, const QGSMatrix* V);
double qgs_fidelity_process(const QGSMatrix* U, const QGSMatrix* V);
double qgs_distance_diamond(const QGSMatrix* U, const QGSMatrix* V);
double qgs_distance_hilbert_schmidt(const QGSMatrix* U, const QGSMatrix* V);
double qgs_distance_operator(const QGSMatrix* U, const QGSMatrix* V);
bool qgs_is_equivalent(const QGSMatrix* U, const QGSMatrix* V, double tol);

/* ============================================================================
 * Core API: Utilities
 * ============================================================================ */

QGSComplex qgs_complex_mul(QGSComplex a, QGSComplex b);
QGSComplex qgs_complex_add(QGSComplex a, QGSComplex b);
QGSComplex qgs_complex_sub(QGSComplex a, QGSComplex b);
QGSComplex qgs_complex_conj(QGSComplex a);
double qgs_complex_abs(QGSComplex a);
QGSComplex qgs_complex_exp(QGSComplex a);
QGSComplex qgs_complex_from_polar(double r, double theta);
int qgs_bit_reverse(int x, int num_bits);
int qgs_gray_code(int n);
bool qgs_is_power_of_two(int n);
int qgs_log2(int n);
double qgs_random_uniform(void);
double qgs_random_gaussian(void);

QGSSynthesisResult* qgs_result_create(void);
void qgs_result_free(QGSSynthesisResult* result);
void qgs_result_print(const QGSSynthesisResult* result);
bool qgs_result_meets_threshold(const QGSSynthesisResult* result, double eps);

#endif /* QGS_CORE_H */
