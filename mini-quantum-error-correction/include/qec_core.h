#ifndef QEC_CORE_H
#define QEC_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>

/* Ensure I is available */
#ifndef I
#define I _Complex_I
#endif

/* ============================================================================
 * Quantum Error Correction — Core Types and Primitives
 *
 * Quantum Error Correction (QEC) protects quantum information from
 * decoherence and operational errors by encoding logical qubits into
 * the entanglement of multiple physical qubits.
 *
 * Key References:
 *   Shor (1995): Scheme for reducing decoherence in quantum memory
 *   Steane (1996): Error correcting codes in quantum theory
 *   Gottesman (1997): Stabilizer codes and quantum error correction
 *   Nielsen & Chuang (2010): Chapter 10, Quantum Error Correction
 *   Calderbank & Shor (1996): Good quantum error-correcting codes exist
 *   Kitaev (2003): Fault-tolerant quantum computation by anyons
 *   Fowler et al. (2012): Surface codes: Towards practical large-scale
 *     quantum computation
 * ============================================================================ */

/* --- Physical Constants --- */
#define QEC_PI  3.14159265358979323846

/* --- Complex number type --- */
typedef double _Complex QECComplex;

/* ============================================================================
 * L1: Pauli Group Elements
 * The Pauli group P_n = {±1, ±i} × {I, X, Y, Z}^{⊗ n}
 * is the foundation of stabilizer-based QEC.
 * ============================================================================ */

typedef enum {
    QEC_PAULI_I = 0,   /* [[1,0],[0,1]] — identity */
    QEC_PAULI_X = 1,   /* [[0,1],[1,0]] — bit flip */
    QEC_PAULI_Y = 2,   /* [[0,-i],[i,0]] — bit+phase flip */
    QEC_PAULI_Z = 3    /* [[1,0],[0,-1]] — phase flip */
} QECPauli;

/* Pauli matrix in 2x2 representation */
typedef struct {
    QECComplex m[4];   /* Row-major 2x2 matrix */
} QECPauliMatrix;

/* Pauli string on n qubits: P = p_1 ⊗ p_2 ⊗ ... ⊗ p_n */
typedef struct {
    QECPauli* ops;      /* Array of n Pauli operators */
    int n_qubits;       /* Number of qubits */
    int phase;          /* 0=I, 1=-1, 2=i, 3=-i (global phase) */
} QECPauliString;

/* ============================================================================
 * L1: Error Types and Models
 * ============================================================================ */

typedef enum {
    QEC_ERR_X        = 0, /* Bit flip: X|ψ⟩ */
    QEC_ERR_Z        = 1, /* Phase flip: Z|ψ⟩ */
    QEC_ERR_Y        = 2, /* Bit+phase: Y|ψ⟩ = iXZ|ψ⟩ */
    QEC_ERR_DEPOL    = 3, /* Depolarizing: ρ → (1-p)ρ + p/3(XρX+ZρZ+YρY) */
    QEC_ERR_ERASURE  = 4, /* Erasure: qubit lost to |e⟩⟨e| */
    QEC_ERR_COHERENT = 5  /* Coherent error: e^{-iθP} type */
} QECErrorType;

/* Pauli error channel: applies P with probability p */
typedef struct {
    QECErrorType type;
    double p_x;     /* Probability of X error */
    double p_y;     /* Probability of Y error */
    double p_z;     /* Probability of Z error */
} QECErrorChannel;

/* ============================================================================
 * L1: Qubit State Representation
 * ============================================================================ */

/* Pure qubit state |ψ⟩ = α|0⟩ + β|1⟩, α,β ∈ ℂ, |α|²+|β|²=1 */
typedef struct {
    QECComplex alpha;  /* Amplitude for |0⟩ */
    QECComplex beta;   /* Amplitude for |1⟩ */
    bool normalized;
} QECQubitState;

/* Multi-qubit state vector |ψ⟩ ∈ ℂ^(2^n) */
typedef struct {
    QECComplex* amplitudes;  /* Array of 2^n amplitudes */
    int n_qubits;
    int dim;                 /* = 2^n_qubits */
    double norm;
    bool normalized;
} QECStateVector;

/* Density matrix ρ for n qubits (2^n × 2^n) */
typedef struct {
    QECComplex* data;   /* Row-major, 2^n × 2^n */
    int n_qubits;
    int dim;
    double trace;
    double purity;
} QECDensityMatrix;

/* ============================================================================
 * L1: Quantum Error-Correcting Code Parameters
 * ============================================================================ */

typedef enum {
    QEC_CODE_SHOR       = 0,  /* Shor's [[9,1,3]] code */
    QEC_CODE_STEANE     = 1,  /* Steane's [[7,1,3]] code */
    QEC_CODE_FIVE_QUBIT = 2,  /* [[5,1,3]] perfect code */
    QEC_CODE_REPETITION = 3,  /* 3-qubit repetition code (bit flip) */
    QEC_CODE_PHASE_FLIP = 4,  /* 3-qubit phase flip code */
    QEC_CODE_CSS        = 5,  /* CSS codes */
    QEC_CODE_SURFACE    = 6,  /* Surface/toric code */
    QEC_CODE_BACON_SHOR = 7,  /* Bacon-Shor subsystem code */
    QEC_CODE_GENERAL    = 8   /* General stabilizer code */
} QECCodeFamily;

/* Code parameters [[n, k, d]]
 * n = physical qubits
 * k = logical qubits
 * d = code distance (corrects t = ⌊(d-1)/2⌋ errors)
 */
typedef struct {
    int n;             /* Physical qubits */
    int k;             /* Logical qubits */
    int d;             /* Code distance */
    QECCodeFamily family;
    const char* name;
} QECCodeParams;

/* ============================================================================
 * L3: Parity Check Matrix (Symplectic Representation)
 *
 * Any Pauli string on n qubits can be represented by two binary
 * vectors (a|b) of length 2n, where a encodes X-type and b encodes
 * Z-type operators.
 *
 * The commutation condition reduces to a symplectic product:
 *   P₁·P₂ = a₁·b₂ ⊕ b₁·a₂ (mod 2)
 * ============================================================================ */

typedef struct {
    int n_qubits;        /* Number of physical qubits */
    int n_stabilizers;   /* Number of stabilizer generators */
    int n_logical_x;     /* Number of logical X operators */
    int n_logical_z;     /* Number of logical Z operators */

    /* Stabilizer check matrix H = (H_x | H_z) dimensions: n_stabilizers × 2n */
    int* H_x;            /* X-part: n_stabilizers × n_qubits (row-major) */
    int* H_z;            /* Z-part: n_stabilizers × n_qubits (row-major) */

    /* Logical operators (optional, for encoding) */
    int* L_x;            /* Logical X: n_logical_x × (2*n_qubits) */
    int* L_z;            /* Logical Z: n_logical_z × (2*n_qubits) */

    /* Whether the matrix represents a valid CSS code (H_x H_z^T = 0) */
    bool is_css;
} QECCheckMatrix;

/* ============================================================================
 * L3: Stabilizer Tableau (Aaronson-Gottesman representation)
 *
 * Used for efficient simulation of stabilizer circuits
 * (Gottesman-Knill theorem). Tableau represents the current
 * stabilizer + destabilizer generators in symplectic form.
 * ============================================================================ */

typedef struct {
    int n_qubits;

    /* Binary tableau: (2n × 2n+1) matrix
     * First n columns: X destabilizers (n × n)
     * Next n columns: Z destabilizers (n × n)
     * Next n columns: X stabilizers (n × n)
     * Next n columns: Z stabilizers (n × n)
     * Last column: phase bits (2n)
     *
     * We store as separate arrays for clarity.
     */
    int* x_dstab;   /* X destabilizer: n × n */
    int* z_dstab;   /* Z destabilizer: n × n */
    int* x_stab;    /* X stabilizer: n × n */
    int* z_stab;    /* Z stabilizer: n × n */
    int* r;         /* Phase bits: 2n (0 or 1 for ± sign) */

    /* Scratch space for measurement simulation */
    int* scratch;
} QECTableau;

/* ============================================================================
 * L3: Clifford Group Operations
 * ============================================================================ */

typedef enum {
    QEC_CLIFF_H = 0,  /* Hadamard H */
    QEC_CLIFF_S = 1,  /* Phase gate S = diag(1,i) */
    QEC_CLIFF_CNOT = 2, /* Controlled-NOT */
    QEC_CLIFF_CZ = 3,   /* Controlled-Z */
    QEC_CLIFF_SWAP = 4, /* SWAP */
    QEC_CLIFF_MEASURE = 5, /* Measurement in Z basis */
    QEC_CLIFF_X = 6,     /* Pauli X */
    QEC_CLIFF_Y = 7,     /* Pauli Y */
    QEC_CLIFF_Z = 8      /* Pauli Z */
} QECCliffordOp;

/* ============================================================================
 * L2: Syndrome and Recovery
 * ============================================================================ */

/* Error syndrome: measurement result of each stabilizer generator
 * s_i ∈ {0, 1} (or {+1, -1} eigenvalue) */
typedef struct {
    int* values;         /* Syndrome bits, length = n_stabilizers */
    int n_stabilizers;
    int weight;          /* Number of non-zero syndrome bits */
} QECSyndrome;

/* Recovery operator: Pauli correction to apply */
typedef struct {
    QECPauliString* correction;  /* Correction Pauli string */
    double       confidence;     /* Decoding confidence (0-1) */
    bool         success;        /* Whether decoding succeeded */
} QECRecovery;

/* ============================================================================
 * L4: Knill-Laflamme Conditions
 *
 * A quantum code with projector Π onto the codespace can correct
 * errors {E_a} iff:
 *   Π E_a† E_b Π = C_{ab} Π
 * where C_{ab} is a Hermitian matrix (independent of the state).
 * ============================================================================ */

/* Error set for evaluating KL conditions */
typedef struct {
    QECPauliString* errors;  /* Array of error operators */
    int n_errors;            /* Number of errors in set */
    int n_qubits;            /* Qubits per error string */
} QECErrorSet;

/* KL condition matrix C_{ab} (n_errors × n_errors, complex) */
typedef struct {
    QECComplex* C;       /* Row-major matrix */
    int n_errors;        /* Dimension */
    bool satisfied;        /* Whether C_{ab} is proportional to identity
                              for each pair with a,b in correctable set */
} QECKLMatrix;

/* ============================================================================
 * L4: Quantum Bounds
 * ============================================================================ */

/* Quantum Hamming bound (code existence):
 * n - k ≥ log₂(Σ_{j=0}^{t} 3^j C(n,j))
 * where t = ⌊(d-1)/2⌋
 */
typedef struct {
    int n;             /* Physical qubits */
    int k;             /* Logical qubits desired */
    int d;             /* Distance desired */
    bool achievable;   /* Does the quantum Hamming bound permit this? */
    double redundancy; /* n - k */
    double bound;      /* RHS of the Hamming bound inequality */
} QECQuantumHammingBound;

/* ============================================================================
 * L2: Encoder and Decoder Interfaces
 * ============================================================================ */

/* Encoding circuit: maps k logical qubits to n physical qubits */
typedef struct {
    int n_physical;
    int n_logical;
    QECComplex* encoding_isometry;  /* V: ℂ^(2^k) → ℂ^(2^n) */
    int* circuit_gates;             /* Sequence of Clifford gate operations */
    int n_gates;
} QECEncoder;

/* Decoding result */
typedef struct {
    QECRecovery recovery;
    QECStateVector* corrected_state;
    double fidelity;      /* Fidelity with ideal state */
    bool logical_error;   /* Whether a logical error occurred */
} QECDecodeResult;

/* ============================================================================
 * Core API: Pauli Operations
 * ============================================================================ */

/* Pauli matrix constructors */
QECPauliMatrix qec_pauli_matrix(QECPauli p);
QECComplex      qec_pauli_trace(const QECPauliMatrix* pm);

/* Pauli string operations */
QECPauliString*  qec_pauli_string_create(int n_qubits);
void             qec_pauli_string_free(QECPauliString* ps);
QECPauliString*  qec_pauli_string_clone(const QECPauliString* ps);
void             qec_pauli_string_set(QECPauliString* ps, int qubit, QECPauli op);
QECPauli         qec_pauli_string_get(const QECPauliString* ps, int qubit);
int              qec_pauli_string_weight(const QECPauliString* ps);
void             qec_pauli_string_print(const QECPauliString* ps);
bool             qec_pauli_string_commute(const QECPauliString* a,
                                           const QECPauliString* b);
QECPauliString*  qec_pauli_string_product(const QECPauliString* a,
                                           const QECPauliString* b);

/* ============================================================================
 * Core API: State Operations
 * ============================================================================ */

QECQubitState     qec_qubit_zero(void);
QECQubitState     qec_qubit_one(void);
QECQubitState     qec_qubit_plus(void);
QECQubitState     qec_qubit_minus(void);
void              qec_qubit_normalize(QECQubitState* qs);
double            qec_qubit_fidelity(const QECQubitState* a, const QECQubitState* b);

/* Multi-qubit state vector */
QECStateVector*   qec_state_create(int n_qubits);
void              qec_state_free(QECStateVector* sv);
void              qec_state_set_basis(QECStateVector* sv, int index);
void              qec_state_set_zero(QECStateVector* sv);
void              qec_state_normalize(QECStateVector* sv);
double            qec_state_norm(const QECStateVector* sv);
QECComplex        qec_state_inner(const QECStateVector* a, const QECStateVector* b);
double            qec_state_fidelity(const QECStateVector* a, const QECStateVector* b);
void              qec_state_print(const QECStateVector* sv);

/* Apply Pauli string to state vector */
void              qec_state_apply_pauli(QECStateVector* sv, const QECPauliString* ps);

/* Density matrix operations */
QECDensityMatrix* qec_dm_create(int n_qubits);
void              qec_dm_free(QECDensityMatrix* dm);
QECDensityMatrix* qec_dm_from_pure(const QECStateVector* sv);
void              qec_dm_apply_channel(QECDensityMatrix* dm,
                                        const QECErrorChannel* ch);

/* ============================================================================
 * Core API: Error Channel Operations
 * ============================================================================ */

void  qec_channel_depolarizing(QECErrorChannel* ch, double p);
void  qec_channel_bit_flip(QECErrorChannel* ch, double p);
void  qec_channel_phase_flip(QECErrorChannel* ch, double p);
void  qec_channel_amplitude_damping(QECErrorChannel* ch, double gamma);
void  qec_apply_error(QECStateVector* sv, QECErrorType err_type, int qubit,
                       double strength);
void  qec_apply_pauli_channel(QECStateVector* sv, const QECErrorChannel* ch);

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

double    qec_complex_abs(QECComplex z);
QECComplex qec_complex_conj(QECComplex z);
QECComplex qec_complex_exp(QECComplex z);
double    qec_random_uniform(void);
double    qec_random_gaussian(void);
int       qec_hamming_weight(int x);
int       qec_bit_count(int x);
int       qec_ilog2(int n);

#endif /* QEC_CORE_H */
