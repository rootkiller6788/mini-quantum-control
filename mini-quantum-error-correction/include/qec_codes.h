#ifndef QEC_CODES_H
#define QEC_CODES_H

#include "qec_core.h"
#include "qec_stabilizer.h"

/* ============================================================================
 * Concrete Quantum Error-Correcting Codes — L1/L6
 *
 * This module implements the canonical QEC codes:
 *
 *   1. 3-qubit repetition code [[3,1,1]] — bit flip protection
 *   2. 3-qubit phase flip code [[3,1,1]] — phase flip protection
 *   3. Shor's 9-qubit code [[9,1,3]] — first QEC code
 *   4. Steane's 7-qubit code [[7,1,3]] — CSS code from [7,4,3] Hamming
 *   5. Five-qubit code [[5,1,3]] — smallest possible code
 *   6. Surface code [[d², 1, d]]
 *   7. Bacon-Shor code [[9,1,3]] — subsystem code
 *
 * Key References:
 *   Shor (1995): Scheme for reducing decoherence in quantum memory
 *   Steane (1996): Multiple-particle interference and quantum error correction
 *   Laflamme et al. (1996): Perfect quantum error correcting code (5-qubit)
 *   Kitaev (2003): Fault-tolerant quantum computation by anyons
 *   Bacon (2006): Operator quantum error-correcting subsystems
 * ============================================================================ */

/* ============================================================================
 * L6: 3-Qubit Repetition Code (Bit Flip Protection)
 *
 * Encoding: |0⟩_L = |000⟩, |1⟩_L = |111⟩
 * Stabilizers: Z₁Z₂, Z₂Z₃
 * Corrects: single X error (bit flip)
 *
 * Syndrome table (s₁=ZZ, s₂=ZZ):
 *   (0,0) = no error
 *   (1,0) = X on qubit 1
 *   (1,1) = X on qubit 2
 *   (0,1) = X on qubit 3
 * ============================================================================ */

QECStabilizerGroup* qec_code_repetition_create(void);
QECStateVector*     qec_code_repetition_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_repetition_syndrome(const QECStateVector* state);
QECDecodeResult     qec_code_repetition_decode(const QECStateVector* state);
QECRecovery         qec_code_repetition_recover(const QECSyndrome* syn);

/* ============================================================================
 * L6: 3-Qubit Phase Flip Code
 *
 * Same as repetition code but in the Hadamard basis:
 * |+⟩_L = |+++⟩, |-⟩_L = |---⟩
 * Stabilizers: X₁X₂, X₂X₃
 * Corrects: single Z error (phase flip)
 * ============================================================================ */

QECStabilizerGroup* qec_code_phaseflip_create(void);
QECStateVector*     qec_code_phaseflip_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_phaseflip_syndrome(const QECStateVector* state);
QECDecodeResult     qec_code_phaseflip_decode(const QECStateVector* state);

/* ============================================================================
 * L6: Shor's 9-Qubit Code [[9,1,3]]
 *
 * Concatenation of 3-qubit phase flip code with 3-qubit bit flip code:
 *   |0⟩_L = (|000⟩ + |111⟩)(|000⟩ + |111⟩)(|000⟩ + |111⟩) / √8
 *   |1⟩_L = (|000⟩ - |111⟩)(|000⟩ - |111⟩)(|000⟩ - |111⟩) / √8
 *
 * 8 stabilizer generators: Z₁Z₂, Z₂Z₃, Z₄Z₅, Z₅Z₆, Z₇Z₈, Z₈Z₉
 *   (bit flip detection within blocks)
 *   X₁X₂X₃X₄X₅X₆, X₄X₅X₆X₇X₈X₉ (phase flip across blocks)
 * Corrects: single-qubit X, Y, or Z error on any physical qubit
 * ============================================================================ */

QECStabilizerGroup* qec_code_shor_create(void);
QECStateVector*     qec_code_shor_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_shor_syndrome(const QECStateVector* state);
QECDecodeResult     qec_code_shor_decode(const QECStateVector* state);
void                qec_code_shor_print(void);

/* ============================================================================
 * L6: Steane's 7-Qubit Code [[7,1,3]]
 *
 * CSS code built from the classical [7,4,3] Hamming code.
 * Stabilizers:
 *   X-check: IIIXXXX, IXXIIXX, XIXIXIX
 *   Z-check: IIIZZZZ, IZZIIZZ, ZIZIZIZ
 *
 * Logical operators:
 *   X_L = XXXXXXX
 *   Z_L = ZZZZZZZ
 * Corrects: any single-qubit Pauli error
 * ============================================================================ */

QECStabilizerGroup* qec_code_steane_create(void);
QECStateVector*     qec_code_steane_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_steane_syndrome(const QECStateVector* state);
QECDecodeResult     qec_code_steane_decode(const QECStateVector* state);
void                qec_code_steane_print(void);

/* Steane code transversal gates */
void qec_code_steane_transversal_h(QECStateVector* state);
void qec_code_steane_transversal_s(QECStateVector* state);
void qec_code_steane_transversal_cnot(QECStateVector* ctrl, QECStateVector* tgt);

/* ============================================================================
 * L6: Five-Qubit Code [[5,1,3]]
 *
 * The smallest possible QEC code that corrects any single-qubit error.
 * Stabilizers (cyclic):
 *   XZZXI, IXZZX, XIXZZ, ZXIXZ
 *
 * Logical operators:
 *   X_L = XXXXX
 *   Z_L = ZZZZZ
 * ============================================================================ */

QECStabilizerGroup* qec_code_five_qubit_create(void);
QECStateVector*     qec_code_five_qubit_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_five_qubit_syndrome(const QECStateVector* state);
QECDecodeResult     qec_code_five_qubit_decode(const QECStateVector* state);
void                qec_code_five_qubit_print(void);

/* ============================================================================
 * L8: Surface Code [[d², 1, d]]
 *
 * Topological QEC code defined on a d×d lattice.
 * Qubits placed on edges, X-type stabilizers on vertices,
 * Z-type stabilizers on plaquettes.
 *
 * Parameters: distance d, n = d² physical qubits (approx),
 * k = 1 logical qubit, threshold ≈ 1% with MWPM decoder.
 *
 * Key features:
 *   - Local stabilizers (weight ≤ 4)
 *   - High threshold (~1% for depolarizing noise)
 *   - Planar layout suitable for superconducting qubits
 * ============================================================================ */

typedef struct {
    int distance;          /* Code distance d */
    int n_qubits;          /* Total physical qubits ≈ d² */
    int n_vertices;        /* Number of X-type (vertex) stabilizers */
    int n_plaquettes;      /* Number of Z-type (plaquette) stabilizers */
    int* qubit_positions;  /* (x, y, orientation) for each qubit, length 3*n */
    int* vertex_qubits;    /* Qubit indices for each vertex stabilizer */
    int* plaquette_qubits; /* Qubit indices for each plaquette stabilizer */

    /* Stabilizer values for tracking errors */
    int* vertex_syndrome;  /* Current X-check syndrome */
    int* plaq_syndrome;    /* Current Z-check syndrome */
} QECSurfaceCode;

QECSurfaceCode*     qec_surface_code_create(int distance);
void                qec_surface_code_free(QECSurfaceCode* sc);
QECStabilizerGroup* qec_surface_code_stabilizers(const QECSurfaceCode* sc);
void                qec_surface_code_apply_x(QECSurfaceCode* sc, int qubit);
void                qec_surface_code_apply_z(QECSurfaceCode* sc, int qubit);
void                qec_surface_code_extract_syndrome(QECSurfaceCode* sc);
int                 qec_surface_code_union_find_decode(QECSurfaceCode* sc);
void                qec_surface_code_print(const QECSurfaceCode* sc);

/* ============================================================================
 * L6: Bacon-Shor Code [[9,1,3]]
 *
 * Subsystem code on a 3×3 lattice. Gauge qubits allow simplified
 * error correction.
 *
 * Gauge group generators:
 *   XX between columns, ZZ between rows
 * ============================================================================ */

QECStabilizerGroup* qec_code_bacon_shor_create(void);
QECStateVector*     qec_code_bacon_shor_encode(const QECQubitState* logical);
QECSyndrome*        qec_code_bacon_shor_syndrome(const QECStateVector* state);

/* ============================================================================
 * L5: General Encoding/Decoding Interface
 * ============================================================================ */

/* Construct any QEC code by family */
QECStabilizerGroup* qec_code_create(QECCodeFamily family);
QECStateVector*     qec_code_encode(QECCodeFamily family,
                                     const QECQubitState* logical);
QECDecodeResult     qec_code_decode(QECCodeFamily family,
                                     const QECStateVector* noisy);
void                qec_code_print(QECCodeFamily family);

/* ============================================================================
 * L4: Knill-Laflamme Condition Verification
 * ============================================================================ */

bool qec_kl_conditions(const QECStabilizerGroup* S,
                        const QECErrorSet* errors,
                        int correctable_weight);

/* ============================================================================
 * L4: Quantum Bounds
 * ============================================================================ */

/* Quantum Hamming bound: Σ_{j=0}^{t} 3^j C(n,j) ≤ 2^{n-k} */
bool qec_hamming_bound_satisfied(int n, int k, int d, double* slack);

/* Quantum Singleton bound (Knill-Laflamme): n - k ≥ 2(d - 1) */
bool qec_singleton_bound_satisfied(int n, int k, int d, double* slack);

/* Quantum Gilbert-Varshamov bound */
bool qec_gv_bound_satisfied(int n, int k, int d, double* slack);

#endif /* QEC_CODES_H */
