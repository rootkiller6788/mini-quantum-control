#ifndef QEC_STABILIZER_H
#define QEC_STABILIZER_H

#include "qec_core.h"

/* ============================================================================
 * Stabilizer Formalism — L2/L3/L5
 *
 * The stabilizer formalism (Gottesman 1997) is the mathematical
 * framework underpinning most QEC codes. A stabilizer group S is
 * an abelian subgroup of the Pauli group P_n with -I ∉ S.
 *
 * The codespace C(S) = {|ψ⟩ : g|ψ⟩ = |ψ⟩ ∀ g ∈ S}
 * has dimension dim(C(S)) = 2^{n - |generators|}.
 *
 * Key references:
 *   Gottesman (1997): Stabilizer codes and quantum error correction
 *   Aaronson & Gottesman (2004): Improved simulation of stabilizer circuits
 *   Calderbank et al. (1998): Quantum error correction via codes over GF(4)
 * ============================================================================ */

/* ============================================================================
 * L3: Stabilizer Group
 * ============================================================================ */

typedef struct {
    QECPauliString** generators;
    int n_generators;
    int n_qubits;
    bool is_abelian;
    bool has_no_minus_identity;
} QECStabilizerGroup;

/* ============================================================================
 * L3: Symplectic Vector Space (GF(2)^{2n})
 * ============================================================================ */

typedef struct {
    int* x_part;
    int* z_part;
    int  n_qubits;
} QECSymplecticVector;

/* ============================================================================
 * L3: Check Matrix Construction
 * ============================================================================ */

QECCheckMatrix* qec_check_matrix_create(int n_qubits, int n_stabs);
void            qec_check_matrix_free(QECCheckMatrix* H);
void            qec_check_matrix_set_stabilizer(QECCheckMatrix* H, int row,
                                                 const QECSymplecticVector* v);
bool            qec_check_matrix_is_css(const QECCheckMatrix* H);
int             qec_symplectic_inner(const QECSymplecticVector* a,
                                      const QECSymplecticVector* b);

/* Conversion between Pauli strings and symplectic vectors */
QECSymplecticVector* qec_symplectic_from_pauli(const QECPauliString* ps);
QECPauliString*      qec_symplectic_to_pauli(const QECSymplecticVector* v,
                                               int phase);
void                 qec_symplectic_free(QECSymplecticVector* v);
QECSymplecticVector* qec_symplectic_create(int n_qubits);

/* ============================================================================
 * L3: Normalizer N(S) and Logical Operators
 * ============================================================================ */

int  qec_normalizer_count_logical(const QECStabilizerGroup* S);
void qec_normalizer_find_logical_x(const QECStabilizerGroup* S,
                                     QECPauliString* out, int logical_index);
void qec_normalizer_find_logical_z(const QECStabilizerGroup* S,
                                     QECPauliString* out, int logical_index);

/* ============================================================================
 * L5: Tableau Operations (Gottesman-Knill Theorem)
 *
 * The stabilizer tableau efficiently tracks stabilizer states under
 * Clifford operations. Each operation updates the tableau in O(n^2)
 * or O(n) time, enabling efficient classical simulation.
 *
 * Theorem (Gottesman-Knill): Any quantum circuit composed of
 * Clifford gates (H, S, CNOT), Pauli measurements, and state
 * preparation in the computational basis can be simulated
 * classically in O(n^2) time per gate.
 * ============================================================================ */

QECTableau*  qec_tableau_create(int n_qubits);
void         qec_tableau_free(QECTableau* tab);
QECTableau*  qec_tableau_clone(const QECTableau* tab);
void         qec_tableau_set_identity(QECTableau* tab);

void qec_tableau_h(QECTableau* tab, int qubit);
void qec_tableau_s(QECTableau* tab, int qubit);
void qec_tableau_cnot(QECTableau* tab, int control, int target);
void qec_tableau_cz(QECTableau* tab, int q1, int q2);
void qec_tableau_swap(QECTableau* tab, int q1, int q2);
void qec_tableau_x(QECTableau* tab, int qubit);
void qec_tableau_y(QECTableau* tab, int qubit);
void qec_tableau_z(QECTableau* tab, int qubit);

int  qec_tableau_measure(QECTableau* tab, int qubit);
QECStateVector* qec_tableau_to_state(const QECTableau* tab);
bool qec_tableau_is_stabilizer_state(const QECTableau* tab);

/* ============================================================================
 * L2: Stabilizer Group Construction API
 * ============================================================================ */

QECStabilizerGroup* qec_stabilizer_group_create(int n_qubits, int n_generators);
void                qec_stabilizer_group_free(QECStabilizerGroup* S);
void                qec_stabilizer_group_add_generator(QECStabilizerGroup* S,
                                                       const QECPauliString* g,
                                                       int index);
bool                qec_stabilizer_group_is_abelian(const QECStabilizerGroup* S);
bool                qec_stabilizer_group_contains(const QECStabilizerGroup* S,
                                                    const QECPauliString* p);
int                 qec_stabilizer_group_rank(const QECStabilizerGroup* S);
void                qec_stabilizer_group_print(const QECStabilizerGroup* S);

/* ============================================================================
 * L5: Code Distance Computation
 * ============================================================================ */

int qec_stabilizer_code_distance(const QECStabilizerGroup* S,
                                  const QECCheckMatrix* H);
int qec_stabilizer_min_weight_logical(const QECStabilizerGroup* S);

/* ============================================================================
 * L5: CSS Code Construction
 *
 * Theorem (Calderbank-Shor-Steane): Given two classical linear codes
 * C1 = [n, k1, d1] and C2 = [n, k2, d2] with C2⊥ ⊆ C1, there exists a
 * quantum CSS code [[n, k1 + k2 - n, min(d1, d2)]].
 * ============================================================================ */

QECStabilizerGroup* qec_css_construct(const int* H_x, int rows_x, int cols,
                                        const int* H_z, int rows_z);

#endif /* QEC_STABILIZER_H */
