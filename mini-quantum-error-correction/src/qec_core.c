#include "qec_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static void* qec_alloc(size_t size) {
    void* ptr = calloc(1, size);
    if (!ptr) { fprintf(stderr, "QEC: allocation of %zu bytes failed\n", size); abort(); }
    return ptr;
}

static double qec_gauss(void) {
    double u1 = (double)rand() / (double)RAND_MAX;
    double u2 = (double)rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * QEC_PI * u2);
}

/* ============================================================================
 * L1: Pauli Matrix Operations
 * ============================================================================ */

QECPauliMatrix qec_pauli_matrix(QECPauli p) {
    QECPauliMatrix pm;
    switch (p) {
        case QEC_PAULI_I:
            pm.m[0] = 1.0; pm.m[1] = 0.0;
            pm.m[2] = 0.0; pm.m[3] = 1.0;
            break;
        case QEC_PAULI_X:
            pm.m[0] = 0.0; pm.m[1] = 1.0;
            pm.m[2] = 1.0; pm.m[3] = 0.0;
            break;
        case QEC_PAULI_Y:
            pm.m[0] = 0.0; pm.m[1] = -I;
            pm.m[2] = I;   pm.m[3] = 0.0;
            break;
        case QEC_PAULI_Z:
            pm.m[0] = 1.0; pm.m[1] = 0.0;
            pm.m[2] = 0.0; pm.m[3] = -1.0;
            break;
        default:
            pm.m[0] = 1.0; pm.m[1] = 0.0;
            pm.m[2] = 0.0; pm.m[3] = 1.0;
    }
    return pm;
}

QECComplex qec_pauli_trace(const QECPauliMatrix* pm) {
    return pm->m[0] + pm->m[3];
}

/* ============================================================================
 * L3: Pauli String Operations
 * ============================================================================ */

QECPauliString* qec_pauli_string_create(int n_qubits) {
    QECPauliString* ps = (QECPauliString*)qec_alloc(sizeof(QECPauliString));
    ps->ops       = (QECPauli*)qec_alloc(n_qubits * sizeof(QECPauli));
    ps->n_qubits  = n_qubits;
    ps->phase     = 0;
    for (int i = 0; i < n_qubits; i++) ps->ops[i] = QEC_PAULI_I;
    return ps;
}

void qec_pauli_string_free(QECPauliString* ps) {
    if (!ps) return;
    free(ps->ops);
    free(ps);
}

QECPauliString* qec_pauli_string_clone(const QECPauliString* ps) {
    if (!ps) return NULL;
    QECPauliString* c = qec_pauli_string_create(ps->n_qubits);
    for (int i = 0; i < ps->n_qubits; i++) c->ops[i] = ps->ops[i];
    c->phase = ps->phase;
    return c;
}

void qec_pauli_string_set(QECPauliString* ps, int qubit, QECPauli op) {
    if (!ps || qubit < 0 || qubit >= ps->n_qubits) return;
    ps->ops[qubit] = op;
}

QECPauli qec_pauli_string_get(const QECPauliString* ps, int qubit) {
    if (!ps || qubit < 0 || qubit >= ps->n_qubits) return QEC_PAULI_I;
    return ps->ops[qubit];
}

int qec_pauli_string_weight(const QECPauliString* ps) {
    if (!ps) return 0;
    int w = 0;
    for (int i = 0; i < ps->n_qubits; i++)
        if (ps->ops[i] != QEC_PAULI_I) w++;
    return w;
}

/*
 * Pauli commutation rule:
 *   [X, Z] ≠ 0 (anticommute), [X,x]=[Z,z]=[I,*]=0
 * General: two Pauli strings (anti)commute if they (anti)commute
 * at an odd number of positions.
 * Returns true if commute, false if anticommute.
 */
bool qec_pauli_string_commute(const QECPauliString* a, const QECPauliString* b) {
    if (!a || !b || a->n_qubits != b->n_qubits) return false;
    int anticommutes = 0;
    for (int i = 0; i < a->n_qubits; i++) {
        QECPauli p = a->ops[i], q = b->ops[i];
        if (p == QEC_PAULI_I || q == QEC_PAULI_I) continue;
        if (p == q) continue;
        /* Different non-identity Paulis: anticommute */
        anticommutes++;
    }
    return (anticommutes % 2) == 0;
}

/*
 * Product of two Pauli strings (up to phase).
 * P_i * Q_i rules (up to ±1, ±i factors):
 *   I*I=I, I*X=X, I*Y=Y, I*Z=Z
 *   X*X=I, X*Y=iZ, X*Z=-iY
 *   Y*X=-iZ, Y*Y=I, Y*Z=iX
 *   Z*X=iY, Z*Y=-iX, Z*Z=I
 */
QECPauliString* qec_pauli_string_product(const QECPauliString* a,
                                          const QECPauliString* b) {
    if (!a || !b || a->n_qubits != b->n_qubits) return NULL;
    QECPauliString* result = qec_pauli_string_create(a->n_qubits);
    int phase_delta = 0; /* Accumulated phase: each factor i or -i adds to this */
    for (int i = 0; i < a->n_qubits; i++) {
        QECPauli p = a->ops[i], q = b->ops[i];
        if (p == QEC_PAULI_I) { result->ops[i] = q; continue; }
        if (q == QEC_PAULI_I) { result->ops[i] = p; continue; }
        if (p == q) { result->ops[i] = QEC_PAULI_I; continue; }
        /* p ≠ q, both non-I. Determine product via table lookup. */
        static const QECPauli prod[4][4] = {
            /*       I    X    Y    Z */
            /* I */ {QEC_PAULI_I, QEC_PAULI_X, QEC_PAULI_Y, QEC_PAULI_Z},
            /* X */ {QEC_PAULI_X, QEC_PAULI_I, QEC_PAULI_Z, QEC_PAULI_Y},
            /* Y */ {QEC_PAULI_Y, QEC_PAULI_Z, QEC_PAULI_I, QEC_PAULI_X},
            /* Z */ {QEC_PAULI_Z, QEC_PAULI_Y, QEC_PAULI_X, QEC_PAULI_I}
        };
        static const int phase_table[4][4] = {
            {0, 0, 0, 0},
            {0, 0, 1, 3},  /* X*Y=+iZ, X*Z=-iY → phase_delta +1 mod4, +3 mod4 */
            {0, 3, 0, 1},  /* Y*X=-iZ, Y*Z=+iX */
            {0, 1, 3, 0}   /* Z*X=+iY, Z*Y=-iX */
        };
        result->ops[i] = prod[p][q];
        phase_delta = (phase_delta + phase_table[p][q]) % 4;
    }
    result->phase = (a->phase + b->phase + phase_delta) % 4;
    return result;
}

void qec_pauli_string_print(const QECPauliString* ps) {
    if (!ps) return;
    const char* labels[] = {"I", "X", "Y", "Z"};
    const char* ph[]     = {"", "-", "i", "-i"};
    printf("%s", ph[ps->phase]);
    for (int i = 0; i < ps->n_qubits; i++)
        printf("%s", labels[ps->ops[i]]);
}

/* ============================================================================
 * L1: Single-Qubit States
 * ============================================================================ */

QECQubitState qec_qubit_zero(void) {
    QECQubitState qs = {1.0 + 0.0 * I, 0.0 + 0.0 * I, true};
    return qs;
}

QECQubitState qec_qubit_one(void) {
    QECQubitState qs = {0.0 + 0.0 * I, 1.0 + 0.0 * I, true};
    return qs;
}

QECQubitState qec_qubit_plus(void) {
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    QECQubitState qs = {inv_sqrt2 + 0.0 * I, inv_sqrt2 + 0.0 * I, true};
    return qs;
}

QECQubitState qec_qubit_minus(void) {
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    QECQubitState qs = {inv_sqrt2 + 0.0 * I, -inv_sqrt2 + 0.0 * I, true};
    return qs;
}

void qec_qubit_normalize(QECQubitState* qs) {
    if (!qs) return;
    double n = sqrt(creal(qs->alpha) * creal(qs->alpha) +
                    cimag(qs->alpha) * cimag(qs->alpha) +
                    creal(qs->beta)  * creal(qs->beta)  +
                    cimag(qs->beta)  * cimag(qs->beta));
    if (n < 1e-30) return;
    qs->alpha /= n;
    qs->beta  /= n;
    qs->normalized = true;
}

double qec_qubit_fidelity(const QECQubitState* a, const QECQubitState* b) {
    if (!a || !b) return 0.0;
    QECComplex ip = conj(a->alpha) * b->alpha + conj(a->beta) * b->beta;
    double abs_ip = qec_complex_abs(ip);
    return abs_ip * abs_ip;
}

/* ============================================================================
 * L1: Multi-Qubit State Vector
 * ============================================================================ */

QECStateVector* qec_state_create(int n_qubits) {
    QECStateVector* sv = (QECStateVector*)qec_alloc(sizeof(QECStateVector));
    sv->n_qubits   = n_qubits;
    sv->dim        = 1 << n_qubits;
    sv->amplitudes = (QECComplex*)qec_alloc(sv->dim * sizeof(QECComplex));
    sv->norm       = 0.0;
    sv->normalized = false;
    return sv;
}

void qec_state_free(QECStateVector* sv) {
    if (!sv) return;
    free(sv->amplitudes);
    free(sv);
}

void qec_state_set_basis(QECStateVector* sv, int index) {
    if (!sv || index < 0 || index >= sv->dim) return;
    for (int i = 0; i < sv->dim; i++)
        sv->amplitudes[i] = (i == index) ? (1.0 + 0.0 * I) : (0.0 + 0.0 * I);
    sv->norm = 1.0;
    sv->normalized = true;
}

void qec_state_set_zero(QECStateVector* sv) {
    if (!sv) return;
    for (int i = 0; i < sv->dim; i++)
        sv->amplitudes[i] = 0.0 + 0.0 * I;
    sv->norm = 0.0;
    sv->normalized = false;
}

void qec_state_normalize(QECStateVector* sv) {
    if (!sv) return;
    double nrm = qec_state_norm(sv);
    if (nrm < 1e-30) return;
    for (int i = 0; i < sv->dim; i++)
        sv->amplitudes[i] /= nrm;
    sv->norm = 1.0;
    sv->normalized = true;
}

double qec_state_norm(const QECStateVector* sv) {
    if (!sv) return 0.0;
    double s = 0.0;
    for (int i = 0; i < sv->dim; i++)
        s += qec_complex_abs(sv->amplitudes[i]) * qec_complex_abs(sv->amplitudes[i]);
    return sqrt(s);
}

QECComplex qec_state_inner(const QECStateVector* a, const QECStateVector* b) {
    if (!a || !b || a->dim != b->dim) return 0.0 + 0.0 * I;
    QECComplex sum = 0.0 + 0.0 * I;
    for (int i = 0; i < a->dim; i++)
        sum += conj(a->amplitudes[i]) * b->amplitudes[i];
    return sum;
}

double qec_state_fidelity(const QECStateVector* a, const QECStateVector* b) {
    QECComplex ip = qec_state_inner(a, b);
    double abs_ip = qec_complex_abs(ip);
    return abs_ip * abs_ip;
}

void qec_state_print(const QECStateVector* sv) {
    if (!sv) return;
    printf("State |ψ⟩ (n=%d, dim=%d, norm=%.6f, %s):\n",
           sv->n_qubits, sv->dim, qec_state_norm(sv),
           sv->normalized ? "normalized" : "un-normalized");
    for (int i = 0; i < sv->dim; i++) {
        double re = creal(sv->amplitudes[i]);
        double im = cimag(sv->amplitudes[i]);
        if (fabs(re) < 1e-10 && fabs(im) < 1e-10) continue;
        printf("  |%d⟩: %+.6f %+.6f i\n", i, re, im);
    }
}

/*
 * Apply a Pauli string to a state vector |ψ'⟩ = P|ψ⟩.
 * P = p_1 ⊗ p_2 ⊗ ... ⊗ p_n acts by applying p_i to qubit i.
 *
 * For computational basis states:
 *   X|b⟩ = |b⊕1⟩  (flip bit)
 *   Z|b⟩ = (-1)^b |b⟩ (add phase)
 *   Y|b⟩ = i(-1)^b |b⊕1⟩ (flip + phase)
 *
 * Complexity: O(2^n). Works by computing the transformed index
 * for each basis state and propagating amplitude with phase.
 */
void qec_state_apply_pauli(QECStateVector* sv, const QECPauliString* ps) {
    if (!sv || !ps || sv->n_qubits != ps->n_qubits) return;

    /* Precompute bit flip mask and phase mask.
     * flip_mask: which qubits get X or Y (bit flip)
     * phase_mask: which qubits get Z or Y (phase flip)
     * Y gives both + a factor of i
     */
    int n       = sv->n_qubits;
    int flip_mask  = 0;
    int phase_mask = 0;
    int y_count    = 0;
    for (int i = 0; i < n; i++) {
        if (ps->ops[i] == QEC_PAULI_X || ps->ops[i] == QEC_PAULI_Y)
            flip_mask |= (1 << i);
        if (ps->ops[i] == QEC_PAULI_Z || ps->ops[i] == QEC_PAULI_Y)
            phase_mask |= (1 << i);
        if (ps->ops[i] == QEC_PAULI_Y) y_count++;
    }

    QECComplex* new_amps = (QECComplex*)qec_alloc(sv->dim * sizeof(QECComplex));

    for (int i = 0; i < sv->dim; i++) {
        int j = i ^ flip_mask;  /* Flipped basis index */
        /* Phase: (-1)^{popcount(i & phase_mask)} * i^{y_count} */
        int phase_bits = __builtin_popcount(i & phase_mask);
        QECComplex phase = (phase_bits % 2 == 0) ? (1.0 + 0.0 * I) : (-1.0 + 0.0 * I);
        /* Multiply by i^{y_count}: i=exp(iπ/2), i^2=-1, i^3=-i, i^4=1 */
        int y_mod = y_count % 4;
        if (y_mod == 1)      phase *= I;
        else if (y_mod == 2) phase *= -1.0 + 0.0 * I;
        else if (y_mod == 3) phase *= -I;

        /* Global phase from Pauli string */
        if (ps->phase == 1)      phase *= -1.0 + 0.0 * I;
        else if (ps->phase == 2) phase *= I;
        else if (ps->phase == 3) phase *= -I;

        new_amps[j] += sv->amplitudes[i] * phase;
    }

    for (int i = 0; i < sv->dim; i++)
        sv->amplitudes[i] = new_amps[i];

    free(new_amps);
    sv->norm = qec_state_norm(sv);
    sv->normalized = (fabs(sv->norm - 1.0) < 1e-10);
}

/* ============================================================================
 * L1: Density Matrix Operations
 * ============================================================================ */

QECDensityMatrix* qec_dm_create(int n_qubits) {
    QECDensityMatrix* dm = (QECDensityMatrix*)qec_alloc(sizeof(QECDensityMatrix));
    dm->n_qubits = n_qubits;
    dm->dim      = 1 << n_qubits;
    dm->data     = (QECComplex*)qec_alloc(dm->dim * dm->dim * sizeof(QECComplex));
    dm->trace    = 0.0;
    dm->purity   = 0.0;
    return dm;
}

void qec_dm_free(QECDensityMatrix* dm) {
    if (!dm) return;
    free(dm->data);
    free(dm);
}

QECDensityMatrix* qec_dm_from_pure(const QECStateVector* sv) {
    if (!sv) return NULL;
    QECDensityMatrix* dm = qec_dm_create(sv->n_qubits);
    for (int i = 0; i < sv->dim; i++)
        for (int j = 0; j < sv->dim; j++)
            dm->data[i * sv->dim + j] = sv->amplitudes[i] * conj(sv->amplitudes[j]);
    dm->trace = 1.0;
    dm->purity = 1.0;
    return dm;
}

/*
 * Apply a Pauli channel to density matrix ρ.
 * For independent Pauli errors on each qubit:
 *   ρ → (1-p)ρ + p_x XρX + p_y YρY + p_z ZρZ
 *
 * For multi-qubit systems with independent single-qubit errors,
 * we apply the channel to each qubit sequentially (Kraus decomposition).
 *
 * This implements the full depolarizing channel on n qubits:
 *   ρ → Π_{i=1}^n [ (1-p)ρ + p/3 Σ_{P∈{X,Y,Z}} P_i ρ P_i ]
 */
void qec_dm_apply_channel(QECDensityMatrix* dm, const QECErrorChannel* ch) {
    if (!dm || !ch) return;

    /* For single qubit, apply directly */
    if (dm->n_qubits == 1) {
        QECComplex rho_new[4] = {0};
        /* Identity component: (1 - p_x - p_y - p_z) ρ */
        double p_i = 1.0 - ch->p_x - ch->p_y - ch->p_z;
        if (p_i < 0.0) p_i = 0.0; /* Clamp to valid */
        for (int k = 0; k < 4; k++) rho_new[k] = p_i * dm->data[k];

        /* X component: p_x * X ρ X† */
        /* X ρ X: [[ρ22, ρ21], [ρ12, ρ11]] */
        rho_new[0] += ch->p_x * dm->data[3];
        rho_new[1] += ch->p_x * dm->data[2];
        rho_new[2] += ch->p_x * dm->data[1];
        rho_new[3] += ch->p_x * dm->data[0];

        /* Y component: p_y * Y ρ Y† */
        /* Y ρ Y: [[ρ22, -ρ21], [-ρ12, ρ11]] */
        rho_new[0] += ch->p_y * dm->data[3];
        rho_new[1] += ch->p_y * (-dm->data[2]);
        rho_new[2] += ch->p_y * (-dm->data[1]);
        rho_new[3] += ch->p_y * dm->data[0];

        /* Z component: p_z * Z ρ Z† */
        /* Z ρ Z: [[ρ11, -ρ12], [-ρ21, ρ22]] */
        rho_new[0] += ch->p_z * dm->data[0];
        rho_new[1] += ch->p_z * (-dm->data[1]);
        rho_new[2] += ch->p_z * (-dm->data[2]);
        rho_new[3] += ch->p_z * dm->data[3];

        for (int k = 0; k < 4; k++) dm->data[k] = rho_new[k];
    } else {
        /* Multi-qubit: apply to each qubit independently via Kraus operators.
         * This computes: ρ → Σ_{i,j,...} (K_i ⊗ K_j ⊗ ...) ρ (K_i ⊗ K_j ⊗ ...)†
         * where K operators for each qubit are {√(1-p)I, √(p_x)X, √(p_y)Y, √(p_z)Z}
         *
         * For simplicity, we do it qubit by qubit: each qubit's channel is
         * applied sequentially. */
        int n     = dm->n_qubits;
        int dim   = dm->dim;
        double p_i = 1.0 - ch->p_x - ch->p_y - ch->p_z;
        if (p_i < 0.0) p_i = 0.0;

        QECComplex* tmp = (QECComplex*)qec_alloc(dim * dim * sizeof(QECComplex));

        for (int q = 0; q < n; q++) {
            memset(tmp, 0, dim * dim * sizeof(QECComplex));
            int mask = 1 << q;

            /* Apply channel to qubit q */
            for (int a = 0; a < dim; a++) {
                for (int b = 0; b < dim; b++) {
                    QECComplex val = dm->data[a * dim + b];
                    double val_abs = qec_complex_abs(val);
                    if (val_abs < 1e-15) continue;

                    /* Identity on qubit q */
                    tmp[a * dim + b] += p_i * val;

                    /* X on qubit q: |a⟩ with bit q flipped */
                    int ap = a ^ mask;
                    int bp = b ^ mask;
                    tmp[ap * dim + bp] += ch->p_x * val;

                    /* Y on qubit q: XZ with phase factor */
                    int bit_a = (a >> q) & 1;
                    int bit_b = (b >> q) & 1;
                    QECComplex phase_y = ((bit_a ^ bit_b) ? (-1.0 + 0.0 * I) : (1.0 + 0.0 * I));
                    tmp[ap * dim + bp] += ch->p_y * val * phase_y;

                    /* Z on qubit q: phase (-1)^{bit_a ⊕ bit_b} */
                    QECComplex phase_z = ((bit_a != bit_b) ? (-1.0 + 0.0 * I) : (1.0 + 0.0 * I));
                    tmp[a * dim + b] += ch->p_z * val * phase_z;
                }
            }
            memcpy(dm->data, tmp, dim * dim * sizeof(QECComplex));
        }
        free(tmp);
    }

    /* Recompute trace and purity */
    dm->trace = 0.0;
    for (int i = 0; i < dm->dim; i++)
        dm->trace += creal(dm->data[i * dm->dim + i]);

    dm->purity = 0.0;
    for (int i = 0; i < dm->dim; i++)
        for (int j = 0; j < dm->dim; j++)
            dm->purity += creal(dm->data[i * dm->dim + j] * dm->data[j * dm->dim + i]);
}

/* ============================================================================
 * L3: Error Channel Definitions
 * ============================================================================ */

void qec_channel_depolarizing(QECErrorChannel* ch, double p) {
    ch->type = QEC_ERR_DEPOL;
    ch->p_x  = p / 3.0;
    ch->p_y  = p / 3.0;
    ch->p_z  = p / 3.0;
}

void qec_channel_bit_flip(QECErrorChannel* ch, double p) {
    ch->type = QEC_ERR_X;
    ch->p_x  = p;
    ch->p_y  = 0.0;
    ch->p_z  = 0.0;
}

void qec_channel_phase_flip(QECErrorChannel* ch, double p) {
    ch->type = QEC_ERR_Z;
    ch->p_x  = 0.0;
    ch->p_y  = 0.0;
    ch->p_z  = p;
}

void qec_channel_amplitude_damping(QECErrorChannel* ch, double gamma) {
    /* Amplitude damping: T1 relaxation from |1⟩→|0⟩.
     * Kraus ops: K0 = [[1,0],[0,√(1-γ)]], K1 = [[0,√γ],[0,0]]
     * This is not a Pauli channel; we store the parameter for later use. */
    ch->type = QEC_ERR_DEPOL; /* Not a Pauli type, marker */
    ch->p_x  = gamma;         /* Store gamma in p_x as parameter */
    ch->p_y  = 0.0;
    ch->p_z  = 0.0;
}

/*
 * Apply a single error to qubit q of a multi-qubit state.
 * For X error (bit flip): flips the q-th bit of each basis index.
 * For Z error (phase flip): multiplies by (-1)^{bit_q}.
 * For Y error: both bit flip + phase flip + factor of i.
 */
void qec_apply_error(QECStateVector* sv, QECErrorType err_type, int qubit,
                      double strength) {
    if (!sv || qubit < 0 || qubit >= sv->n_qubits) return;
    int mask = 1 << qubit;
    int dim  = sv->dim;
    QECComplex* new_amps = (QECComplex*)qec_alloc(dim * sizeof(QECComplex));

    if (err_type == QEC_ERR_X || err_type == QEC_ERR_DEPOL) {
        /* Apply X error with probability amplitude √strength */
        double sqrt_p = sqrt(strength);
        double sqrt_1mp = sqrt(1.0 - strength);
        for (int i = 0; i < dim; i++) {
            int j = i ^ mask;
            new_amps[i] += sqrt_1mp * sv->amplitudes[i];
            new_amps[j] += sqrt_p   * sv->amplitudes[i];
        }
    } else if (err_type == QEC_ERR_Z) {
        /* Phase flip with probability strength */
        double sqrt_p = sqrt(strength);
        double sqrt_1mp = sqrt(1.0 - strength);
        for (int i = 0; i < dim; i++) {
            int phase = ((i >> qubit) & 1) ? -1 : 1;
            double amp = (fabs(sqrt_p - sqrt_1mp) < 1e-12) ?
                         1.0 : ((phase == 1) ? sqrt_1mp + sqrt_p : sqrt_1mp - sqrt_p);
            new_amps[i] = amp * sv->amplitudes[i];
        }
    } else if (err_type == QEC_ERR_Y) {
        double sqrt_p = sqrt(strength);
        double sqrt_1mp = sqrt(1.0 - strength);
        for (int i = 0; i < dim; i++) {
            int j = i ^ mask;
            int phase = ((i >> qubit) & 1) ? -1 : 1;
            new_amps[i] += sqrt_1mp * sv->amplitudes[i];
            new_amps[j] += sqrt_p * phase * I * sv->amplitudes[i];
        }
    }

    for (int i = 0; i < dim; i++) sv->amplitudes[i] = new_amps[i];
    free(new_amps);
    sv->norm = qec_state_norm(sv);
    sv->normalized = (fabs(sv->norm - 1.0) < 1e-10);
}

/*
 * Apply a probabilistic Pauli channel: with prob ch->p_x apply X,
 * with prob ch->p_y apply Y, with prob ch->p_z apply Z.
 * Done stochastically (Monte Carlo sampling).
 */
void qec_apply_pauli_channel(QECStateVector* sv, const QECErrorChannel* ch) {
    if (!sv || !ch) return;
    QECPauliString* error = qec_pauli_string_create(sv->n_qubits);

    for (int q = 0; q < sv->n_qubits; q++) {
        double r = qec_random_uniform();
        if (r < ch->p_x) {
            error->ops[q] = QEC_PAULI_X;
        } else if (r < ch->p_x + ch->p_y) {
            error->ops[q] = QEC_PAULI_Y;
        } else if (r < ch->p_x + ch->p_y + ch->p_z) {
            error->ops[q] = QEC_PAULI_Z;
        }
        /* else: identity (no error) */
    }

    qec_state_apply_pauli(sv, error);
    qec_pauli_string_free(error);
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

double qec_complex_abs(QECComplex z) {
    return sqrt(creal(z) * creal(z) + cimag(z) * cimag(z));
}

QECComplex qec_complex_conj(QECComplex z) {
    return creal(z) - cimag(z) * I;
}

QECComplex qec_complex_exp(QECComplex z) {
    double re = creal(z), im = cimag(z);
    double e_r = exp(re);
    return e_r * cos(im) + e_r * sin(im) * I;
}

double qec_random_uniform(void) {
    return (double)rand() / (double)RAND_MAX;
}

double qec_random_gaussian(void) {
    return qec_gauss();
}

int qec_hamming_weight(int x) {
    return __builtin_popcount(x);
}

int qec_bit_count(int x) {
    return __builtin_popcount(x);
}

int qec_ilog2(int n) {
    if (n <= 0) return 0;
    int r = 0;
    while (n >>= 1) r++;
    return r;
}
