#ifndef QSM_COMPOSITE_H
#define QSM_COMPOSITE_H

#include "qsm_core.h"

/* ============================================================================
 * Quantum State Manipulation — Composite Pulses & Dynamical Decoupling
 *
 * Composite Pulses:
 *   Sequences of pulses designed to be robust against systematic errors
 *   (e.g., pulse area or detuning errors). Each pulse in the sequence
 *   has a specific rotation angle θ_k and phase φ_k.
 *
 * Dynamical Decoupling (DD):
 *   Open-loop control sequences that average out environmental couplings,
 *   preserving quantum coherence beyond the natural T₂ time.
 *
 * Key Sequences:
 *   BB1, CORPSE, SCROFULOUS (composite pulses for single-qubit gates)
 *   CPMG, XY4, XY8, KDD, UDD (dynamical decoupling for coherence preservation)
 *
 * References:
 *   Wimperis (1994): Broadband and narrowband composite pulses (BB1)
 *   Cummins & Jones (2000): CORPSE in NMR
 *   Carr & Purcell (1954), Meiboom & Gill (1958): CPMG
 *   Viola & Lloyd (1998): Dynamical decoupling of open quantum systems (XY4)
 *   Uhrig (2007): Keeping a quantum bit alive (UDD)
 *   Souza et al. (2011): KDD (Knill dynamical decoupling)
 * ============================================================================ */

/* --- Composite Pulse Sequence --- */
typedef struct {
    double* rotation_angles;    /* θ_k (radians): rotation angles */
    double* phases;             /* φ_k (radians): axis phases */
    int num_pulses;             /* Number of pulses in sequence */
    char* name;                 /* Sequence name (BB1, CORPSE, etc.) */
    double fidelity_robust;     /* Expected fidelity under ±10% amp error */
    double fidelity_nominal;    /* Expected fidelity at nominal amplitude */
} QSMCompositeSequence;

/* --- Dynamical Decoupling Sequence --- */
typedef struct {
    int* pulse_axes;            /* Axis indices: 0=X, 1=Y, 2=Z */
    double* pulse_times;        /* Time of each π-pulse */
    int num_pulses;             /* Total number of pulses */
    double total_duration;      /* Sequence duration T */
    char* name;                 /* Sequence name */
    int filter_order;           /* Filter function order (approximate) */
} QSMDDSequence;

/* --- Dynamical Decoupling Result --- */
typedef struct {
    double* coherence_decay;    /* Coherence |ρ₀₁| at each sampling time */
    int num_samples;
    double t2_effective;        /* Effective T₂ with DD applied */
    double improvement_factor;  /* t2_eff / t2_natural */
    const QSMDDSequence* sequence;
} QSMDDResult;

/* ============================================================================
 * Composite Pulse API
 * ============================================================================ */

/* Popular Composite Sequences */
QSMCompositeSequence* qsm_composite_bb1(void);         /* Wimperis BB1 */
QSMCompositeSequence* qsm_composite_corpse(void);       /* CORPSE 90° */
QSMCompositeSequence* qsm_composite_scrofulous(void);   /* SCROFULOUS 90° */
QSMCompositeSequence* qsm_composite_knill(void);        /* Knill 90° */
void qsm_composite_sequence_free(QSMCompositeSequence* seq);

/* Apply composite pulse to a state */
void qsm_composite_apply(const QSMCompositeSequence* seq,
                          QSMState* state, double pulse_area_error);

/* Simulate composite pulse fidelity over error range */
void qsm_composite_fidelity_scan(const QSMCompositeSequence* seq,
                                   QSMState* initial, QSMState* target,
                                   double err_min, double err_max, int err_steps,
                                   double* fidelities);

/* Design a custom composite pulse numerically */
QSMCompositeSequence* qsm_composite_design(int num_pulses,
                                              double target_angle,
                                              double err_range,
                                              double* best_angles,
                                              double* best_phases);

/* ============================================================================
 * Dynamical Decoupling API
 * ============================================================================ */

/* Standard DD Sequences */
QSMDDSequence* qsm_dd_cpmg(int num_pulses, double total_time);
QSMDDSequence* qsm_dd_xy4(int cycles, double total_time);
QSMDDSequence* qsm_dd_xy8(int cycles, double total_time);
QSMDDSequence* qsm_dd_kdd(int cycles, double total_time);
QSMDDSequence* qsm_dd_udd(int order, double total_time);
void qsm_dd_sequence_free(QSMDDSequence* seq);

/* Apply DD sequence to preserve coherence */
QSMDDResult* qsm_dd_apply(const QSMDDSequence* seq,
                            const QSMDensityMatrix* rho0,
                            const QSMOperator* H_system,
                            const QSMOperator** noise_ops, int num_noise,
                            double t2_natural, int num_samples);

void qsm_dd_result_free(QSMDDResult* result);

/* Filter Function Analysis */
void qsm_dd_filter_function(const QSMDDSequence* seq, double* freqs,
                              int num_freqs, double* filter_values);
double qsm_dd_overlap_integral(const QSMDDSequence* seq,
                                 double* noise_spectrum, double* freqs,
                                 int num_freqs);

/* Coherence Recovery via DD */
double qsm_dd_coherence_after_time(const QSMDDSequence* seq,
                                     double initial_coherence,
                                     double t2_natural, double time);

#endif /* QSM_COMPOSITE_H */
