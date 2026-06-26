#ifndef QSM_ADIABATIC_H
#define QSM_ADIABATIC_H

#include "qsm_core.h"

/* ============================================================================
 * Quantum State Manipulation — Adiabatic Protocols
 *
 * Adiabatic Theorem: A system stays in the n-th instantaneous eigenstate
 * of H(t) if H(t) varies slowly enough.
 *
 * Key Protocols:
 *
 * STIRAP (Stimulated Raman Adiabatic Passage):
 *   Counterintuitive pulse sequence transfers population |1⟩→|3⟩
 *   without populating the intermediate lossy state |2⟩.
 *
 * Shortcuts to Adiabaticity (STA):
 *   Transitionless tracking — add counterdiabatic Hamiltonian H_CD
 *   to cancel non-adiabatic transitions:
 *   H(t) → H(t) + H_CD(t), H_CD = iℏ Σ_n (|∂ₜn⟩⟨n| - ⟨n|∂ₜn⟩|n⟩⟨n|)
 *
 * References:
 *   Born & Fock (1928): Beweis des Adiabatensatzes
 *   Bergmann et al. (1998): STIRAP review
 *   Berry (2009): Transitionless quantum driving
 *   Demirplak & Rice (2003): Adiabatic population transfer
 *   Chen et al. (2010): Shortcuts to adiabaticity review
 * ============================================================================ */

/* --- Adiabatic Protocol Type --- */
typedef enum {
    QSM_ADIABATIC_SLOW     = 0,  /* Genuinely slow adiabatic */
    QSM_STIRAP            = 1,   /* Stimulated Raman Adiabatic Passage */
    QSM_FRACTIONAL_STIRAP = 2,   /* Partial population transfer */
    QSM_STA_COUNTERDIAB   = 3,   /* Shortcut — counterdiabatic driving */
    QSM_STA_INVARIANT     = 4,   /* Shortcut — Lewis-Riesenfeld invariants */
    QSM_SAFARI            = 5    /* SA-FA-rapid adiabatic passage */
} QSMAdiabaticProtocol;

/* --- STIRAP Configuration (3-level Λ system) --- */
typedef struct {
    double pump_amplitude;     /* Ω_p: |1⟩ ↔ |2⟩ coupling */
    double stokes_amplitude;   /* Ω_s: |2⟩ ↔ |3⟩ coupling */
    double pump_detuning;      /* Δ_p: pump laser detuning */
    double stokes_detuning;    /* Δ_s: Stokes laser detuning */
    double two_photon_detuning;/* δ = Δ_p - Δ_s */
    double pulse_width;        /* σ: Gaussian pulse width */
    double pulse_delay;        /* τ: Stokes-advances-pump delay */
    double total_time;         /* Pulse sequence duration */
    int num_steps;             /* Number of time grid points */
} QSMStirapConfig;

/* --- STIRAP Result --- */
typedef struct {
    double* population_1;     /* Population in state |1⟩ over time */
    double* population_2;     /* Population in state |2⟩ over time */
    double* population_3;     /* Population in state |3⟩ over time */
    double* pump_pulse;       /* Ω_p(t) pulse shape */
    double* stokes_pulse;     /* Ω_s(t) pulse shape */
    double final_transfer;    /* Final population in |3⟩ */
    double* dark_state_fidelity; /* Overlap with dark state at each step */
    int num_steps;
} QSMStirapResult;

/* --- Counterdiabatic Driving Configuration --- */
typedef struct {
    int num_time_steps;
    double total_time;
    bool use_approximate;     /* Approximate CD (avoid full diagonalization) */
    double regularization;    /* Tikhonov regularization for near-degeneracies */
} QSMCounterDiabaticConfig;

/* --- Lewis-Riesenfeld Invariant Configuration --- */
typedef struct {
    int num_time_steps;
    double total_time;
    double* invariant_params; /* Parameters for invariant I(t) */
    int num_params;
    bool use_fourier_ansatz;  /* Parameterize invariant via Fourier series */
} QSMInvariantConfig;

/* ============================================================================
 * Adiabatic Protocol API
 * ============================================================================ */

/* Adiabatic Condition Checker */
double qsm_adiabatic_parameter(const QSMOperator* H, const QSMOperator* dHdt,
                                 int n, int m);
bool qsm_is_adiabatic(const QSMOperator* H, const QSMOperator* dHdt,
                       double total_time, int dim, double threshold);
void qsm_adiabatic_gap(const QSMOperator* H, double* gaps);

/* STIRAP */
QSMStirapConfig qsm_stirap_config_default(void);
QSMStirapResult* qsm_stirap_simulate(const QSMStirapConfig* config);
void qsm_stirap_result_free(QSMStirapResult* result);
void qsm_stirap_hamiltonian(const QSMStirapConfig* cfg, double t,
                              QSMOperator* H);
void qsm_stirap_dark_state(const QSMStirapConfig* cfg, double t,
                             QSMState* dark_state);

/* Shortcuts to Adiabaticity */
QSMOperator* qsm_counterdiabatic_hamiltonian(const QSMOperator* H,
                                               const QSMOperator* H_eigenvecs,
                                               const QSMOperator* dHdt_eigenvecs,
                                               double hbar);
void qsm_sta_transitionless_step(QSMState* state, const QSMOperator* H,
                                   const QSMOperator* H_cd,
                                   double dt, double hbar);
void qsm_sta_invariant_step(QSMState* state, const QSMOperator* H,
                              const QSMOperator* I_invariant,
                              double dt, double hbar);

/* Adiabatic Rapid Passage (ARP) */
void qsm_landau_zener_probability(double coupling, double sweep_rate,
                                    double* p_excited, double* p_ground);
double qsm_landau_zener_transition_prob(double delta, double sweep_rate);

/* General Adiabatic Evolution */
void qsm_adiabatic_evolve(QSMState* state, const QSMOperator** H_t,
                            int num_hamiltonians, double total_time,
                            bool use_counterdiabatic);

/* Instantaneous Eigenstate Tracking */
int qsm_track_eigenstate(const QSMOperator** H_t, int num_hamiltonians,
                           int target_level, QSMState* state_out);

#endif /* QSM_ADIABATIC_H */
