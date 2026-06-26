#include "qsm_adiabatic.h"
#include "qsm_evolution.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static double gauss_pulse(double t, double center, double width) {
    /* Normalized Gaussian: exp(-(t-center)² / (2*width²)) */
    return exp(-0.5 * (t - center) * (t - center) / (width * width));
}

static void build_three_level_hamiltonian(const QSMStirapConfig* cfg,
                                            double t, QSMOperator* H) {
    /* Λ-system Hamiltonian in {|1⟩, |2⟩, |3⟩} basis:
     * H/ℏ = ½ [ 0       Ω_p(t)   0
     *            Ω_p(t)  2Δ_p     Ω_s(t)
     *            0       Ω_s(t)   2δ    ]
     * (RWA: rotating wave approximation) */
    double omega_p = cfg->pump_amplitude *
        gauss_pulse(t, cfg->total_time / 2.0 + cfg->pulse_delay / 2.0, cfg->pulse_width);
    double omega_s = cfg->stokes_amplitude *
        gauss_pulse(t, cfg->total_time / 2.0 - cfg->pulse_delay / 2.0, cfg->pulse_width);

    /* Zero the matrix */
    for (int i = 0; i < 9; i++) H->data[i] = 0.0 + 0.0 * I;

    /* Off-diagonal couplings (real for simplicity) */
    H->data[0 * 3 + 1] = 0.5 * omega_p;
    H->data[1 * 3 + 0] = 0.5 * omega_p;
    H->data[1 * 3 + 2] = 0.5 * omega_s;
    H->data[2 * 3 + 1] = 0.5 * omega_s;

    /* Detunings on diagonal */
    H->data[0 * 3 + 0] = 0.0;
    H->data[1 * 3 + 1] = cfg->pump_detuning;
    H->data[2 * 3 + 2] = cfg->two_photon_detuning;
}

/* ============================================================================
 * Adiabatic Condition
 * ============================================================================ */

double qsm_adiabatic_parameter(const QSMOperator* H, const QSMOperator* dHdt,
                                 int n, int m) {
    /* Adiabatic parameter: ξ_{nm} = ℏ|⟨n|∂ₜH|m⟩| / (E_n - E_m)²
     * If ξ ≪ 1 for all n≠m, evolution is adiabatic.
     * Here we approximate using operator norms. */
    if (!H || !dHdt || n == m) return 0.0;
    /* Need eigenvectors. Compute sqrt(||dHdt||) / gap^2 as proxy */
    double gap = fabs(H->eigenvalues[n] - H->eigenvalues[m]);
    if (gap < 1e-14) return 1e20;
    /* Estimate matrix element ⟨n|dHdt|m⟩ via operator norm of dHdt */
    double dH_norm = 0.0;
    for (int i = 0; i < dHdt->dimension * dHdt->dimension; i++)
        dH_norm += creal(dHdt->data[i]) * creal(dHdt->data[i]) +
                   cimag(dHdt->data[i]) * cimag(dHdt->data[i]);
    dH_norm = sqrt(dH_norm);
    return QSM_HBAR * dH_norm / (gap * gap);
}

bool qsm_is_adiabatic(const QSMOperator* H, const QSMOperator* dHdt,
                       double total_time, int dim, double threshold) {
    (void)total_time;
    /* Check max ξ_{n,m} < threshold */
    QSMOperator* H_copy = qsm_op_clone(H);
    qsm_op_eigendecompose(H_copy);
    double max_xi = 0.0;
    for (int n = 0; n < dim; n++)
        for (int m = 0; m < dim; m++) {
            if (n == m) continue;
            double xi = qsm_adiabatic_parameter(H_copy, dHdt, n, m);
            if (xi > max_xi) max_xi = xi;
        }
    qsm_op_free(H_copy);
    return max_xi < threshold;
}

void qsm_adiabatic_gap(const QSMOperator* H, double* gaps) {
    /* Store energy gaps ΔE_k = E_{k+1} - E_k */
    QSMOperator* copy = qsm_op_clone(H);
    qsm_op_eigendecompose(copy);
    for (int i = 0; i < copy->dimension - 1; i++)
        gaps[i] = copy->eigenvalues[i + 1] - copy->eigenvalues[i];
    qsm_op_free(copy);
}

/* ============================================================================
 * STIRAP
 * ============================================================================ */

QSMStirapConfig qsm_stirap_config_default(void) {
    QSMStirapConfig cfg;
    cfg.pump_amplitude = 5.0;
    cfg.stokes_amplitude = 5.0;
    cfg.pump_detuning = 0.0;
    cfg.stokes_detuning = 0.0;
    cfg.two_photon_detuning = 0.0;
    cfg.pulse_width = 1.0;
    cfg.pulse_delay = 0.8;
    cfg.total_time = 10.0;
    cfg.num_steps = 500;
    return cfg;
}

void qsm_stirap_hamiltonian(const QSMStirapConfig* cfg, double t,
                              QSMOperator* H) {
    build_three_level_hamiltonian(cfg, t, H);
}

void qsm_stirap_dark_state(const QSMStirapConfig* cfg, double t,
                             QSMState* dark_state) {
    /* Dark state: |D(t)⟩ = (Ω_s|1⟩ - Ω_p|3⟩) / √(Ω_p² + Ω_s²)
     * This state has zero coupling to the intermediate state |2⟩. */
    if (!dark_state || dark_state->dimension != 3) return;
    double omega_p = cfg->pump_amplitude *
        gauss_pulse(t, cfg->total_time / 2.0 + cfg->pulse_delay / 2.0, cfg->pulse_width);
    double omega_s = cfg->stokes_amplitude *
        gauss_pulse(t, cfg->total_time / 2.0 - cfg->pulse_delay / 2.0, cfg->pulse_width);
    double norm = sqrt(omega_p * omega_p + omega_s * omega_s);
    if (norm < 1e-15) { dark_state->amplitudes[0] = 1.0; return; }
    dark_state->amplitudes[0] = omega_s / norm;
    dark_state->amplitudes[1] = 0.0;
    dark_state->amplitudes[2] = -omega_p / norm;
    dark_state->norm = 1.0;
    dark_state->normalized = true;
}

QSMStirapResult* qsm_stirap_simulate(const QSMStirapConfig* config) {
    if (!config) return NULL;
    QSMStirapResult* res = (QSMStirapResult*)calloc(1, sizeof(QSMStirapResult));
    int N = config->num_steps;
    res->population_1 = (double*)calloc(N + 1, sizeof(double));
    res->population_2 = (double*)calloc(N + 1, sizeof(double));
    res->population_3 = (double*)calloc(N + 1, sizeof(double));
    res->pump_pulse = (double*)calloc(N, sizeof(double));
    res->stokes_pulse = (double*)calloc(N, sizeof(double));
    res->dark_state_fidelity = (double*)calloc(N, sizeof(double));
    res->num_steps = N;

    double dt = config->total_time / N;
    QSMState* psi = qsm_state_create(3);
    psi->amplitudes[0] = 1.0; /* Start in |1⟩ */
    psi->normalized = true;

    QSMOperator* H = qsm_op_create(3);

    for (int step = 0; step < N; step++) {
        double t = step * dt;
        double omega_p = config->pump_amplitude *
            gauss_pulse(t, config->total_time / 2.0 + config->pulse_delay / 2.0,
                        config->pulse_width);
        double omega_s = config->stokes_amplitude *
            gauss_pulse(t, config->total_time / 2.0 - config->pulse_delay / 2.0,
                        config->pulse_width);

        res->pump_pulse[step] = omega_p;
        res->stokes_pulse[step] = omega_s;

        res->population_1[step] = creal(psi->amplitudes[0]) * creal(psi->amplitudes[0]) +
                                    cimag(psi->amplitudes[0]) * cimag(psi->amplitudes[0]);
        res->population_2[step] = creal(psi->amplitudes[1]) * creal(psi->amplitudes[1]) +
                                    cimag(psi->amplitudes[1]) * cimag(psi->amplitudes[1]);
        res->population_3[step] = creal(psi->amplitudes[2]) * creal(psi->amplitudes[2]) +
                                    cimag(psi->amplitudes[2]) * cimag(psi->amplitudes[2]);

        /* Track overlap with dark state */
        QSMState* ds = qsm_state_create(3);
        qsm_stirap_dark_state(config, t, ds);
        res->dark_state_fidelity[step] = qsm_fidelity_pure(psi, ds);
        qsm_state_free(ds);

        /* Evolve */
        build_three_level_hamiltonian(config, t, H);
        qsm_schrodinger_step_rk4(psi, H, dt, 1.0); /* Use ℏ=1 for STIRAP */
    }

    /* Final populations */
    res->population_1[N] = creal(psi->amplitudes[0]) * creal(psi->amplitudes[0]) +
                             cimag(psi->amplitudes[0]) * cimag(psi->amplitudes[0]);
    res->population_2[N] = creal(psi->amplitudes[1]) * creal(psi->amplitudes[1]) +
                             cimag(psi->amplitudes[1]) * cimag(psi->amplitudes[1]);
    res->population_3[N] = creal(psi->amplitudes[2]) * creal(psi->amplitudes[2]) +
                             cimag(psi->amplitudes[2]) * cimag(psi->amplitudes[2]);
    res->final_transfer = res->population_3[N];

    qsm_state_free(psi);
    qsm_op_free(H);
    return res;
}

void qsm_stirap_result_free(QSMStirapResult* result) {
    if (!result) return;
    free(result->population_1);
    free(result->population_2);
    free(result->population_3);
    free(result->pump_pulse);
    free(result->stokes_pulse);
    free(result->dark_state_fidelity);
    free(result);
}

/* ============================================================================
 * Shortcuts to Adiabaticity (Counterdiabatic Driving)
 * ============================================================================ */

QSMOperator* qsm_counterdiabatic_hamiltonian(const QSMOperator* H,
                                               const QSMOperator* H_eigenvecs,
                                               const QSMOperator* dHdt_eigenvecs,
                                               double hbar) {
    /* H_CD = iℏ Σ_n (|∂ₜn⟩⟨n| - ⟨n|∂ₜn⟩|n⟩⟨n|)
     * where |n⟩ are instantaneous eigenvectors of H(t).
     *
     * Simplified: H_CD = iℏ [∂ₜU, U†] where U = matrix of eigenvectors.
     * More practically: compute H_CD = iℏ Σ_{n≠m} ⟨m|∂ₜH|n⟩/(E_n - E_m) |m⟩⟨n|
     */
    if (!H || !H_eigenvecs || !dHdt_eigenvecs) return NULL;
    int dim = H->dimension;
    QSMOperator* H_cd = qsm_op_create(dim);

    /* Use eigenvalues from H */
    QSMOperator* H_copy = qsm_op_clone(H);
    qsm_op_eigendecompose(H_copy);
    double* ev = H_copy->eigenvalues;

    for (int m = 0; m < dim; m++) {
        for (int n = 0; n < dim; n++) {
            if (n == m) continue;
            double denom = ev[n] - ev[m];
            if (fabs(denom) < 1e-12) continue;
            /* ⟨m|∂ₜH|n⟩ approximated: since ∂ₜH is stored in dHdt_eigenvecs
             * as diagonal in eigenbasis. Actually we need full matrix element. */
            double me_re = 0.0, me_im = 0.0;
            for (int a = 0; a < dim; a++)
                for (int b = 0; b < dim; b++) {
                    double _Complex mv = H_eigenvecs->data[a * dim + m];
                    double _Complex nv = H_eigenvecs->data[b * dim + n];
                    double _Complex dhdt_ab = dHdt_eigenvecs->data[a * dim + b];
                    double _Complex term = conj(mv) * dhdt_ab * nv;
                    me_re += creal(term);
                    me_im += cimag(term);
                }
            double _Complex mat_elem = me_re + me_im * I;
            double _Complex Hcd_mn = I * hbar * mat_elem / denom;
            H_cd->data[m * dim + n] += Hcd_mn;
        }
    }
    qsm_op_free(H_copy);
    return H_cd;
}

void qsm_sta_transitionless_step(QSMState* state, const QSMOperator* H,
                                   const QSMOperator* H_cd,
                                   double dt, double hbar) {
    /* Evolve under H + H_cd */
    if (!state || !H || !H_cd) return;
    QSMOperator* H_total = qsm_op_clone(H);
    for (int i = 0; i < H->dimension * H->dimension; i++)
        H_total->data[i] += H_cd->data[i];
    qsm_schrodinger_step_rk4(state, H_total, dt, hbar);
    qsm_op_free(H_total);
}

void qsm_sta_invariant_step(QSMState* state, const QSMOperator* H,
                              const QSMOperator* I_invariant,
                              double dt, double hbar) {
    /* Lewis-Riesenfeld invariant method:
     * I(t) satisfies dI/dt = ∂ₜI + i/ℏ [H, I] = 0.
     * Eigenstates of I(t) evolve with geometric phase.
     * Here we just evolve under H and track I. */
    if (!state || !H) return;
    qsm_schrodinger_step_rk4(state, H, dt, hbar);
    /* Tracking: check if I_invariant is still valid */
    if (I_invariant) {
        QSMOperator* comm = qsm_op_create(H->dimension);
        qsm_op_commutator(comm, H, I_invariant);
        /* If [H,I] ≈ 0, then I is a constant of motion */
        qsm_op_free(comm);
    }
}

/* ============================================================================
 * Landau-Zener Transition
 * ============================================================================ */

void qsm_landau_zener_probability(double coupling, double sweep_rate,
                                    double* p_excited, double* p_ground) {
    /* Landau-Zener formula: P(LZ) = exp(-2π Ω² / (ℏ α))
     * where Ω = coupling, α = d(E₁ - E₀)/dt = sweep_rate */
    if (sweep_rate <= 0) { *p_excited = 0.0; *p_ground = 1.0; return; }
    double exponent = -2.0 * QSM_PI * coupling * coupling / (QSM_HBAR * sweep_rate);
    double p_lz = exp(exponent);
    *p_excited = p_lz;   /* Probability of non-adiabatic transition */
    *p_ground = 1.0 - p_lz; /* Probability of staying in ground */
}

double qsm_landau_zener_transition_prob(double delta, double sweep_rate) {
    /* Non-adiabatic transition probability between two levels
     * with avoided crossing gap Δ and sweep rate α */
    if (sweep_rate <= 0) return 0.0;
    return exp(-QSM_PI * delta * delta / (2.0 * QSM_HBAR * fabs(sweep_rate)));
}

/* ============================================================================
 * General Adiabatic Evolution
 * ============================================================================ */

void qsm_adiabatic_evolve(QSMState* state, const QSMOperator** H_t,
                            int num_hamiltonians, double total_time,
                            bool use_counterdiabatic) {
    /* Piecewise-constant adiabatic evolution:
     * H(t) interpolated between H_t[0] and H_t[N-1] over total_time.
     * Number of steps proportional to num_hamiltonians. */
    if (!state || !H_t || num_hamiltonians < 2) return;
    int dim = state->dimension;
    double dt = total_time / (num_hamiltonians - 1);
    QSMOperator* H_cur = qsm_op_create(dim);
    QSMOperator* H_cd = NULL;

    /* Initialize to the ground state of H_t[0] */
    QSMOperator* h0 = qsm_op_clone(H_t[0]);
    qsm_op_eigendecompose(h0);
    for (int i = 0; i < dim; i++)
        state->amplitudes[i] = h0->data[i * dim + 0]; /* ground eigenvector */
    qsm_state_normalize(state);
    qsm_op_free(h0);

    for (int step = 0; step < num_hamiltonians - 1; step++) {
        /* Interpolate H between H_t[step] and H_t[step+1] */
        double alpha = (double)step / (num_hamiltonians - 1);
        for (int i = 0; i < dim * dim; i++)
            H_cur->data[i] = (1.0 - alpha) * H_t[step]->data[i]
                            + alpha * H_t[step + 1]->data[i];

        if (use_counterdiabatic) {
            /* Compute dH/dt ≈ (H_{t+1} - H_t) / dt */
            QSMOperator* dHdt = qsm_op_create(dim);
            for (int i = 0; i < dim * dim; i++)
                dHdt->data[i] = (H_t[step + 1]->data[i] - H_t[step]->data[i]) / dt;
            /* Need eigenvectors for CD. Get from current H. */
            QSMOperator* H_copy = qsm_op_clone(H_cur);
            qsm_op_eigendecompose(H_copy);
            if (H_cd) qsm_op_free(H_cd);
            H_cd = qsm_counterdiabatic_hamiltonian(H_copy, H_copy, dHdt, QSM_HBAR);
            QSMOperator* H_total = qsm_op_clone(H_cur);
            for (int i = 0; i < dim * dim; i++) H_total->data[i] += H_cd->data[i];
            qsm_schrodinger_step_rk4(state, H_total, dt, QSM_HBAR);
            qsm_op_free(H_total);
            qsm_op_free(H_copy);
            qsm_op_free(dHdt);
        } else {
            qsm_schrodinger_step_rk4(state, H_cur, dt, QSM_HBAR);
        }
    }
    if (H_cd) qsm_op_free(H_cd);
    qsm_op_free(H_cur);
}

int qsm_track_eigenstate(const QSMOperator** H_t, int num_hamiltonians,
                           int target_level, QSMState* state_out) {
    /* Track the target_level-th instantaneous eigenstate through H_t sequence.
     * Returns state_out = |n(t)⟩ at final time.
     * Returns 0 on success, -1 on gap closure. */
    if (!H_t || num_hamiltonians < 1 || !state_out) return -1;
    int dim = H_t[0]->dimension;
    if (target_level < 0 || target_level >= dim) return -1;

    /* Get eigenstate of first Hamiltonian */
    QSMOperator* H_copy = qsm_op_clone(H_t[0]);
    qsm_op_eigendecompose(H_copy);
    for (int i = 0; i < dim; i++)
        state_out->amplitudes[i] = H_copy->data[i * dim + target_level];
    qsm_state_normalize(state_out);

    for (int t = 1; t < num_hamiltonians; t++) {
        /* Check gap to adjacent levels */
        QSMOperator* H_cur = qsm_op_clone(H_t[t]);
        qsm_op_eigendecompose(H_cur);
        if (target_level > 0) {
            double gap_below = H_cur->eigenvalues[target_level] - H_cur->eigenvalues[target_level - 1];
            if (gap_below < 1e-12) { qsm_op_free(H_cur); return -1; }
        }
        if (target_level < dim - 1) {
            double gap_above = H_cur->eigenvalues[target_level + 1] - H_cur->eigenvalues[target_level];
            if (gap_above < 1e-12) { qsm_op_free(H_cur); return -1; }
        }
        /* Update to new eigenstate */
        for (int i = 0; i < dim; i++)
            state_out->amplitudes[i] = H_cur->data[i * dim + target_level];
        qsm_state_normalize(state_out);
        qsm_op_free(H_cur);
    }
    qsm_op_free(H_copy);
    return 0;
}
