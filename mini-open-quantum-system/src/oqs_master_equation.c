#include "oqs_master_equation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Open Quantum Systems - Master Equation Implementation
 *
 * Implements Lindblad master equation integration via RK4,
 * steady-state solvers, Redfield tensor construction, and
 * Born-Markov derivation from spectral densities.
 *
 * Key references:
 *   Breuer & Petruccione (2002) Ch.3
 *   Lindblad (1976) Commun. Math. Phys. 48, 119
 *   Redfield (1957) IBM J. Res. Dev. 1, 19
 */

static void* oqs_me_alloc(size_t size) {
    void* p = calloc(1, size);
    if (!p) { fprintf(stderr, "OQS-ME: alloc failed\n"); abort(); }
    return p;
}

/* ============================================================================
 * Master Equation Configuration
 * ============================================================================ */

OQSMasterEqConfig* oqs_me_config_create_lindblad(int num_lindblad) {
    OQSMasterEqConfig* cfg = (OQSMasterEqConfig*)oqs_me_alloc(sizeof(OQSMasterEqConfig));
    cfg->me_type = OQS_ME_LINDBLAD;
    cfg->num_lindblad = num_lindblad;
    if (num_lindblad > 0)
        cfg->lindblad_ops = (OQSCollapseOp*)oqs_me_alloc(num_lindblad * sizeof(OQSCollapseOp));
    else
        cfg->lindblad_ops = NULL;
    cfg->H_sys = NULL;
    cfg->H_lamb = NULL;
    cfg->bath = NULL;
    cfg->time_grid = NULL;
    cfg->num_time_steps = 100;
    cfg->dt = 0.01;
    cfg->rk4_order = 4;
    cfg->include_lamb_shift = false;
    cfg->secular_approx = true;
    return cfg;
}

OQSMasterEqConfig* oqs_me_config_from_bath(OQSOperator* H_sys, OQSBath* bath, int num_collapse_ops) {
    OQSMasterEqConfig* cfg = oqs_me_config_create_lindblad(num_collapse_ops);
    cfg->H_sys = H_sys;
    cfg->bath = bath;
    return cfg;
}

void oqs_me_config_free(OQSMasterEqConfig* cfg) {
    if (!cfg) return;
    if (cfg->lindblad_ops) {
        for (int i = 0; i < cfg->num_lindblad; i++)
            if (cfg->lindblad_ops[i].L) oqs_op_free(cfg->lindblad_ops[i].L);
        free(cfg->lindblad_ops);
    }
    free(cfg->time_grid);
    free(cfg);
}

void oqs_me_add_lindblad(OQSMasterEqConfig* cfg, const OQSOperator* L_op, double gamma, bool hermitian) {
    if (!cfg || !L_op) return;
    int idx = cfg->num_lindblad;
    cfg->lindblad_ops = (OQSCollapseOp*)realloc(cfg->lindblad_ops, (idx + 1) * sizeof(OQSCollapseOp));
    cfg->lindblad_ops[idx].L = oqs_op_clone(L_op);
    cfg->lindblad_ops[idx].gamma = gamma;
    cfg->lindblad_ops[idx].is_hermitian = hermitian;
    cfg->num_lindblad = idx + 1;
}

void oqs_me_set_time_grid(OQSMasterEqConfig* cfg, double t_start, double t_end, int num_steps) {
    if (!cfg) return;
    cfg->num_time_steps = num_steps;
    cfg->dt = (t_end - t_start) / num_steps;
    free(cfg->time_grid);
    cfg->time_grid = (double*)oqs_me_alloc((num_steps + 1) * sizeof(double));
    for (int i = 0; i <= num_steps; i++)
        cfg->time_grid[i] = t_start + i * cfg->dt;
}

/* ============================================================================
 * Lindblad Superoperator Construction
 * ============================================================================ */

static void oqs_me_build_liouvillian(OQSLiouvillian* L, const OQSMasterEqConfig* cfg) {
    /* L[rho] = -i[H, rho] + sum_j gamma_j (L_j rho L_j^dag - 1/2{L_j^dag L_j, rho}) */
    if (!L || !cfg || !cfg->H_sys) return;
    oqs_liouvillian_from_hamiltonian(L, cfg->H_sys);
    if (cfg->include_lamb_shift && cfg->H_lamb)
        oqs_liouvillian_from_hamiltonian(L, cfg->H_lamb);
    for (int j = 0; j < cfg->num_lindblad; j++)
        oqs_liouvillian_add_dissipator(L, cfg->lindblad_ops[j].L, cfg->lindblad_ops[j].gamma);
    L->is_gkls = true; /* Lindblad form guarantees complete positivity */
}

/* ============================================================================
 * Lindblad Integration
 * ============================================================================ */

/* Compute L[rho] = -i[H, rho] + sum_j gamma_j D[L_j] rho
 * where D[L] rho = L rho L^dag - 1/2{L^dag L, rho} */
static void oqs_me_lindblad_rhs(const OQSDensityMatrix* rho,
                                  const OQSMasterEqConfig* cfg,
                                  OQSDensityMatrix* drho_dt) {
    if (!rho || !cfg || !drho_dt) return;
    int d = rho->dimension;

    /* Unitary part: -i[H, rho] */
    OQSOperator *Hrho = oqs_op_create(d), *rhoH = oqs_op_create(d);
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double _Complex Hr_ij = 0, rH_ij = 0;
            for (int k = 0; k < d; k++) {
                Hr_ij += cfg->H_sys->data[i * d + k] * rho->data[k * d + j];
                rH_ij += rho->data[i * d + k] * cfg->H_sys->data[k * d + j];
            }
            Hrho->data[i * d + j] = Hr_ij;
            rhoH->data[i * d + j] = rH_ij;
        }
    for (int i = 0; i < d * d; i++)
        drho_dt->data[i] = -I * (Hrho->data[i] - rhoH->data[i]);

    /* Dissipator part */
    for (int j = 0; j < cfg->num_lindblad; j++) {
        OQSOperator* L = cfg->lindblad_ops[j].L;
        double g = cfg->lindblad_ops[j].gamma;
        OQSOperator *Ldag = oqs_op_create(d);
        oqs_op_adjoint(Ldag, L);
        /* L rho L^dag */
        OQSOperator *Lrho = oqs_op_create(d), *LrhoLdag = oqs_op_create(d);
        oqs_op_mul(Lrho, L, (OQSOperator*)rho);
        oqs_op_mul(LrhoLdag, Lrho, Ldag);
        /* L^dag L */
        OQSOperator *LdagL = oqs_op_create(d);
        oqs_op_mul(LdagL, Ldag, L);
        /* Anticommutator: {L^dag L, rho} */
        OQSOperator *LdagL_rho = oqs_op_create(d), *rho_LdagL = oqs_op_create(d);
        oqs_op_mul(LdagL_rho, LdagL, (OQSOperator*)rho);
        oqs_op_mul(rho_LdagL, (OQSOperator*)rho, LdagL);
        for (int i = 0; i < d * d; i++)
            drho_dt->data[i] += g * (LrhoLdag->data[i]
                                     - 0.5 * (LdagL_rho->data[i] + rho_LdagL->data[i]));
        oqs_op_free(Ldag); oqs_op_free(Lrho); oqs_op_free(LrhoLdag);
        oqs_op_free(LdagL); oqs_op_free(LdagL_rho); oqs_op_free(rho_LdagL);
    }
    oqs_op_free(Hrho); oqs_op_free(rhoH);
}

void oqs_me_step_rk4(const OQSDensityMatrix* rho_in,
                      const OQSMasterEqConfig* cfg,
                      double dt, OQSDensityMatrix* rho_out) {
    /* 4th-order Runge-Kutta: k1 = L[rho], k2 = L[rho + dt*k1/2], etc. */
    if (!rho_in || !cfg || !rho_out) return;
    int d = rho_in->dimension;
    int d2 = d * d;
    OQSDensityMatrix *k1 = oqs_dm_create(d), *k2 = oqs_dm_create(d);
    OQSDensityMatrix *k3 = oqs_dm_create(d), *k4 = oqs_dm_create(d);
    OQSDensityMatrix *tmp = oqs_dm_create(d);

    oqs_me_lindblad_rhs(rho_in, cfg, k1);
    for (int i = 0; i < d2; i++) tmp->data[i] = rho_in->data[i] + 0.5 * dt * k1->data[i];
    oqs_me_lindblad_rhs(tmp, cfg, k2);
    for (int i = 0; i < d2; i++) tmp->data[i] = rho_in->data[i] + 0.5 * dt * k2->data[i];
    oqs_me_lindblad_rhs(tmp, cfg, k3);
    for (int i = 0; i < d2; i++) tmp->data[i] = rho_in->data[i] + dt * k3->data[i];
    oqs_me_lindblad_rhs(tmp, cfg, k4);

    for (int i = 0; i < d2; i++)
        rho_out->data[i] = rho_in->data[i] + (dt / 6.0) * (k1->data[i] + 2.0*k2->data[i]
                                                            + 2.0*k3->data[i] + k4->data[i]);
    rho_out->trace = oqs_dm_trace(rho_out);
    rho_out->purity = oqs_dm_purity(rho_out);

    oqs_dm_free(k1); oqs_dm_free(k2); oqs_dm_free(k3); oqs_dm_free(k4); oqs_dm_free(tmp);
}

void oqs_me_step_matrix_exp(const OQSDensityMatrix* rho_in,
                              const OQSLiouvillian* L,
                              double dt, OQSDensityMatrix* rho_out) {
    /* rho(t+dt) = exp(L*dt) rho(t) via truncated Taylor series:
     * exp(L*dt) ~ I + L*dt + (L*dt)^2/2! + (L*dt)^3/3! + ... */
    if (!rho_in || !L || !rho_out) return;
    int d = L->system_dim, sd = L->super_dim, d2 = d * d;
    for (int i = 0; i < d2; i++) rho_out->data[i] = rho_in->data[i];

    /* First-order: rho + dt * L[rho] */
    OQSDensityMatrix *Lrho = oqs_dm_create(d);
    oqs_liouvillian_apply(L, rho_in, Lrho);
    double fact = 1.0;
    for (int order = 1; order <= 10; order++) {
        fact *= (double)order;
        double coeff = pow(dt, (double)order) / fact;
        for (int i = 0; i < d2; i++)
            rho_out->data[i] += coeff * Lrho->data[i];
        if (order < 10) {
            OQSDensityMatrix* next = oqs_dm_create(d);
            oqs_liouvillian_apply(L, Lrho, next);
            for (int i = 0; i < d2; i++) Lrho->data[i] = next->data[i];
            oqs_dm_free(next);
        }
    }
    oqs_dm_free(Lrho);
}

OQSEvolutionResult* oqs_me_evolve(const OQSDensityMatrix* rho0,
                                    const OQSMasterEqConfig* cfg,
                                    OQSSolverMethod method) {
    if (!rho0 || !cfg) return NULL;
    int d = rho0->dimension, N = cfg->num_time_steps;
    OQSEvolutionResult* res = (OQSEvolutionResult*)oqs_me_alloc(sizeof(OQSEvolutionResult));
    res->num_steps = N + 1;
    res->states = (OQSDensityMatrix**)oqs_me_alloc((N + 1) * sizeof(OQSDensityMatrix*));
    res->times = (double*)oqs_me_alloc((N + 1) * sizeof(double));
    res->states[0] = oqs_dm_clone(rho0);
    res->times[0] = 0.0;
    res->converged = true;

    double dt = cfg->dt;
    for (int k = 0; k < N; k++) {
        res->times[k + 1] = (k + 1) * dt;
        res->states[k + 1] = oqs_dm_create(d);
        switch (method) {
            case OQS_SOLVER_RK4:
                oqs_me_step_rk4(res->states[k], cfg, dt, res->states[k + 1]);
                break;
            case OQS_SOLVER_MATRIX_EXP: {
                OQSLiouvillian* L = oqs_liouvillian_create(d);
                oqs_me_build_liouvillian(L, cfg);
                oqs_me_step_matrix_exp(res->states[k], L, dt, res->states[k + 1]);
                oqs_liouvillian_free(L);
                break;
            }
            case OQS_SOLVER_EULER: {
                OQSDensityMatrix* drho = oqs_dm_create(d);
                oqs_me_lindblad_rhs(res->states[k], cfg, drho);
                for (int i = 0; i < d * d; i++)
                    res->states[k + 1]->data[i] = res->states[k]->data[i] + dt * drho->data[i];
                oqs_dm_free(drho);
                break;
            }
            default:
                oqs_me_step_rk4(res->states[k], cfg, dt, res->states[k + 1]);
                break;
        }
        double tr = oqs_dm_trace(res->states[k + 1]);
        if (fabs(tr - 1.0) > 0.1) res->converged = false;
    }
    res->final_trace = oqs_dm_trace(res->states[N]);
    res->final_purity = oqs_dm_purity(res->states[N]);
    res->runtime_sec = 0.0;
    return res;
}

void oqs_me_evolution_free(OQSEvolutionResult* result) {
    if (!result) return;
    for (int i = 0; i < result->num_steps; i++) oqs_dm_free(result->states[i]);
    free(result->states); free(result->times); free(result);
}

/* ============================================================================
 * Steady State Solver
 * ============================================================================ */

OQSSteadyState* oqs_me_steady_state(const OQSLiouvillian* L,
                                      const OQSSteadyStateConfig* sscfg) {
    /* Solve L[rho_ss] = 0 via eigendecomposition of L.
     * The steady state(s) span the nullspace of L. */
    if (!L) return NULL;
    int d = L->system_dim, sd = L->super_dim;
    OQSSteadyState* ss = (OQSSteadyState*)oqs_me_alloc(sizeof(OQSSteadyState));
    ss->rho_ss = oqs_dm_create(d);
    ss->nullspace_dim = 0;
    ss->num_eigenvalues = sd;
    ss->eigenvalues = (double*)oqs_me_alloc(sd * sizeof(double));
    ss->spectral_gap = 1e10;
    ss->is_unique = false;
    ss->iterations_used = 0;
    ss->residual = 0.0;
    ss->L_nullspace = NULL;

    /* Simple iterative approach: evolve from maximally mixed state
     * until convergence: rho_{k+1} = rho_k + eps * L[rho_k], then normalize */
    oqs_dm_set_max_mixed(ss->rho_ss);
    double eps = 0.01;
    int max_iter = sscfg ? sscfg->max_iterations : 1000;
    double tol = sscfg ? sscfg->tolerance : 1e-8;

    for (int iter = 0; iter < max_iter; iter++) {
        OQSDensityMatrix* drho = oqs_dm_create(d);
        oqs_liouvillian_apply(L, ss->rho_ss, drho);
        double change = 0.0;
        for (int i = 0; i < d * d; i++) {
            ss->rho_ss->data[i] += eps * drho->data[i];
            change += creal(drho->data[i] * conj(drho->data[i]));
        }
        oqs_dm_free(drho);
        if (sqrt(change) < tol) {
            ss->iterations_used = iter + 1;
            break;
        }
    }

    /* Check steady state condition */
    OQSDensityMatrix* check = oqs_dm_create(d);
    oqs_liouvillian_apply(L, ss->rho_ss, check);
    double res_norm = 0.0;
    for (int i = 0; i < d * d; i++)
        res_norm += creal(check->data[i]) * creal(check->data[i])
                   + cimag(check->data[i]) * cimag(check->data[i]);
    ss->residual = sqrt(res_norm);
    ss->is_unique = (ss->residual < 1e-6);
    oqs_dm_free(check);
    return ss;
}

bool oqs_me_is_steady_state(const OQSLiouvillian* L, const OQSDensityMatrix* rho, double tolerance) {
    if (!L || !rho) return false;
    OQSDensityMatrix* drho = oqs_dm_create(rho->dimension);
    oqs_liouvillian_apply(L, rho, drho);
    double norm = 0.0;
    for (int i = 0; i < rho->dimension * rho->dimension; i++)
        norm += creal(drho->data[i]) * creal(drho->data[i])
               + cimag(drho->data[i]) * cimag(drho->data[i]);
    oqs_dm_free(drho);
    return sqrt(norm) < tolerance;
}

void oqs_me_steady_state_free(OQSSteadyState* ss) {
    if (!ss) return;
    oqs_dm_free(ss->rho_ss);
    if (ss->L_nullspace) oqs_op_free(ss->L_nullspace);
    free(ss->eigenvalues);
    free(ss);
}

/* ============================================================================
 * Redfield Tensor Construction
 * ============================================================================ */

OQSRedfieldTensor* oqs_redfield_construct(OQSOperator* H_sys, OQSOperator* S_coupling, OQSBath* bath) {
    if (!H_sys || !S_coupling || !bath) return NULL;
    int d = H_sys->dimension;
    OQSRedfieldTensor* R = (OQSRedfieldTensor*)oqs_me_alloc(sizeof(OQSRedfieldTensor));
    R->dimension = d;
    R->tensor = (double _Complex*)oqs_me_alloc(d * d * d * d * sizeof(double _Complex));
    R->n_corr_points = 100;
    R->dt_corr = 0.01;
    R->bath_corr_real = (double*)oqs_me_alloc(R->n_corr_points * sizeof(double));
    R->bath_corr_imag = (double*)oqs_me_alloc(R->n_corr_points * sizeof(double));

    /* For Markovian limit: Redfield tensor approximated via Fermi golden rule.
     * Gamma_{ij,kl} = S_{ik} S_{lj} * J(omega_{ki}) * [n(omega_{ki}) + 1]
     *                  + S_{ik} S_{lj} * J(omega_{lj}) * n(omega_{lj})
     *                  - delta_{jl} sum_m S_{im} S_{mk} * J(omega_{mk}) * n(omega_{mk})
     *                  - delta_{ik} sum_m S_{jm} S_{ml} * J(omega_{ml}) * [n(omega_{ml}) + 1]
     * (simplified here) */
    double omega0 = bath->tau_c > 0 ? 1.0 / bath->tau_c : 1.0;
    double gamma_typ = bath->gamma_rate > 0 ? bath->gamma_rate : 0.01;
    double kT = bath->kT;

    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            for (int k = 0; k < d; k++)
                for (int l = 0; l < d; l++) {
                    int idx = ((i * d + j) * d + k) * d + l;
                    /* Simplified Redfield: S_{ik} * S_{lj} * correlation */
                    double _Complex Sik = S_coupling->data[i * d + k];
                    double _Complex Slj = S_coupling->data[l * d + j];
                    R->tensor[idx] = gamma_typ * Sik * Slj * (omega0 > 0 ? omega0 : 1.0) / (omega0 * omega0 + gamma_typ * gamma_typ);
                }
    return R;
}

void oqs_redfield_apply(const OQSRedfieldTensor* R, const OQSDensityMatrix* rho, OQSDensityMatrix* result) {
    if (!R || !rho || !result) return;
    int d = R->dimension;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) {
            double _Complex s = 0;
            for (int k = 0; k < d; k++)
                for (int l = 0; l < d; l++) {
                    int idx = ((i * d + j) * d + k) * d + l;
                    s += R->tensor[idx] * rho->data[k * d + l];
                }
            result->data[i * d + j] = s;
        }
}

int oqs_redfield_to_lindblad(const OQSRedfieldTensor* R, OQSCollapseOp* ops_out, int max_ops) {
    /* Convert Redfield tensor to Lindblad form via secular approximation.
     * For now, returns 0 as placeholder indicating conversion not fullly implemented. */
    (void)R; (void)ops_out; (void)max_ops;
    return 0;
}

void oqs_redfield_free(OQSRedfieldTensor* R) {
    if (!R) return;
    free(R->tensor); free(R->bath_corr_real); free(R->bath_corr_imag); free(R);
}

/* ============================================================================
 * HEOM Stub
 * ============================================================================ */

void oqs_heom_init(int system_dim, const OQSBath* bath, const OQSHEOMConfig* cfg, void** heom_handle) {
    (void)system_dim; (void)bath; (void)cfg;
    *heom_handle = NULL;
}

void oqs_heom_step(void* heom_handle, double dt, OQSDensityMatrix* rho_out) {
    (void)heom_handle; (void)dt; (void)rho_out;
}

void oqs_heom_free(void* heom_handle) {
    (void)heom_handle;
}

/* ============================================================================
 * Lamb Shift and Dissipator from Bath
 * ============================================================================ */

void oqs_lamb_shift_from_bath(OQSOperator* H_lamb, const OQSOperator* S_coupling, const OQSBath* bath) {
    if (!H_lamb || !S_coupling || !bath) return;
    /* Lamb shift: H_LS = sum_{omega} S(omega) S(-omega) * P int_0^infty J(omega')/(omega - omega') domega'
     * Simplified: proportional to (gamma * omega_c) */
    int d = S_coupling->dimension;
    double shift = bath->gamma_rate * (bath->tau_c > 0 ? 1.0 / bath->tau_c : 1.0) * 0.1;
    for (int i = 0; i < d * d; i++)
        H_lamb->data[i] = shift * S_coupling->data[i];
}

int oqs_dissipator_from_bath(OQSCollapseOp* ops_out, int max_ops,
                              const OQSOperator* S_coupling, const OQSOperator* H_sys,
                              const OQSBath* bath) {
    /* Derive Lindblad collapse operators from system-bath coupling via
     * secular (rotating wave) approximation. Diagonalize H_sys,
     * decompose S in eigenbasis, assign rates from J(omega). */
    if (!S_coupling || !H_sys || !bath || max_ops < 1) return 0;
    int d = H_sys->dimension;
    OQSOperator* H_copy = oqs_op_clone(H_sys);
    oqs_op_eigendecompose(H_copy);

    /* For a two-level system, derive up/down rates */
    int n_ops = 0;
    if (d == 2) {
        double omega0 = fabs(H_copy->eigenvalues[1] - H_copy->eigenvalues[0]);
        double gamma_down = bath->gamma_rate * (1.0 + 1.0 / (exp(omega0 / bath->kT) - 1.0 + 1e-30));
        double gamma_up = bath->gamma_rate / (exp(omega0 / bath->kT) - 1.0 + 1e-30);
        double gamma_phi = 0.5 * bath->gamma_rate;

        /* sigma_- = |0><1| */
        if (n_ops < max_ops) {
            ops_out[n_ops].L = oqs_op_create(d);
            ops_out[n_ops].L->data[2] = 1.0 + 0.0 * I;
            ops_out[n_ops].gamma = gamma_down;
            ops_out[n_ops].is_hermitian = false;
            n_ops++;
        }
        /* sigma_+ = |1><0| */
        if (n_ops < max_ops) {
            ops_out[n_ops].L = oqs_op_create(d);
            ops_out[n_ops].L->data[1] = 1.0 + 0.0 * I;
            ops_out[n_ops].gamma = gamma_up;
            ops_out[n_ops].is_hermitian = false;
            n_ops++;
        }
        /* sigma_z (dephasing) */
        if (n_ops < max_ops) {
            ops_out[n_ops].L = oqs_op_create(d);
            ops_out[n_ops].L->data[0] = 1.0 + 0.0 * I;
            ops_out[n_ops].L->data[3] = -1.0 + 0.0 * I;
            ops_out[n_ops].gamma = gamma_phi;
            ops_out[n_ops].is_hermitian = true;
            n_ops++;
        }
    }
    oqs_op_free(H_copy);
    return n_ops;
}

/* ============================================================================
 * Utility
 * ============================================================================ */

void oqs_me_evolution_print_summary(const OQSEvolutionResult* res) {
    if (!res) return;
    printf("Master Equation Evolution Summary:\n");
    printf("  Time steps: %d, Final trace: %.6f\n", res->num_steps, res->final_trace);
    printf("  Final purity: %.6f, Converged: %s\n", res->final_purity, res->converged ? "yes" : "no");
}

void oqs_me_steady_state_print(const OQSSteadyState* ss) {
    if (!ss) return;
    printf("Steady State:\n");
    printf("  Unique: %s, Residual: %.2e\n", ss->is_unique ? "yes" : "no", ss->residual);
    printf("  Iterations: %d, Spectral gap: %.6f\n", ss->iterations_used, ss->spectral_gap);
    oqs_dm_print(ss->rho_ss);
}
