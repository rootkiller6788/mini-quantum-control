#include "oqs_trajectories.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Open Quantum Systems - Quantum Trajectories Implementation
 * MCWF, quantum jumps, diffusive unraveling.
 * Refs: Dalibard et al. (1992), Plenio & Knight (1998)
 */

static void* oqs_traj_alloc(size_t size) {
    void* p = calloc(1, size);
    if (!p) { fprintf(stderr, "OQS-TRAJ: alloc failed\n"); abort(); }
    return p;
}

static double oqs_traj_gauss(void) {
    double u1 = (double)rand() / (double)RAND_MAX;
    double u2 = (double)rand() / (double)RAND_MAX;
    return sqrt(-2.0 * log(u1 + 1e-15)) * cos(2.0 * OQS_PI * u2);
}

OQSStateVector* oqs_sv_create(int dimension) {
    OQSStateVector* sv = (OQSStateVector*)oqs_traj_alloc(sizeof(OQSStateVector));
    sv->amplitudes = (double _Complex*)oqs_traj_alloc(dimension * sizeof(double _Complex));
    sv->dimension = dimension; sv->norm = 0.0; sv->normalized = false;
    return sv;
}

void oqs_sv_free(OQSStateVector* sv) { if (sv) { free(sv->amplitudes); free(sv); } }

OQSStateVector* oqs_sv_clone(const OQSStateVector* sv) {
    if (!sv) return NULL;
    OQSStateVector* c = oqs_sv_create(sv->dimension);
    for (int i = 0; i < sv->dimension; i++) c->amplitudes[i] = sv->amplitudes[i];
    c->norm = sv->norm; c->normalized = sv->normalized; return c;
}

void oqs_sv_set_basis(OQSStateVector* sv, int index) {
    if (!sv || index < 0 || index >= sv->dimension) return;
    for (int i = 0; i < sv->dimension; i++)
        sv->amplitudes[i] = (i == index) ? (1.0 + 0.0 * I) : 0;
    sv->norm = 1.0; sv->normalized = true;
}

void oqs_sv_normalize(OQSStateVector* sv) {
    if (!sv) return;
    double nrm = oqs_sv_norm(sv);
    if (nrm < 1e-30) return;
    for (int i = 0; i < sv->dimension; i++) sv->amplitudes[i] /= nrm;
    sv->norm = 1.0; sv->normalized = true;
}

double oqs_sv_norm(const OQSStateVector* sv) {
    if (!sv) return 0.0;
    double n2 = 0.0;
    for (int i = 0; i < sv->dimension; i++)
        n2 += creal(sv->amplitudes[i]) * creal(sv->amplitudes[i])
            + cimag(sv->amplitudes[i]) * cimag(sv->amplitudes[i]);
    return sqrt(n2);
}

OQSComplex oqs_sv_inner(const OQSStateVector* a, const OQSStateVector* b) {
    if (!a || !b || a->dimension != b->dimension) return 0.0 + 0.0 * I;
    double _Complex ip = 0;
    for (int i = 0; i < a->dimension; i++) ip += conj(a->amplitudes[i]) * b->amplitudes[i];
    return ip;
}

void oqs_sv_to_dm(const OQSStateVector* sv, OQSDensityMatrix* dm) {
    if (!sv || !dm || sv->dimension != dm->dimension) return;
    int d = sv->dimension;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            dm->data[i * d + j] = sv->amplitudes[i] * conj(sv->amplitudes[j]);
    dm->trace = 1.0; dm->purity = 1.0; dm->is_physical = true;
}

OQSEffectiveHamiltonian* oqs_eff_hamiltonian_create(OQSOperator* H_sys,
                                                      OQSCollapseOp* ops, int n_ops) {
    if (!H_sys) return NULL;
    OQSEffectiveHamiltonian* heff = (OQSEffectiveHamiltonian*)oqs_traj_alloc(sizeof(OQSEffectiveHamiltonian));
    heff->H_sys = oqs_op_clone(H_sys); heff->H_eff = oqs_op_clone(H_sys);
    heff->collapse_ops = (OQSCollapseOp*)oqs_traj_alloc(n_ops * sizeof(OQSCollapseOp));
    heff->num_collapse = n_ops; heff->is_constructed = true;
    int d = H_sys->dimension;
    for (int j = 0; j < n_ops; j++) {
        heff->collapse_ops[j].L = oqs_op_clone(ops[j].L);
        heff->collapse_ops[j].gamma = ops[j].gamma;
        heff->collapse_ops[j].is_hermitian = ops[j].is_hermitian;
        OQSOperator *Ldag = oqs_op_create(d), *LdagL = oqs_op_create(d);
        oqs_op_adjoint(Ldag, heff->collapse_ops[j].L);
        oqs_op_mul(LdagL, Ldag, heff->collapse_ops[j].L);
        for (int i = 0; i < d * d; i++)
            heff->H_eff->data[i] -= 0.5 * heff->collapse_ops[j].gamma * I * LdagL->data[i];
        oqs_op_free(Ldag); oqs_op_free(LdagL);
    }
    return heff;
}

void oqs_eff_hamiltonian_free(OQSEffectiveHamiltonian* heff) {
    if (!heff) return;
    oqs_op_free(heff->H_sys); oqs_op_free(heff->H_eff);
    for (int i = 0; i < heff->num_collapse; i++) oqs_op_free(heff->collapse_ops[i].L);
    free(heff->collapse_ops); free(heff);
}

void oqs_eff_hamiltonian_apply(const OQSEffectiveHamiltonian* heff,
                                const OQSStateVector* psi, OQSStateVector* result) {
    if (!heff || !psi || !result) return;
    int d = psi->dimension;
    for (int i = 0; i < d; i++) { result->amplitudes[i] = 0;
        for (int j = 0; j < d; j++)
            result->amplitudes[i] += heff->H_eff->data[i * d + j] * psi->amplitudes[j]; }
}

OQSMCWFConfig oqs_mcwf_config_default(void) {
    OQSMCWFConfig cfg;
    cfg.max_trajectories = 100; cfg.max_time_steps = 1000;
    cfg.dt = 0.01; cfg.total_time = 10.0;
    cfg.record_jump_times = true; cfg.record_states = true;
    cfg.record_stride = 10; cfg.random_seed = 12345;
    return cfg;
}

double oqs_jump_probability(const OQSStateVector* psi, const OQSCollapseOp* op, double dt) {
    if (!psi || !op || !op->L) return 0.0;
    int d = psi->dimension;
    OQSOperator *Ldag = oqs_op_create(d), *LdagL = oqs_op_create(d);
    oqs_op_adjoint(Ldag, op->L); oqs_op_mul(LdagL, Ldag, op->L);
    double _Complex expect = 0;
    for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
            expect += conj(psi->amplitudes[i]) * LdagL->data[i * d + j] * psi->amplitudes[j];
    oqs_op_free(Ldag); oqs_op_free(LdagL);
    return creal(expect) * op->gamma * dt;
}

int oqs_select_jump_channel(const OQSStateVector* psi, OQSCollapseOp* ops,
                              int n_ops, double uniform_rand) {
    if (!psi || !ops || n_ops < 1) return -1;
    double* probs = (double*)oqs_traj_alloc(n_ops * sizeof(double));
    double total = 0.0;
    for (int k = 0; k < n_ops; k++) { probs[k] = oqs_jump_probability(psi, &ops[k], 1.0); total += probs[k]; }
    if (total < 1e-30) { free(probs); return -1; }
    double cum = 0.0; int selected = 0;
    for (int k = 0; k < n_ops; k++) { cum += probs[k] / total; if (uniform_rand <= cum) { selected = k; break; } }
    free(probs); return selected;
}

void oqs_mcwf_single_trajectory(const OQSStateVector* psi0,
                                  const OQSEffectiveHamiltonian* heff,
                                  const OQSMCWFConfig* cfg, OQSTrajectory* traj) {
    if (!psi0 || !heff || !cfg || !traj) return;
    int d = psi0->dimension, n_steps = cfg->max_time_steps;
    traj->num_steps = n_steps + 1; traj->total_time = cfg->total_time; traj->num_jumps = 0;
    traj->states = (OQSStateVector**)oqs_traj_alloc((n_steps + 1) * sizeof(OQSStateVector*));
    traj->times = (double*)oqs_traj_alloc((n_steps + 1) * sizeof(double));
    traj->jump_indices = (int*)oqs_traj_alloc(n_steps * sizeof(int));
    traj->terminated = false;
    traj->states[0] = oqs_sv_clone(psi0); traj->times[0] = 0.0;
    double dt = cfg->dt;
    OQSStateVector* psi = oqs_sv_clone(psi0);
    for (int step = 0; step < n_steps; step++) {
        OQSStateVector* dpsi = oqs_sv_create(d);
        oqs_eff_hamiltonian_apply(heff, psi, dpsi);
        for (int i = 0; i < d; i++) psi->amplitudes[i] += -I * dpsi->amplitudes[i] * dt;
        oqs_sv_free(dpsi);
        double total_prob = 0.0;
        for (int k = 0; k < heff->num_collapse; k++)
            total_prob += oqs_jump_probability(psi, &heff->collapse_ops[k], dt);
        double r = (double)rand() / (double)RAND_MAX;
        if (r < total_prob && total_prob > 0) {
            int jump_k = oqs_select_jump_channel(psi, heff->collapse_ops, heff->num_collapse, r / total_prob);
            if (jump_k >= 0) {
                OQSStateVector* jumped = oqs_sv_create(d);
                OQSOperator* Lk = heff->collapse_ops[jump_k].L;
                for (int i = 0; i < d; i++) { jumped->amplitudes[i] = 0;
                    for (int j = 0; j < d; j++) jumped->amplitudes[i] += Lk->data[i*d+j] * psi->amplitudes[j]; }
                oqs_sv_normalize(jumped);
                for (int i = 0; i < d; i++) psi->amplitudes[i] = jumped->amplitudes[i];
                oqs_sv_free(jumped);
                traj->jump_indices[traj->num_jumps++] = jump_k;
            }
        }
        oqs_sv_normalize(psi);
        traj->times[step + 1] = (step + 1) * dt;
        traj->states[step + 1] = oqs_sv_clone(psi);
    }
    oqs_sv_free(psi);
}

OQSMCWFEnsemble* oqs_mcwf_evolve(const OQSStateVector* psi0,
                                   const OQSEffectiveHamiltonian* heff,
                                   const OQSMCWFConfig* cfg) {
    if (!psi0 || !heff || !cfg) return NULL;
    int d = psi0->dimension;
    OQSMCWFEnsemble* ens = (OQSMCWFEnsemble*)oqs_traj_alloc(sizeof(OQSMCWFEnsemble));
    ens->num_trajectories = cfg->max_trajectories; ens->total_jumps = 0;
    ens->rho_avg = oqs_dm_create(d); oqs_dm_set_zero(ens->rho_avg);
    ens->jump_counts = (double*)oqs_traj_alloc(heff->num_collapse * sizeof(double));
    ens->jump_rate_estimates = (double*)oqs_traj_alloc(heff->num_collapse * sizeof(double));
    for (int i = 0; i < heff->num_collapse; i++) { ens->jump_counts[i]=0; ens->jump_rate_estimates[i]=0; }
    OQSTrajectory traj;
    for (int n = 0; n < cfg->max_trajectories; n++) {
        oqs_mcwf_single_trajectory(psi0, heff, cfg, &traj);
        OQSDensityMatrix* rho_final = oqs_dm_create(d);
        oqs_sv_to_dm(traj.states[traj.num_steps - 1], rho_final);
        for (int i = 0; i < d*d; i++) ens->rho_avg->data[i] += rho_final->data[i] / cfg->max_trajectories;
        ens->total_jumps += traj.num_jumps;
        for (int j = 0; j < traj.num_jumps && j < heff->num_collapse; j++)
            ens->jump_counts[traj.jump_indices[j]] += 1.0;
        for (int s = 0; s < traj.num_steps; s++) oqs_sv_free(traj.states[s]);
        free(traj.states); free(traj.times); free(traj.jump_indices); oqs_dm_free(rho_final);
    }
    ens->rho_trace = oqs_dm_trace(ens->rho_avg); ens->rho_purity = oqs_dm_purity(ens->rho_avg);
    for (int k = 0; k < heff->num_collapse; k++)
        ens->jump_rate_estimates[k] = ens->jump_counts[k] / (cfg->max_trajectories * cfg->total_time);
    return ens;
}

void oqs_mcwf_ensemble_free(OQSMCWFEnsemble* ens) {
    if (!ens) return; oqs_dm_free(ens->rho_avg);
    free(ens->jump_counts); free(ens->jump_rate_estimates);
    if (ens->sample_states) { for(int i=0;i<ens->num_trajectories;i++) oqs_dm_free(ens->sample_states[i]); free(ens->sample_states); }
    free(ens);
}

void oqs_diffusive_step(OQSStateVector* psi, const OQSEffectiveHamiltonian* heff,
                         const OQSDiffusiveConfig* cfg, double dt, double dW) {
    if (!psi || !heff || !cfg) return; int d = psi->dimension;
    OQSStateVector* det_part = oqs_sv_create(d);
    oqs_eff_hamiltonian_apply(heff, psi, det_part);
    for (int i = 0; i < d; i++) psi->amplitudes[i] += -I * det_part->amplitudes[i] * dt;
    if (cfg->measurement_op) {
        OQSOperator* L = cfg->measurement_op;
        double _Complex L_expect = 0;
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++)
            L_expect += conj(psi->amplitudes[i]) * L->data[i*d+j] * psi->amplitudes[j];
        OQSStateVector* stoch = oqs_sv_create(d);
        for (int i = 0; i < d; i++) { stoch->amplitudes[i]=0;
            for (int j = 0; j < d; j++)
                stoch->amplitudes[i] += (L->data[i*d+j] - L_expect*(i==j?1.0:0)) * psi->amplitudes[j]; }
        for (int i = 0; i < d; i++) psi->amplitudes[i] += sqrt(cfg->epsilon) * stoch->amplitudes[i] * dW;
        oqs_sv_free(stoch);
    }
    oqs_sv_normalize(psi); oqs_sv_free(det_part);
}

void oqs_diffusive_evolve(const OQSStateVector* psi0, const OQSEffectiveHamiltonian* heff,
                           const OQSDiffusiveConfig* cfg, int num_steps, double dt,
                           OQSTrajectory* result) {
    if (!psi0 || !heff || !result) return; int d = psi0->dimension;
    result->num_steps = num_steps+1; result->total_time = num_steps*dt;
    result->states = (OQSStateVector**)oqs_traj_alloc((num_steps+1)*sizeof(OQSStateVector*));
    result->times = (double*)oqs_traj_alloc((num_steps+1)*sizeof(double));
    result->jump_indices = NULL; result->num_jumps = 0; result->terminated = false;
    result->states[0] = oqs_sv_clone(psi0); result->times[0] = 0.0;
    OQSStateVector* psi = oqs_sv_clone(psi0);
    for (int k = 0; k < num_steps; k++) {
        double dW = sqrt(dt) * oqs_traj_gauss();
        oqs_diffusive_step(psi, heff, cfg, dt, dW);
        result->times[k+1] = (k+1)*dt; result->states[k+1] = oqs_sv_clone(psi);
    }
    oqs_sv_free(psi);
}

OQSWaitingTimeDist* oqs_waiting_time_distribution(
    const OQSStateVector* psi0, const OQSEffectiveHamiltonian* heff,
    double max_time, int num_bins) {
    if (!psi0 || !heff) return NULL;
    OQSWaitingTimeDist* wtd = (OQSWaitingTimeDist*)oqs_traj_alloc(sizeof(OQSWaitingTimeDist));
    wtd->num_points = num_bins;
    wtd->times = (double*)oqs_traj_alloc(num_bins*sizeof(double));
    wtd->pdf = (double*)oqs_traj_alloc(num_bins*sizeof(double));
    double bin_width = max_time / num_bins;
    double total_rate = 0.0;
    for (int k = 0; k < heff->num_collapse; k++)
        total_rate += oqs_jump_probability(psi0, &heff->collapse_ops[k], 1.0);
    wtd->jump_rate = total_rate; wtd->mean_wait = total_rate > 0 ? 1.0/total_rate : 1e10;
    for (int i = 0; i < num_bins; i++) {
        wtd->times[i] = (i + 0.5) * bin_width;
        wtd->pdf[i] = total_rate * exp(-total_rate * wtd->times[i]);
    }
    return wtd;
}

void oqs_waiting_time_free(OQSWaitingTimeDist* wtd) {
    if (!wtd) return; free(wtd->times); free(wtd->pdf); free(wtd);
}

void oqs_trajectory_free(OQSTrajectory* traj) {
    if (!traj) return;
    for (int i = 0; i < traj->num_steps; i++) oqs_sv_free(traj->states[i]);
    free(traj->states); free(traj->times);
    if (traj->jump_indices) free(traj->jump_indices);
}

void oqs_trajectory_print_summary(const OQSTrajectory* traj) {
    if (!traj) return;
    printf("Quantum Trajectory: steps=%d, jumps=%d, T=%.4f, rate=%.4f\n",
           traj->num_steps, traj->num_jumps, traj->total_time,
           traj->total_time > 0 ? traj->num_jumps / traj->total_time : 0.0);
}

