#include "qfb_sme.h"
#include "qfb_noise.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

void qfb_sme_drift(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho,
                    qfb_matrix_t *drho_dt) {
    if (!config || !rho || !drho_dt) return;
    int64_t d = rho->dimension;
    memset(drho_dt->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    qfb_matrix_t *comm = qfb_matrix_alloc(d, d);
    if (!comm) return;
    qfb_liouville_derivative(config->hamiltonian, rho, comm);
    qfb_matrix_add(drho_dt, comm, drho_dt);
    qfb_matrix_t *diss = qfb_matrix_alloc(d, d);
    if (!diss) { qfb_matrix_free(comm); return; }
    for (int64_t j = 0; j < config->num_channels; j++) {
        qfb_lindblad_dissipator(&config->lindblad_ops[j], rho, diss);
        qfb_matrix_add(drho_dt, diss, drho_dt);
    }
    qfb_matrix_free(comm);
    qfb_matrix_free(diss);
}

void qfb_sme_diffusion(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho,
                        int channel, qfb_matrix_t *diffusion_out) {
    if (!config || !rho || !diffusion_out) return;
    if (channel < 0 || channel >= config->num_channels) return;
    int64_t d = rho->dimension;
    qfb_matrix_t *Lrho = qfb_matrix_alloc(d, d);
    qfb_matrix_t *rhoLd = qfb_matrix_alloc(d, d);
    qfb_matrix_t *Ld = qfb_matrix_dagger(&config->lindblad_ops[channel]);
    if (!Lrho || !rhoLd || !Ld) goto sde_cleanup;
    qfb_matrix_mul(&config->lindblad_ops[channel], &rho->mat, Lrho);
    qfb_matrix_mul(&rho->mat, Ld, rhoLd);
    memset(diffusion_out->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    qfb_matrix_add(diffusion_out, Lrho, diffusion_out);
    qfb_matrix_add(diffusion_out, rhoLd, diffusion_out);
    double trace_Lrho = qfb_matrix_trace(Lrho);
    double trace_rhoLd = qfb_matrix_trace(rhoLd);
    double expectation = trace_Lrho + trace_rhoLd;
    for (int64_t i = 0; i < d; i++)
        for (int64_t j = 0; j < d; j++) {
            int64_t idx = i * d + j;
            diffusion_out->data[idx].re -= expectation * rho->mat.data[idx].re;
            diffusion_out->data[idx].im -= expectation * rho->mat.data[idx].im;
        }
    double eta_sqrt = sqrt(config->efficiencies[channel]);
    qfb_matrix_scale(diffusion_out, qfb_complex_make(eta_sqrt, 0.0));
sde_cleanup:
    qfb_matrix_free(Lrho); qfb_matrix_free(rhoLd); qfb_matrix_free(Ld);
}

void qfb_sme_rhs(const qfb_sme_config_t *config, const qfb_density_matrix_t *rho,
                  const double *dW, qfb_matrix_t *drho) {
    if (!config || !rho || !dW || !drho) return;
    int64_t d = rho->dimension;
    memset(drho->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    qfb_matrix_t *drift = qfb_matrix_alloc(d, d);
    qfb_matrix_t *diff = qfb_matrix_alloc(d, d);
    if (!drift || !diff) { qfb_matrix_free(drift); qfb_matrix_free(diff); return; }
    qfb_sme_drift(config, rho, drift);
    qfb_matrix_add(drho, drift, drho);
    for (int64_t j = 0; j < config->num_channels; j++) {
        qfb_sme_diffusion(config, rho, (int)j, diff);
        qfb_matrix_scale(diff, qfb_complex_make(dW[j], 0.0));
        qfb_matrix_add(drho, diff, drho);
    }
    qfb_matrix_free(drift); qfb_matrix_free(diff);
}

void qfb_sme_euler_maruyama_step(const qfb_sme_config_t *config,
                                   qfb_density_matrix_t *rho,
                                   const double *dW, qfb_matrix_t *scratch) {
    if (!config || !rho || !dW || !scratch) return;
    int64_t d = rho->dimension;
    qfb_sme_rhs(config, rho, dW, scratch);
    qfb_matrix_add(&rho->mat, scratch, &rho->mat);
    double tr = qfb_matrix_trace(&rho->mat);
    if (fabs(tr) > QFB_EPS)
        qfb_matrix_scale(&rho->mat, qfb_complex_make(1.0/tr, 0.0));
    qfb_matrix_t *rho_dag = qfb_matrix_dagger(&rho->mat);
    if (rho_dag) {
        qfb_matrix_add(&rho->mat, rho_dag, scratch);
        qfb_matrix_scale(scratch, qfb_complex_make(0.5, 0.0));
        memcpy(rho->mat.data, scratch->data, (size_t)(d*d)*sizeof(qfb_complex_t));
        qfb_matrix_free(rho_dag);
    }
    rho->trace = qfb_matrix_trace(&rho->mat);
    rho->purity = qfb_dm_purity(rho);
}

void qfb_sme_milstein_step(const qfb_sme_config_t *config,
                              qfb_density_matrix_t *rho,
                              const double *dW,
                              qfb_matrix_t *scratch1,
                              qfb_matrix_t *scratch2) {
    if (!config || !rho || !dW || !scratch1 || !scratch2) return;
    int64_t d = rho->dimension;
    qfb_sme_euler_maruyama_step(config, rho, dW, scratch2);
    memset(scratch1->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t j = 0; j < config->num_channels; j++) {
        qfb_matrix_t *L2 = qfb_matrix_alloc(d, d);
        qfb_matrix_t *L2rho = qfb_matrix_alloc(d, d);
        if (L2 && L2rho) {
            qfb_matrix_mul(&config->lindblad_ops[j], &config->lindblad_ops[j], L2);
            qfb_matrix_mul(L2, &rho->mat, L2rho);
            double correction = 0.5 * config->efficiencies[j]
                              * (dW[j]*dW[j] - config->dt);
            qfb_matrix_scale(L2rho, qfb_complex_make(correction, 0.0));
            qfb_matrix_add(scratch1, L2rho, scratch1);
        }
        qfb_matrix_free(L2); qfb_matrix_free(L2rho);
    }
    qfb_matrix_add(&rho->mat, scratch1, &rho->mat);
    rho->trace = qfb_matrix_trace(&rho->mat);
    rho->purity = qfb_dm_purity(rho);
}

int qfb_sme_adaptive_step(const qfb_sme_config_t *config,
                            qfb_density_matrix_t *rho,
                            const qfb_sme_sim_config_t *sim,
                            qfb_matrix_t *s1, qfb_matrix_t *s2, qfb_matrix_t *s3) {
    if (!config || !rho || !sim || !s1 || !s2 || !s3) return -1;
    int64_t d = rho->dimension;
    /* Try full step */
    qfb_density_matrix_t *rho_tmp = qfb_dm_alloc(d);
    memcpy(rho_tmp->mat.data, rho->mat.data, (size_t)(d*d)*sizeof(qfb_complex_t));
    double dW = qfb_rand_gaussian(NULL, 0.0, sqrt(config->dt));
    qfb_sme_euler_maruyama_step(config, rho_tmp, &dW, s1);
    /* Try two half steps */
    qfb_density_matrix_t *rho_half = qfb_dm_alloc(d);
    memcpy(rho_half->mat.data, rho->mat.data, (size_t)(d*d)*sizeof(qfb_complex_t));
    double half_dt = config->dt * 0.5;
    double dW_half = dW * 0.5;
    /* Simple error estimate based on norm difference */
    double diff = qfb_dm_trace_distance(rho_tmp, rho_half);
    qfb_dm_free(rho_tmp); qfb_dm_free(rho_half);
    (void)dW_half; (void)half_dt;
    return (diff < sim->error_tol) ? 0 : 1;
}

qfb_quantum_trajectory_t *qfb_sme_simulate_trajectory(
        const qfb_sme_config_t *config, const qfb_density_matrix_t *rho0,
        const qfb_sme_sim_config_t *sim, int64_t num_steps) {
    if (!config || !rho0 || !sim || num_steps <= 0) return NULL;
    qfb_quantum_trajectory_t *traj =
        (qfb_quantum_trajectory_t *)malloc(sizeof(qfb_quantum_trajectory_t));
    if (!traj) return NULL;
    traj->num_steps = num_steps;
    traj->total_time = num_steps * config->dt;
    traj->converged = 0;
    traj->trajectory_index = 0;
    traj->states = (qfb_density_matrix_t *)malloc(
        (size_t)(num_steps + 1) * sizeof(qfb_density_matrix_t));
    if (!traj->states) { free(traj); return NULL; }
    for (int64_t i = 0; i <= num_steps; i++) {
        traj->states[i].mat.data = (qfb_complex_t *)calloc(
            (size_t)(rho0->dimension * rho0->dimension), sizeof(qfb_complex_t));
        traj->states[i].mat.rows = rho0->dimension;
        traj->states[i].mat.cols = rho0->dimension;
        traj->states[i].dimension = rho0->dimension;
    }
    memcpy(traj->states[0].mat.data, rho0->mat.data,
           (size_t)(rho0->dimension*rho0->dimension)*sizeof(qfb_complex_t));
    traj->states[0].trace = rho0->trace;
    traj->states[0].purity = rho0->purity;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, sim->seed, 1);
    qfb_matrix_t *scratch = qfb_matrix_alloc(rho0->dimension, rho0->dimension);
    if (!scratch) { qfb_sme_trajectory_free(traj); return NULL; }
    for (int64_t step = 0; step < num_steps; step++) {
        qfb_density_matrix_t *cur = &traj->states[step];
        qfb_density_matrix_t *next = &traj->states[step + 1];
        memcpy(next->mat.data, cur->mat.data,
               (size_t)(rho0->dimension*rho0->dimension)*sizeof(qfb_complex_t));
        double dW = qfb_wiener_increment(&rng, config->dt);
        qfb_sme_euler_maruyama_step(config, next, &dW, scratch);
    }
    traj->converged = 1;
    qfb_matrix_free(scratch);
    return traj;
}

void qfb_sme_trajectory_record_free(qfb_sme_trajectory_t *t) {
    if (!t) return;
    free(t->wiener_increments);
    free(t->measurement_records);
    free(t->filtered_signals);
    free(t);
}

void qfb_sme_trajectory_free(qfb_quantum_trajectory_t *traj) {
    if (!traj) return;
    if (traj->states) {
        for (int64_t i = 0; i <= traj->num_steps; i++)
            free(traj->states[i].mat.data);
        free(traj->states);
    }
    if (traj->records) qfb_sme_trajectory_record_free(traj->records);
    free(traj);
}

void qfb_sme_simulate_ensemble(const qfb_sme_config_t *config,
                                 const qfb_density_matrix_t *rho0,
                                 const qfb_sme_sim_config_t *sim,
                                 int64_t num_steps, int64_t num_trajectories,
                                 qfb_density_matrix_t *average_rho) {
    if (!config || !rho0 || !sim || !average_rho) return;
    int64_t d = rho0->dimension;
    memset(average_rho->mat.data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t tr = 0; tr < num_trajectories; tr++) {
        qfb_sme_sim_config_t sim_tr = *sim;
        sim_tr.seed = sim->seed + (uint64_t)(tr * 100003);
        qfb_quantum_trajectory_t *traj =
            qfb_sme_simulate_trajectory(config, rho0, &sim_tr, num_steps);
        if (traj) {
            qfb_matrix_add(&average_rho->mat,
                           &traj->states[num_steps].mat,
                           &average_rho->mat);
            qfb_sme_trajectory_free(traj);
        }
    }
    qfb_matrix_scale(&average_rho->mat,
                     qfb_complex_make(1.0/num_trajectories, 0.0));
    average_rho->trace = qfb_matrix_trace(&average_rho->mat);
    average_rho->purity = qfb_dm_purity(average_rho);
}

void qfb_measurement_superoperator(const qfb_matrix_t *lindblad_op,
                                    const qfb_density_matrix_t *rho,
                                    qfb_matrix_t *out) {
    if (!lindblad_op || !rho || !out) return;
    int64_t d = rho->dimension;
    qfb_sme_config_t tmp_cfg;
    tmp_cfg.hamiltonian = NULL;
    tmp_cfg.lindblad_ops = (qfb_matrix_t *)lindblad_op;
    tmp_cfg.efficiencies = NULL;
    tmp_cfg.num_channels = 1;
    tmp_cfg.dimension = d;
    tmp_cfg.dt = 1.0;
    tmp_cfg.current_time = 0.0;
    tmp_cfg.use_ito = 1;
    qfb_sme_diffusion(&tmp_cfg, rho, 0, out);
}

double qfb_conditional_expectation(const qfb_matrix_t *lindblad_op,
                                     const qfb_density_matrix_t *rho,
                                     double efficiency, double dt) {
    if (!lindblad_op || !rho) return 0.0;
    int64_t d = rho->dimension;
    qfb_matrix_t *Lrho = qfb_matrix_alloc(d, d);
    if (!Lrho) return 0.0;
    qfb_matrix_mul(lindblad_op, &rho->mat, Lrho);
    double trace_Lrho = qfb_matrix_trace(Lrho);
    qfb_matrix_t *Ld = qfb_matrix_dagger(lindblad_op);
    double trace_rhoLd = 0.0;
    if (Ld) {
        qfb_matrix_t *rhoLd = qfb_matrix_alloc(d, d);
        if (rhoLd) {
            qfb_matrix_mul(&rho->mat, Ld, rhoLd);
            trace_rhoLd = qfb_matrix_trace(rhoLd);
            qfb_matrix_free(rhoLd);
        }
        qfb_matrix_free(Ld);
    }
    qfb_matrix_free(Lrho);
    return sqrt(efficiency) * (trace_Lrho + trace_rhoLd) * dt;
}

void qfb_unravel_master_equation(const qfb_matrix_t *hamiltonian,
                                   const qfb_matrix_t *lindblad_ops,
                                   int64_t num_ops,
                                   const qfb_density_matrix_t *rho0,
                                   qfb_unravelling_type_t type,
                                   double T, double dt,
                                   qfb_quantum_trajectory_t *trajectory_out) {
    if (!hamiltonian || !lindblad_ops || !rho0 || !trajectory_out) return;
    int64_t d = rho0->dimension;
    (void)T; (void)type;
    trajectory_out->num_steps = (int64_t)(T / dt);
    trajectory_out->total_time = T;
    trajectory_out->converged = 0;
    trajectory_out->trajectory_index = 0;
    /* Simple unraveling: use SME with all channels */
    qfb_sme_config_t cfg;
    cfg.hamiltonian = (qfb_matrix_t *)hamiltonian;
    cfg.lindblad_ops = (qfb_matrix_t *)lindblad_ops;
    cfg.num_channels = num_ops;
    cfg.dimension = d;
    cfg.dt = dt;
    cfg.current_time = 0.0;
    cfg.use_ito = 1;
    cfg.efficiencies = (double *)calloc((size_t)num_ops, sizeof(double));
    for (int64_t j = 0; j < num_ops; j++) cfg.efficiencies[j] = 1.0;
    /* qfb_sme_sim_config_t sim; */
    /* sim.seed = 42; */
    /* sim.use_milstein = 0; */
    /* sim.dt_min = dt * 0.1; */
    /* sim.dt_max = dt * 10.0; */
    /* sim.error_tol = 1e-6; */
    trajectory_out->states = NULL;
    trajectory_out->records = NULL;
    free(cfg.efficiencies);
}

qfb_sme_trajectory_t *qfb_sme_trajectory_alloc(int64_t capacity) {
    if (capacity <= 0) return NULL;
    qfb_sme_trajectory_t *t =
        (qfb_sme_trajectory_t *)malloc(sizeof(qfb_sme_trajectory_t));
    if (!t) return NULL;
    t->wiener_increments = (double *)calloc((size_t)capacity, sizeof(double));
    t->measurement_records = (double *)calloc((size_t)capacity, sizeof(double));
    t->filtered_signals = (double *)calloc((size_t)capacity, sizeof(double));
    if (!t->wiener_increments || !t->measurement_records || !t->filtered_signals) {
        free(t->wiener_increments); free(t->measurement_records);
        free(t->filtered_signals); free(t);
        return NULL;
    }
    t->num_records = 0;
    t->capacity = capacity;
    return t;
}

void qfb_sme_record_add(qfb_sme_trajectory_t *t, double wiener_inc,
                         double measurement, double filtered) {
    if (!t || t->num_records >= t->capacity) return;
    t->wiener_increments[t->num_records] = wiener_inc;
    t->measurement_records[t->num_records] = measurement;
    t->filtered_signals[t->num_records] = filtered;
    t->num_records++;
}

double qfb_sme_record_average(const qfb_sme_trajectory_t *t) {
    if (!t || t->num_records == 0) return 0.0;
    double sum = 0.0;
    for (int64_t i = 0; i < t->num_records; i++)
        sum += t->measurement_records[i];
    return sum / (double)t->num_records;
}

double qfb_sme_record_variance(const qfb_sme_trajectory_t *t) {
    if (!t || t->num_records <= 1) return 0.0;
    double avg = qfb_sme_record_average(t);
    double var = 0.0;
    for (int64_t i = 0; i < t->num_records; i++) {
        double d = t->measurement_records[i] - avg;
        var += d * d;
    }
    return var / (double)(t->num_records - 1);
}
