with open('src/quantum_integrator.c', 'w') as f:
    f.write("""/**
 * quantum_integrator.c -- Numerical Integration of Quantum Dynamics
 *
 * Implements RK4, Chebyshev, Lanczos, split-operator, and
 * Suzuki-Trotter integrators for Schrodinger and Liouville equations.
 * Knowledge Levels: L5 (Algorithms)
 */
#include "quantum_integrator.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define EPSILON 1e-12
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void *salloc(size_t n) {
    void *p = malloc(n);
    if (!p && n > 0) fprintf(stderr,"integrator: malloc(%zu) failed\n",n);
    return p;
}
static void *scalloc(size_t n, size_t s) {
    void *p = calloc(n,s);
    if (!p && n>0 && s>0) fprintf(stderr,"integrator: calloc(%zu,%zu) failed\n",n,s);
    return p;
}

void integrator_config_init(IntegratorConfig *cfg, IntegratorType type,
                             double dt, double t_final) {
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->type = type;
    cfg->dt = dt;
    cfg->t_current = 0.0;
    cfg->t_final = t_final;
    cfg->n_steps = (int)(t_final / dt);
    cfg->adaptive = 0;
    cfg->atol = 1e-8;
    cfg->rtol = 1e-6;
    cfg->dt_min = dt * 0.01;
    cfg->dt_max = dt * 10.0;
    cfg->lanczos_krylov_dim = 10;
    cfg->chebyshev_order = 20;
    cfg->split_order = 2;
}

void integrator_config_set_adaptive(IntegratorConfig *cfg,
                                     double atol, double rtol,
                                     double dt_min, double dt_max) {
    if (!cfg) return;
    cfg->adaptive = 1;
    cfg->atol = atol;
    cfg->rtol = rtol;
    cfg->dt_min = dt_min;
    cfg->dt_max = dt_max;
}

int integrator_step_count(const IntegratorConfig *cfg) {
    return cfg ? cfg->current_step : 0;
}

void integrator_print_stats(const IntegratorConfig *cfg) {
    if (!cfg) return;
    printf("Integrator stats: steps=%d, H_evals=%d, M_mults=%d, wall=%.3fs\n",
           cfg->current_step, cfg->hamiltonian_evals,
           cfg->matrix_multiplies, cfg->wall_time);
}

/* ================================================================
 * RK4 for Schrodinger Equation
 *
 * k1 = -i*dt * H(t) * psi
 * k2 = -i*dt * H(t+dt/2) * (psi + k1/2)
 * k3 = -i*dt * H(t+dt/2) * (psi + k2/2)
 * k4 = -i*dt * H(t+dt) * (psi + k3)
 * psi_new = psi + (k1 + 2*k2 + 2*k3 + k4)/6
 * ================================================================ */

int rk4_step_schrodinger(PureState *psi, const ControlSystem *cs,
                          const double *fields, double t, double dt) {
    if (!psi || !cs || !fields) return -1;
    int dim = psi->dim;
    double complex *H = scalloc(dim * dim, sizeof(double complex));
    if (!H) return -1;
    control_system_total_hamiltonian(cs, fields, H);

    double complex *k1 = scalloc(dim, sizeof(double complex));
    double complex *k2 = scalloc(dim, sizeof(double complex));
    double complex *k3 = scalloc(dim, sizeof(double complex));
    double complex *k4 = scalloc(dim, sizeof(double complex));
    double complex *tmp = scalloc(dim, sizeof(double complex));
    if (!k1 || !k2 || !k3 || !k4 || !tmp) {
        free(H); free(k1); free(k2); free(k3); free(k4); free(tmp);
        return -1;
    }

    /* k1 = -i * dt * H * psi */
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k1[a] += -I * H[a * dim + b] * psi->coeffs[b] * dt;

    /* k2: psi + k1/2 */
    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + 0.5 * k1[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k2[a] += -I * H[a * dim + b] * tmp[b] * dt;

    /* k3: psi + k2/2 */
    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + 0.5 * k2[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k3[a] += -I * H[a * dim + b] * tmp[b] * dt;

    /* k4: psi + k3 */
    for (int a = 0; a < dim; a++) tmp[a] = psi->coeffs[a] + k3[a];
    for (int a = 0; a < dim; a++)
        for (int b = 0; b < dim; b++)
            k4[a] += -I * H[a * dim + b] * tmp[b] * dt;

    for (int a = 0; a < dim; a++)
        psi->coeffs[a] += (k1[a] + 2.0*k2[a] + 2.0*k3[a] + k4[a]) / 6.0;
    pure_state_normalize(psi);

    free(H); free(k1); free(k2); free(k3); free(k4); free(tmp);
    return 0;
}
""")
print("Part 1 written")
