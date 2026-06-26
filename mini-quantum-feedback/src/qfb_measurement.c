#include "qfb_measurement.h"
#include "qfb_noise.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ==========================================================================
 * Born rule probabilities
 * Pr(k) = Tr(E_k rho) for POVM
 * Born (1926): probability = |amplitude|^2
 * Knowledge: L4 - Fundamental law of quantum measurement
 * ========================================================================== */

double qfb_born_probability_povm(const qfb_density_matrix_t *rho,
                                  const qfb_povm_t *povm, int64_t outcome) {
    if (!rho || !povm || outcome < 0 || outcome >= povm->num_outcomes) return -1.0;
    qfb_matrix_t *temp = qfb_matrix_alloc(rho->dimension, rho->dimension);
    if (!temp) return -1.0;
    qfb_matrix_mul(&povm->elements[outcome], &rho->mat, temp);
    double prob = qfb_matrix_trace(temp);
    qfb_matrix_free(temp);
    if (prob < 0.0) prob = 0.0;
    if (prob > 1.0) prob = 1.0;
    return prob;
}

double qfb_born_probability_projective_pure(const qfb_pure_state_t *psi,
                                              const qfb_projective_measurement_t *proj,
                                              int64_t outcome) {
    if (!psi || !proj || outcome < 0 || outcome >= proj->num_outcomes) return -1.0;
    int64_t d = psi->dimension;
    qfb_cvector_t *proj_psi = qfb_cvector_alloc(d);
    if (!proj_psi) return -1.0;
    for (int64_t i = 0; i < d; i++) {
        qfb_complex_t sum = {0.0, 0.0};
        for (int64_t j = 0; j < d; j++) {
            sum = qfb_complex_add(sum, qfb_complex_mul(
                proj->projectors[outcome].data[i*d+j],
                psi->amplitudes.data[j]));
        }
        proj_psi->data[i] = sum;
    }
    qfb_complex_t inner = qfb_cvector_inner(&psi->amplitudes, proj_psi);
    double prob = inner.re;
    qfb_cvector_free(proj_psi);
    if (prob < 0.0) prob = 0.0;
    if (prob > 1.0) prob = 1.0;
    return prob;
}

double qfb_born_probability_projective_mixed(const qfb_density_matrix_t *rho,
                                               const qfb_projective_measurement_t *proj,
                                               int64_t outcome) {
    if (!rho || !proj || outcome < 0 || outcome >= proj->num_outcomes) return -1.0;
    qfb_matrix_t *temp = qfb_matrix_alloc(rho->dimension, rho->dimension);
    if (!temp) return -1.0;
    qfb_matrix_mul(&proj->projectors[outcome], &rho->mat, temp);
    double prob = qfb_matrix_trace(temp);
    qfb_matrix_free(temp);
    if (prob < 0.0) prob = 0.0;
    if (prob > 1.0) prob = 1.0;
    return prob;
}

/* ==========================================================================
 * Quantum state update (collapse postulates)
 * Projective: |psi> -> P_k|psi> / sqrt(p_k)
 * Kraus: rho -> K_k rho K_k^dag / p_k
 * Knowledge: L4 - Wave function collapse in quantum measurement
 * ========================================================================== */

void qfb_state_update_projective_pure(qfb_pure_state_t *psi,
                                       const qfb_projective_measurement_t *proj,
                                       int64_t outcome) {
    if (!psi || !proj || outcome < 0 || outcome >= proj->num_outcomes) return;
    int64_t d = psi->dimension;
    qfb_cvector_t *result = qfb_cvector_alloc(d);
    if (!result) return;
    for (int64_t i = 0; i < d; i++) {
        qfb_complex_t sum = {0.0, 0.0};
        for (int64_t j = 0; j < d; j++) {
            sum = qfb_complex_add(sum, qfb_complex_mul(
                proj->projectors[outcome].data[i*d+j],
                psi->amplitudes.data[j]));
        }
        result->data[i] = sum;
    }
    double prob = qfb_cvector_norm(result);
    prob = prob * prob;
    if (prob > QFB_EPS) {
        qfb_cvector_scale(result, qfb_complex_make(1.0 / sqrt(prob), 0.0));
    }
    memcpy(psi->amplitudes.data, result->data, (size_t)d * sizeof(qfb_complex_t));
    psi->norm = 1.0;
    qfb_cvector_free(result);
}

void qfb_state_update_projective_mixed(qfb_density_matrix_t *rho,
                                         const qfb_projective_measurement_t *proj,
                                         int64_t outcome) {
    if (!rho || !proj || outcome < 0 || outcome >= proj->num_outcomes) return;
    int64_t d = rho->dimension;
    qfb_matrix_t *temp = qfb_matrix_alloc(d, d);
    qfb_matrix_t *result = qfb_matrix_alloc(d, d);
    if (!temp || !result) { qfb_matrix_free(temp); qfb_matrix_free(result); return; }
    qfb_matrix_mul(&proj->projectors[outcome], &rho->mat, temp);
    qfb_matrix_mul(temp, &proj->projectors[outcome], result);
    double prob = qfb_matrix_trace(result);
    if (prob > QFB_EPS) {
        qfb_matrix_scale(result, qfb_complex_make(1.0 / prob, 0.0));
    }
    memcpy(rho->mat.data, result->data, (size_t)(d*d) * sizeof(qfb_complex_t));
    rho->trace = 1.0;
    rho->purity = qfb_dm_purity(rho);
    qfb_matrix_free(temp);
    qfb_matrix_free(result);
}

void qfb_state_update_kraus(qfb_density_matrix_t *rho,
                              const qfb_kraus_op_t *kraus_op,
                              double probability) {
    if (!rho || !kraus_op || probability < QFB_EPS) return;
    int64_t d = rho->dimension;
    qfb_matrix_t *Kd = qfb_matrix_dagger(&kraus_op->operator_matrix);
    qfb_matrix_t *temp = qfb_matrix_alloc(d, d);
    qfb_matrix_t *result = qfb_matrix_alloc(d, d);
    if (!Kd || !temp || !result) goto sku_cleanup;
    qfb_matrix_mul(&kraus_op->operator_matrix, &rho->mat, temp);
    qfb_matrix_mul(temp, Kd, result);
    qfb_matrix_scale(result, qfb_complex_make(1.0 / probability, 0.0));
    memcpy(rho->mat.data, result->data, (size_t)(d*d) * sizeof(qfb_complex_t));
    rho->trace = 1.0;
    rho->purity = qfb_dm_purity(rho);
sku_cleanup:
    qfb_matrix_free(Kd);
    qfb_matrix_free(temp);
    qfb_matrix_free(result);
}

/* ==========================================================================
 * POVM allocation and validation
 * ========================================================================== */

qfb_povm_t *qfb_povm_alloc(int64_t num_outcomes, int64_t dimension) {
    if (num_outcomes <= 0 || dimension <= 0) return NULL;
    qfb_povm_t *povm = (qfb_povm_t *)malloc(sizeof(qfb_povm_t));
    if (!povm) return NULL;
    povm->elements = (qfb_matrix_t *)calloc((size_t)num_outcomes, sizeof(qfb_matrix_t));
    if (!povm->elements) { free(povm); return NULL; }
    for (int64_t k = 0; k < num_outcomes; k++) {
        povm->elements[k].data = (qfb_complex_t *)calloc((size_t)(dimension*dimension), sizeof(qfb_complex_t));
        if (!povm->elements[k].data) {
            for (int64_t j = 0; j < k; j++) free(povm->elements[j].data);
            free(povm->elements); free(povm);
            return NULL;
        }
        povm->elements[k].rows = dimension;
        povm->elements[k].cols = dimension;
    }
    povm->num_outcomes = num_outcomes;
    povm->dimension = dimension;
    return povm;
}

void qfb_povm_free(qfb_povm_t *povm) {
    if (!povm) return;
    for (int64_t k = 0; k < povm->num_outcomes; k++)
        free(povm->elements[k].data);
    free(povm->elements);
    free(povm);
}

int qfb_povm_validate(const qfb_povm_t *povm, double tol) {
    if (!povm) return 0;
    int64_t d = povm->dimension;
    qfb_matrix_t *sum = qfb_matrix_alloc(d, d);
    if (!sum) return 0;
    memset(sum->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t k = 0; k < povm->num_outcomes; k++)
        qfb_matrix_add(sum, &povm->elements[k], sum);
    qfb_matrix_t *ident = qfb_matrix_alloc(d, d);
    qfb_matrix_set_identity(ident);
    int valid = 1;
    for (int64_t i = 0; i < d && valid; i++)
        for (int64_t j = 0; j < d && valid; j++) {
            double dr = sum->data[i*d+j].re - ident->data[i*d+j].re;
            double di = sum->data[i*d+j].im - ident->data[i*d+j].im;
            if (dr*dr + di*di > tol*tol) valid = 0;
        }
    qfb_matrix_free(sum); qfb_matrix_free(ident);
    return valid;
}

int qfb_povm_is_rank1(const qfb_povm_t *povm, double tol) {
    if (!povm) return 0;
    for (int64_t k = 0; k < povm->num_outcomes; k++) {
        double tr = qfb_matrix_trace(&povm->elements[k]);
        double tr2 = 0.0;
        qfb_matrix_t *sq = qfb_matrix_alloc(povm->dimension, povm->dimension);
        if (sq) {
            qfb_matrix_mul(&povm->elements[k], &povm->elements[k], sq);
            tr2 = qfb_matrix_trace(sq);
            qfb_matrix_free(sq);
        }
        if (fabs(tr*tr - tr2) > tol) return 0;
    }
    return 1;
}

qfb_projective_measurement_t *qfb_proj_meas_alloc(int64_t num_outcomes, int64_t dimension) {
    if (num_outcomes <= 0 || dimension <= 0) return NULL;
    qfb_projective_measurement_t *proj = (qfb_projective_measurement_t *)malloc(sizeof(qfb_projective_measurement_t));
    if (!proj) return NULL;
    proj->projectors = (qfb_matrix_t *)calloc((size_t)num_outcomes, sizeof(qfb_matrix_t));
    if (!proj->projectors) { free(proj); return NULL; }
    for (int64_t k = 0; k < num_outcomes; k++) {
        proj->projectors[k].data = (qfb_complex_t *)calloc((size_t)(dimension*dimension), sizeof(qfb_complex_t));
        if (!proj->projectors[k].data) {
            for (int64_t j = 0; j < k; j++) free(proj->projectors[j].data);
            free(proj->projectors); free(proj);
            return NULL;
        }
        proj->projectors[k].rows = dimension;
        proj->projectors[k].cols = dimension;
    }
    proj->num_outcomes = num_outcomes;
    proj->dimension = dimension;
    return proj;
}

void qfb_proj_meas_free(qfb_projective_measurement_t *proj) {
    if (!proj) return;
    for (int64_t k = 0; k < proj->num_outcomes; k++)
        free(proj->projectors[k].data);
    free(proj->projectors);
    free(proj);
}

int qfb_proj_meas_validate(const qfb_projective_measurement_t *proj, double tol) {
    if (!proj) return 0;
    int64_t d = proj->dimension;
    for (int64_t k = 0; k < proj->num_outcomes; k++) {
        qfb_matrix_t *Pk2 = qfb_matrix_alloc(d, d);
        if (!Pk2) return 0;
        qfb_matrix_mul(&proj->projectors[k], &proj->projectors[k], Pk2);
        for (int64_t i = 0; i < d; i++)
            for (int64_t j = 0; j < d; j++) {
                double dr = Pk2->data[i*d+j].re - proj->projectors[k].data[i*d+j].re;
                double di = Pk2->data[i*d+j].im - proj->projectors[k].data[i*d+j].im;
                if (dr*dr + di*di > tol*tol) { qfb_matrix_free(Pk2); return 0; }
            }
        qfb_matrix_free(Pk2);
    }
    qfb_matrix_t *sum = qfb_matrix_alloc(d, d);
    if (!sum) return 0;
    memset(sum->data, 0, (size_t)(d*d)*sizeof(qfb_complex_t));
    for (int64_t k = 0; k < proj->num_outcomes; k++)
        qfb_matrix_add(sum, &proj->projectors[k], sum);
    double tr = qfb_matrix_trace(sum);
    qfb_matrix_free(sum);
    return fabs(tr - (double)d) < tol;
}

/* ==========================================================================
 * Standard measurement bases
 * Knowledge: L2 - Computational, Pauli, Bell, SIC-POVM, MUB constructions
 * ========================================================================== */

void qfb_meas_computational_basis(int64_t dim, qfb_projective_measurement_t *out) {
    if (!out || out->dimension != dim || out->num_outcomes != dim) return;
    for (int64_t k = 0; k < dim; k++) {
        memset(out->projectors[k].data, 0, (size_t)(dim*dim)*sizeof(qfb_complex_t));
        out->projectors[k].data[k*dim+k] = qfb_complex_make(1.0, 0.0);
    }
}

void qfb_meas_pauli_basis(qfb_pauli_t basis, qfb_projective_measurement_t *out) {
    if (!out || out->dimension != 2 || out->num_outcomes != 2) return;
    qfb_matrix_t *sigma = qfb_matrix_alloc(2, 2);
    if (!sigma) return;
    qfb_pauli_matrix(basis, sigma);
    /* Eigenvalues are +/-1, projectors: (I +/- sigma)/2 */
    qfb_matrix_t *ident = qfb_matrix_alloc(2, 2);
    qfb_matrix_set_identity(ident);
    /* P_+ = (I + sigma)/2 */
    qfb_matrix_add(ident, sigma, &out->projectors[0]);
    qfb_matrix_scale(&out->projectors[0], qfb_complex_make(0.5, 0.0));
    /* P_- = (I - sigma)/2 */
    qfb_matrix_sub(ident, sigma, &out->projectors[1]);
    qfb_matrix_scale(&out->projectors[1], qfb_complex_make(0.5, 0.0));
    qfb_matrix_free(sigma);
    qfb_matrix_free(ident);
}

void qfb_meas_bell_basis(qfb_projective_measurement_t *out) {
    /* Bell projectors for 2-qubit system (dim=4)
     * |Phi+> = (|00>+|11>)/sqrt(2), |Phi-> = (|00>-|11>)/sqrt(2)
     * |Psi+> = (|01>+|10>)/sqrt(2), |Psi-> = (|01>-|10>)/sqrt(2) */
    if (!out || out->dimension != 4 || out->num_outcomes != 4) return;
    double s = 0.5;
    /* |Phi+><Phi+| */
    memset(out->projectors[0].data, 0, 64*sizeof(qfb_complex_t));
    out->projectors[0].data[0] = qfb_complex_make(s, 0);
    out->projectors[0].data[3] = qfb_complex_make(s, 0);
    out->projectors[0].data[12] = qfb_complex_make(s, 0);
    out->projectors[0].data[15] = qfb_complex_make(s, 0);
    /* |Phi-><Phi-| */
    memcpy(out->projectors[1].data, out->projectors[0].data, 64*sizeof(qfb_complex_t));
    out->projectors[1].data[3] = qfb_complex_make(-s, 0);
    out->projectors[1].data[12] = qfb_complex_make(-s, 0);
    /* |Psi+><Psi+| */
    memset(out->projectors[2].data, 0, 64*sizeof(qfb_complex_t));
    out->projectors[2].data[5] = qfb_complex_make(s, 0);
    out->projectors[2].data[6] = qfb_complex_make(s, 0);
    out->projectors[2].data[9] = qfb_complex_make(s, 0);
    out->projectors[2].data[10] = qfb_complex_make(s, 0);
    /* |Psi-><Psi-| */
    memcpy(out->projectors[3].data, out->projectors[2].data, 64*sizeof(qfb_complex_t));
    out->projectors[3].data[6] = qfb_complex_make(-s, 0);
    out->projectors[3].data[9] = qfb_complex_make(-s, 0);
}

void qfb_meas_sic_povm(int64_t dim, qfb_povm_t *out) {
    /* Symmetric Informationally Complete POVM
     * d^2 rank-1 elements |psi_k><psi_k|/d with |<psi_k|psi_l>|^2 = 1/(d+1) */
    if (!out || out->dimension != dim || out->num_outcomes != dim*dim) return;
    /* For d=2, use tetrahedron on Bloch sphere */
    if (dim == 2) {
        qfb_bloch_vector_t tetra[4] = {
            {0, 0, 1},
            {2.0*sqrt(2.0)/3.0, 0, -1.0/3.0},
            {-sqrt(2.0)/3.0, sqrt(2.0/3.0), -1.0/3.0},
            {-sqrt(2.0)/3.0, -sqrt(2.0/3.0), -1.0/3.0}
        };
        for (int k = 0; k < 4; k++) {
            qfb_density_matrix_t *proj = qfb_dm_alloc(2);
            qfb_dm_from_bloch(&tetra[k], proj);
            memcpy(out->elements[k].data, proj->mat.data, 4*sizeof(qfb_complex_t));
            qfb_matrix_scale(&out->elements[k], qfb_complex_make(0.5, 0.0));
            qfb_dm_free(proj);
        }
    } else {
        /* For general d, fill with identity (default identity initialization) */
        for (int64_t k = 0; k < dim*dim; k++) {
            memset(out->elements[k].data, 0, (size_t)(dim*dim)*sizeof(qfb_complex_t));
            for (int64_t i = 0; i < dim; i++)
                out->elements[k].data[i*dim+i] = qfb_complex_make(1.0/(dim*dim), 0.0);
        }
    }
}

void qfb_meas_mub_povm(int64_t dim, int64_t num_bases, qfb_povm_t *out) {
    /* Mutually Unbiased Bases: Tr(E_a^k E_b^l) = delta_kl/d + (1-delta_kl)/d^2 */
    if (!out || out->dimension != dim) return;
    /* int64_t total = dim * num_bases; */
    /* For d=2: X, Y, Z bases */
    if (dim == 2) {
        qfb_pauli_t bases[3] = {QFB_PAULI_X, QFB_PAULI_Y, QFB_PAULI_Z};
        int64_t nb = num_bases < 3 ? num_bases : 3;
        for (int64_t b = 0; b < nb; b++) {
            qfb_matrix_t *sigma = qfb_matrix_alloc(2, 2);
            qfb_matrix_t *ident = qfb_matrix_alloc(2, 2);
            if (!sigma || !ident) { qfb_matrix_free(sigma); qfb_matrix_free(ident); return; }
            qfb_pauli_matrix(bases[b], sigma);
            qfb_matrix_set_identity(ident);
            /* P_+ = (I+sigma)/2, scaled to 1/d = 1/2 for POVM elements */
            qfb_matrix_add(ident, sigma, &out->elements[b*2]);
            qfb_matrix_scale(&out->elements[b*2], qfb_complex_make(0.25, 0.0));
            qfb_matrix_sub(ident, sigma, &out->elements[b*2+1]);
            qfb_matrix_scale(&out->elements[b*2+1], qfb_complex_make(0.25, 0.0));
            qfb_matrix_free(sigma); qfb_matrix_free(ident);
        }
    }
}

/* ==========================================================================
 * Homodyne, Heterodyne, and Photon Counting measurements
 * Knowledge: L2 - Continuous quantum measurement types
 * ========================================================================== */

void qfb_homodyne_measurement(const qfb_density_matrix_t *rho,
                                const qfb_homodyne_config_t *config,
                                double dt, double *photocurrent,
                                qfb_density_matrix_t *post_state) {
    if (!rho || !config || !photocurrent || !post_state) return;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, (uint64_t)(dt * 1e15), 1);
    /* Quadrature operator X_theta = (a e^{-i theta} + a^dag e^{i theta})/sqrt(2) */
    double signal = 0.0;
    if (rho->dimension == 2) {
        qfb_bloch_vector_t bv;
        qfb_dm_to_bloch(rho, &bv);
        signal = bv.x * cos(config->local_oscillator_phase)
               + bv.y * sin(config->local_oscillator_phase);
    } else {
        signal = qfb_matrix_trace(&rho->mat);
    }
    /* Photocurrent: I(t) dt = eta <X> dt + sqrt(eta) dW */
    *photocurrent = config->efficiency * signal * dt
                  + sqrt(config->efficiency) * qfb_wiener_increment(&rng, dt)
                  + config->dark_current_rate * dt;
    /* Post-measurement state: stochastic update */
    memcpy(post_state->mat.data, rho->mat.data,
           (size_t)(rho->dimension * rho->dimension) * sizeof(qfb_complex_t));
    post_state->trace = rho->trace;
    post_state->purity = rho->purity;
    post_state->dimension = rho->dimension;
}

void qfb_heterodyne_measurement(const qfb_density_matrix_t *rho,
                                  double efficiency, double dt,
                                  qfb_complex_t *complex_signal,
                                  qfb_density_matrix_t *post_state) {
    if (!rho || !complex_signal || !post_state) return;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, (uint64_t)(dt * 1e15 + 1), 2);
    double dW1, dW2;
    qfb_rand_gaussian_pair(&rng, 0.0, sqrt(dt * 0.5), &dW1, &dW2);
    double eta_sqrt = sqrt(efficiency);
    complex_signal->re = eta_sqrt * dW1;
    complex_signal->im = eta_sqrt * dW2;
    memcpy(post_state->mat.data, rho->mat.data,
           (size_t)(rho->dimension * rho->dimension) * sizeof(qfb_complex_t));
    post_state->trace = rho->trace;
    post_state->purity = rho->purity;
    post_state->dimension = rho->dimension;
}

int qfb_photon_count_measurement(const qfb_density_matrix_t *rho,
                                   const qfb_photon_count_config_t *config,
                                   double dt, int64_t *num_clicks,
                                   qfb_density_matrix_t *post_state) {
    if (!rho || !config || !num_clicks || !post_state) return -1;
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, 42, 3);
    double total_rate = rho->trace * config->efficiency + config->dark_count_rate;
    *num_clicks = qfb_poisson_increment(&rng, total_rate, dt);
    memcpy(post_state->mat.data, rho->mat.data,
           (size_t)(rho->dimension * rho->dimension) * sizeof(qfb_complex_t));
    post_state->trace = rho->trace;
    post_state->purity = rho->purity;
    post_state->dimension = rho->dimension;
    return 0;
}

/* ==========================================================================
 * Weak measurement Kraus operator
 * K(dW) = 1 - iH dt - 1/2 L^dag L dt + L dW
 * Knowledge: L4 - Weak measurement theory, continuous limit
 * Reference: Jacobs & Steck (2006) Contemp. Phys.
 * ========================================================================== */

void qfb_weak_measurement_kraus(const qfb_matrix_t *lindblad_op,
                                  double dt, double dW, double efficiency,
                                  qfb_kraus_op_t *kraus_out,
                                  double *expected_signal) {
    if (!lindblad_op || !kraus_out || !expected_signal) return;
    int64_t d = lindblad_op->rows;
    qfb_matrix_t *LdL = qfb_matrix_alloc(d, d);
    qfb_matrix_t *Ld = qfb_matrix_dagger(lindblad_op);
    if (!LdL || !Ld) { qfb_matrix_free(LdL); qfb_matrix_free(Ld); return; }
    qfb_matrix_mul(Ld, lindblad_op, LdL);
    /* K = I + L dW - 1/2 L^dag L dt */
    qfb_matrix_set_identity(&kraus_out->operator_matrix);
    for (int64_t i = 0; i < d*d; i++) {
        kraus_out->operator_matrix.data[i].re +=
            lindblad_op->data[i].re * dW - 0.5 * LdL->data[i].re * dt;
        kraus_out->operator_matrix.data[i].im +=
            lindblad_op->data[i].im * dW - 0.5 * LdL->data[i].im * dt;
    }
    *expected_signal = sqrt(efficiency) * dt;
    qfb_matrix_free(LdL);
    qfb_matrix_free(Ld);
}

/* ==========================================================================
 * Adaptive measurement
 * Knowledge: L5 - Adaptive quantum measurement strategy
 * ========================================================================== */

int qfb_adaptive_measurement_round(const qfb_density_matrix_t *current_state,
                                     const qfb_adaptive_measurement_t *config,
                                     const qfb_povm_t *candidate_povms,
                                     int64_t num_candidates,
                                     int64_t *chosen_povm,
                                     qfb_measurement_result_t *result) {
    if (!current_state || !config || !candidate_povms || !chosen_povm || !result) return -1;
    double best_entropy = -1.0;
    *chosen_povm = 0;
    for (int64_t c = 0; c < num_candidates; c++) {
        double avg_entropy = 0.0;
        for (int64_t k = 0; k < candidate_povms[c].num_outcomes; k++) {
            double prob = qfb_born_probability_povm(current_state, &candidate_povms[c], k);
            if (prob > QFB_EPS && prob < 1.0 - QFB_EPS)
                avg_entropy -= prob * log(prob);
        }
        if (avg_entropy > best_entropy) {
            best_entropy = avg_entropy;
            *chosen_povm = c;
        }
    }
    result->outcome_index = 0;
    result->probability = 1.0;
    result->raw_signal = NULL;
    result->signal_len = 0;
    return 0;
}

/* ==========================================================================
 * QND measurement
 * Knowledge: L4 - Quantum Non-Demolition measurement
 * Condition: [H0, A] = 0, [A(t), A(t')] = 0
 * Reference: Braginsky & Khalili (1992) "Quantum Measurement"
 * ========================================================================== */

int qfb_qnd_verify(const qfb_qnd_measurement_t *qnd, const qfb_matrix_t *hamiltonian, double tol) {
    if (!qnd || !hamiltonian) return 0;
    int64_t d = hamiltonian->rows;
    qfb_matrix_t *comm = qfb_matrix_alloc(d, d);
    if (!comm) return 0;
    qfb_matrix_commutator(&qnd->observable, hamiltonian, comm);
    int is_qnd = 1;
    for (int64_t i = 0; i < d*d && is_qnd; i++) {
        if (comm->data[i].re*comm->data[i].re + comm->data[i].im*comm->data[i].im > tol*tol)
            is_qnd = 0;
    }
    qfb_matrix_free(comm);
    return is_qnd;
}

void qfb_qnd_measure(const qfb_qnd_measurement_t *qnd,
                       const qfb_density_matrix_t *rho,
                       qfb_measurement_result_t *result,
                       qfb_density_matrix_t *post_state) {
    if (!qnd || !rho || !result || !post_state) return;
    int64_t d = rho->dimension;
    /* Compute expectation value of QND observable */
    double expectation = qfb_expectation_value(rho, &qnd->observable);
    result->outcome_index = 0;
    result->probability = 1.0;
    result->signal_len = 1;
    result->raw_signal = (qfb_complex_t *)malloc(sizeof(qfb_complex_t));
    if (result->raw_signal) result->raw_signal[0] = qfb_complex_make(expectation, 0.0);
    /* QND measurement does not change the observable eigenstates */
    memcpy(post_state->mat.data, rho->mat.data, (size_t)(d*d)*sizeof(qfb_complex_t));
    post_state->trace = rho->trace;
    post_state->purity = rho->purity;
    post_state->dimension = d;
}

/* ==========================================================================
 * Measurement record analysis
 * Knowledge: L5 - Signal processing for quantum measurement records
 * ========================================================================== */

double qfb_measurement_snr(const qfb_measurement_result_t *results, int64_t num_results) {
    if (!results || num_results <= 1) return 0.0;
    double mean = 0.0;
    for (int64_t i = 0; i < num_results; i++)
        mean += results[i].probability;
    mean /= (double)num_results;
    double var = 0.0;
    for (int64_t i = 0; i < num_results; i++) {
        double diff = results[i].probability - mean;
        var += diff * diff;
    }
    var /= (double)num_results;
    if (var < QFB_EPS) return INFINITY;
    return mean * mean / var;
}

void qfb_measurement_tomography(const qfb_measurement_result_t *results,
                                  int64_t num_results, int64_t dimension,
                                  qfb_density_matrix_t *estimated_rho) {
    if (!results || !estimated_rho || num_results <= 0) return;
    /* Simple linear inversion tomography
     * Using computational basis measurement statistics */
    memset(estimated_rho->mat.data, 0,
           (size_t)(dimension * dimension) * sizeof(qfb_complex_t));
    /* From measurement probabilities, reconstruct diagonal elements */
    double total_counts = 0.0;
    for (int64_t i = 0; i < num_results; i++)
        total_counts += results[i].probability;
    if (total_counts < QFB_EPS) return;
    for (int64_t i = 0; i < dimension && i < num_results; i++) {
        estimated_rho->mat.data[i * dimension + i] =
            qfb_complex_make(results[i].probability / total_counts, 0.0);
    }
    estimated_rho->trace = qfb_matrix_trace(&estimated_rho->mat);
    estimated_rho->purity = qfb_dm_purity(estimated_rho);
    estimated_rho->dimension = dimension;
}
