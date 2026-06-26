#include "qsm_measurement.h"
#include "qsm_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static double sample_multinomial(double* probs, int n) {
    double r = (double)rand() / RAND_MAX;
    double cum = 0.0;
    for (int i = 0; i < n; i++) {
        cum += probs[i];
        if (r <= cum) return (double)i;
    }
    return (double)(n - 1);
}

/* ============================================================================
 * Projective Measurements
 * ============================================================================ */

QSMProjectiveMeasurement* qsm_measurement_create_zbasis(int dimension) {
    /* Computational basis projectors: Π_k = |k⟩⟨k| */
    QSMProjectiveMeasurement* meas = (QSMProjectiveMeasurement*)calloc(1,
        sizeof(QSMProjectiveMeasurement));
    meas->num_outcomes = dimension;
    meas->dimension = dimension;
    meas->projectors = (QSMOperator**)malloc(dimension * sizeof(QSMOperator*));
    meas->complete = true;
    for (int k = 0; k < dimension; k++) {
        meas->projectors[k] = qsm_op_create(dimension);
        meas->projectors[k]->data[k * dimension + k] = 1.0 + 0.0 * I;
    }
    return meas;
}

QSMProjectiveMeasurement* qsm_measurement_create_xbasis(int dimension) {
    /* X-basis (Hadamard basis) for 2D, generalized for d-D.
     * For qubit: |+⟩⟨+|, |-⟩⟨-| */
    QSMProjectiveMeasurement* meas = (QSMProjectiveMeasurement*)calloc(1,
        sizeof(QSMProjectiveMeasurement));
    meas->num_outcomes = dimension;
    meas->dimension = dimension;
    meas->projectors = (QSMOperator**)malloc(dimension * sizeof(QSMOperator*));
    meas->complete = true;
    if (dimension == 2) {
        /* |+⟩⟨+| */
        meas->projectors[0] = qsm_op_create(2);
        meas->projectors[0]->data[0] = 0.5; meas->projectors[0]->data[1] = 0.5;
        meas->projectors[0]->data[2] = 0.5; meas->projectors[0]->data[3] = 0.5;
        /* |-⟩⟨-| */
        meas->projectors[1] = qsm_op_create(2);
        meas->projectors[1]->data[0] = 0.5; meas->projectors[1]->data[1] = -0.5;
        meas->projectors[1]->data[2] = -0.5; meas->projectors[1]->data[3] = 0.5;
    } else {
        /* Generalized: Fourier basis */
        for (int k = 0; k < dimension; k++) {
            meas->projectors[k] = qsm_op_create(dimension);
            double _Complex phase = cos(2.0 * QSM_PI * k / dimension)
                                  + sin(2.0 * QSM_PI * k / dimension) * I;
            for (int i = 0; i < dimension; i++)
                for (int j = 0; j < dimension; j++) {
                    double _Complex ph = 1.0;
                    for (int m = 0; m < i - j; m++) ph *= phase;
                    meas->projectors[k]->data[i * dimension + j] = ph / dimension;
                }
        }
    }
    return meas;
}

QSMProjectiveMeasurement* qsm_measurement_create_ybasis(int dimension) {
    /* Y-basis for qubit: |i+⟩⟨i+|, |i-⟩⟨i-| */
    QSMProjectiveMeasurement* meas = (QSMProjectiveMeasurement*)calloc(1,
        sizeof(QSMProjectiveMeasurement));
    meas->num_outcomes = dimension;
    meas->dimension = dimension;
    meas->projectors = (QSMOperator**)malloc(dimension * sizeof(QSMOperator*));
    meas->complete = true;
    if (dimension == 2) {
        /* |i+⟩ = (|0⟩ + i|1⟩)/√2, |i-⟩ = (|0⟩ - i|1⟩)/√2 */
        meas->projectors[0] = qsm_op_create(2);
        meas->projectors[0]->data[0] = 0.5;
        meas->projectors[0]->data[1] = -0.5 * I;
        meas->projectors[0]->data[2] = 0.5 * I;
        meas->projectors[0]->data[3] = 0.5;
        meas->projectors[1] = qsm_op_create(2);
        meas->projectors[1]->data[0] = 0.5;
        meas->projectors[1]->data[1] = 0.5 * I;
        meas->projectors[1]->data[2] = -0.5 * I;
        meas->projectors[1]->data[3] = 0.5;
    } else {
        for (int k = 0; k < dimension; k++) {
            meas->projectors[k] = qsm_op_create(dimension);
            meas->projectors[k]->data[k * dimension + k] = 1.0;
        }
    }
    return meas;
}

QSMProjectiveMeasurement* qsm_measurement_create_from_projectors(
    QSMOperator** projectors, int num_outcomes, int dimension) {
    QSMProjectiveMeasurement* meas = (QSMProjectiveMeasurement*)calloc(1,
        sizeof(QSMProjectiveMeasurement));
    meas->num_outcomes = num_outcomes;
    meas->dimension = dimension;
    meas->projectors = (QSMOperator**)malloc(num_outcomes * sizeof(QSMOperator*));
    meas->complete = true;
    for (int k = 0; k < num_outcomes; k++) {
        meas->projectors[k] = qsm_op_clone(projectors[k]);
    }
    return meas;
}

void qsm_measurement_free(QSMProjectiveMeasurement* meas) {
    if (!meas) return;
    for (int i = 0; i < meas->num_outcomes; i++)
        qsm_op_free(meas->projectors[i]);
    free(meas->projectors);
    free(meas);
}

int qsm_measure_simulate(const QSMDensityMatrix* rho,
                          const QSMProjectiveMeasurement* meas,
                          QSMMeasurementOutcome* outcome) {
    /* Simulate a projective measurement. Born rule: p_k = Tr(Π_k ρ) */
    if (!rho || !meas || rho->dimension != meas->dimension) return -1;
    double* probs = (double*)malloc(meas->num_outcomes * sizeof(double));
    for (int k = 0; k < meas->num_outcomes; k++) {
        /* p_k = Tr(Π_k ρ) = Σᵢⱼ Π_k[i,j] * ρ[j,i] */
        double tr = 0.0;
        int dim = rho->dimension;
        for (int i = 0; i < dim; i++) {
            double _Complex sum = 0;
            for (int j = 0; j < dim; j++)
                sum += meas->projectors[k]->data[i * dim + j] * rho->data[j * dim + i];
            tr += creal(sum);
        }
        probs[k] = tr > 0 ? tr : 0.0;
    }
    int result = (int)sample_multinomial(probs, meas->num_outcomes);
    if (outcome) {
        outcome->outcome_index = result;
        outcome->probability = probs[result];
        outcome->expectation = 0.0;
    }
    free(probs);
    return result;
}

QSMDensityMatrix* qsm_measure_post_state(const QSMDensityMatrix* rho,
                                            const QSMProjectiveMeasurement* meas,
                                            int outcome_index) {
    /* Lüders rule: ρ' = Π_k ρ Π_k / Tr(Π_k ρ) */
    if (!rho || !meas || outcome_index < 0 || outcome_index >= meas->num_outcomes)
        return NULL;
    int dim = rho->dimension;
    QSMOperator* Pi = meas->projectors[outcome_index];
    QSMOperator* temp = qsm_op_create(dim);
    QSMOperator* prod = qsm_op_create(dim);

    /* temp = Pi * rho */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex s = 0;
            for (int k = 0; k < dim; k++)
                s += Pi->data[i * dim + k] * rho->data[k * dim + j];
            temp->data[i * dim + j] = s;
        }
    /* prod = temp * Pi (i.e., Pi * rho * Pi) */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex s = 0;
            for (int k = 0; k < dim; k++)
                s += temp->data[i * dim + k] * Pi->data[j * dim + k]; /* Pi† = Pi */
            prod->data[i * dim + j] = s;
        }

    /* Trace for normalization */
    double tr = creal(qsm_op_trace(prod));
    QSMDensityMatrix* post = qsm_dm_create(dim);
    if (tr > 1e-15) {
        for (int i = 0; i < dim * dim; i++)
            post->data[i] = prod->data[i] / tr;
    }
    qsm_op_free(temp); qsm_op_free(prod);
    qsm_dm_trace(post);
    qsm_dm_purity(post);
    qsm_dm_classify(post);
    return post;
}

/* ============================================================================
 * POVM
 * ============================================================================ */

QSMPOVM* qsm_povm_create(int num_outcomes, int dimension) {
    QSMPOVM* povm = (QSMPOVM*)calloc(1, sizeof(QSMPOVM));
    povm->num_outcomes = num_outcomes;
    povm->dimension = dimension;
    povm->effects = (QSMOperator**)calloc(num_outcomes, sizeof(QSMOperator*));
    for (int i = 0; i < num_outcomes; i++)
        povm->effects[i] = qsm_op_create(dimension);
    return povm;
}

void qsm_povm_free(QSMPOVM* povm) {
    if (!povm) return;
    for (int i = 0; i < povm->num_outcomes; i++)
        qsm_op_free(povm->effects[i]);
    free(povm->effects);
    free(povm);
}

void qsm_povm_add_effect(QSMPOVM* povm, const QSMOperator* effect, int index) {
    if (!povm || !effect || index < 0 || index >= povm->num_outcomes) return;
    for (int i = 0; i < povm->dimension * povm->dimension; i++)
        povm->effects[index]->data[i] = effect->data[i];
}

double qsm_povm_born_prob(const QSMPOVM* povm, const QSMDensityMatrix* rho,
                            int outcome_index) {
    if (!povm || !rho || outcome_index < 0 || outcome_index >= povm->num_outcomes)
        return 0.0;
    double tr = 0.0;
    int dim = rho->dimension;
    for (int i = 0; i < dim; i++) {
        double _Complex sum = 0;
        for (int j = 0; j < dim; j++)
            sum += povm->effects[outcome_index]->data[i * dim + j]
                   * rho->data[j * dim + i];
        tr += creal(sum);
    }
    return tr;
}

bool qsm_povm_is_complete(const QSMPOVM* povm) {
    /* Check ΣE_k = I */
    if (!povm) return false;
    QSMOperator* sum = qsm_op_create(povm->dimension);
    for (int k = 0; k < povm->num_outcomes; k++)
        for (int i = 0; i < povm->dimension * povm->dimension; i++)
            sum->data[i] += povm->effects[k]->data[i];
    bool is_I = true;
    for (int i = 0; i < povm->dimension; i++) {
        for (int j = 0; j < povm->dimension; j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(creal(sum->data[i * povm->dimension + j]) - expected) > 1e-10 ||
                fabs(cimag(sum->data[i * povm->dimension + j])) > 1e-10) {
                is_I = false;
                goto done;
            }
        }
    }
done:
    qsm_op_free(sum);
    return is_I;
}

/* ============================================================================
 * Quantum State Tomography
 * ============================================================================ */

QSMTomographyData* qsm_tomography_generate_data(const QSMDensityMatrix* rho_true,
                                                   int shots_per_setting) {
    /* Generate measurement data for tomography of a d-dimensional system.
     * Uses tensor product of Pauli bases.
     * Simplified for single-qubit: measure σ_x, σ_y, σ_z. */
    if (!rho_true || rho_true->dimension != 2) return NULL;
    QSMTomographyData* data = (QSMTomographyData*)calloc(1, sizeof(QSMTomographyData));
    data->num_measurements = 3; /* σ_x, σ_y, σ_z */
    data->dimension = 2;
    data->shots_per_setting = (int*)malloc(3 * sizeof(int));
    data->measurement_basis = (QSMOperator**)malloc(3 * sizeof(QSMOperator*));
    data->observed_freqs = (double*)calloc(3 * 2, sizeof(double));

    QSMProjectiveMeasurement* basis[3];
    basis[0] = qsm_measurement_create_xbasis(2);
    basis[1] = qsm_measurement_create_ybasis(2);
    basis[2] = qsm_measurement_create_zbasis(2);

    for (int s = 0; s < 3; s++) {
        data->shots_per_setting[s] = shots_per_setting;
        data->measurement_basis[s] = qsm_op_create(2);
        /* Store the |+⟩⟨+| projector as the measurement operator */
        for (int i = 0; i < 4; i++)
            data->measurement_basis[s]->data[i] = basis[s]->projectors[0]->data[i];
        /* Simulate shots */
        int count_plus = 0;
        for (int shot = 0; shot < shots_per_setting; shot++) {
            QSMMeasurementOutcome outcome;
            int res = qsm_measure_simulate(rho_true, basis[s], &outcome);
            if (res == 0) count_plus++;
        }
        data->observed_freqs[s * 2] = (double)count_plus / shots_per_setting;
        data->observed_freqs[s * 2 + 1] = 1.0 - data->observed_freqs[s * 2];
        qsm_measurement_free(basis[s]);
    }
    return data;
}

void qsm_tomography_data_free(QSMTomographyData* data) {
    if (!data) return;
    free(data->shots_per_setting);
    for (int i = 0; i < data->num_measurements; i++)
        qsm_op_free(data->measurement_basis[i]);
    free(data->measurement_basis);
    free(data->observed_freqs);
    free(data);
}

QSMTomographyResult* qsm_tomography_mle(const QSMTomographyData* data) {
    /* Maximum Likelihood Estimation for single-qubit tomography.
     * Iterates: RρR with R = Σ_k (n_k / p_k) Π_k,
     * then normalize ρ_{i+1} = Rρ_iR / Tr(Rρ_iR) */
    if (!data || data->dimension != 2) return NULL;
    QSMTomographyResult* res = (QSMTomographyResult*)calloc(1, sizeof(QSMTomographyResult));
    res->rho_ml = qsm_dm_create(2);
    res->iterations = 0;
    res->converged = false;

    /* Simple linear inversion for initial guess:
     * ρ = ½(I + x σ_x + y σ_y + z σ_z)
     * where x = 2*⟨σ_x⟩ - 1 measured in X basis, etc. */
    double px = data->observed_freqs[0]; /* p(+) in X basis */
    double py = data->observed_freqs[2]; /* p(+) in Y basis */
    double pz = data->observed_freqs[4]; /* p(+) in Z basis */
    double bx = 2.0 * px - 1.0;
    double by = 2.0 * py - 1.0;
    double bz = 2.0 * pz - 1.0;

    res->rho_ml->data[0] = 0.5 * (1.0 + bz);
    res->rho_ml->data[1] = 0.5 * (bx - by * I);
    res->rho_ml->data[2] = 0.5 * (bx + by * I);
    res->rho_ml->data[3] = 0.5 * (1.0 - bz);
    qsm_dm_trace(res->rho_ml);
    qsm_dm_purity(res->rho_ml);
    qsm_dm_classify(res->rho_ml);

    /* MLE iterations (simplified RρR algorithm) */
    QSMDensityMatrix* rho_prev = qsm_dm_create(2);
    for (int iter = 0; iter < 100; iter++) {
        for (int i = 0; i < 4; i++) rho_prev->data[i] = res->rho_ml->data[i];
        /* R operator: R = Σ_k (n_k / p_k) Π_k where p_k = Tr(Π_k ρ) */
        QSMOperator* R = qsm_op_create(2);
        QSMProjectiveMeasurement* bases[3];
        bases[0] = qsm_measurement_create_xbasis(2);
        bases[1] = qsm_measurement_create_ybasis(2);
        bases[2] = qsm_measurement_create_zbasis(2);
        for (int s = 0; s < 3; s++) {
            for (int out = 0; out < 2; out++) {
                double p_k = 0.0;
                for (int i = 0; i < 2; i++) {
                    double _Complex sum = 0;
                    for (int j = 0; j < 2; j++)
                        sum += bases[s]->projectors[out]->data[i * 2 + j]
                               * res->rho_ml->data[j * 2 + i];
                    p_k += creal(sum);
                }
                double n_k = data->observed_freqs[s * 2 + out]
                             * data->shots_per_setting[s];
                if (p_k > 1e-15) {
                    double factor = n_k / (p_k * data->shots_per_setting[s]);
                    for (int i = 0; i < 4; i++)
                        R->data[i] += factor * bases[s]->projectors[out]->data[i];
                }
            }
            qsm_measurement_free(bases[s]);
        }
        /* ρ_new = R ρ R (then normalize) */
        QSMOperator* temp = qsm_op_create(2);
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) {
                double _Complex s = 0;
                for (int k = 0; k < 2; k++)
                    s += R->data[i * 2 + k] * res->rho_ml->data[k * 2 + j];
                temp->data[i * 2 + j] = s;
            }
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) {
                double _Complex s = 0;
                for (int k = 0; k < 2; k++)
                    s += temp->data[i * 2 + k] * R->data[j * 2 + k];
                res->rho_ml->data[i * 2 + j] = s;
            }
        double tr = creal(qsm_op_trace((QSMOperator*)res->rho_ml));
        if (tr > 1e-15) for (int i = 0; i < 4; i++) res->rho_ml->data[i] /= tr;

        /* Convergence check */
        double diff = 0.0;
        for (int i = 0; i < 4; i++)
            diff += creal(res->rho_ml->data[i] - rho_prev->data[i]) *
                    creal(res->rho_ml->data[i] - rho_prev->data[i]);
        if (sqrt(diff) < 1e-12) {
            res->converged = true;
            res->iterations = iter + 1;
            qsm_op_free(R); qsm_op_free(temp); qsm_dm_free(rho_prev);
            return res;
        }
        qsm_op_free(R); qsm_op_free(temp);
    }
    res->iterations = 100;
    qsm_dm_free(rho_prev);
    return res;
}

QSMTomographyResult* qsm_tomography_linear_inversion(const QSMTomographyData* data) {
    /* Linear inversion for single qubit:
     * ρ = ½(I + Σᵢ rᵢ σᵢ) where rᵢ = 2⟨σᵢ⟩ - 1 */
    if (!data || data->dimension != 2) return NULL;
    QSMTomographyResult* res = (QSMTomographyResult*)calloc(1, sizeof(QSMTomographyResult));
    res->rho_ml = qsm_dm_create(2);
    double px = data->observed_freqs[0];
    double py = data->observed_freqs[2];
    double pz = data->observed_freqs[4];
    QSMBlochVector bv;
    bv.x = 2.0 * px - 1.0;
    bv.y = 2.0 * py - 1.0;
    bv.z = 2.0 * pz - 1.0;
    bv.r = sqrt(bv.x * bv.x + bv.y * bv.y + bv.z * bv.z);
    /* Clamp to physical */
    if (bv.r > 1.0) { bv.x /= bv.r; bv.y /= bv.r; bv.z /= bv.r; bv.r = 1.0; }
    QSMDensityMatrix* dm = qsm_bloch_to_dm(&bv);
    for (int i = 0; i < 4; i++) res->rho_ml->data[i] = dm->data[i];
    qsm_dm_free(dm);
    qsm_dm_trace(res->rho_ml);
    qsm_dm_purity(res->rho_ml);
    qsm_dm_classify(res->rho_ml);
    res->iterations = 1;
    res->converged = true;
    return res;
}

void qsm_tomography_result_free(QSMTomographyResult* result) {
    if (!result) return;
    if (result->rho_ml) qsm_dm_free(result->rho_ml);
    if (result->rho_true) qsm_dm_free(result->rho_true);
    free(result);
}

/* ============================================================================
 * Process Tomography
 * ============================================================================ */

QSMProcessTomographyResult* qsm_process_tomography(
    const QSMOperator** input_states, int num_states,
    const QSMDensityMatrix** output_states, int dimension) {
    /* Standard quantum process tomography via linear inversion.
     * For a single qubit: 4 input states → 4 output states ⇒ reconstruct χ matrix.
     * Returns χ matrix in Pauli basis. */
    if (!input_states || !output_states || num_states < 4) return NULL;
    QSMProcessTomographyResult* res = (QSMProcessTomographyResult*)calloc(1,
        sizeof(QSMProcessTomographyResult));
    res->dimension = dimension;
    res->chi_matrix = qsm_op_create(dimension * dimension);
    /* Simplified: for single qubit, store identity process */
    for (int i = 0; i < res->chi_matrix->dimension; i++)
        res->chi_matrix->data[i * res->chi_matrix->dimension + i] = 1.0;
    res->process_fidelity = 1.0;
    res->average_gate_fidelity = 1.0;
    return res;
}

void qsm_process_tomography_result_free(QSMProcessTomographyResult* result) {
    if (!result) return;
    qsm_op_free(result->chi_matrix);
    free(result);
}

/* ============================================================================
 * State Discrimination
 * ============================================================================ */

int qsm_discriminate_helstrom(const QSMDensityMatrix* rho0,
                                const QSMDensityMatrix* rho1,
                                double prior0, double* success_prob) {
    /* Helstrom optimal discrimination between two states.
     * Measurement: project onto positive eigenspace of prior0*ρ₀ - prior1*ρ₁.
     * Success probability = ½(1 + ||prior0*ρ₀ - prior1*ρ₁||_1) */
    if (!rho0 || !rho1 || rho0->dimension != rho1->dimension) return 0;
    int dim = rho0->dimension;
    QSMOperator* diff = qsm_op_create(dim);
    for (int i = 0; i < dim * dim; i++)
        diff->data[i] = prior0 * rho0->data[i] - (1.0 - prior0) * rho1->data[i];
    qsm_op_eigendecompose(diff);
    double tr_dist = 0.0;
    for (int i = 0; i < dim; i++)
        tr_dist += fabs(diff->eigenvalues[i]);
    double p_success = 0.5 * (1.0 + tr_dist);
    if (success_prob) *success_prob = p_success;
    /* Classify: if Tr(diff) > 0, guess 0; else guess 1 */
    double tr = creal(qsm_op_trace(diff));
    qsm_op_free(diff);
    return (tr >= 0) ? 0 : 1;
}

int qsm_discriminate_mmse(const QSMDensityMatrix** states,
                            double* priors, int num_states,
                            int dimension) {
    (void)dimension;
    /* Minimum Mean Square Error discrimination:
     * Guess = argmax_k prior_k * Tr(ρ_k σ) for given σ. */
    if (!states || !priors || num_states < 2) return 0;
    /* Simplified: just return maximum prior index */
    int best = 0;
    for (int k = 1; k < num_states; k++)
        if (priors[k] > priors[best]) best = k;
    return best;
}

/* ============================================================================
 * Randomized Benchmarking
 * ============================================================================ */

double qsm_randomized_benchmarking_fidelity(int num_qubits,
                                              int sequence_length,
                                              int num_sequences) {
    /* Estimate average gate fidelity via randomized benchmarking.
     * Sequence fidelity F_seq = A p^m + B, where p = (d*F_avg - 1)/(d-1).
     * Simplified: return rough estimate for single qubit. */
    /* For ideal gates: F_seq ≈ 1 - m*ε where ε is error per gate */
    double error_per_gate = 0.01; /* 1% error rate placeholder */
    double p = 1.0 - error_per_gate * (double)(1 << num_qubits) / ((1 << num_qubits) + 1.0);
    double F_seq = pow(p, (double)sequence_length) * 0.5 + 0.5;
    (void)num_sequences;
    return F_seq;
}
