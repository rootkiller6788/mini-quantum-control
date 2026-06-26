#include "qfb_core.h"
#include "qfb_measurement.h"
#include "qfb_sme.h"
#include "qfb_feedback.h"
#include "qfb_filter.h"
#include "qfb_noise.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

static int passed = 0;
static int total = 0;

#define T(name) do { total++; printf("  %s... ", name); } while(0)
#define P() do { passed++; printf("PASSED\n"); } while(0)
#define F(m) do { printf("FAILED: %s\n", m); } while(0)
#define CHK_NEAR(a,b,tol,m) do { if(fabs((a)-(b))>(tol)){F(m);return;} } while(0)
#define CHK_TRUE(c,m) do { if(!(c)){F(m);return;} } while(0)
#define CHK_EQ(a,b,m) do { if((a)!=(b)){F(m);return;} } while(0)

static void test_complex(void) {
    T("complex_make");
    qfb_complex_t c = qfb_complex_make(3.0, 4.0);
    CHK_NEAR(c.re, 3.0, QFB_EPS, "re=3");
    CHK_NEAR(c.im, 4.0, QFB_EPS, "im=4");
    P();
    T("complex_add");
    qfb_complex_t a = qfb_complex_make(1.0, 2.0);
    qfb_complex_t b = qfb_complex_make(3.0, 4.0);
    qfb_complex_t s = qfb_complex_add(a, b);
    CHK_NEAR(s.re, 4.0, QFB_EPS, "add re");
    CHK_NEAR(s.im, 6.0, QFB_EPS, "add im");
    P();
    T("complex_mul");
    qfb_complex_t m = qfb_complex_mul(a, b);
    CHK_NEAR(m.re, -5.0, QFB_EPS, "mul re");
    CHK_NEAR(m.im, 10.0, QFB_EPS, "mul im");
    P();
    T("complex_conj");
    qfb_complex_t cj = qfb_complex_conj(a);
    CHK_NEAR(cj.re, 1.0, QFB_EPS, "conj re");
    CHK_NEAR(cj.im, -2.0, QFB_EPS, "conj im");
    P();
    T("complex_abs");
    CHK_NEAR(qfb_complex_abs(c), 5.0, QFB_EPS, "abs=5");
    P();
}

static void test_matrix(void) {
    T("matrix_alloc");
    qfb_matrix_t *m = qfb_matrix_alloc(2, 2);
    CHK_TRUE(m != NULL, "alloc");
    P();
    T("matrix_identity");
    qfb_matrix_set_identity(m);
    CHK_NEAR(m->data[0].re, 1.0, QFB_EPS, "I[0,0]");
    P();
    T("pauli_X");
    qfb_pauli_matrix(QFB_PAULI_X, m);
    CHK_NEAR(m->data[1].re, 1.0, QFB_EPS, "X[0,1]");
    P();
    T("matrix_mul_X2");
    qfb_matrix_t *a = qfb_matrix_alloc(2, 2);
    qfb_matrix_t *b = qfb_matrix_alloc(2, 2);
    qfb_matrix_t *o = qfb_matrix_alloc(2, 2);
    qfb_pauli_matrix(QFB_PAULI_X, a);
    qfb_pauli_matrix(QFB_PAULI_X, b);
    qfb_matrix_mul(a, b, o);
    CHK_NEAR(o->data[0].re, 1.0, QFB_EPS, "X^2=I");
    P();
    T("matrix_trace");
    qfb_matrix_set_identity(a);
    CHK_NEAR(qfb_matrix_trace(a), 2.0, QFB_EPS, "tr=2");
    P();
    qfb_matrix_free(m); qfb_matrix_free(a); qfb_matrix_free(b); qfb_matrix_free(o);
}

static void test_dm(void) {
    T("dm_from_bloch");
    qfb_density_matrix_t *dm = qfb_dm_alloc(2);
    qfb_bloch_vector_t bv = {0.0, 0.0, 1.0};
    qfb_dm_from_bloch(&bv, dm);
    CHK_NEAR(dm->mat.data[0].re, 1.0, QFB_EPS, "|0><0|");
    CHK_NEAR(dm->trace, 1.0, QFB_EPS, "tr=1");
    P();
    T("dm_purity");
    CHK_NEAR(qfb_dm_purity(dm), 1.0, QFB_EPS, "purity=1");
    P();
    T("dm_classify");
    CHK_EQ(qfb_dm_classify(dm, 1e-10), QFB_PURE_STATE, "pure");
    P();
    T("dm_trace_dist");
    qfb_density_matrix_t *dm2 = qfb_dm_alloc(2);
    qfb_bloch_vector_t bv2 = {0.0, 0.0, -1.0};
    qfb_dm_from_bloch(&bv2, dm2);
    CHK_NEAR(qfb_dm_trace_distance(dm, dm2), 1.0, 0.01, "td=1");
    P();
    T("dm_fidelity");
    CHK_NEAR(qfb_dm_fidelity(dm, dm2), 0.0, 0.01, "fid=0");
    CHK_NEAR(qfb_dm_fidelity(dm, dm), 1.0, 0.01, "fid=1");
    P();
    T("dm_entropy");
    CHK_NEAR(qfb_dm_von_neumann_entropy(dm), 0.0, 0.01, "S=0");
    P();
    qfb_dm_free(dm); qfb_dm_free(dm2);
}

static void test_ps(void) {
    T("ps_computational");
    qfb_pure_state_t *ps = qfb_ps_alloc(2);
    qfb_ps_set_computational(ps, 0);
    CHK_NEAR(ps->amplitudes.data[0].re, 1.0, QFB_EPS, "|0>");
    P();
    T("ps_fidelity");
    qfb_pure_state_t *ps2 = qfb_ps_alloc(2);
    qfb_ps_set_computational(ps2, 1);
    CHK_NEAR(qfb_ps_fidelity(ps, ps2), 0.0, QFB_EPS, "<0|1>=0");
    CHK_NEAR(qfb_ps_fidelity(ps, ps), 1.0, QFB_EPS, "<0|0>=1");
    P();
    qfb_ps_free(ps); qfb_ps_free(ps2);
}

static void test_meas(void) {
    T("born_prob");
    qfb_density_matrix_t *dm = qfb_dm_alloc(2);
    qfb_bloch_vector_t bv = {0.0, 0.0, 1.0};
    qfb_dm_from_bloch(&bv, dm);
    qfb_projective_measurement_t *proj = qfb_proj_meas_alloc(2, 2);
    qfb_meas_computational_basis(2, proj);
    CHK_NEAR(qfb_born_probability_projective_mixed(dm, proj, 0), 1.0, QFB_EPS, "P(|0>)");
    P();
    T("povm_valid");
    qfb_povm_t *povm = qfb_povm_alloc(2, 2);
    for (int k = 0; k < 2; k++)
        memcpy(povm->elements[k].data, proj->projectors[k].data, 4*sizeof(qfb_complex_t));
    CHK_TRUE(qfb_povm_validate(povm, 1e-10), "valid");
    P();
    T("qnd_verify");
    qfb_qnd_measurement_t qnd;
    qnd.observable.data = (qfb_complex_t *)calloc(4, sizeof(qfb_complex_t));
    qnd.observable.rows = 2; qnd.observable.cols = 2;
    qnd.observable.data[0] = qfb_complex_make(1.0, 0.0);
    qnd.observable.data[3] = qfb_complex_make(-1.0, 0.0);
    qfb_matrix_t *H0 = qfb_matrix_alloc(2, 2);
    qfb_pauli_matrix(QFB_PAULI_Z, H0);
    CHK_TRUE(qfb_qnd_verify(&qnd, H0, 1e-10), "[Z,Z]=0");
    P();
    free(qnd.observable.data); qfb_matrix_free(H0);
    qfb_povm_free(povm); qfb_proj_meas_free(proj); qfb_dm_free(dm);
}

static void test_noise(void) {
    T("pcg_seed");
    qfb_pcg_state_t rng;
    qfb_pcg_seed(&rng, 42, 1);
    CHK_TRUE(qfb_pcg_next_u32(&rng) != 0, "nonzero");
    P();
    T("wiener");
    double dW = qfb_wiener_increment(&rng, 0.01);
    CHK_TRUE(fabs(dW) < 1.0, "bounded");
    P();
    T("gaussian");
    double g = qfb_rand_gaussian(&rng, 0.0, 1.0);
    CHK_TRUE(fabs(g) < 10.0, "bounded");
    P();
    T("sql");
    CHK_NEAR(qfb_sql_variance(), 0.25, QFB_EPS, "0.25");
    P();
}

static void test_feedback(void) {
    T("fb_init");
    qfb_markovian_feedback_t fb;
    qfb_markovian_feedback_init(&fb, 2);
    CHK_NEAR(fb.gain, 0.0, QFB_EPS, "gain=0");
    P();
    T("fb_apply");
    qfb_density_matrix_t *dm = qfb_dm_alloc(2);
    qfb_bloch_vector_t bv = {1.0, 0.0, 0.0};
    qfb_dm_from_bloch(&bv, dm);
    qfb_markovian_feedback_apply(&fb, 1.0, dm, 0.01);
    CHK_TRUE(qfb_dm_validate(dm, 1e-6), "valid");
    P();
    T("cooling");
    CHK_TRUE(qfb_feedback_cooling_limit(1e6, 1e9) >= 0.0, ">=0");
    P();
    qfb_markovian_feedback_free(&fb); qfb_dm_free(dm);
}

static void test_filter(void) {
    T("kf_init");
    qfb_kalman_filter_t kf;
    qfb_kalman_filter_init(&kf, 1, 1);
    CHK_TRUE(kf.system_A != NULL, "alloc");
    P();
    T("kf_predict");
    double x[1] = {0.0}, P[1] = {1.0};
    kf.system_A->data[0] = qfb_complex_make(1.0, 0.0);
    kf.process_noise_Q->data[0] = qfb_complex_make(0.01, 0.0);
    qfb_kalman_filter_predict(&kf, x, P);
    CHK_NEAR(x[0], 0.0, QFB_EPS, "pred");
    P();
    qfb_kalman_filter_free(&kf);
}

static void test_lindblad(void) {
    T("lindblad_tr");
    qfb_density_matrix_t *dm = qfb_dm_alloc(2);
    qfb_bloch_vector_t bv = {0.0, 0.0, 1.0};
    qfb_dm_from_bloch(&bv, dm);
    qfb_matrix_t *L = qfb_matrix_alloc(2, 2);
    qfb_pauli_matrix(QFB_PAULI_Z, L);
    qfb_matrix_t *out = qfb_matrix_alloc(2, 2);
    qfb_lindblad_dissipator(L, dm, out);
    CHK_NEAR(qfb_matrix_trace(out), 0.0, 1e-10, "tr=0");
    P();
    T("liouville_tr");
    qfb_matrix_t *H = qfb_matrix_alloc(2, 2);
    qfb_pauli_matrix(QFB_PAULI_X, H);
    qfb_liouville_derivative(H, dm, out);
    CHK_NEAR(qfb_matrix_trace(out), 0.0, 1e-10, "tr=0");
    P();
    T("expectation");
    CHK_NEAR(qfb_expectation_value(dm, L), 1.0, QFB_EPS, "<Z>=1");
    P();
    T("variance");
    CHK_NEAR(qfb_variance(dm, L), 0.0, QFB_EPS, "Var=0");
    P();
    qfb_dm_free(dm); qfb_matrix_free(L); qfb_matrix_free(out); qfb_matrix_free(H);
}

int main(void) {
    printf("=== mini-quantum-feedback Test Suite ===\n\n");
    test_complex();
    test_matrix();
    test_dm();
    test_ps();
    test_meas();
    test_noise();
    test_feedback();
    test_filter();
    test_lindblad();
    printf("\n=== Results: %d/%d tests passed ===\n", passed, total);
    return (passed == total) ? 0 : 1;
}
