#ifndef QFB_CORE_H
#define QFB_CORE_H
#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include <math.h>

typedef struct { double re; double im; } qfb_complex_t;

typedef struct { double *data; int64_t size; } qfb_vector_t;

typedef struct { qfb_complex_t *data; int64_t size; } qfb_cvector_t;

typedef struct { qfb_complex_t *data; int64_t rows; int64_t cols; } qfb_matrix_t;

typedef struct { qfb_cvector_t amplitudes; double norm; int64_t dimension; } qfb_pure_state_t;

typedef struct { qfb_matrix_t mat; double trace; double purity; int64_t dimension; } qfb_density_matrix_t;

typedef struct { qfb_matrix_t operator_matrix; int64_t dim_in; int64_t dim_out; } qfb_kraus_op_t;

typedef struct { qfb_kraus_op_t *kraus_operators; int64_t num_operators; int64_t dimension; } qfb_quantum_channel_t;

typedef enum { QFB_PAULI_I=0, QFB_PAULI_X=1, QFB_PAULI_Y=2, QFB_PAULI_Z=3 } qfb_pauli_t;

typedef struct { double x; double y; double z; } qfb_bloch_vector_t;

typedef enum { QFB_PURE_STATE=0, QFB_MIXED_STATE=1, QFB_MAXIMALLY_MIXED=2 } qfb_purity_class_t;

qfb_complex_t qfb_complex_make(double re, double im);
qfb_complex_t qfb_complex_add(qfb_complex_t a, qfb_complex_t b);
qfb_complex_t qfb_complex_sub(qfb_complex_t a, qfb_complex_t b);
qfb_complex_t qfb_complex_mul(qfb_complex_t a, qfb_complex_t b);
qfb_complex_t qfb_complex_conj(qfb_complex_t a);
qfb_complex_t qfb_complex_div(qfb_complex_t a, qfb_complex_t b);
qfb_complex_t qfb_complex_scale(qfb_complex_t a, double s);
double qfb_complex_abs(qfb_complex_t a);
double qfb_complex_abs2(qfb_complex_t a);
double qfb_complex_arg(qfb_complex_t a);
qfb_complex_t qfb_complex_exp(qfb_complex_t a);

qfb_vector_t *qfb_vector_alloc(int64_t size);
void qfb_vector_free(qfb_vector_t *v);
double qfb_vector_dot(const qfb_vector_t *a, const qfb_vector_t *b);
double qfb_vector_norm(const qfb_vector_t *v);
void qfb_vector_normalize(qfb_vector_t *v);

qfb_cvector_t *qfb_cvector_alloc(int64_t size);
void qfb_cvector_free(qfb_cvector_t *v);
qfb_complex_t qfb_cvector_inner(const qfb_cvector_t *a, const qfb_cvector_t *b);
double qfb_cvector_norm(const qfb_cvector_t *v);
void qfb_cvector_normalize(qfb_cvector_t *v);
void qfb_cvector_scale(qfb_cvector_t *v, qfb_complex_t s);
qfb_cvector_t *qfb_cvector_clone(const qfb_cvector_t *v);

qfb_matrix_t *qfb_matrix_alloc(int64_t rows, int64_t cols);
void qfb_matrix_free(qfb_matrix_t *m);
void qfb_matrix_set(qfb_matrix_t *m, int64_t i, int64_t j, qfb_complex_t v);
qfb_complex_t qfb_matrix_get(const qfb_matrix_t *m, int64_t i, int64_t j);
void qfb_matrix_set_identity(qfb_matrix_t *m);
qfb_matrix_t *qfb_matrix_clone(const qfb_matrix_t *m);
void qfb_matrix_mul(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out);
qfb_matrix_t *qfb_matrix_dagger(const qfb_matrix_t *m);
int qfb_matrix_is_hermitian(const qfb_matrix_t *m, double tol);
double qfb_matrix_trace(const qfb_matrix_t *m);
void qfb_matrix_add(qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out);
void qfb_matrix_sub(qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out);
void qfb_matrix_scale(qfb_matrix_t *m, qfb_complex_t s);
void qfb_matrix_commutator(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out);
void qfb_matrix_anticommutator(const qfb_matrix_t *a, const qfb_matrix_t *b, qfb_matrix_t *out);

void qfb_pauli_matrix(qfb_pauli_t p, qfb_matrix_t *out);
void qfb_pauli_decompose(const qfb_matrix_t *rho, qfb_bloch_vector_t *out);

qfb_density_matrix_t *qfb_dm_alloc(int64_t dimension);
void qfb_dm_free(qfb_density_matrix_t *dm);
void qfb_dm_from_pure(const qfb_pure_state_t *psi, qfb_density_matrix_t *out);
void qfb_dm_from_bloch(const qfb_bloch_vector_t *r, qfb_density_matrix_t *out);
void qfb_dm_to_bloch(const qfb_density_matrix_t *dm, qfb_bloch_vector_t *out);
int qfb_dm_validate(const qfb_density_matrix_t *dm, double tol);
double qfb_dm_purity(const qfb_density_matrix_t *dm);
qfb_purity_class_t qfb_dm_classify(const qfb_density_matrix_t *dm, double tol);
double qfb_dm_fidelity(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b);
double qfb_dm_trace_distance(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b);
double qfb_dm_von_neumann_entropy(const qfb_density_matrix_t *dm);

qfb_pure_state_t *qfb_ps_alloc(int64_t dimension);
void qfb_ps_free(qfb_pure_state_t *ps);
void qfb_ps_set_computational(qfb_pure_state_t *ps, int64_t index);
void qfb_ps_set_superposition(qfb_pure_state_t *ps, const double *real_parts, const double *imag_parts, int64_t len);
void qfb_ps_set_random(qfb_pure_state_t *ps, uint64_t seed);
double qfb_ps_fidelity(const qfb_pure_state_t *a, const qfb_pure_state_t *b);

qfb_quantum_channel_t *qfb_channel_alloc(int64_t num_kraus, int64_t dimension);
void qfb_channel_free(qfb_quantum_channel_t *ch);
int qfb_channel_validate(const qfb_quantum_channel_t *ch, double tol);
void qfb_channel_apply(const qfb_quantum_channel_t *ch, const qfb_density_matrix_t *in, qfb_density_matrix_t *out);

qfb_matrix_t *qfb_tensor_product(const qfb_matrix_t *a, const qfb_matrix_t *b);
qfb_density_matrix_t *qfb_dm_tensor_product(const qfb_density_matrix_t *a, const qfb_density_matrix_t *b);
void qfb_partial_trace(const qfb_density_matrix_t *dm_ab, int64_t dim_a, int64_t dim_b, qfb_density_matrix_t *out, int trace_out_system);

double qfb_expectation_value(const qfb_density_matrix_t *rho, const qfb_matrix_t *observable);
double qfb_variance(const qfb_density_matrix_t *rho, const qfb_matrix_t *observable);

void qfb_liouville_derivative(const qfb_matrix_t *hamiltonian, const qfb_density_matrix_t *rho, qfb_matrix_t *drho_dt);
void qfb_lindblad_dissipator(const qfb_matrix_t *lindblad_op, const qfb_density_matrix_t *rho, qfb_matrix_t *out);

#define QFB_HBAR 1.054571817e-34
#define QFB_EPS 1e-12

#endif
