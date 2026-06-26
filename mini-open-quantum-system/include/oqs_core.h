#ifndef OQS_CORE_H
#define OQS_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <complex.h>

#ifndef I
#define I _Complex_I
#endif

/*
 * Open Quantum Systems ¡ª Core Types and Utilities
 *
 * An open quantum system interacts with an environment (bath) causing:
 *   - Decoherence (loss of quantum coherence)
 *   - Dissipation (energy exchange with environment)
 *   - Non-unitary evolution described by master equations
 *
 * Key References:
 *   Breuer & Petruccione (2002): The Theory of Open Quantum Systems
 *   Lindblad (1976): On the generators of quantum dynamical semigroups
 *   Gorini, Kossakowski, Sudarshan (1976): Positive semigroups
 *   Nielsen & Chuang (2010): Quantum Computation, Ch.8
 *   Weiss (2012): Quantum Dissipative Systems (4th ed.)
 *   Carmichael (1993): An Open Systems Approach to QO
 *   Rivas & Huelga (2012): Open Quantum Systems: An Introduction
 */

#define OQS_HBAR  1.054571817e-34
#define OQS_KB    1.380649e-23
#define OQS_PI    3.14159265358979323846
#define OQS_I     _Complex_I

typedef double _Complex OQSComplex;

/* Bath spectral density type: J(omega) = sum |g_k|^2 delta(omega - omega_k) */
typedef enum {
    OQS_BATH_OHMIC            = 0,
    OQS_BATH_SUBOHMIC         = 1,
    OQS_BATH_SUPEROHMIC       = 2,
    OQS_BATH_STRUCTURED       = 3,
    OQS_BATH_LORENTZIAN       = 4,
    OQS_BATH_GAUSSIAN         = 5,
    OQS_BATH_STRICTLY_OHMIC   = 6,
    OQS_BATH_BROWNIAN         = 7
} OQSBathType;

typedef enum {
    OQS_REGIME_MARKOVIAN      = 0,
    OQS_REGIME_NONMARKOVIAN   = 1,
    OQS_REGIME_STRONGCOUPLING = 2,
    OQS_REGIME_ULTRASSTRONG   = 3,
    OQS_REGIME_WEAKCOUPLING   = 4
} OQSDynamicalRegime;

/* Density Matrix: rho in C^{dxd}, Hermitian, PSD, Tr(rho)=1 */
typedef struct {
    double _Complex* data;
    int dimension;
    double trace;
    double purity;
    double entropy_vn;
    bool is_physical;
} OQSDensityMatrix;

/* Operator: A in C^{dxd} */
typedef struct {
    double _Complex* data;
    int dimension;
    double* eigenvalues;
    bool decomposed;
} OQSOperator;

/* Liouvillian: L such that partial_t rho = L[rho], d^2 x d^2 matrix */
typedef struct {
    double _Complex* data;
    int system_dim;
    int super_dim;
    bool is_gkls;
} OQSLiouvillian;

/* Spectral Density: J(omega) */
typedef struct {
    OQSBathType type;
    double s;
    double omega_c;
    double eta;
    double temperature;
    double* frequencies;
    double* values;
    int num_points;
    double omega_min;
    double omega_max;
} OQSSpectralDensity;

/* Bath Environment */
typedef struct {
    OQSBathType bath_type;
    OQSDynamicalRegime regime;
    OQSSpectralDensity* J;
    double temperature;
    double kT;
    double tau_c;
    double gamma_rate;
} OQSBath;

/* Collapse (Lindblad) Operator */
typedef struct {
    OQSOperator* L;
    double gamma;
    bool is_hermitian;
} OQSCollapseOp;

typedef enum {
    OQS_ME_LINDBLAD            = 0,
    OQS_ME_REDFIELD            = 1,
    OQS_ME_NAKAJIMA_ZWANZIG    = 2,
    OQS_ME_TIME_CONVOLESS      = 3,
    OQS_ME_HIERARCHICAL        = 4,
    OQS_ME_STOCHASTIC          = 5
} OQSMEtype;

typedef struct {
    OQSMEtype me_type;
    OQSCollapseOp* lindblad_ops;
    int num_lindblad;
    OQSOperator* H_sys;
    OQSOperator* H_lamb;
    OQSBath* bath;
    double* time_grid;
    int num_time_steps;
    double dt;
    int rk4_order;
    bool include_lamb_shift;
    bool secular_approx;
} OQSMasterEqConfig;

typedef struct {
    int max_iterations;
    double tolerance;
    bool use_direct;
    bool use_arnoldi;
    int krylov_dim;
    bool compute_eigenvalues;
} OQSSteadyStateConfig;

typedef struct {
    double x, y, z, r;
} OQSBlochVector;

typedef enum {
    OQS_CHANNEL_UNITAL         = 0,
    OQS_CHANNEL_NONUNITAL      = 1,
    OQS_CHANNEL_BISTOCHASTIC   = 2,
    OQS_CHANNEL_ENTANGL_BREAK  = 3,
    OQS_CHANNEL_DEGRADABLE     = 4,
    OQS_CHANNEL_ANTIDEGRADABLE = 5
} OQSChannelClass;

/* Memory Management */
OQSDensityMatrix* oqs_dm_create(int dimension);
void oqs_dm_free(OQSDensityMatrix* dm);
OQSDensityMatrix* oqs_dm_clone(const OQSDensityMatrix* dm);
OQSOperator* oqs_op_create(int dimension);
void oqs_op_free(OQSOperator* op);
OQSOperator* oqs_op_clone(const OQSOperator* op);
OQSLiouvillian* oqs_liouvillian_create(int system_dim);
void oqs_liouvillian_free(OQSLiouvillian* L);

/* Density Matrix Operations */
void oqs_dm_set_zero(OQSDensityMatrix* dm);
void oqs_dm_set_identity(OQSDensityMatrix* dm);
void oqs_dm_set_pure(OQSDensityMatrix* dm, int state_index);
void oqs_dm_set_max_mixed(OQSDensityMatrix* dm);
void oqs_dm_from_bloch(const OQSBlochVector* bv, OQSDensityMatrix* dm);
void oqs_dm_to_bloch(const OQSDensityMatrix* dm, OQSBlochVector* bv);
double oqs_dm_trace(const OQSDensityMatrix* dm);
double oqs_dm_purity(const OQSDensityMatrix* dm);
double oqs_dm_vn_entropy(OQSDensityMatrix* dm);
bool oqs_dm_is_valid(const OQSDensityMatrix* dm);
bool oqs_dm_is_hermitian(const OQSDensityMatrix* dm);
bool oqs_dm_is_positive(const OQSDensityMatrix* dm);
void oqs_dm_add(OQSDensityMatrix* res, const OQSDensityMatrix* a, const OQSDensityMatrix* b);
void oqs_dm_scale(OQSDensityMatrix* dm, double scalar);
OQSDensityMatrix* oqs_partial_trace(const OQSDensityMatrix* dm,
                                     int subsys_A_dim, int keep_subsys);
void oqs_dm_tensor_product(OQSDensityMatrix* res,
                            const OQSDensityMatrix* a, const OQSDensityMatrix* b);
double oqs_fidelity(const OQSDensityMatrix* a, const OQSDensityMatrix* b);
double oqs_trace_distance(const OQSDensityMatrix* a, const OQSDensityMatrix* b);
double oqs_hilbert_schmidt_dist(const OQSDensityMatrix* a, const OQSDensityMatrix* b);
double oqs_bures_distance(const OQSDensityMatrix* a, const OQSDensityMatrix* b);
double oqs_relative_entropy(const OQSDensityMatrix* a, const OQSDensityMatrix* b);

/* Operator Operations */
void oqs_op_set_identity(OQSOperator* op);
void oqs_op_set_zero(OQSOperator* op);
void oqs_op_set_pauli(OQSOperator* op, int which);
void oqs_op_set_hadamard(OQSOperator* op);
bool oqs_op_is_hermitian(const OQSOperator* op);
bool oqs_op_is_unitary(const OQSOperator* op);
void oqs_op_add(OQSOperator* res, const OQSOperator* a, const OQSOperator* b);
void oqs_op_sub(OQSOperator* res, const OQSOperator* a, const OQSOperator* b);
void oqs_op_mul(OQSOperator* res, const OQSOperator* a, const OQSOperator* b);
void oqs_op_scale(OQSOperator* op, OQSComplex scalar);
void oqs_op_adjoint(OQSOperator* res, const OQSOperator* op);
void oqs_op_commutator(OQSOperator* res, const OQSOperator* a, const OQSOperator* b);
void oqs_op_anticommutator(OQSOperator* res, const OQSOperator* a, const OQSOperator* b);
OQSComplex oqs_op_trace(const OQSOperator* op);
double oqs_op_operator_norm(const OQSOperator* op);
int oqs_op_eigendecompose(OQSOperator* op);
void oqs_op_matrix_function(OQSOperator* res, const OQSOperator* op,
                             double _Complex (*fn)(double _Complex));

/* Liouvillian Operations */
void oqs_liouvillian_from_hamiltonian(OQSLiouvillian* L, const OQSOperator* H);
void oqs_liouvillian_add_dissipator(OQSLiouvillian* L,
                                     const OQSOperator* lindblad_op, double gamma);
void oqs_liouvillian_apply(const OQSLiouvillian* L,
                            const OQSDensityMatrix* rho, OQSDensityMatrix* result);
bool oqs_liouvillian_check_gkls(const OQSLiouvillian* L);

/* Utilities */
double oqs_complex_abs(OQSComplex z);
OQSComplex oqs_complex_exp(OQSComplex z);
double oqs_random_uniform(void);
double oqs_random_gaussian(void);
void oqs_dm_print(const OQSDensityMatrix* dm);
void oqs_op_print(const OQSOperator* op);

#endif /* OQS_CORE_H */
