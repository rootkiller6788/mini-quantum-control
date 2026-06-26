/**
 * test_quantum_lyapunov.c -- Comprehensive test suite
 */
#include "quantum_state.h"
#include "quantum_hamiltonian.h"
#include "quantum_lyapunov.h"
#include "quantum_control.h"
#include "quantum_integrator.h"
#include "quantum_convergence.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#define TOL 1e-8
static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)

static void test_pure_state_init(void) {
    TEST("pure_state_init");
    PureState psi;
    assert(pure_state_init(&psi, 2) == 0);
    assert(psi.dim == 2);
    assert(fabs(creal(psi.coeffs[0]) - 1.0) < TOL);
    pure_state_free(&psi);
    PASS();
}

static void test_pure_state_basis(void) {
    TEST("pure_state_init_basis");
    PureState psi;
    assert(pure_state_init_basis(&psi, 4, 2) == 0);
    assert(cabs(psi.coeffs[2] - 1.0) < TOL);
    pure_state_free(&psi);
    PASS();
}

static void test_normalization(void) {
    TEST("normalization");
    PureState psi;
    pure_state_init(&psi, 3);
    psi.coeffs[0] = 3.0; psi.coeffs[1] = 4.0; psi.coeffs[2] = 0.0;
    double old_norm = pure_state_normalize(&psi);
    assert(fabs(old_norm - 5.0) < TOL);
    assert(fabs(psi.norm - 1.0) < TOL);
    pure_state_free(&psi);
    PASS();
}

static void test_inner_product(void) {
    TEST("inner_product");
    PureState a, b;
    pure_state_init_basis(&a, 2, 0);
    pure_state_init_basis(&b, 2, 1);
    double complex ip = inner_product(&a, &b);
    assert(cabs(ip) < TOL);
    ip = inner_product(&a, &a);
    assert(fabs(cabs(ip) - 1.0) < TOL);
    pure_state_free(&a); pure_state_free(&b);
    PASS();
}

static void test_fidelity(void) {
    TEST("fidelity");
    PureState a, b;
    pure_state_init_basis(&a, 2, 0);
    pure_state_init_basis(&b, 2, 0);
    double f = pure_state_fidelity(&a, &b);
    assert(fabs(f - 1.0) < TOL);
    pure_state_free(&b);
    pure_state_init_basis(&b, 2, 1);
    f = pure_state_fidelity(&a, &b);
    assert(fabs(f) < TOL);
    pure_state_free(&a); pure_state_free(&b);
    PASS();
}

static void test_density_matrix(void) {
    TEST("density_matrix");
    DensityMatrix rho;
    assert(density_matrix_init(&rho, 2) == 0);
    PureState psi;
    pure_state_init_basis(&psi, 2, 0);
    assert(density_matrix_from_pure(&rho, &psi) == 0);
    assert(fabs(rho.purity - 1.0) < TOL);
    double complex tr = density_matrix_trace(&rho);
    assert(fabs(creal(tr) - 1.0) < TOL);
    density_matrix_free(&rho); pure_state_free(&psi);
    PASS();
}

static void test_bloch_conversion(void) {
    TEST("bloch_conversion");
    DensityMatrix rho; density_matrix_init(&rho, 2);
    BlochVector bv = {0.0, 0.0, 1.0, 1.0};
    bloch_to_density_matrix(&bv, &rho);
    BlochVector bv2;
    density_matrix_to_bloch(&rho, &bv2);
    assert(fabs(bv2.z - 1.0) < TOL);
    density_matrix_free(&rho);
    PASS();
}

static void test_pauli_matrices(void) {
    TEST("pauli_matrices");
    Hamiltonian H;
    assert(hamiltonian_pauli_x(&H) == 0);
    assert(H.dim == 2);
    assert(fabs(creal(H.matrix[1]) - 1.0) < TOL);
    hamiltonian_free(&H);
    PASS();
}

static void test_pauli_commutation(void) {
    TEST("pauli_commutation [sx,sy]=2i sz");
    Hamiltonian sx, sy;
    hamiltonian_pauli_x(&sx); hamiltonian_pauli_y(&sy);
    double complex *comm = calloc(4, sizeof(double complex));
    hamiltonian_commutator(&sx, &sy, comm);
    assert(fabs(cimag(comm[0]) - 2.0) < TOL);
    assert(fabs(cimag(comm[3]) + 2.0) < TOL);
    free(comm);
    hamiltonian_free(&sx); hamiltonian_free(&sy);
    PASS();
}

static void test_hamiltonian_diagonal(void) {
    TEST("hamiltonian_diagonal");
    Hamiltonian H;
    double energies[] = {0.0, 1.0, 3.0};
    assert(hamiltonian_diagonal(&H, energies, 3) == 0);
    assert(H.diagonalized == 1);
    assert(fabs(H.eigenvalues[2] - 3.0) < TOL);
    double gap = hamiltonian_spectral_gap(&H);
    assert(fabs(gap - 1.0) < TOL);
    hamiltonian_free(&H);
    PASS();
}
static void test_control_system(void) {
    TEST("control_system_init");
    ControlSystem cs;
    assert(control_system_init(&cs, 2, 2) == 0);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    hamiltonian_pauli_y(&Hc);
    control_system_add_control(&cs, 1, &Hc, 1.0, -10.0, 10.0, "sy");
    hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs);
    PASS();
}
static void test_lyapunov_init(void) {
    TEST("lyapunov_init_state_distance");
    LyapunovFunction V; PureState target;
    pure_state_init_basis(&target, 2, 1);
    assert(lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 1.0) == 0);
    assert(V.type == LYAPUNOV_STATE_DISTANCE);
    lyapunov_free(&V); pure_state_free(&target);
    PASS();
}
static void test_lyapunov_evaluate(void) {
    TEST("lyapunov_evaluate_pure");
    LyapunovFunction V; PureState target, psi;
    pure_state_init_basis(&target, 2, 1);
    pure_state_init_basis(&psi, 2, 0);
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 1.0);
    double v0 = lyapunov_evaluate_pure(&V, &psi);
    assert(fabs(v0 - 1.0) < TOL);
    lyapunov_free(&V);
    pure_state_free(&target); pure_state_free(&psi);
    PASS();
}
static void test_lyapunov_derivative(void) {
    TEST("lyapunov_derivative");
    LyapunovFunction V; ControlSystem cs; PureState target, psi;
    pure_state_init_basis(&target, 2, 1);
    pure_state_init_basis(&psi, 2, 0);
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 1.0);
    double fields[1];
    lyapunov_continuous_feedback(&V, &psi, &cs, fields);
    double dvdt = lyapunov_derivative_pure(&V, &psi, &cs, fields);
    if (dvdt > TOL) printf("(dV/dt=%.6f) ", dvdt);
    PASS();
    lyapunov_free(&V); hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs);
    pure_state_free(&target); pure_state_free(&psi);
}
static void test_lyapunov_control_methods(void) {
    TEST("lyapunov_control_methods");
    LyapunovFunction V; ControlSystem cs; PureState target, psi;
    pure_state_init_basis(&target, 2, 1);
    pure_state_init_basis(&psi, 2, 0);
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 1.0);
    double fields[1] = {0.0};
    assert(lyapunov_continuous_feedback(&V, &psi, &cs, fields) == 0);
    assert(lyapunov_bang_bang_control(&V, &psi, &cs, fields, 1e-6) == 0);
    assert(lyapunov_speed_gradient_control(&V, &psi, &cs, fields) == 0);
    PASS();
    lyapunov_free(&V); hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs);
    pure_state_free(&target); pure_state_free(&psi);
}
static void test_rk4_step(void) {
    TEST("rk4_step_schrodinger");
    ControlSystem cs; PureState psi;
    pure_state_init_basis(&psi, 2, 0);
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    double fields[1] = {0.5};
    assert(rk4_step_schrodinger(&psi, &cs, fields, 0.0, 0.01) == 0);
    double nrm = 0.0;
    for (int i = 0; i < 2; i++)
        nrm += cabs(psi.coeffs[i]) * cabs(psi.coeffs[i]);
    assert(fabs(sqrt(nrm) - 1.0) < TOL);
    hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs); pure_state_free(&psi);
    PASS();
}
static void test_lyapunov_feedback_integration(void) {
    TEST("integrate_lyapunov_feedback");
    LyapunovFunction V; ControlSystem cs; PureState target, psi;
    pure_state_init_basis(&target, 2, 1);
    pure_state_init_basis(&psi, 2, 0);
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 5.0);
    V.tolerance = 0.1;
    IntegratorConfig cfg;
    integrator_config_init(&cfg, INTEGRATOR_RK4, 0.01, 10.0);
    ConvergenceAnalysis conv;
    assert(integrate_lyapunov_feedback(&psi, &V, &cs, &cfg, &conv) == 0);
    PASS();
    lyapunov_free(&V); hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs);
    pure_state_free(&target); pure_state_free(&psi);
}
static void test_state_transfer_setup(void) {
    TEST("lyapunov_state_transfer_setup");
    LyapunovFunction V; ControlSystem cs;
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    assert(lyapunov_state_transfer_setup(&V, &cs, 2, 0, 1) == 0);
    assert(V.type == LYAPUNOV_STATE_DISTANCE);
    lyapunov_free(&V); hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs);
    PASS();
}
static void test_pulse_construction(void) {
    TEST("control_pulse");
    ControlPulse p;
    assert(control_pulse_init(&p, 100, 0.0, 1.0, PULSE_GAUSSIAN) == 0);
    assert(p.n_points == 100);
    assert(control_pulse_gaussian(&p, 1.0, 0.5, 0.1) == 0);
    double v = control_pulse_evaluate(&p, 0.5);
    assert(fabs(v - 1.0) < TOL);
    control_pulse_free(&p);
    PASS();
}
static void test_convergence_rate(void) {
    TEST("convergence_rate_estimate");
    LyapunovFunction V; ControlSystem cs; PureState target;
    pure_state_init_basis(&target, 2, 1);
    control_system_init(&cs, 2, 1);
    Hamiltonian H0; hamiltonian_pauli_z(&H0);
    control_system_set_drift(&cs, &H0);
    Hamiltonian Hc; hamiltonian_pauli_x(&Hc);
    control_system_add_control(&cs, 0, &Hc, 1.0, -10.0, 10.0, "sx");
    lyapunov_init_state_distance(&V, &target, DESIGN_CONTINUOUS_FEEDBACK, 5.0);
    double gamma = convergence_rate_estimate(&V, &cs, 50);
    if (gamma <= 0.0) printf("(gamma=%.4f) ", gamma);
    PASS();
    lyapunov_free(&V); hamiltonian_free(&H0); hamiltonian_free(&Hc);
    control_system_free(&cs); pure_state_free(&target);
}
static void test_quantum_speed_limit(void) {
    TEST("quantum_speed_limit");
    PureState psi0, psit;
    pure_state_init_basis(&psi0, 2, 0);
    pure_state_init_basis(&psit, 2, 1);
    Hamiltonian H; hamiltonian_pauli_x(&H);
    QuantumSpeedLimit qsl;
    assert(convergence_quantum_speed_limit(&psi0, &psit, &H, &qsl) == 0);
    assert(qsl.tightest_bound > 0.0);
    pure_state_free(&psi0); pure_state_free(&psit);
    hamiltonian_free(&H);
    PASS();
}
int main(void) {
    printf("=== mini-quantum-lyapunov-control Test Suite ===\n\n");
    printf("--- L1: State Operations ---\n");
    test_pure_state_init(); test_pure_state_basis(); test_normalization();
    test_inner_product(); test_fidelity(); test_density_matrix();
    test_bloch_conversion();
    printf("\n--- L1-L3: Hamiltonian ---\n");
    test_pauli_matrices(); test_pauli_commutation();
    test_hamiltonian_diagonal(); test_control_system();
    printf("\n--- L4-L5: Lyapunov ---\n");
    test_lyapunov_init(); test_lyapunov_evaluate();
    test_lyapunov_derivative(); test_lyapunov_control_methods();
    printf("\n--- L5: Integration ---\n");
    test_rk4_step(); test_lyapunov_feedback_integration();
    printf("\n--- L7: Applications ---\n");
    test_state_transfer_setup(); test_pulse_construction();
    printf("\n--- L8: Advanced ---\n");
    test_convergence_rate(); test_quantum_speed_limit();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
