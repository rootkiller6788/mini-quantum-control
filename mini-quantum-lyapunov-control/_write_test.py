with open('tests/test_quantum_lyapunov.c', 'w') as f:
    f.write("""/**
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
    assert(fabs(creal(comm[0]) - 2.0) < TOL);
    assert(fabs(creal(comm[3]) + 2.0) < TOL);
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
    assert(cs.n_levels == 2);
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
""")
print("test part 1 done")
