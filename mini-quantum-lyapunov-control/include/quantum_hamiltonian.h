/**
 * quantum_hamiltonian.h -- Quantum Hamiltonian and Control System Structures
 *
 * Defines the mathematical structures for quantum control systems:
 * drift Hamiltonian H0, control Hamiltonians {Hj}, and the total
 * time-dependent Hamiltonian H(t) = H0 + sum_j u_j(t) Hj.
 *
 * Course Mapping:
 *   - MIT 6.845: Quantum control Hamiltonians
 *   - Caltech CS 154: Hamiltonian dynamics
 *   - Oxford Adv. Complexity: Controlled quantum systems
 *
 * Knowledge Levels: L1 (Definitions), L3 (Math Structures)
 *
 * References:
 *   - D'Alessandro, "Introduction to Quantum Control and Dynamics" (2008)
 *   - Nielsen and Chuang (2010), Ch. 8
 */

#ifndef QUANTUM_HAMILTONIAN_H
#define QUANTUM_HAMILTONIAN_H

#include <complex.h>
#include <stddef.h>

/* === L1: Hamiltonian Types === */

typedef struct {
    int      dim;
    double complex *data;
} HermitianMatrix;

typedef struct {
    int      dim;
    double complex *matrix;
    double   *eigenvalues;
    double   *spectral_gap;
    char     *label;
    int      diagonalized;
} Hamiltonian;

typedef struct {
    Hamiltonian hamiltonian;
    double      coupling;
    double      min_amplitude;
    double      max_amplitude;
    char        *label;
} ControlHamiltonian;

typedef struct {
    int                  n_levels;
    Hamiltonian          *H0;
    int                  n_controls;
    ControlHamiltonian   **controls;
    double               *current_fields;
    int                  is_controllable;
} ControlSystem;

/* === L1: Pauli Matrices === */

int hamiltonian_identity(Hamiltonian *H, int dim);
int hamiltonian_pauli_x(Hamiltonian *H);
int hamiltonian_pauli_y(Hamiltonian *H);
int hamiltonian_pauli_z(Hamiltonian *H);
int hamiltonian_pauli_direction(Hamiltonian *H, double nx, double ny, double nz);
int hamiltonian_raising(Hamiltonian *H);
int hamiltonian_lowering(Hamiltonian *H);
int hamiltonian_gell_mann(Hamiltonian *H, int index);

/* === L2: Common Physical Hamiltonians === */

int hamiltonian_ising_chain(Hamiltonian *H, int n_qubits, double J, double h);
int hamiltonian_heisenberg_xxx(Hamiltonian *H, int n_qubits, double J);
int hamiltonian_jaynes_cummings(Hamiltonian *H, double omega_c,
                                 double omega_a, double g, int n_photons);
int hamiltonian_diagonal(Hamiltonian *H, const double *energies, int dim);

/* === L3: Hamiltonian Operations === */

int   hamiltonian_alloc(Hamiltonian *H, int dim, const char *label);
void  hamiltonian_free(Hamiltonian *H);
int   hamiltonian_copy(Hamiltonian *dest, const Hamiltonian *src);
int   hamiltonian_commutator(const Hamiltonian *A, const Hamiltonian *B,
                              double complex *result);
int   hamiltonian_anticommutator(const Hamiltonian *A, const Hamiltonian *B,
                                  double complex *result);
int   hamiltonian_commute(const Hamiltonian *A, const Hamiltonian *B, double tol);
int   hamiltonian_tensor(const Hamiltonian *A, const Hamiltonian *B,
                          Hamiltonian *result);
int   hamiltonian_propagator(const Hamiltonian *H, double t,
                              double complex *U);
int   hamiltonian_diagonalize(Hamiltonian *H);
double hamiltonian_spectral_gap(const Hamiltonian *H);

/* === L3: Control System Operations === */

int   control_system_init(ControlSystem *cs, int dim, int n_controls);
void  control_system_free(ControlSystem *cs);
int   control_system_set_drift(ControlSystem *cs, const Hamiltonian *H0);
int   control_system_add_control(ControlSystem *cs, int index,
                                  const Hamiltonian *Hc, double coupling,
                                  double u_min, double u_max,
                                  const char *label);
int   control_system_total_hamiltonian(const ControlSystem *cs,
                                        const double *fields,
                                        double complex *H_total);
int   control_system_controllability_rank(const ControlSystem *cs,
                                           int max_iter, double tol);

#endif /* QUANTUM_HAMILTONIAN_H */
