# Knowledge Graph -- Quantum Optimal Control

## L1: Definitions (COMPLETE)

| # | Concept | C Type/Function | Lean Reference |
|---|---------|-----------------|----------------|
| 1 | Quantum state vector | `QOCVector` | Pure state in Hilbert space |
| 2 | Density matrix | `QOCDensityMatrix` | Mixed state representation |
| 3 | Hermitian operator | `QOCHermitian` | Observable/Hamiltonian |
| 4 | Unitary propagator | `QOCPropagator` | Time evolution operator |
| 5 | Control pulse | `QOCControlPulse` | Piecewise-constant discretization |
| 6 | Hamiltonian decomposition | `QOCHamiltonian` | H(t) = H0 + sum u_k H_k |
| 7 | Objective functional | `QOCCostType` | State/Gate/Observable cost |
| 8 | Optimization methods | `QOCOptimizerType` | GRAPE/Krotov/CRAB/BFGS/Nelder-Mead |
| 9 | Convergence status | `QOCConvergenceStatus` | Converged/MaxIter/Stagnated/Diverged |
| 10 | Controllability | `QOCControllability` | Lie rank condition classification |

## L2: Core Concepts (COMPLETE)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Schrodinger equation | `qoc_schrodinger_rk4` |
| 2 | Liouville-von Neumann equation | `qoc_liouville_rk4` |
| 3 | State fidelity | `qoc_fidelity`, `qoc_cost_state_fidelity` |
| 4 | Gate fidelity | `qoc_cost_gate_fidelity` |
| 5 | Gradient-based optimization | GRAPE via `qoc_grape_optimize` |
| 6 | Monotonic convergence | Krotov via `qoc_krotov_optimize` |
| 7 | Control landscape | Cost functional topology |
| 8 | Reachable set | Lie algebra condition |

## L3: Mathematical Structures (COMPLETE)

| # | Structure | C Type | Operations |
|---|-----------|--------|------------|
| 1 | Complex numbers | `QOCComplex` | add/sub/mul/div/conj/exp/polar |
| 2 | Hilbert space vectors | `QOCVector` | inner/norm/normalize/scale |
| 3 | Complex matrices | `QOCMatrix` | mul/dagger/trace/kron/frobenius |
| 4 | Hermitian matrices | `QOCHermitian` | is_hermitian |
| 5 | Unitary matrices | `QOCPropagator` | is_unitary |
| 6 | Density matrices | `QOCDensityMatrix` | purity/entropy/fidelity/partial_trace |
| 7 | Lie algebra su(n) | Commutator `qoc_commutator` | [A,B] = AB - BA |
| 8 | Matrix exponential | `qoc_matrix_exp` | Pade scaling-and-squaring |

## L4: Fundamental Laws (COMPLETE)

| # | Theorem | Implementation |
|---|---------|---------------|
| 1 | Pontryagin's Minimum Principle | `qoc_control_hamiltonian` |
| 2 | Adjoint gradient formula | `qoc_gradient_adjoint` |
| 3 | Mandelstam-Tamm bound | `qoc_speed_limit_mandelstam_tamm` |
| 4 | Margolus-Levitin bound | `qoc_speed_limit_margolus_levitin` |
| 5 | Combined quantum speed limit | `qoc_speed_limit_combined` |
| 6 | Stone's theorem (unitary evolution) | `qoc_unitary_step` |
| 7 | Krotov global improvement | `qoc_krotov_optimize` (monotonic guarantee) |
| 8 | Conservation of trace | `qoc_liouville_rk4` (preserves Tr(rho)=1) |

## L5: Algorithms/Methods (COMPLETE)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | GRAPE | `qoc_grape_optimize`, `qoc_grape_gate_optimize` |
| 2 | Krotov method | `qoc_krotov_optimize`, `qoc_krotov_density_optimize` |
| 3 | Adjoint gradient computation | `qoc_gradient_adjoint` |
| 4 | Backtracking line search | `qoc_backtracking_line_search` |
| 5 | RK4 for Schrodinger | `qoc_schrodinger_rk4` |
| 6 | Trotter-Suzuki splitting | `qoc_schrodinger_trotter` |
| 7 | Chebyshev expansion | `qoc_schrodinger_chebyshev` |
| 8 | Pade matrix exponential | `qoc_matrix_exp` |
| 9 | Finite-difference gradient verification | `qoc_gradient_finite_diff`, `qoc_gradient_verify` |
| 10 | Monotonic GRAPE | `qoc_grape_monotonic` |

## L6: Canonical Problems (COMPLETE)

| # | Problem | Implementation |
|---|---------|---------------|
| 1 | Two-level state transfer | `example_grape_twolevel.c` |
| 2 | Superposition state preparation | `example_krotov_transfer.c` |
| 3 | Quantum brachistochrone (2-level) | `qoc_brachistochrone_twolevel`, `example_brachistochrone.c` |
| 4 | Gate synthesis | `qoc_grape_gate_optimize` |

## L7: Applications (Partial+)

| # | Application | Implementation |
|---|-------------|---------------|
| 1 | NMR quantum computing | GRAPE algorithm (core of NMR pulse design) |
| 2 | Superconducting qubit control | Gate optimization framework |
| 3 | Trapped-ion control | State transfer and gate synthesis |

## L8: Advanced Topics (Partial+)

| # | Topic | Status |
|---|-------|--------|
| 1 | Method comparison (GRAPE vs Krotov) | `qoc_compare_methods` |
| 2 | Monotonic convergence analysis | Krotov implementation |
| 3 | Density matrix control | `qoc_krotov_density_optimize` |
| 4 | Quantum speed limits for gates | `qoc_speed_limit_gate` |

## L9: Research Frontiers (Partial)

| # | Topic | Status |
|---|-------|--------|
| 1 | Robust optimal control | Documented in Lean file |
| 2 | CRAB sampling-based methods | Documented |
| 3 | Reinforcement learning for control | Documented |
| 4 | Fault-tolerant optimal control | Documented |
| 5 | Multi-objective Pareto optimization | Documented |