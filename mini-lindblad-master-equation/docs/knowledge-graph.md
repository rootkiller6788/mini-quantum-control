# Knowledge Graph -- Lindblad Master Equation

## L1: Definitions
| # | Concept | C Implementation | Lean Definition | Status |
|---|---------|-----------------|-----------------|--------|
| 1 | Density Matrix rho | `LMEDensityMatrix` (lme_core.h) | `DensityMatrix n` | Complete |
| 2 | Hermitian Operator H | `LMEHermitianOp` (lme_core.h) | `HermitianOperator n` | Complete |
| 3 | Lindblad Jump Operator L_k | `LMEJumpOperator` (lme_dissipator.h) | `JumpOperator n` | Complete |
| 4 | Liouvillian Superoperator L | `LMELiouvillian` (lme_dissipator.h) | `Liouvillian n` | Complete |
| 5 | Commutator [A,B] | `lme_dm_commutator` (lme_core.c) | `commutator` | Complete |
| 6 | Anti-commutator {A,B} | `lme_dm_anticommutator` (lme_core.c) | `anticommutator` | Complete |
| 7 | Dissipator D[L] | `LMEDissipator` (lme_dissipator.h) | -- | Complete |
| 8 | Choi Matrix | `LMEChoiMatrix` (lme_channel.h) | `ChoiMatrix n` | Complete |
| 9 | Kraus Channel | `LMEKrausChannel` (lme_channel.h) | `KrausChannel n` | Complete |
| 10 | Vectorized Density Matrix | `LMEVectorizedDM` (lme_core.h) | `VectorizedDM n` | Complete |
| 11 | CPTP Map | `LMECPTPMap` (lme_core.h) | -- | Complete |
| 12 | Fidelity | `lme_dm_fidelity` (lme_core.c) | -- | Complete |
| 13 | Trace Distance | `lme_dm_trace_distance` (lme_core.c) | -- | Complete |

## L2: Core Concepts
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Markovian Approximation | `lme_cp_divisibility_measure` in evolution.c |
| 2 | Complete Positivity (CP) | `lme_choi_is_positive` in channel.c |
| 3 | Trace Preservation (TP) | `lme_liouvillian_is_cptp` in dissipator.c |
| 4 | Quantum Dynamical Semigroup | `semigroup_property` in lindblad.lean |
| 5 | CP Divisibility | `lme_cp_divisibility_measure` in evolution.c |
| 6 | RHP Markovianity | `lme_rhp_markovianity_measure` in evolution.c |
| 7 | Detailed Balance | `lme_check_detailed_balance` in steady.c |
| 8 | Purity Classification | `lme_dm_classify` in core.c |
| 9 | Quantum Relative Entropy | `lme_dm_relative_entropy` in core.c |
| 10 | Decoherence Channels | Standard sets in dissipator.c |

## L3: Mathematical Structures
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Liouville Space (n^2 dim) | `LMELiouvillian` matrices |
| 2 | Kronecker Product | `lme_kron` in dissipator.c |
| 3 | Eigenvalue Decomposition | `lme_hop_eigensolve` (Jacobi) |
| 4 | Choi-Jamiolkowski Isomorphism | `lme_choi_from_kraus` |
| 5 | Fock-Liouville Space | `LMEVectorizedDM` |
| 6 | Kraus Operator Algebra | Channel concatenation, tensor product |
| 7 | Bloch Sphere (for qubits) | Qubit-specific distance formulas |
| 8 | Stinespring Dilation | `lme_stinespring_from_kraus` |

## L4: Fundamental Theorems
| # | Theorem | C Verification | Lean |
|---|---------|---------------|------|
| 1 | GKSL Theorem | `lme_liouvillian_assemble` | `gksl_theorem` |
| 2 | Spohn Uniqueness | `lme_spohn_condition_check` | `spohn_uniqueness` |
| 3 | Contraction of Trace Distance | `lme_channel_is_trace_preserving` | `trace_distance_contraction` |
| 4 | Purity Bounds (1/d <= P <= 1) | `lme_dm_purity` | `purity_bounds` |
| 5 | Choi CP Criterion (C>=0 <=> CP) | `lme_choi_is_positive` | `choi_positive_iff_cp` |
| 6 | Semigroup Property | `lme_evolve` | `semigroup_property` |
| 7 | Detailed Balance => Gibbs SS | `lme_check_detailed_balance` | `detailed_balance_implies_thermal_ss` |
| 8 | Quantum Regression Theorem | -- | `quantum_regression` |
| 9 | Wigner-Weisskopf Decay | -- | `wigner_weisskopf_decay` |
| 10 | Adjoint Lindblad Evolution | `lme_liouvillian_adjoint_apply` | `adjoint_lindblad_evolution` |

## L5: Algorithms/Methods
| # | Method | Implementation |
|---|--------|---------------|
| 1 | RK4 Integration | `lme_rk4_step` in evolution.c |
| 2 | Adaptive RK45 | `lme_rk45_adaptive` in evolution.c |
| 3 | Matrix Exponentiation (expm) | `lme_expm` in evolution.c |
| 4 | Trotter-Suzuki Splitting | `lme_trotter1_step`, `lme_strang_step`, `lme_suzuki4_step` |
| 5 | Chebyshev Polynomial Evolution | `lme_evolve_chebyshev` |
| 6 | Implicit Midpoint Method | `lme_implicit_midpoint_step` |
| 7 | Crank-Nicolson Method | `lme_crank_nicolson_step` |
| 8 | Steady State (nullspace) | `lme_steady_nullspace` |
| 9 | Steady State (eigensolve) | `lme_steady_eigensolve` |
| 10 | Steady State (time evolution) | `lme_steady_time_evolve` |
| 11 | Matrix Sign Function | `lme_steady_matrix_sign` |
| 12 | Jacobi Eigenvalue Algorithm | `lme_hop_eigensolve` |

## L6: Canonical Problems
| # | Problem | Example |
|---|---------|---------|
| 1 | Two-level system with decay | example_two_level.c |
| 2 | Damped harmonic oscillator | example_damped_oscillator.c |
| 3 | Qubit thermal relaxation + dephasing | example_thermal_relaxation.c |
| 4 | Amplitude damping channel | `lme_channel_amplitude_damping` |
| 5 | Dephasing channel | `lme_channel_dephasing_qubit` |
| 6 | Depolarizing channel | `lme_channel_depolarizing_qubit` |
| 7 | Pauli error channel | `lme_channel_pauli_error` |

## L7: Applications
| # | Application | Implementation |
|---|-------------|---------------|
| 1 | Quantum Error Correction Modeling | Pauli error, correlated noise channels |
| 2 | NMR T1/T2 Relaxation | example_thermal_relaxation.c |
| 3 | Cavity QED Damping | Damped oscillator example |
| 4 | Thermalization to Gibbs State | `lme_steady_thermal` |
| 5 | Quantum Channel Capacity | Holevo, quantum capacity lower bounds |

## L8: Advanced Topics
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Time-Dependent Lindbladians | `LMETimeDependentJO`, `lme_tdjo_*` |
| 2 | Time-Convolutionless (TCL) Form | `LMETCLGenerator`, `lme_tcl_*` |
| 3 | Non-Markovianity Detection | BLP measure, RHP measure |
| 4 | Symmetry-Protected Steady States | `lme_find_symmetry_sectors` |
| 5 | Perturbation Theory for SS | `lme_steady_perturbation` |

## L9: Research Frontiers
| # | Frontier | Status |
|---|---------|--------|
| 1 | ML for Open Quantum Systems | Documented only |
| 2 | Quantum Thermodynamics | Thermal state analysis implemented |
| 3 | Many-body Localization in OQS | Documented only |
| 4 | Floquet-Lindblad Theory | Partial (time-dependent JOs) |
