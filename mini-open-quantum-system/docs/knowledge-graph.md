# Knowledge Graph — Open Quantum Systems

## L1: Definitions (Complete ✅)

| # | Definition | C Implementation | Lean Formalization |
|---|-----------|-----------------|-------------------|
| 1 | Density Matrix ρ | `OQSDensityMatrix` (oqs_core.h) | `DensityMatrix` (open_quantum.lean) |
| 2 | Lindblad Operator L_j | `OQSCollapseOp` (oqs_core.h) | `LindbladOperator` (open_quantum.lean) |
| 3 | Kraus Channel Φ | `OQSKrausChannel` (oqs_quantum_channel.h) | `KrausChannel` (open_quantum.lean) |
| 4 | Choi Matrix J(Φ) | `OQSChoiMatrix` (oqs_quantum_channel.h) | `ChoiMatrix` (open_quantum.lean) |
| 5 | Stinespring Dilation | `OQSStinespringDilation` (oqs_quantum_channel.h) | — |
| 6 | Spectral Density J(ω) | `OQSSpectralDensity` (oqs_spin_boson.h) | `SpectralDensity` (open_quantum.lean) |
| 7 | Liouvillian Superoperator L | `OQSLiouvillian` (oqs_core.h) | `Liouvillian` (open_quantum.lean) |
| 8 | Bath Environment | `OQSBath` (oqs_core.h) | — |
| 9 | Redfield Tensor R_{ij,kl} | `OQSRedfieldTensor` (oqs_master_equation.h) | — |
| 10 | Effective Hamiltonian H_eff | `OQSEffectiveHamiltonian` (oqs_trajectories.h) | — |
| 11 | Spin-Boson Parameters | `OQSSpinBosonParams` (oqs_spin_boson.h) | — |
| 12 | Caldeira-Leggett Model | `OQSCaldeiraLeggett` (oqs_spin_boson.h) | — |
| 13 | Polaron Parameters | `OQSPolaronParams` (oqs_spin_boson.h) | — |
| 14 | Bloch Vector | `OQSBlochVector` (oqs_core.h) | — |
| 15 | Decoherence-Free Subspace | `OQSDecoherenceFreeSubspace` (oqs_decoherence.h) | — |
| 16 | Pointer States | `OQSPointerStates` (oqs_decoherence.h) | — |

## L2: Core Concepts (Complete ✅)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | CPTP Maps | `oqs_kraus_check_trace_preserving`, `oqs_choi_is_cptp` |
| 2 | Markovian Approximation | `oqs_me_config_create_lindblad` |
| 3 | Born-Markov Approximation | `oqs_dissipator_from_bath` |
| 4 | Secular (Rotating Wave) Approximation | `oqs_redfield_to_lindblad` |
| 5 | Decoherence (T1, T2, T2*) | `OQSDecoherenceTimes`, `oqs_decoherence_apply` |
| 6 | Einselection (Pointer States) | `oqs_pointer_states_compute` |
| 7 | Quantum Dynamical Semigroup | `OQSLiouvillian`, `oqs_liouvillian_check_gkls` |
| 8 | Unital vs Non-Unital Channels | `oqs_kraus_check_unital` |
| 9 | Entanglement-Breaking Channels | `oqs_channel_is_entanglement_breaking` |
| 10 | Dynamical Decoupling | `OQSDDSequence`, filter function |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex Matrix Algebra (d×d) | All operator ops in oqs_core.c |
| 2 | Hermitian Conjugation | `oqs_op_adjoint` |
| 3 | Commutator / Anticommutator | `oqs_op_commutator`, `oqs_op_anticommutator` |
| 4 | Jacobi Eigenvalue Decomposition | `oqs_op_eigendecompose` |
| 5 | Matrix Exponential | `oqs_op_matrix_function`, `oqs_me_step_matrix_exp` |
| 6 | Partial Trace | `oqs_partial_trace` |
| 7 | Tensor Product | `oqs_dm_tensor_product`, `oqs_kraus_tensor` |
| 8 | Superoperator (d²×d²) | `OQSLiouvillian` |
| 9 | Bath Correlation Function | `OQSBathCorrelation` |
| 10 | Choi-Jamiolkowski Isomorphism | `oqs_choi_from_kraus` |
| 11 | Spectral Density Integral | `oqs_bath_correlation_from_J` |

## L4: Fundamental Theorems (Complete ✅)

| # | Theorem | C Test | Lean Statement |
|---|---------|--------|---------------|
| 1 | GKLS Theorem (Lindblad form) | Liouvillian construction | `gkls_theorem_statement` |
| 2 | Choi's CP Theorem | `oqs_choi_is_cptp` | `choi_cp_equivalence` |
| 3 | Stinespring Dilation | `oqs_stinespring_check_isometry` | — |
| 4 | Trace Preservation | `oqs_dm_trace` consistency | `trace_preservation_lindblad` |
| 5 | Complete Positivity of Dissipator | `oqs_liouvillian_check_gkls` | `dissipator_cp` |
| 6 | Evans' Steady State Uniqueness | `oqs_me_steady_state` | `evans_uniqueness` |
| 7 | Spohn's Entropy Inequality | — | `spohn_inequality` |
| 8 | Purity Bounds (1/d ≤ P ≤ 1) | `oqs_dm_purity` | `purity_bounds` |
| 9 | MCWF Convergence | `oqs_mcwf_evolve` | `mcwf_convergence` |

## L5: Algorithms/Methods (Complete ✅)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | RK4 Lindblad Integration | `oqs_me_step_rk4` |
| 2 | Matrix Exponetial Evolution | `oqs_me_step_matrix_exp` |
| 3 | Iterative Steady State Solver | `oqs_me_steady_state` |
| 4 | MCWF (Quantum Jumps) | `oqs_mcwf_single_trajectory` |
| 5 | Diffusive Unraveling | `oqs_diffusive_step` |
| 6 | Jump Channel Selection | `oqs_select_jump_channel` |
| 7 | Kraus→Choi Interconversion | `oqs_choi_from_kraus`, `oqs_kraus_from_choi` |
| 8 | Redfield Tensor Construction | `oqs_redfield_construct` |
| 9 | Secular Approximation (Redfield→Lindblad) | `oqs_redfield_to_lindblad` |
| 10 | DD Filter Function | `oqs_dd_filter_function` |
| 11 | Polaron Transform | `oqs_polaron_transform` |
| 12 | Reaction Coordinate Mapping | `oqs_reaction_coordinate_map` |

## L6: Canonical Problems (Complete ✅)

| # | Problem | Example/Demo |
|---|---------|-------------|
| 1 | Amplitude Damping (T1) | `example_amplitude_damping.c` |
| 2 | Phase Damping (T2) | `example_phase_damping.c`, `demo_dephasing.c` |
| 3 | Quantum Jumps | `example_quantum_jumps.c` |
| 4 | Spin-Boson Dissipation | `oqs_spin_boson_lindblad_rates` |
| 5 | Depolarizing Channel | `oqs_channel_depolarizing` |
| 6 | Caldeira-Leggett Brownian Motion | `oqs_caldeira_leggett_master_equation` |

## L7: Applications (Complete ✅)

| # | Application | Implementation File |
|---|------------|-------------------|
| 1 | Quantum Error Channels (Pauli, erasure) | `oqs_quantum_channel.c` |
| 2 | NV Center Decoherence (noise spectrum) | `oqs_decoherence_rates_from_noise` |
| 3 | Cavity QED Dissipation (spin-boson) | `oqs_spin_boson.c` |

## L8: Advanced Topics (Partial ✅)

| # | Topic | Status |
|---|-------|--------|
| 1 | Non-Markovian Redfield | Complete |
| 2 | Polaron Transformation (Strong Coupling) | Complete |
| 3 | Reaction Coordinate Mapping | Complete |
| 4 | Hierarchical Equations of Motion (HEOM) | Stub (API defined) |
| 5 | Concatenated Dynamical Decoupling | Complete |

## L9: Research Frontiers (Partial)

| # | Topic | Status |
|---|-------|--------|
| 1 | Quantum Thermodynamics | Documented |
| 2 | Error Mitigation | Documented |
| 3 | Machine Learning for Open Systems | Documented |

