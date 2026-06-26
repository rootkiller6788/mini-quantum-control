# Knowledge Graph — Quantum State Manipulation

## L1: Definitions
| # | Concept | C Implementation | Lean Definition | Status |
|---|---------|-----------------|-----------------|--------|
| 1 | Quantum State \|ψ⟩ | `QSMState` (qsm_core.h) | `QuantumState n` | Complete |
| 2 | Density Matrix ρ | `QSMDensityMatrix` (qsm_core.h) | `DensityMatrix n` | Complete |
| 3 | Hermitian Operator | `QSMOperator` (qsm_core.h) | `Hamiltonian n` | Complete |
| 4 | Unitary Operator | In `qsm_op_is_unitary()` | `UnitaryOperator n` | Complete |
| 5 | Pauli Matrices | `QSMPauliSet` (qsm_core.h) | — | Complete |
| 6 | Bloch Vector | `QSMBlochVector` (qsm_core.h) | — | Complete |
| 7 | Quantum Channel | `QSMChannel` (qsm_core.h) | — | Complete |
| 8 | Control Pulse | `QSMPulse` (qsm_core.h) | `ControlPulse` | Complete |
| 9 | Fidelity | `qsm_fidelity_pure/dm` | `fidelity` | Complete |
| 10 | Measurement Outcome | `QSMMeasurementOutcome` | `MeasurementOutcome` | Complete |

## L2: Core Concepts
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | State Transfer | `qsm_propagate_with_controls` in control.c |
| 2 | State Preparation | `qsm_state_set_*` functions in core.c |
| 3 | Controllability | `ControlRegime` in quantum_state.lean |
| 4 | Purity Classification | `qsm_dm_classify` in core.c |
| 5 | Born Rule | `qsm_measure_simulate` in measurement.c |
| 6 | Quantum Speed Limit | `qsm_quantum_speed_limit` in evolution.c |
| 7 | Uncertainty Principle | `qsm_heisenberg_uncertainty` in evolution.c |
| 8 | Adiabaticity | `qsm_is_adiabatic` in adiabatic.c |

## L3: Mathematical Structures
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex Hilbert Space Cⁿ | `QSMComplex`, matrix ops in core.c |
| 2 | Lie Algebra su(n) | `qsm_op_commutator` in core.c |
| 3 | Unitary Group U(n) | `qsm_unitary_evolution_op` in evolution.c |
| 4 | Lindblad Semigroup | `qsm_lindblad_step` in evolution.c |
| 5 | Tensor Product Structure | `qsm_partial_trace` in core.c |
| 6 | Bloch Sphere Geometry | `qsm_bloch_from_dm/to_dm` in core.c |
| 7 | Kraus Representation | `QSMChannel` + Kraus ops in core.c |
| 8 | Choi-Jamiolkowski Isomorphism | Referenced in process tomography |

## L4: Fundamental Theorems
| # | Theorem | Statement | C Verification | Lean |
|---|---------|-----------|---------------|------|
| 1 | Schrödinger Eq. | iℏ d\|ψ⟩/dt = H\|ψ⟩ | `qsm_schrodinger_step_*` | — |
| 2 | Liouville-von Neumann Eq. | dρ/dt = -i/ℏ[H,ρ] | `qsm_liouville_step` | — |
| 3 | Lindblad Master Eq. | dρ/dt = -i/ℏ[H,ρ] + ΣD[Lᵢ]ρ | `qsm_lindblad_step` | `LindbladDynamics` |
| 4 | No-Cloning Theorem | No U: U\|ψ⟩\|0⟩=\|ψ⟩\|ψ⟩ ∀\|ψ⟩ | — | `no_cloning` |
| 5 | Purity Bound | 1/d ≤ Tr(ρ²) ≤ 1 | `qsm_dm_purity` | `purity_bound_one` |
| 6 | Mandelstam-Tamm QSL | τ ≥ ℏ arccos(√F)/ΔE | `qsm_mandelstam_tamm_time` | `mandelstam_tamm_bound` |
| 7 | Margolus-Levitin QSL | τ ≥ πℏ(1-√F)/(2⟨E-E₀⟩) | `qsm_margolus_levitin_time` | — |
| 8 | Adiabatic Theorem | Slow H(t) → stay in eigenstate | `qsm_adiabatic_parameter` | `adiabatic_limit_slow` |
| 9 | Landau-Zener | P = exp(-2πΩ²/ℏα) | `qsm_landau_zener_probability` | — |
| 10 | Heisenberg Uncertainty | ΔA ΔB ≥ ½\|⟨[A,B]⟩\| | `qsm_heisenberg_uncertainty` | — |

## L5: Algorithms/Methods
| # | Method | Implementation |
|---|--------|---------------|
| 1 | GRAPE | `qsm_grape_optimize` in control.c |
| 2 | Krotov Method | `qsm_krotov_optimize` in control.c |
| 3 | CRAB | `qsm_crab_optimize` in control.c |
| 4 | Lyapunov Quantum Control | `qsm_lyapunov_control` in control.c |
| 5 | STIRAP | `qsm_stirap_simulate` in adiabatic.c |
| 6 | Shortcuts to Adiabaticity | `qsm_counterdiabatic_hamiltonian` |
| 7 | Trotter-Suzuki Decomposition | `qsm_trotter_suzuki_step` |
| 8 | Composite Pulses (BB1, CORPSE) | `qsm_composite_*` in composite.c |
| 9 | Dynamical Decoupling (CPMG, XY) | `qsm_dd_*` in composite.c |
| 10 | MLE Tomography | `qsm_tomography_mle` in measurement.c |

## L6: Canonical Problems
| # | Problem | Example |
|---|---------|---------|
| 1 | Qubit State Transfer \|0⟩→\|1⟩ | `example_qubit_transfer.c` |
| 2 | Λ-system STIRAP | `example_stirap.c` |
| 3 | Bell State Preparation | `example_bell_state.c` |
| 4 | GHZ State Preparation | `qsm_ghz_state_create` in tomography.c |
| 5 | W State Preparation | `qsm_w_state_create` in tomography.c |
| 6 | Population Inversion | Landau-Zener in adiabatic.c |
| 7 | Coherence Preservation | Dynamical decoupling in composite.c |

## L7: Applications
| # | Application | Implementation |
|---|-------------|---------------|
| 1 | Quantum Computing Init | Bell/GHZ state preparation, composite pulses |
| 2 | Quantum Memory | Dynamical decoupling (CPMG, XY4, XY8, UDD) |
| 3 | Quantum Sensing Prep | STIRAP for NV center initialization |
| 4 | Quantum Error Mitigation | Composite pulses (BB1, CORPSE, SCROFULOUS) |
| 5 | Quantum Process Verification | State tomography (MLE, linear inversion) |
| 6 | Noise Channel Simulation | Depolarizing, dephasing, amplitude damping |

## L8: Advanced Topics
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Robust Quantum Control | Composite pulses with systematic error robustness |
| 2 | Monotonic Convergence | Krotov method guarantees improvement |
| 3 | Time-Optimal Control | Quantum speed limit bounds |
| 4 | Open-loop vs Feedback | Lyapunov control (feedback) vs GRAPE (open-loop) |
| 5 | Counterdiabatic Driving | Shortcuts to adiabaticity |
| 6 | Entanglement Witnessing | Bell test, concurrence, negativity |

## L9: Research Frontiers
| # | Frontier | Status |
|---|---------|--------|
| 1 | Machine Learning for Q-ctrl | Documented, not implemented |
| 2 | Topological State Manipulation | Documented, not implemented |
| 3 | Many-body State Preparation | Documented, not implemented |
| 4 | Quantum Error Correction + Control Codesign | Documented, not implemented |
| 5 | Reinforcement Learning Pulse Design | Documented, not implemented |
