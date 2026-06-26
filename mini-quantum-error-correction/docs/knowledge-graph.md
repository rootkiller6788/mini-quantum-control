# Knowledge Graph — Quantum Error Correction

## L1: Definitions

| # | Entry | Type | C Implementation | Lean Definition |
|---|-------|------|-----------------|-----------------|
| 1 | Pauli operators {I, X, Y, Z} | enum | `QECPauli` in `qec_core.h` | `inductive Pauli` in `qec_theorems.lean` |
| 2 | Pauli string P = p₁⊗...⊗p_n | struct | `QECPauliString` in `qec_core.h` | `def PauliString` in `qec_theorems.lean` |
| 3 | Qubit state |α|²+|β|²=1 | struct | `QECQubitState` in `qec_core.h` | — |
| 4 | Multi-qubit state vector ∈ ℂ²ⁿ | struct | `QECStateVector` in `qec_core.h` | — |
| 5 | Density matrix ρ (PSD, Tr=1) | struct | `QECDensityMatrix` in `qec_core.h` | — |
| 6 | Error types: X, Z, Y, depolarizing | enum | `QECErrorType` in `qec_core.h` | — |
| 7 | Error channel (Pauli channel) | struct | `QECErrorChannel` in `qec_core.h` | — |
| 8 | [[n,k,d]] code parameters | struct | `QECCodeParams` in `qec_core.h` | — |
| 9 | Code family taxonomy | enum | `QECCodeFamily` in `qec_core.h` | — |
| 10 | Syndrome vector s ∈ {0,1}ⁿ⁻ᵏ | struct | `QECSyndrome` in `qec_core.h` | — |
| 11 | Recovery operator (Pauli correction) | struct | `QECRecovery` in `qec_core.h` | — |
| 12 | Logical qubit vs physical qubit | implicit | `k` in code parameters | — |
| 13 | Fault-tolerant threshold p_th | struct | `QECThresholdAnalysis` in `qec_fault_tolerant.h` | `structure ThresholdTheorem` |

**Status: COMPLETE** (13/13 core definitions implemented)

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Stabilizer formalism | `qec_stabilizer.h/c` — group creation, membership, rank |
| 2 | Pauli commutation | `qec_pauli_string_commute()` — odd/even count |
| 3 | Symplectic representation | `qec_stabilizer.h/c` — GF(2)²ⁿ vectors |
| 4 | Normalizer N(S) | `qec_normalizer_find_logical_x/z()` |
| 5 | Clifford group | `QECCliffordOp` enum + tableau operations |
| 6 | Gottesman-Knill theorem | `qec_tableau_*` — classical simulation |
| 7 | CSS codes | `qec_css_construct()` — from classical codes |
| 8 | Code distance | `qec_stabilizer_code_distance()` |
| 9 | Logical operators | `qec_normalizer_count_logical()` |
| 10 | Error model (depolarizing) | `qec_channel_depolarizing()` |

**Status: COMPLETE** (10/10 core concepts implemented)

## L3: Mathematical Structures

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Pauli group P_n = {±1,±i}×{I,X,Y,Z}⊗ⁿ | `QECPauliString` + phase field |
| 2 | Stabilizer group S (abelian, -I∉S) | `QECStabilizerGroup` |
| 3 | Check matrix H = (H_x | H_z) | `QECCheckMatrix` |
| 4 | Symplectic form Ω = [[0,I],[I,0]] | `qec_symplectic_inner()` |
| 5 | Symplectic vector space GF(2)²ⁿ | `QECSymplecticVector` |
| 6 | Tableau representation (2n×2n+1) | `QECTableau` |
| 7 | Pauli multiplication table | `qec_pauli_string_product()` |
| 8 | Normalizer N(S)/S ≅ logical Paulis | `qec_normalizer_count_logical()` |
| 9 | Parity check matrix (CSS) | `qec_check_matrix_is_css()` |
| 10 | Surface code lattice (d×d) | `QECSurfaceCode` |

**Status: COMPLETE** (10/10 mathematical structures implemented)

## L4: Fundamental Theorems

| # | Theorem | C Verification | Lean Formalization |
|---|---------|---------------|-------------------|
| 1 | Knill-Laflamme conditions | `qec_kl_conditions()` | `structure KLConditions` |
| 2 | Quantum Hamming bound | `qec_hamming_bound_satisfied()` | `def quantumHammingBound` |
| 3 | Quantum Singleton bound | `qec_singleton_bound_satisfied()` | `def singletonBound` |
| 4 | Quantum GV bound | `qec_gv_bound_satisfied()` | — |
| 5 | Eastin-Knill theorem | `qec_eastin_knill_check_transversal()` | `theorem eastin_knill` |
| 6 | Gottesman-Knill theorem | Tableau simulation O(n²) | — |
| 7 | Threshold theorem | `qec_threshold_analyze()` | `structure ThresholdTheorem` |
| 8 | CSS construction theorem | `qec_css_construct()` | `theorem css_commutation` |

**Status: COMPLETE** (8/8 fundamental theorems implemented/formalized)

## L5: Algorithms and Methods

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Stabilizer tableau update (H, S, CNOT) | `qec_tableau_h/s/cnot/cz()` |
| 2 | Tableau measurement | `qec_tableau_measure()` |
| 3 | Syndrome extraction | `qec_syndrome_extract()` |
| 4 | Lookup table decoder | `qec_lookup_decoder_create/decode()` |
| 5 | Belief propagation decoder | `qec_bp_decode()` |
| 6 | Minimum weight perfect matching | `qec_mwpm_solve()` (greedy) |
| 7 | Union-Find decoder (surface codes) | `qec_union_find_decode()` |
| 8 | Maximum likelihood decoder | `qec_ml_decode()` |
| 9 | CSS construction algorithm | `qec_css_construct()` |
| 10 | Stabilizer rank (Gaussian elimination) | `qec_stabilizer_group_rank()` |
| 11 | Code distance (brute force) | `qec_stabilizer_code_distance()` |

**Status: COMPLETE** (11/11 algorithms implemented)

## L6: Canonical Problems

| # | Code | Parameters | Implementation |
|---|------|-----------|---------------|
| 1 | 3-qubit repetition code | [[3,1,1]] | `qec_code_repetition_*` |
| 2 | 3-qubit phase flip code | [[3,1,1]] | `qec_code_phaseflip_*` |
| 3 | Shor's 9-qubit code | [[9,1,3]] | `qec_code_shor_*` |
| 4 | Steane's 7-qubit code | [[7,1,3]] | `qec_code_steane_*` |
| 5 | Five-qubit code | [[5,1,3]] | `qec_code_five_qubit_*` |
| 6 | Surface code | [[d²,1,d]] | `qec_surface_code_*` |
| 7 | Bacon-Shor code | [[9,1,3]] | `qec_code_bacon_shor_*` |

**Status: COMPLETE** (7/7 canonical codes implemented)

## L7: Applications

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Fault-tolerant Hadamard (transversal) | `qec_ft_steane_hadamard()` |
| 2 | Fault-tolerant CNOT (transversal) | `qec_ft_transversal_cnot()` |
| 3 | Shor-style FT syndrome measurement | `qec_ft_measure_stabilizers_shor()` |
| 4 | Steane-style FT syndrome extraction | `qec_ft_measure_stabilizers_steane()` |
| 5 | Fault-tolerant state preparation | `qec_ft_prepare_zero/plus()` |
| 6 | Quantum memory protection | `demo_error_correction.c` |
| 7 | FT circuit construction | `qec_ft_circuit_*` |

**Status: COMPLETE** (7/7 applications implemented)

## L8: Advanced Topics

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Surface code (topological QEC) | `qec_surface_code_*` |
| 2 | Magic state distillation (15-to-1) | `qec_magic_state_distill_15to1()` |
| 3 | Concatenated codes | `qec_concat_code_*` |
| 4 | Threshold theorem analysis | `qec_threshold_analyze()` |
| 5 | Union-Find decoder | `qec_union_find_decode()` |
| 6 | Bacon-Shor subsystem code | `qec_code_bacon_shor_*` |

**Status: COMPLETE** (6/6 advanced topics implemented)

## L9: Research Frontiers

| # | Topic | Documentation |
|---|-------|--------------|
| 1 | Quantum LDPC codes | `qec_theorems.lean` — `structure QuantumLDPCCode` |
| 2 | Good quantum LDPC codes | `qec_theorems.lean` — `theorem good_ldpc_existence` |
| 3 | Holographic/tensor-network codes | `gap-report.md` |
| 4 | Bosonic/GKP codes | `gap-report.md` |

**Status: PARTIAL** (2 formalized, 2 documented only)
