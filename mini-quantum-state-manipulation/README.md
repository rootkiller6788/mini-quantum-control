# mini-quantum-state-manipulation

Quantum State Manipulation — Theory and numerical implementation of quantum state transfer, preparation, and control.

## Nine-Layer Knowledge Coverage

| Level | Rating | Key Items |
|-------|--------|-----------|
| **L1** Definitions | ✅ Complete | Quantum state, density matrix, Pauli matrices, Bloch sphere, fidelity, measurement outcome, quantum channel, control pulse |
| **L2** Core Concepts | ✅ Complete | State transfer, state preparation, controllability, purity classification, Born rule, quantum speed limit, uncertainty |
| **L3** Math Structures | ✅ Complete | Complex Hilbert space Cⁿ, Lie algebra su(n), unitary group, Lindblad semigroup, tensor products, Bloch geometry |
| **L4** Fundamental Laws | ✅ Complete | Schrödinger eq., Liouville-vN eq., Lindblad master eq., no-cloning, purity bounds, QSL (Mandelstam-Tamm, Margolus-Levitin), adiabatic theorem, Landau-Zener, Heisenberg uncertainty |
| **L5** Algorithms | ✅ Complete | GRAPE, Krotov, CRAB, Lyapunov control, STIRAP, shortcuts to adiabaticity, Trotter-Suzuki, composite pulses (BB1,CORPSE,SCROFULOUS,Knill), dynamical decoupling (CPMG,XY4,XY8,KDD,UDD), MLE tomography |
| **L6** Canonical Problems | ✅ Complete | Qubit transfer \|0⟩→\|1⟩, Λ-system STIRAP, Bell state prep, GHZ/W states, population inversion, coherence preservation |
| **L7** Applications | ✅ Complete | Quantum computing init, quantum memory (DD), quantum sensing (NV center), error mitigation (composite pulses), process verification (tomography), noise simulation |
| **L8** Advanced Topics | ✅ Complete | Robust control, monotonic convergence (Krotov), time-optimal bounds, open-loop vs feedback, counterdiabatic driving, entanglement witnessing |
| **L9** Research Frontiers | ⚠️ Partial | ML for quantum control, topological manipulation, many-body state prep (documented, not implemented) |

## Core Definitions

- **Quantum State** |ψ⟩ ∈ ℂⁿ: Normalized complex vector representing pure state
- **Density Matrix** ρ ∈ ℂⁿˣⁿ: Hermitian, PSD, Tr(ρ)=1, Tr(ρ²)≤1
- **Bloch Vector** r⃗ ∈ ℝ³: ⟨σ⃗⟩ for single-qubit mixed states (|r⃗|≤1)
- **Fidelity** F(ρ,σ) = [Tr√(√ρ σ √ρ)]² ∈ [0,1]
- **Unitary Evolution** U = exp(-iHt/ℏ), U†U = I
- **Kraus Operators** {Kₖ}: ρ → Σₖ KₖρKₖ†, Σₖ Kₖ†Kₖ = I

## Core Theorems

### Schrödinger Equation
```
iℏ ∂/∂t |ψ(t)⟩ = H(t) |ψ(t)⟩
```

### Liouville-von Neumann Equation
```
dρ/dt = -i/ℏ [H, ρ]
```

### Lindblad Master Equation
```
dρ/dt = -i/ℏ [H, ρ] + Σⱼ (LⱼρLⱼ† - ½{Lⱼ†Lⱼ, ρ})
```

### Quantum Speed Limit
```
τ_QSL ≥ max(ℏ arccos(√F)/ΔE,  πℏ(1-√F)/(2⟨H-E₀⟩))
```

### Adiabatic Theorem Condition
```
ξ_{nm} = ℏ |⟨n|∂ₜH|m⟩| / (E_n - E_m)² ≪ 1  (∀n≠m)
```

### No-Cloning Theorem
```
∄ U: U(|ψ⟩⊗|0⟩) = |ψ⟩⊗|ψ⟩  ∀|ψ⟩
```

## Core Algorithms

| Algorithm | Type | Complexity |
|-----------|------|------------|
| GRAPE | Gradient ascent on pulse amplitudes | O(N·n³) per iteration |
| Krotov | Monotonic, backward co-state propagation | O(N·n³) per iteration |
| CRAB | Random basis, low-dim optimization | O(n³·N_basis) per iteration |
| Lyapunov control | Feedback, dV/dt ≤ 0 guaranteed | O(n³) per time step |
| STIRAP | Adiabatic, dark-state tracking | O(n³) per time step |
| STA | Counterdiabatic driving | O(n⁵) for full H_CD |
| MLE Tomography | RρR iterative algorithm | O(n⁶) per iteration |

## Classic Problems

1. **Qubit State Transfer**: |0⟩ → |1⟩ via H_c = σ_x with optimal u(t) — GRAPE, Krotov
2. **STIRAP in Λ-system**: |1⟩ → |3⟩ via counterintuitive pump-Stokes sequence
3. **Bell State Preparation**: |Φ⁺⟩, |Φ⁻⟩, |Ψ⁺⟩, |Ψ⁻⟩ + entanglement verification
4. **GHZ State**: (|000⟩+|111⟩)/√2 for 3+ qubits
5. **Population Inversion**: Adiabatic rapid passage vs Landau-Zener tunneling
6. **Coherence Preservation**: CPMG/XY4/XY8/UDD dynamical decoupling

## Nine-School Course Mapping

| School | Course(s) | Topics Aligned |
|--------|-----------|---------------|
| MIT | 6.845 Quantum Complexity, 6.453 Quantum Info | State defs, fidelity, measurement |
| Stanford | PHYSICS 53 QM II, EE 364 Convex Opt | Time evolution, GRAPE optimization |
| Berkeley | PHYSICS 221AB QM, CS 294 QC | Operators, Bell/GHZ/W states |
| CMU | 15-859 Quantum Computation | State transfer, adiabatic protocols |
| Princeton | PHY 526 QM, COS 598D QC | Adiabatic theorem, LZ, Lyapunov |
| Caltech | Ph 229/219 Quantum Info | Decoherence, Lindblad, tomography |
| Cambridge | Part II/III QM & QI | Adiabatic approximation, entanglement |
| Oxford | Quantum Info, Adv QM | Bell inequalities, open systems |
| ETH | 402-0800 QM | Quantum optimal control |

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (6 applications)
- **L8**: Complete (6 advanced topics)
- **L9**: Partial (documented, not implemented)

**Score**: 17/18 (threshold ≥16/18 for COMPLETE)

## Build & Test

```bash
make          # Build static library
make test     # Run all tests
make examples # Build all examples
make demo     # Run all examples
make clean    # Clean build artifacts
```

## File Structure

```
mini-quantum-state-manipulation/
├── Makefile
├── README.md                 (this file)
├── include/
│   ├── qsm_core.h            Core types, state/operator/dm API
│   ├── qsm_evolution.h       Schrödinger, Liouville, Lindblad
│   ├── qsm_control.h         GRAPE, Krotov, CRAB, Lyapunov
│   ├── qsm_adiabatic.h       STIRAP, STA, Landau-Zener
│   ├── qsm_composite.h       Composite pulses, DD sequences
│   └── qsm_measurement.h     Measurement, tomography, POVM
├── src/
│   ├── qsm_core.c            ~600 lines
│   ├── qsm_evolution.c       ~450 lines
│   ├── qsm_control.c         ~550 lines
│   ├── qsm_adiabatic.c       ~400 lines
│   ├── qsm_composite.c       ~450 lines
│   ├── qsm_measurement.c     ~450 lines
│   ├── qsm_tomography.c      ~400 lines
│   └── quantum_state.lean    Lean 4 formalization
├── tests/
│   └── test_quantum_state.c  Comprehensive test suite
├── examples/
│   ├── example_qubit_transfer.c   GRAPE + Krotov + Lyapunov
│   ├── example_stirap.c           Λ-system STIRAP
│   └── example_bell_state.c       Entanglement verification
├── demos/
│   └── demo_bloch_sphere.c   Bloch sphere trajectory visualization
├── benches/
│   └── bench_evolution.c     Performance benchmarks
└── docs/
    ├── knowledge-graph.md    Nine-layer knowledge entries
    ├── coverage-report.md    Coverage assessment
    ├── gap-report.md         Gap analysis & priorities
    ├── course-alignment.md   Nine-school curriculum mapping
    └── course-tree.md        Prerequisite dependencies
```

## Key References

| Reference | Topic |
|-----------|-------|
| Nielsen & Chuang (2010) | Quantum Computation & Information |
| Breuer & Petruccione (2002) | Open Quantum Systems |
| d'Alessandro (2007) | Quantum Control & Dynamics |
| Glaser et al. (2015) EPJ D | Quantum Optimal Control (review) |
| Khaneja et al. (2005) JMR | GRAPE algorithm |
| Krotov (1996) | Monotonic control optimization |
| Bergmann et al. (1998) RMP | STIRAP review |
| Berry (2009) JPA | Transitionless quantum driving |
| Wimperis (1994) JMR | BB1 composite pulses |
| Viola & Lloyd (1998) PRA | Dynamical decoupling (XY4) |
| Uhrig (2007) PRL | UDD dynamical decoupling |
