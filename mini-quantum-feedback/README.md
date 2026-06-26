# mini-quantum-feedback

Quantum Feedback Control — Measurement-based feedback and quantum state estimation for open quantum systems.

## Nine-Layer Knowledge Coverage

| Level | Rating | Key Items |
|-------|--------|-----------|
| **L1** Definitions | ✅ Complete | Quantum state, density matrix, POVM, Kraus operator, quantum channel, measurement record, QND, Bloch sphere, measurement efficiency |
| **L2** Core Concepts | ✅ Complete | Measurement back-action, conditional evolution, Markovian feedback, Bayesian feedback, coherent feedback, quantum trajectories, innovation process, homodyne/heterodyne detection |
| **L3** Math Structures | ✅ Complete | Complex Hilbert space, matrix algebra, POVM formalism, SDEs, Ito calculus, Bloch geometry, tensor products, partial trace |
| **L4** Fundamental Laws | ✅ Complete | Born rule, state update (collapse), Stochastic Master Equation, Wiseman-Milburn equation, Liouville-vN, Lindblad, QND condition, Standard Quantum Limit |
| **L5** Algorithms | ✅ Complete | Euler-Maruyama, Milstein, adaptive SDE, Kalman filter, particle filter (SMC), Lyapunov control, Bayesian estimation, PCG/Box-Muller, 1/f noise |
| **L6** Canonical Problems | ✅ Complete | Qubit stabilization, quantum trajectories, Bell state measurement, SIC-POVM, MUB, QND verification, feedback cooling, spin squeezing |
| **L7** Applications | ✅ Complete | Quantum computing (qubit feedback), quantum metrology (spin squeezing), optomechanical cooling, QEC feedback, state tomography, SQL sensing |
| **L8** Advanced Topics | ✅ Complete | Particle filter (nonlinear), time-delayed feedback, continuous QEC, adaptive measurement, filter stability, Milstein integration, Lyapunov design, LQG control |
| **L9** Research Frontiers | ⚠️ Partial | ML quantum feedback, topological feedback, quantum feedback networks (documented, not fully implemented) |

## Core Definitions

- **Density Matrix** ρ ∈ ℂⁿˣⁿ: Hermitian, PSD, Tr(ρ)=1, Tr(ρ²)≤1
- **POVM** {Eₖ}: Eₖ≥0, Σₖ Eₖ=I — generalized quantum measurement
- **Kraus Operator** Kₖ: ρ→ΣₖKₖρKₖ†, ΣₖKₖ†Kₖ=I
- **Stochastic Master Equation (SME)**: dρ = -i[H,ρ]dt + D[L]ρ dt + √η H[L]ρ dW
- **Measurement Superoperator**: H[L]ρ = Lρ + ρL† - Tr[(L+L†)ρ]ρ
- **Lindblad Dissipator**: D[L]ρ = LρL† - ½{L†L, ρ}
- **Innovation Process**: dW_innov = dY - √η Tr[(L+L†)ρ_c] dt
- **QND Condition**: [H₀, A] = 0 — back-action only in conjugate variable

## Core Theorems

### Born Rule (Fundamental)
```
Pr(k) = Tr(E_k ρ)     for POVM {E_k}
Pr(k) = ⟨ψ|P_k|ψ⟩     for projective measurement on pure state
```

### Quantum State Update (Collapse Postulate)
```
|ψ⟩ → P_k|ψ⟩ / √p_k           (projective, pure)
ρ → K_k ρ K_k† / p_k          (Kraus, general)
```

### Stochastic Master Equation
```
dρ = -i[H, ρ] dt + Σ_j D[L_j]ρ dt + Σ_j √η_j H[L_j]ρ dW_j
```

### Wiseman-Milburn Feedback Master Equation
```
dρ/dt = -i[H₀, ρ] + D[L - iF]ρ
```
where F is the feedback Hamiltonian operator proportional to the photocurrent I(t).

### Standard Quantum Limit
```
ΔX_θ · ΔX_{θ+π/2} ≥ 1/4   (equality for coherent states)
```

### Feedback Cooling Limit (Resolved Sideband)
```
n_min = (κ / 4ω_m)²
```

### QND Condition
```
[H₀, A] = 0   and   [A(t), A(t')] = 0  ∀t,t'
```

## Core Algorithms

| Algorithm | Type | Complexity |
|-----------|------|------------|
| Euler-Maruyama | SDE integration (strong order 0.5) | O(N·n³) |
| Milstein | SDE integration (strong order 1.0) | O(N·n³) |
| Kalman filter | Linear state estimation | O(n³) |
| Particle filter | Nonlinear state estimation (SMC) | O(N_p·n³) |
| Lyapunov control | Feedback optimization | O(n³) per step |
| Box-Muller | Gaussian random generation | O(1) |
| Voss-McCartney | 1/f noise generation | O(k) per sample |

## Classic Problems

1. **Qubit Stabilization**: Stabilize a qubit to target |0⟩ via Markovian feedback
2. **Quantum Trajectory Simulation**: Simulate SME for a qubit with dephasing
3. **Kalman State Estimation**: Estimate a quantum state from noisy measurements
4. **QND Measurement Verification**: Test commutator condition [H₀, A]=0
5. **Bell State Measurement**: Complete projective measurement in Bell basis
6. **SIC-POVM Construction**: Tetrahedral POVM on Bloch sphere (d=2)
7. **Feedback Cooling**: Compute sideband cooling limit for optomechanics

## Nine-School Course Mapping

| School | Course(s) | Topics Aligned |
|--------|-----------|---------------|
| MIT | 6.845 Quantum Complexity, 6.453 Quantum Info | Measurement theory, POVM, feedback |
| Stanford | PHYSICS 53 QM II, EE 364 Convex Opt | Kalman filter, optimal estimation |
| Berkeley | PHYSICS 221AB QM, CS 294 QC | Quantum channels, Kraus operators |
| CMU | 15-859 Quantum Computation | Quantum trajectories, feedback control |
| Princeton | PHY 526 QM, COS 598D QC | QND measurement, SQL |
| Caltech | Ph 229/219 Quantum Info | SME, quantum filter, particle filter |
| Cambridge | Part II/III QM & QI | Quantum measurement, Bayesian update |
| Oxford | Quantum Info, Adv QM | Coherent feedback, spin squeezing |
| ETH | 402-0800 QM, 227-0216 Sys Ident | Markovian feedback, Kalman filter |

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (7 applications)
- **L8**: Complete (8 advanced topics)
- **L9**: Partial (documented, not implemented)

**Score**: 17/18 (threshold ≥16/18 for COMPLETE)

## Build & Test

```bash
make          # Build static library
make test     # Run all tests (34/34 passing)
make examples # Build all examples
make demo     # Run all examples
make clean    # Clean build artifacts
```

## File Structure

```
mini-quantum-feedback/
├── Makefile
├── README.md                       (this file)
├── include/
│   ├── qfb_core.h                  Core types, matrix/complex algebra
│   ├── qfb_measurement.h           POVM, projective, QND, adaptive
│   ├── qfb_sme.h                   Stochastic master equation
│   ├── qfb_feedback.h              Markovian/Bayesian/coherent/LQG
│   ├── qfb_filter.h                Quantum filter, Kalman, particle
│   └── qfb_noise.h                 PCG, Wiener, colored, 1/f, SQL
├── src/
│   ├── qfb_core.c                  ~760 lines (matrix, DM, Liouville, Lindblad)
│   ├── qfb_measurement.c           ~590 lines (Born, POVM, bases, QND)
│   ├── qfb_sme.c                   ~360 lines (SME integration, trajectories)
│   ├── qfb_feedback.c              ~470 lines (WM, Lyapunov, LQG, cooling)
│   ├── qfb_filter.c                ~350 lines (quantum filter, Kalman, particle)
│   ├── qfb_noise.c                 ~240 lines (PCG, Wiener, Poisson, colored)
│   └── quantum_feedback.lean       Lean 4 formalization (~140 lines)
├── tests/
│   └── test_quantum_feedback.c     34 tests, all passing
├── examples/
│   ├── example_qubit_feedback.c    Qubit stabilization + measurement
│   ├── example_quantum_trajectory.c SME trajectory simulation
│   └── example_kalman_filter.c     Kalman filter for state estimation
└── docs/
    ├── knowledge-graph.md          Nine-layer knowledge entries
    ├── coverage-report.md          Coverage assessment (17/18)
    ├── gap-report.md               Gap analysis & priorities
    ├── course-alignment.md         Nine-school curriculum mapping
    └── course-tree.md              Prerequisite dependencies
```

## Key References

| Reference | Topic |
|-----------|-------|
| Wiseman & Milburn (2010) | Quantum Measurement and Control |
| Jacobs (2014) | Quantum Measurement Theory and its Applications |
| Nielsen & Chuang (2010) | Quantum Computation and Quantum Information |
| Braginsky & Khalili (1992) | Quantum Measurement |
| Belavkin (1992) | Quantum Filtering Theory |
| Bouten, Van Handel, James (2007) | Quantum Feedback Networks |
| Kloeden & Platen (1992) | Numerical Solution of SDEs |
| O'Neill (2014) | PCG Random Number Generation |
