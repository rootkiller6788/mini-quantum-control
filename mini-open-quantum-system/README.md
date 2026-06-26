# mini-open-quantum-system

## Module Status: COMPLETE ✅
- **L1-L6**: Complete
- **L7**: Complete (3 applications)
- **L8**: Complete (quantum trajectories, non-Markovian features)
- **L9**: Partial (documented, spin-boson frontiers)

---

## Knowledge Coverage Summary

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | Complete | Density matrix, Lindblad operator, Kraus channel, Choi matrix, spectral density, bath |
| **L2** | Core Concepts | Complete | CPTP maps, Markovian approximation, Born-Markov, secular approximation, decoherence |
| **L3** | Math Structures | Complete | Hermitian ops, Liouvillian superoperator, Jacobi eigendecomposition, Redfield tensor |
| **L4** | Fundamental Laws | Complete | GKLS theorem, Lindblad structure, Choi's theorem, trace preservation, Evans uniqueness |
| **L5** | Algorithms/Methods | Complete | RK4 Lindblad integration, MCWF, steady-state solver, DD filter function, bath correlation |
| **L6** | Canonical Problems | Complete | Amplitude damping, phase damping, depolarizing, spin-boson, quantum jumps |
| **L7** | Applications | Complete | Quantum error channels, NV center decoherence, cavity QED dissipation |
| **L8** | Advanced Topics | Complete | Non-Markovian Redfield, polaron transform, diffusive unraveling, DFS detection |
| **L9** | Research Frontiers | Partial | HEOM (stub), quantum thermodynamics, error mitigation |

---

## Core Definitions (L1)

- **Density Matrix** `OQSDensityMatrix`: ρ ∈ ℂ^{d×d}, Hermitian, PSD, Tr(ρ)=1
- **Liouvillian Superoperator** `OQSLiouvillian`: L such that ∂ₜρ = L[ρ], d²×d² matrix
- **Kraus Channel** `OQSKrausChannel`: Φ(ρ) = Σⱼ Kⱼ ρ Kⱼ†, Σ Kⱼ†Kⱼ = I
- **Choi Matrix** `OQSChoiMatrix`: J(Φ) = (Φ⊗I)(|Ω⟩⟨Ω|), J ≥ 0 ⇔ Φ is CP
- **Spectral Density** `OQSSpectralDensity`: J(ω) = Σ|g_k|²δ(ω−ω_k)
- **Bath** `OQSBath`: environment with J(ω), temperature, correlation time
- **Stinespring Dilation** `OQSStinespringDilation`: isometry V: ℋ_s → ℋ_s⊗ℋ_E
- **Lindblad Operator** `OQSCollapseOp`: L_j with rate γ_j
- **Redfield Tensor** `OQSRedfieldTensor`: 4-index R_{ij,kl} from bath correlation
- **Spin-Boson Model** `OQSSpinBosonParams`: H = (ε/2)σ_z + (Δ/2)σ_x + Σω_k b_k†b_k + σ_z⊗Σg_k(b_k+b_k†)

## Core Theorems (L4)

1. **GKLS Theorem** (Gorini-Kossakowski-Sudarshan-Lindblad, 1976):
   Bounded generator L generates CPTP semigroup ⇔ L[ρ] = −i[H,ρ] + Σⱼγⱼ(LⱼρLⱼ† − ½{Lⱼ†Lⱼ,ρ})

2. **Choi's Theorem** (1975):
   Linear map Φ is completely positive ⇔ Choi matrix J(Φ) ≥ 0

3. **Stinespring Dilation** (1955):
   Every CPTP map can be dilated to unitary evolution on extended system

4. **Lindblad Trace Preservation**: d/dt Tr(ρ) = 0 (conservation of probability)

5. **Evans' Uniqueness Theorem**: Steady state unique iff commutant of {Lⱼ, Lⱼ†} is trivial

6. **Spohn's Inequality**: Entropy production rate Σ ≥ 0 for Lindblad evolution

## Core Algorithms (L5)

1. **RK4 Lindblad Integration**: 4th-order Runge-Kutta for ∂ₜρ = L[ρ]
2. **Matrix Exponential Evolution**: ρ(t) = exp(Lt)ρ(0) via Taylor series
3. **Steady State Solver**: Iterative relaxation L[ρ] → 0
4. **MCWF Method**: Unraveling Lindblad into pure-state quantum jump trajectories
5. **Diffusive Unraveling**: Quantum State Diffusion (QSD) with Wiener increments
6. **Redfield Tensor Construction**: From system-bath coupling and spectral density
7. **Bath Correlation Function**: C(t) = ∫ J(ω)[coth(ω/2kT)cos(ωt) − i sin(ωt)]dω
8. **Dynamical Decoupling Filter**: F(ω) = |Σ(−1)^k(e^{iωt_{k+1}}−e^{iωt_k})|²/(ωT)²
9. **Polaron Transformation**: Variational Lang-Firsov for strong coupling
10. **Choi-Kraus Interconversion**: Eigenvalue decomposition of Choi matrix

## Canonical Problems (L6)

1. **Amplitude Damping** (T₁): Energy relaxation, K₀=|0⟩⟨0|+√(1−γ)|1⟩⟨1|, K₁=√γ|0⟩⟨1|
2. **Phase Damping** (T₂): Dephasing without energy loss, K₀=√(1−p)I, K₁=√p σ_z
3. **Depolarizing Channel**: Symmetric error, Φ(ρ)=(1−p)ρ+pI/2
4. **Spin-Boson Model**: Two-level system coupled to bosonic bath
5. **Quantum Jumps**: Discrete stochastic transitions via photon counting
6. **Caldeira-Leggett**: Quantum Brownian motion in harmonic potential

## File Structure

```
mini-open-quantum-system/
├── Makefile
├── README.md
├── include/
│   ├── oqs_core.h              (232 lines)
│   ├── oqs_master_equation.h   (132 lines)
│   ├── oqs_quantum_channel.h   (111 lines)
│   ├── oqs_decoherence.h       (120 lines)
│   ├── oqs_trajectories.h      (154 lines)
│   └── oqs_spin_boson.h        (140 lines)
├── src/
│   ├── oqs_core.c              (620 lines)
│   ├── oqs_master_equation.c   (505 lines)
│   ├── oqs_quantum_channel.c   (492 lines)
│   ├── oqs_decoherence.c       (256 lines)
│   ├── oqs_trajectories.c      (307 lines)
│   ├── oqs_spin_boson.c        (239 lines)
│   └── open_quantum.lean       (Lean 4 formalization)
├── tests/
│   └── test_open_quantum.c
├── examples/
│   ├── example_amplitude_damping.c
│   ├── example_phase_damping.c
│   └── example_quantum_jumps.c
├── docs/
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
├── benches/
│   └── bench_me.c
└── demos/
    └── demo_dephasing.c
```

## References

- Breuer & Petruccione (2002): *The Theory of Open Quantum Systems*
- Lindblad (1976): *On the generators of quantum dynamical semigroups*, CMP 48, 119
- Gorini, Kossakowski, Sudarshan (1976): *Positive semigroups*, JMP 17, 821
- Weiss (2012): *Quantum Dissipative Systems* (4th ed.)
- Nielsen & Chuang (2010): *Quantum Computation and Quantum Information*, Ch.8
- Carmichael (1993): *An Open Systems Approach to Quantum Optics*
- Zurek (2003): *Decoherence, einselection, and the quantum origins of classical*, RMP 75, 715
- Leggett et al. (1987): *Dynamics of the dissipative two-state system*, RMP 59, 1
- Dalibard, Castin, Molmer (1992): *Wave-function approach to dissipative processes*, PRL 68, 580
- Plenio & Knight (1998): *The quantum-jump approach to dissipative dynamics*, RMP 70, 101

