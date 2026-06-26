# Course Tree — Open Quantum Systems

## Prerequisites Dependency Tree

```
mini-open-quantum-system
│
├── Prerequisites (external)
│   ├── Complex linear algebra (matrix ops, eigendecomposition)
│   ├── Basic quantum mechanics (state vectors, operators)
│   ├── Probability theory (stochastic processes)
│   └── Numerical methods (ODE solvers, Monte Carlo)
│
├── Internal Dependencies
│   │
│   ├── oqs_core.h/c (no internal deps)
│   │   ├── Density matrix algebra
│   │   ├── Operator algebra
│   │   ├── Liouvillian superoperator
│   │   └── Jacobi eigendecomposition
│   │
│   ├── oqs_quantum_channel.h/c
│   │   ├── requires: oqs_core
│   │   ├── Kraus representations
│   │   ├── Choi-Jamiolkowski isomorphism
│   │   └── Stinespring dilation
│   │
│   ├── oqs_master_equation.h/c
│   │   ├── requires: oqs_core
│   │   ├── Lindblad integration (RK4)
│   │   ├── Steady-state solver
│   │   └── Redfield tensor
│   │
│   ├── oqs_decoherence.h/c
│   │   ├── requires: oqs_core, oqs_quantum_channel
│   │   ├── T1/T2 channel construction
│   │   ├── DFS detection
│   │   └── Pointer states
│   │
│   ├── oqs_trajectories.h/c
│   │   ├── requires: oqs_core
│   │   ├── MCWF method
│   │   └── Diffusive unraveling
│   │
│   ├── oqs_spin_boson.h/c
│   │   ├── requires: oqs_core
│   │   ├── Spectral densities
│   │   ├── Caldeira-Leggett model
│   │   └── Polaron transform
│   │
│   └── open_quantum.lean
│       ├── requires: (none — standalone Lean 4)
│       └── Formalizes: all core structures and theorems
│
├── Tests
│   └── test_open_quantum.c (covers all modules)
│
├── Examples
│   ├── example_amplitude_damping.c (uses: channel, core)
│   ├── example_phase_damping.c (uses: channel, decoherence, core)
│   └── example_quantum_jumps.c (uses: trajectories, core)
│
├── Benchmarks
│   └── bench_me.c (uses: core, me, channel)
│
└── Demos
    └── demo_dephasing.c (uses: channel, decoherence, core)
```

## Learning Path

1. **L1 Definitions** → Read `include/oqs_core.h` types
2. **L2 Concepts** → Understand CPTP, Markovian vs non-Markovian
3. **L3 Structures** → Study matrix ops in `src/oqs_core.c`
4. **L4 Theorems** → Read GKLS proof sketch, Choi's theorem
5. **L5 Algorithms** → Implement RK4, MCWF, DD filter
6. **L6 Problems** → Run examples: amplitude damping, phase damping, quantum jumps
7. **L7 Applications** → Noise analysis with spectral densities
8. **L8 Advanced** → Polaron transform, non-Markovian Redfield
9. **L9 Frontiers** → Explore HEOM, quantum thermodynamics

