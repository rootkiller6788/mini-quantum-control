# Course Tree — Quantum State Manipulation

## Prerequisite Dependencies

```
mini-quantum-state-manipulation
├── Linear Algebra (complex matrices, eigendecomposition)
│   └── From: mini-linear-system-theory
├── Quantum Mechanics Fundamentals
│   ├── Schrödinger equation → mini-lindblad-master-equation
│   ├── Density matrix formalism → mini-open-quantum-system
│   └── Measurement theory
├── Classical Control Theory
│   ├── Optimal control (LQR → GRAPE) → mini-optimal-control
│   ├── Lyapunov stability → mini-stability-theory
│   └── Feedback control → mini-quantum-feedback
├── Numerical Methods
│   ├── Matrix exponentials
│   ├── Eigendecomposition (Jacobi)
│   └── Gradient-based optimization
└── Information Theory
    └── von Neumann entropy, fidelity measures
```

## Knowledge Dependency Tree

```
L1: Definitions
├── Hilbert space, quantum state, density matrix
└── Prerequisites: Linear algebra, complex numbers

L2: Core Concepts
├── State transfer, controllability, adiabaticity
└── Prerequisites: L1

L3: Mathematical Structures
├── Lie algebras, unitary group, Bloch sphere
└── Prerequisites: L1, group theory

L4: Fundamental Theorems
├── Schrödinger, Liouville-von Neumann, Lindblad
├── No-cloning, uncertainty, quantum speed limit
└── Prerequisites: L1-L3

L5: Algorithms
├── GRAPE, Krotov, CRAB, Lyapunov, STIRAP
└── Prerequisites: L4 + numerical methods

L6: Canonical Problems
├── Qubit transfer, STIRAP, Bell/GHZ/W states
└── Prerequisites: L5

L7: Applications
├── Quantum memory, sensing, error mitigation
└── Prerequisites: L6

L8: Advanced Topics
├── Robust control, counterdiabatic driving
└── Prerequisites: L7

L9: Research Frontiers
├── ML control, topological manipulation
└── Prerequisites: L8
```

## Cross-Module Dependencies

| Depends On | Type | For |
|-----------|------|-----|
| mini-linear-system-theory | Hard | Matrix operations, eigenvalues |
| mini-stability-theory | Soft | Lyapunov control method |
| mini-optimal-control | Soft | GRAPE as optimal control |
| mini-quantum-feedback | Soft | Closed-loop quantum control |
| mini-lindblad-master-equation | Soft | Open quantum system dynamics |
| mini-quantum-gate-synthesis | Soft | Composite pulse decomposition |
| mini-quantum-error-correction | Soft | Error mitigation via DD |
