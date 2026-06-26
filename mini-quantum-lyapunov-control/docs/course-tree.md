# Course Tree -- mini-quantum-lyapunov-control

## Prerequisites
- Linear algebra (complex vector spaces, eigenvalues)
- Quantum mechanics (Schrodinger equation, Dirac notation)
- Control theory (Lyapunov stability, feedback)
- Numerical methods (ODE integration, optimization)

## Dependency Graph
```
Quantum Mechanics
  |
  +--> Schrodinger Equation
  |       |
  |       +--> Hamiltonian Dynamics
  |               |
  |               +--> Bilinear Control Model
  |                       |
  Control Theory          |
  |                       |
  +--> Lyapunov Stability |
  |       |               |
  |       +--> Lyapunov Quantum Control
  |               |
  |               +--> Continuous Feedback
  |               +--> LaSalle Invariance
  |               +--> Convergence Analysis
  |
  Optimization
  |
  +--> GRAPE / Krotov / CRAB
          |
          +--> Optimal Control
```

## Cross-module dependencies
- mini-quantum-state-manipulation: State representation
- mini-lindblad-master-equation: Open system dynamics
- mini-quantum-optimal-control: GRAPE/Krotov methods
