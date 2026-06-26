# Course Tree -- Lindblad Master Equation

## Prerequisites
```
Quantum Mechanics (pure states, Schrodinger equation)
    |
Density Matrix Formalism (mixed states, Born rule)
    |
    +---> Liouville-von Neumann Equation
    |
    +---> Quantum Channels (Kraus, Choi, Stinespring)
    |
    +---> Born-Markov Approximation
             |
             +---> Lindblad (GKSL) Master Equation  <-- THIS MODULE
                      |
                      +---> Steady State Analysis
                      |       |
                      |       +---> Spohn Theorem
                      |       +---> Detailed Balance
                      |
                      +---> Numerical Integration
                      |       |
                      |       +---> RK4, expm, Trotter
                      |
                      +---> Quantum Error Correction
                      |       |
                      |       +---> Pauli Channel Models
                      |
                      +---> Non-Markovian Extensions
                              |
                              +---> TCL, NZ, HEOM
```

## Downstream Dependencies
- Quantum optimal control (mini-quantum-optimal-control)
- Quantum error correction (mini-quantum-error-correction)
- Quantum feedback (mini-quantum-feedback)
- Quantum Lyapunov control (mini-quantum-lyapunov-control)
