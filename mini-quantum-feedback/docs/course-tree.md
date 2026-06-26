# Course Tree - mini-quantum-feedback

## Prerequisites
```
Quantum Mechanics (basic)
  +-- Linear Algebra (complex matrices)
  +-- Probability Theory (stochastic processes)
  +-- Classical Control Theory (feedback, stability)
  +-- Quantum Information (states, measurements)
       +-- Quantum Measurement Theory (POVM)
            +-- mini-quantum-feedback (this module)
                 +-- Quantum Error Correction
                 +-- Quantum Optimal Control
                 +-- Quantum Metrology
```

## Internal Dependencies
```
qfb_core.h (no internal deps)
  +-- qfb_noise.h
  +-- qfb_measurement.h
       +-- qfb_sme.h
       +-- qfb_feedback.h
            +-- qfb_filter.h
```

## Learning Path
1. L1: Quantum states, density matrices, measurement operators
2. L2: Measurement back-action, conditional evolution, feedback types
3. L3: SDE formalism, Ito calculus, matrix operations
4. L4: SME, Wiseman-Milburn equation, QND condition
5. L5: Integration schemes, filtering algorithms
6. L6: Canonical problems (qubit stabilization, trajectory)
7. L7: Applications (computing, metrology, error correction)
8. L8: Advanced (particle filter, adaptive, Lyapunov)
9. L9: Research (ML feedback, topological protection)
