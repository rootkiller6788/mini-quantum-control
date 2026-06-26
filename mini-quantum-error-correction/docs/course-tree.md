# Course Tree — Quantum Error Correction Dependency Graph

## Prerequisites (Dependencies of this Module)

```
Linear Algebra (Hilbert spaces, ℂⁿ, tensor products)
  └── mini-quantum-state-manipulation (QSM)
        └── Quantum state vector, density matrix, operators

Group Theory (Pauli group, abelian groups, normal subgroups)
  └── mini-quantum-gate-synthesis
        └── Clifford group, gate decompositions

Classical Coding Theory (Hamming codes, linear codes, GF(2))
  └── mini-theory-of-computation/0.mini-complexity-foundations
        └── GF(2) matrices, rank, syndrome decoding

Quantum Mechanics
  └── mini-open-quantum-system
        └── Decoherence channels, Kraus operators, Lindblad equation
```

## Internal Module Structure (Learning Path)

```
L1: Definitions (qec_core.h)
  ├── Pauli operators I, X, Y, Z
  ├── Pauli strings on n qubits
  ├── Qubit state, state vector, density matrix
  ├── Error types and channels
  └── Code parameters [[n,k,d]]
      │
      └── L2: Core Concepts (qec_stabilizer.h)
            ├── Stabilizer group S
            ├── Symplectic representation GF(2)^{2n}
            ├── Normalizer N(S)
            ├── CSS codes (from classical codes)
            └── Clifford group operations
                │
                └── L3: Mathematical Structures (qec_stabilizer.c)
                      ├── Symplectic vector space
                      ├── Check matrix construction
                      ├── Tableau (Aaronson-Gottesman)
                      └── Normalizer computation
                          │
                          └── L4: Fundamental Theorems
                                ├── Knill-Laflamme conditions
                                ├── Quantum Hamming bound
                                ├── Quantum Singleton bound
                                ├── Eastin-Knill theorem
                                └── Threshold theorem
                                    │
                                    └── L5: Algorithms (qec_syndrome.c)
                                          ├── Syndrome extraction
                                          ├── Lookup table decoder
                                          ├── BP (Belief Propagation) decoder
                                          ├── MWPM (Matching) decoder
                                          ├── Union-Find decoder
                                          └── ML decoder
                                              │
                                              └── L6: Canonical Codes (qec_codes.c)
                                                    ├── 3-qubit repetition code
                                                    ├── 3-qubit phase flip code
                                                    ├── Shor [[9,1,3]]
                                                    ├── Steane [[7,1,3]]
                                                    ├── Five-qubit [[5,1,3]]
                                                    ├── Surface code [[d²,1,d]]
                                                    └── Bacon-Shor [[9,1,3]]
                                                        │
                                                        └── L7: Applications (qec_fault_tolerant.c)
                                                              ├── FT Hadamard, CNOT
                                                              ├── FT syndrome measurement
                                                              ├── FT state preparation
                                                              └── FT circuit construction
                                                                  │
                                                                  └── L8: Advanced Topics
                                                                        ├── Surface code (topological)
                                                                        ├── Magic state distillation
                                                                        ├── Concatenated codes
                                                                        └── Threshold analysis
                                                                            │
                                                                            └── L9: Frontiers
                                                                                  ├── Quantum LDPC codes
                                                                                  ├── Good LDPC codes
                                                                                  ├── Holographic codes
                                                                                  └── Bosonic/GKP codes
```

## Postrequisites (Modules that Depend on This)

```
mini-quantum-error-correction (THIS)
  └── mini-quantum-feedback (measurement-based QEC)
  └── mini-quantum-optimal-control (FT gate optimization)
  └── mini-quantum-gate-synthesis (fault-tolerant gate sets)
  └── Quantum computer architecture (hardware QEC layers)
```

## Key Cross-References

| Concept | This Module | Related Module |
|---------|------------|----------------|
| Pauli operators | `QECPauli` | QSM core (spin operators) |
| State vector | `QECStateVector` | QSM core (quantum state) |
| Density matrix | `QECDensityMatrix` | QSM core, Lindblad |
| Error channels | `QECErrorChannel` | Lindblad master equation |
| Clifford gates | `QECCliffordOp` | Gate synthesis |
| Stabilizer group | `QECStabilizerGroup` | This module only |
| Surface code | `QECSurfaceCode` | This module only |
