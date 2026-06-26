# mini-quantum-error-correction

Quantum Error Correction (QEC) — protecting quantum information from decoherence and operational errors.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all definitions, concepts, structures, theorems, algorithms, canonical codes)
- **L7**: Complete (7 applications: FT gates, syndrome measurement, state prep, quantum memory)
- **L8**: Complete (6 advanced topics: surface code, magic state distillation, concatenated codes, threshold)
- **L9**: Partial (2 formalized, 2 documented)

**Score: 17/18** | **include/ + src/ lines: 5400** | **Tests: 30+ asserts**

---

## Nine-Layer Knowledge Coverage

| Level | Name | Status | Key Artifacts |
|-------|------|--------|--------------|
| **L1** | Definitions | Complete | `QECPauli`, `QECPauliString`, `QECStateVector`, `QECDensityMatrix`, `QECSyndrome`, `QECCodeParams` |
| **L2** | Core Concepts | Complete | Stabilizer group, Pauli commutation, symplectic representation, Clifford group, CSS, code distance |
| **L3** | Math Structures | Complete | Pauli group P_n, symplectic GF(2)^{2n}, check matrix, tableau (2n×2n+1), surface code lattice |
| **L4** | Fundamental Laws | Complete | Knill-Laflamme conditions, Hamming/Singleton/GV bounds, Eastin-Knill theorem, Threshold theorem |
| **L5** | Algorithms | Complete | Syndrome extraction, lookup decoder, BP decoder, MWPM, Union-Find, ML decoder, tableau simulation |
| **L6** | Canonical Problems | Complete | Repetition code, Shor [[9,1,3]], Steane [[7,1,3]], 5-qubit [[5,1,3]], Surface code, Bacon-Shor |
| **L7** | Applications | Complete | FT gates (H, CNOT), Shor/Steane FT syndrome, FT state prep, quantum memory, FT circuits |
| **L8** | Advanced Topics | Complete | Surface codes, magic state distillation, concatenated codes, threshold analysis, Union-Find decoder |
| **L9** | Research Frontiers | Partial | Quantum LDPC codes (Lean), good LDPC existence, holographic/GKP codes (docs) |

---

## Core Definitions (L1)

- **Pauli operators**: I, X, Y, Z — the error basis for QEC
- **Pauli string**: P = p₁ ⊗ p₂ ⊗ ... ⊗ p_n, the fundamental error model
- **[[n,k,d]] code**: n physical qubits, k logical qubits, distance d
- **Stabilizer group S**: abelian subgroup of P_n, -I ∉ S
- **Syndrome**: s ∈ {0,1}^{n-k}, measurement outcomes of stabilizer generators
- **Recovery operator**: Pauli correction inferred from syndrome

## Core Theorems (L4)

1. **Knill-Laflamme**: Π E_a† E_b Π = C_{ab} Π ⇔ errors {E_a} correctable
2. **Quantum Hamming bound**: Σ_{j=0}^t 3^j C(n,j) ≤ 2^{n-k}
3. **Quantum Singleton bound**: n - k ≥ 2(d - 1)
4. **Eastin-Knill**: No QEC code has universal transversal gate set
5. **Gottesman-Knill**: Clifford circuits simulable in O(n²)
6. **Threshold theorem**: ∃ p_th > 0 for fault tolerance
7. **CSS theorem**: C2⊥ ⊆ C1 ⇒ ∃ [[n, k1+k2-n, min(d1,d2)]] code

## Core Algorithms (L5)

- **Syndrome extraction**: ⟨ψ|S_i|ψ⟩ eigenvalue measurement
- **Lookup table decoder**: O(1) recovery from precomputed table
- **Belief propagation**: Iterative LLR message-passing on Tanner graph
- **MWPM decoder**: Minimum weight perfect matching (greedy 2-approximation)
- **Union-Find decoder**: O(n α(n)) for surface codes
- **ML decoder**: Exhaustive enumeration for small codes

## Canonical Codes (L6)

| Code | Parameters | Error Correction | Encoding |
|------|-----------|-----------------|----------|
| 3-qubit repetition | [[3,1,1]] | Single X | ∣α∣000⟩ + β∣111⟩ |
| 3-qubit phase flip | [[3,1,1]] | Single Z | α∣+++⟩ + β∣---⟩ |
| Shor code | [[9,1,3]] | Any single error | Concatenation of repetition + phase flip |
| Steane code | [[7,1,3]] | Any single error | CSS from [7,4,3] Hamming code |
| Five-qubit code | [[5,1,3]] | Any single error | Smallest possible QEC code |
| Surface code | [[d²,1,d]] | t = ⌊(d-1)/2⌋ | Topological, high threshold |

## Key References

- Shor, PRA 52, R2493 (1995) — First QEC code
- Steane, PRL 77, 793 (1996) — 7-qubit CSS code
- Gottesman, PhD Thesis (1997) — Stabilizer formalism
- Kitaev, Ann. Phys. 303, 2 (2003) — Surface codes
- Fowler et al., PRA 86, 032324 (2012) — Surface code practical review
- Bravyi & Kitaev, PRA 71, 022316 (2005) — Magic state distillation
- Eastin & Knill, PRL 102, 110502 (2009) — Transversal gate limits
- Nielsen & Chuang (2010) — Chapter 10

## Building and Testing

```bash
# Build the library
make

# Run all tests
make test

# Build examples
make examples

# Run demo
make demo

# Run benchmarks
make bench

# Clean
make clean
```

## Directory Structure

```
mini-quantum-error-correction/
├── Makefile                    # Build system
├── README.md                   # This file
├── include/
│   ├── qec_core.h              # Core types, Pauli, state, error channels
│   ├── qec_stabilizer.h        # Stabilizer formalism, tableau
│   ├── qec_codes.h             # Concrete QEC codes
│   ├── qec_syndrome.h          # Syndrome extraction, decoders
│   └── qec_fault_tolerant.h    # FT gates, magic state, concatenation
├── src/
│   ├── qec_core.c              # Core implementations (640 lines)
│   ├── qec_stabilizer.c        # Stabilizer/tableau ops (871 lines)
│   ├── qec_codes.c             # All 6 codes + bounds (1275 lines)
│   ├── qec_syndrome.c          # 5 decoder implementations (792 lines)
│   ├── qec_fault_tolerant.c    # FT ops, magic state (690 lines)
│   └── qec_theorems.lean       # Lean 4 formalization
├── tests/
│   └── test_qec.c              # 30+ assert-based tests
├── examples/
│   ├── example_repetition_code.c
│   ├── example_steane_code.c
│   └── example_five_qubit_code.c
├── demos/
│   └── demo_error_correction.c
├── benches/
│   └── bench_qec.c
└── docs/
    ├── knowledge-graph.md      # Full L1-L9 coverage map
    ├── coverage-report.md      # Level-by-level assessment
    ├── gap-report.md           # Missing items and priorities
    ├── course-alignment.md     # 9-school curriculum mapping
    └── course-tree.md          # Dependency graph
```

## Nine-School Curriculum Mapping

| School | Key Course | Alignment |
|--------|-----------|-----------|
| MIT | 6.453/6.845 Quantum Info | Stabilizer codes, threshold |
| Stanford | CS269Q Quantum Systems | Decoders, hardware models |
| Berkeley | CS294 QEC | Stabilizer, topological codes |
| CMU | 15-859 Quantum Computation | Shor/Steane codes, FT basics |
| Princeton | COS 551 Advanced Quantum | Concatenated, magic state |
| Caltech | Ph 219 Quantum Computation | Stabilizer, Gottesman-Knill |
| Cambridge | Part III Quantum Info | Bounds, KL conditions |
| Oxford | QEC & Fault Tolerance | Surface codes, decoders |
| ETH | 402-0822 Quantum Info | CSS, FT, Eastin-Knill |
