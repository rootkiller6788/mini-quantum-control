# Course Alignment — Quantum Error Correction

## Nine-School Curriculum Mapping

### MIT
- **Course**: 6.453 Quantum Optical Communication / 6.845 Quantum Complexity Theory
- **Alignment**: Stabilizer codes, fault-tolerant quantum computation, threshold theorem
- **Coverage**: All core topics including surface codes and magic state distillation

### Stanford
- **Course**: CS269Q Quantum Computer Systems / PHYSICS 364 Advanced Quantum
- **Alignment**: QEC codes, decoding algorithms, hardware-specific error models
- **Coverage**: Lookup table decoders, BP decoder, surface code

### Berkeley
- **Course**: CS294/PHYSICS 229 Quantum Error Correction
- **Alignment**: Stabilizer formalism, topological codes, decoders
- **Coverage**: Full stabilizer formalism, surface code, Union-Find decoder

### CMU
- **Course**: 15-459 Undergraduate Quantum Computing / 15-859 Quantum Computation
- **Alignment**: Shor code, Steane code, fault tolerance basics
- **Coverage**: All canonical codes (Shor, Steane, 5-qubit) with encode/decode

### Princeton
- **Course**: COS 551 Advanced Topics in Quantum Computing
- **Alignment**: Concatenated codes, threshold theorem, magic state distillation
- **Coverage**: Concatenated codes, threshold analysis, 15-to-1 distillation

### Caltech
- **Course**: Ph 219/CS 219 Quantum Computation
- **Alignment**: Stabilizer codes, Gottesman-Knill theorem
- **Coverage**: Full tableau simulation, Clifford group operations

### Cambridge
- **Course**: Part III Quantum Information Theory
- **Alignment**: Quantum error correction theory, bounds
- **Coverage**: Hamming, Singleton, GV bounds; Knill-Laflamme conditions

### Oxford
- **Course**: Quantum Error Correction and Fault Tolerance
- **Alignment**: Topological codes, surface codes, decoding
- **Coverage**: Surface code with MWPM and Union-Find decoders

### ETH
- **Course**: 402-0822-13L Quantum Information Theory
- **Alignment**: Stabilizer formalism, CSS codes, fault tolerance
- **Coverage**: Full CSS construction, FT gates, Eastin-Knill theorem

## Textbook References

| Textbook | Chapters | Coverage in This Module |
|----------|----------|------------------------|
| Nielsen & Chuang (2010) | Ch. 10: Quantum Error Correction | All codes, bounds, FT gates |
| Gottesman (1997) | Stabilizer Codes and QEC | Stabilizer formalism, tableau |
| Kitaev (2003) | Fault-tolerant QC by Anyons | Surface code, topological QEC |
| Fowler et al. (2012) | Surface Codes (Rev. Mod. Phys.) | Surface code, thresholds, decoders |
| Bravyi & Kitaev (2005) | Universal QC with Magic States | Magic state distillation |

## Prerequisites Coverage

This module assumes:
- ✅ Linear algebra (Hilbert spaces, tensor products) → `qec_core.h` types
- ✅ Basic quantum mechanics (qubits, entanglement) → `qec_core.h` states
- ✅ Classical error correction (Hamming codes) → `qec_codes.c` Steane/Shor
- ⚠️ Group theory (Pauli group) — partially self-contained in definitions
