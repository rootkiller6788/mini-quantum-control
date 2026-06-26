# Gap Report — mini-quantum-error-correction

## Missing Items by Level

### L1-L6: No gaps (Complete)

All core definitions, concepts, structures, theorems, algorithms, and
canonical problems are fully implemented in C and formalized in Lean.

### L7 (Applications): Complete

All 7 applications implemented:
- FT Hadamard, CNOT
- Shor/Steane FT syndrome measurement
- FT state preparation
- Quantum memory protection (demo)
- FT circuit construction

### L8 (Advanced Topics): Complete

All 6 advanced topics implemented:
- Surface code (topological)
- Magic state distillation
- Concatenated codes
- Threshold theorem analysis
- Union-Find decoder
- Bacon-Shor subsystem code

### L9 (Research Frontiers): Partial

| Gap | Priority | Notes |
|-----|----------|-------|
| Holographic/tensor-network codes | Low | Documented only. Implementation requires tensor network library |
| Bosonic/GKP codes | Low | Documented only. Continuous-variable systems need different framework |
| Quantum Tanner codes | Medium | Panteleev-Kalachev (2022) breakthrough. Requires expander graph library |
| Flag fault-tolerant protocols | Medium | Chamberland-Beverland (2018). Enhancement of existing framework |

## Implementation Priority

1. **Quantum LDPC code decoder** — BP-OSD (Belief Propagation + Ordered Statistics Decoding) for near-term relevance
2. **Flag fault-tolerant protocols** — Better error suppression for small codes
3. **Tensor network decoder** — For holographic codes and tensor network states

## No Critical Gaps

The module is suitable for teaching and research in quantum error correction
at the graduate level. All foundational material (L1-L6) is complete.
