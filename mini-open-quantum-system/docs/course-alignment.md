# Course Alignment — Open Quantum Systems

## Nine-School Curriculum Mapping

### MIT
- **6.453 Quantum Optical Communication** → Lindblad ME, quantum channels, MCWF
- **6.845 Quantum Complexity Theory** → CPTP maps, channel capacity
- Coverage: Lindblad solvers, Kraus algebra, Choi matrix

### Stanford
- **CS269Q Quantum Computer Systems** → Decoherence, T1/T2, DD
- **AP387 Quantum Optics** → Master equations, cavity QED
- Coverage: Decoherence channels, DD sequences, noise spectra

### Berkeley
- **Physics 221AB Quantum Mechanics** → Open systems, density matrices
- **CS294 Quantum Computing** → Error channels, fault tolerance
- Coverage: Kraus decomposition, Pauli channel, erasure channel

### CMU
- **33-765 Quantum Mechanics II** → Spin-boson, Caldeira-Leggett
- Coverage: Spectral densities, polaron transform, bath correlations

### Princeton
- **PHY 568 Quantum Many-Body Physics** → Non-Markovian dynamics
- Coverage: Redfield tensor, Nakajima-Zwanzig, TCL approach

### Caltech
- **Ph 229 Advanced Quantum Mechanics** → Decoherence theory
- Coverage: Pointer states, einselection, DFS detection

### Cambridge
- **Part III Quantum Condensed Matter** → Spin-boson, Kondo
- Coverage: Ohmic/sub-Ohmic baths, localization transition

### Oxford
- **Quantum Information Theory** → Channel capacities, diamond norm
- Coverage: Choi-Jamiolkowski, channel classification, Stinespring

### ETH
- **263-4650 Advanced Quantum Theory** → Open quantum systems
- Coverage: Complete GKLS framework, Redfield, HEOM framework

## Textbook Alignment

| Textbook | Chapters Covered | Our Implementation |
|----------|-----------------|-------------------|
| Breuer & Petruccione (2002) | Ch.3 (Markov processes), Ch.4 (Monitoring), Ch.9 (Spin-Boson) | Lindblad RK4, MCWF, spectral densities |
| Nielsen & Chuang (2010) | Ch.8 (Quantum noise and operations) | Kraus channels, Choi, Stinespring |
| Weiss (2012) | Ch.1-8 (Dissipative quantum systems) | Spin-boson, Caldeira-Leggett, polaron |
| Wiseman & Milburn (2010) | Ch.6 (Quantum trajectories) | MCWF, diffusive unraveling |
| Carmichael (1993) | Ch.4-7 (Quantum jumps) | Jump probabilities, waiting times |
| Nitzan (2006) | Ch.10-11 (Condensed-phase dynamics) | Redfield, spectral densities |

