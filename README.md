# Mini Quantum Control

A collection of **from-scratch, zero-dependency C implementations** of university-level quantum control theory. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating quantum dynamics equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-lindblad-master-equation](mini-lindblad-master-equation/) | GKSL master equation, CPTP semigroups, dissipation channels (dephasing, relaxation, thermal), time evolution (RK4, Trotter-Suzuki, matrix exponential), steady-state solvers | MIT 5.74, MIT 8.422 |
| [mini-open-quantum-system](mini-open-quantum-system/) | Decoherence & dissipation, spectral density functions (Ohmic/sub-Ohmic/super-Ohmic), spin-boson model, quantum channels (amplitude damping, phase damping), non-unitary evolution | MIT 5.74, MIT 8.422, Caltech Ph 219 |
| [mini-quantum-error-correction](mini-quantum-error-correction/) | Stabilizer codes (Gottesman formalism), Pauli group & symplectic representation, syndrome measurement & decoding, Shor/Steane/surface codes, fault-tolerant computation, toric codes | MIT 6.841, MIT 18.435J, Caltech Ph 219 |
| [mini-quantum-feedback](mini-quantum-feedback/) | Markovian/Bayesian/coherent feedback control, quantum measurement theory, quantum filtering (stochastic master equation), Bayesian state estimation, Kraus operators & POVMs | MIT 5.74, MIT 6.241J, MIT 6.841 |
| [mini-quantum-gate-synthesis](mini-quantum-gate-synthesis/) | Solovay-Kitaev algorithm, unitary decomposition (Cartan, QR, Cosine-Sine), gate set universality, optimal gate sequences, approximation theory on SU(2ⁿ) | MIT 6.841, MIT 18.435J, Stanford CS358 |
| [mini-quantum-lyapunov-control](mini-quantum-lyapunov-control/) | Lyapunov functions for quantum systems, LaSalle invariance principle, convergence guarantees, control field design (GRAPE, Krotov, CRAB), closed-loop quantum control | MIT 5.74, MIT 6.241J, Caltech CS 154 |
| [mini-quantum-optimal-control](mini-quantum-optimal-control/) | Pontryagin maximum principle, gradient-based pulse engineering (GRAPE), Krotov monotonic method, quantum brachistochrone, time-optimal control, adjoint sensitivity | MIT 5.74, MIT 6.241J, MIT 8.422 |
| [mini-quantum-state-manipulation](mini-quantum-state-manipulation/) | Pure/mixed state preparation, composite pulses (BB1, CORPSE), adiabatic evolution (STIRAP, adiabatic passage), unitary dynamics & quantum channels (CPTP), Bloch sphere control | MIT 8.06, MIT 6.841, MIT 5.74 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes
- **Practical demos** — quantum simulators, pulse optimizers, error-correcting code decoders, feedback controllers, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-lindblad-master-equation
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-quantum-control/
├── mini-lindblad-master-equation/   # GKSL master equation, CPTP evolution, steady-state solvers
├── mini-open-quantum-system/        # Decoherence, dissipation, spectral baths, quantum channels
├── mini-quantum-error-correction/   # Stabilizer codes, syndrome decoding, fault-tolerant QEC
├── mini-quantum-feedback/           # Measurement-based feedback, quantum filtering, Bayesian control
├── mini-quantum-gate-synthesis/     # Solovay-Kitaev, unitary decomposition, gate optimization
├── mini-quantum-lyapunov-control/   # Lyapunov stability, convergence guarantees, control fields
├── mini-quantum-optimal-control/    # GRAPE, Krotov, Pontryagin, time-optimal quantum control
└── mini-quantum-state-manipulation/ # Composite pulses, adiabatic passage, state preparation
```

## License

MIT
