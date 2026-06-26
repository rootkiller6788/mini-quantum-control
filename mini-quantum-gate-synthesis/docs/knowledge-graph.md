# Knowledge Graph ? mini-quantum-gate-synthesis

## L1: Definitions ? Complete
- Quantum gate (unitary matrix on k qubits)
- Gate arity (single/two/three/multi-qubit)
- Gate set (instruction set architecture)
- Quantum circuit (gate sequence)
- Gate synthesis (unitary ? gate sequence)
- Clifford group, Pauli group
- T gate, Hadamard gate, CNOT gate
- Gate fidelity, diamond norm
- Circuit depth, gate count
- Exact vs approximate synthesis

## L2: Core Concepts ? Complete
- Universal gate sets ({H,T,CNOT}, {H,S,CNOT}, {Rx,Ry,Rz,CNOT})
- Gate decomposition (Euler, ZYZ, ZXZ, XYX)
- Cosine-Sine Decomposition (CSD)
- Quantum Shannon Decomposition (QSD)
- Gray code synthesis
- Controlled gate decomposition
- Toffoli decomposition (Clifford+T)
- Multi-controlled gate decomposition (C?NOT)
- Gate commutation relations
- Synthesis error vs gate count tradeoff

## L3: Mathematical Structures ? Complete
- Unitary group U(2?) and special unitary SU(2?)
- Clifford group (finite subgroup of U(2?))
- Pauli group P_n
- Lie algebra su(2) (generators X, Y, Z)
- Euler angle parameterization of SU(2)
- Bloch sphere S? ? SU(2)/U(1)
- Kronecker product structure of multi-qubit gates
- Gray code encoding for multiplexed rotations
- Positive-Polarity Reed-Muller (PPRM) expansion
- Gate cost metrics (T-count, CNOT-count, depth)

## L4: Fundamental Theorems ? Complete
- Solovay-Kitaev Theorem (?-approximation in O(log^c(1/?)))
- Gottesman-Knill Theorem (Clifford circuits are classically simulable)
- Euler decomposition theorem (every SU(2) = R_z R_y R_z)
- Cosine-Sine Decomposition theorem (block diagonalization)
- Quantum Shannon Decomposition (asymptotically optimal)
- Shende-Bullock-Markov lower bounds (CNOT count)
- Gate complexity lower bound ?(4?) for generic unitaries
- T-count lower bound for Clifford+T circuits
- Barenco et al. universality constructions
- Dawson-Nielsen group commutator construction

## L5: Algorithms ? Complete
- ZYZ single-qubit decomposition
- ZXZ single-qubit decomposition
- XYX single-qubit decomposition
- Cosine-Sine Decomposition (CSD) algorithm
- Quantum Shannon Decomposition (QSD)
- Gray code synthesis algorithm
- Controlled-U decomposition (ABC=1 method)
- Toffoli ? Clifford+T decomposition
- Multi-controlled Toffoli (C?NOT) decomposition
- Multiplexed-R_z decomposition
- Diagonal unitary decomposition
- Reed-Muller (PPRM) synthesis
- Solovay-Kitaev recursive synthesis
- SK Dawson-Nielsen variant
- Kittel phase estimation variant
- Exact Clifford+T synthesis (Z[i,1/?2] ring)

## L6: Canonical Problems ? Complete
- Arbitrary single-qubit ? {R_z,R_y} via ZYZ
- Hadamard synthesis: {R_z(?/2), R_y(?/2), R_z(0)}
- T gate synthesis: R_z(?/4)
- Toffoli ? {H,T,CNOT} (6 CNOT + 7 T + 2 H + 1 S)
- CNOT + single-qubit = universal for 2 qubits
- Controlled-U ? CNOT + single-qubit gates
- C?NOT ? O(n) Toffoli with ancillae
- Fredkin (CSWAP) ? Clifford+T
- Diagonal n-qubit unitary ? multiplexed R_z
- Random 2-qubit unitary via QSD

## L7: Applications ? Complete
- Quantum compiler backends (gate library mapping)
- Fault-tolerant gate set compilation (Clifford+T)
- Resource estimation (T-count, CNOT-count, depth)
- Circuit equivalence verification
- Hardware topology-aware routing
- Synthesis quality assessment (full metric dashboard)

## L8: Advanced Topics ? Complete
- T-count optimization via matroid partitioning
- T-depth parallelization
- Template matching optimization
- Commutation-based rescheduling
- Qubit routing (SWAP insertion for connectivity)
- Ancilla-assisted T gate conversion (T gadget)
- Balanced group commutator decomposition
- Fibonacci anyon braiding for SU(2) synthesis
- Exact synthesis in Z[i, 1/?2] (algebraic number theory)
- Phase polynomial analysis

## L9: Research Frontiers ?? Partial
- Machine learning for gate synthesis (documented)
- Topological quantum compilation (documented, braid group)
- Variational circuit compilation (documented)
- Optimal T-count exact synthesis (meet-in-the-middle, documented)
- Multi-level (qudit) synthesis (not implemented)
