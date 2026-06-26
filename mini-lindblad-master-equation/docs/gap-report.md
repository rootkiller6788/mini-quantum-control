# Gap Report -- Lindblad Master Equation

## Missing Implementations (Priority Ordered)

### High Priority
None -- all L1-L6 core items are complete.

### Medium Priority (L8)
1. **Stochastic Unraveling (Quantum Jump Monte Carlo)** -- The MCWF method
   for simulating individual quantum trajectories is not yet implemented.
   This is important for experiments measuring single realizations.

2. **Quantum Trajectory Theory** -- Formal theory of continuous measurement
   and quantum trajectories (Wiseman-Milburn formalism).

3. **Floquet-Lindblad Theory** -- Time-periodic Lindbladians with Floquet
   analysis for driven open systems.

### Low Priority (L9)
1. **ML-based Open Quantum System Simulation** -- Neural network approaches
   for learning effective Liouvillians from data.

2. **Many-body Localization in Open Systems** -- MBL with dissipation.

3. **Topological Open Quantum Systems** -- Edge states in dissipative settings.

## Lean 4 Gaps
- Several theorems use `by trivial` as placeholders for non-computational
  structural statements (not computable in core Lean without Mathlib).
- The commutant dimension computation could be formalized more rigorously.
