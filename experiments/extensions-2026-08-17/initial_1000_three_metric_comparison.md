# |1000> addition: three-metric comparison with |0000>

## Fixed scope

Only the initial state was changed. `|1000>` means q0=1 and q1=q2=q3=0 in ket order `|q0 q1 q2 q3>`; internally site i is computational-basis bit i, so the basis index is 1. The Hamiltonian, lambda/time grids, operators, Q03 definition, and numerical floor are unchanged. State distance is measured from each initial state's own lambda=0 evolution.

The existing |0000> curves were read from the prior immutable outputs. Only |1000> was newly evolved.

## Three comparisons

| initial state | E_RMS at lambda=0 | E_RMS at lambda=1 | Q03 at lambda=0.05 | Q03 at lambda=1 | state-distance RMS at lambda=1 |
|---|---:|---:|---:|---:|---:|
| \|0000> | 0.084838 | 0.000000 | 0.235105 | 0.451198 | 0.393869 |
| \|1000> | 0.247139 | 0.249492 | 0.020359 | 0.109157 | 0.457350 |

For |1000>, E_RMS is `nondecreasing`, Q03 is `nonmonotonic`, and time-RMS state distance is `nondecreasing` on the sampled grid.
For |0000>, the corresponding labels are `nonincreasing`, `nondecreasing`, and `nondecreasing`.

The |1000> result differs qualitatively from |0000>: E_RMS is nearly flat but rises slightly (`0.247139` to `0.249492`) instead of being suppressed. Q03 has a shallow minimum `0.020056` at lambda `0.10`, then rises to `0.109157`; it stays below the |0000> Q03 curve at every defined lambda. State-distance RMS rises monotonically for both states and is larger for |1000> at every nonzero sampled lambda, reaching `0.457350` versus `0.393869` at lambda=1.

The three panels must be read separately: E is a one-body occupation contrast, Q03 is a normalized two-body connected-difference concentration, and state distance is a state-space separation. Their numerical scales are not interchangeable.

## Numerical and claim boundary

Numerical audit: **PASS**. Independent regeneration is provided by `verify_initial_1000_comparison.py`.
This finite N=4 comparison does not establish a phase transition, topology-induced mechanism, transport, information flow, causation, or a general initial-state law.


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
