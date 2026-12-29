# |0100> addition: three states, three metrics

## Fixed scope

Only `|0100>` was newly evolved. Ket order is `|q0 q1 q2 q3>`, so `|0100>` means q1=1 and basis index 2 in the existing site-i/bit-i convention. Hamiltonian, grid, operators, Q03 definition, and floor are unchanged. State distance uses each initial state's own lambda=0 evolution.

The |0000> and |1000> curves are immutable references from the prior comparison.

## Three metrics

| initial state | E_RMS at lambda=0 | E_RMS at lambda=1 | Q03 at lambda=0.05 | Q03 at lambda=1 | D_state,RMS at lambda=1 |
|---|---:|---:|---:|---:|---:|
| \|0000> | 0.084838 | 0.000000 | 0.235105 | 0.451198 | 0.393869 |
| \|1000> | 0.247139 | 0.249492 | 0.020359 | 0.109157 | 0.457350 |
| \|0100> | 0.275810 | 0.249492 | 0.020359 | 0.109157 | 0.457350 |

- |0000>: E_RMS `nonincreasing`, Q03 `nondecreasing`, D_state,RMS `nondecreasing`
- |1000>: E_RMS `nondecreasing`, Q03 `nonmonotonic`, D_state,RMS `nondecreasing`
- |0100>: E_RMS `nonincreasing`, Q03 `nonmonotonic`, D_state,RMS `nondecreasing`

For the added |0100> state, Q03 reaches its sampled minimum `0.020056` at lambda `0.10`. The full 21-point values are in the comparison CSV; the three figures use separate y-scales because the metrics have different meanings.

A direct curve audit shows that |0100> and |1000> have the same Q03 curve to max residual `4.382e-15` and the same D_state,RMS curve to `1.221e-15`. Their E_RMS curves are different: |0100> decreases from `0.275810` while |1000> rises slightly from `0.247139`; both reach `0.249492` at lambda=1.

## Audit and boundary

Numerical audit: **PASS**. The isolated verifier regenerates only |0100> and compares the seven primary artifacts.
This finite N=4 three-initial-state comparison does not establish a general initial-state law, mechanism, phase transition, transport, information flow, or causation.


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
