# Four-qubit closing-bond weak-link sweep

## Scope and method

This is a separate exact-diagonalization extension of the sealed open/closed baseline.
The sealed files were not overwritten. The Hamiltonian is

`H(lambda) = Omega/2 sum_i X_i + J/2 (Z0Z1 + Z1Z2 + Z2Z3 + lambda Z3Z0)`,

with `N=4`, `Omega=1`, `J=0.7`, initial state `|0000>`, `0<=t<=3.688`,
`dt=0.002`, and 21 values `lambda=0,0.05,...,1`. This is a weak-link or
closing-bond-strength sweep, not a topology interpolation.

State distance uses lambda=0 as the fixed reference. Connected correlations use
`C=<A_i A_j>-<A_i><A_j>` and signed differences are `C(lambda)-C(0)`.

## Numerical floor and concentration definitions

Pointwise fractions are undefined (`NaN`) when the relevant difference norm is <= `1.0e-08`.
This inherits the sealed baseline's `D_corr > 1e-8` nonzero-event convention and is
far above exact-diagonalization roundoff. Time-integrated fractions integrate numerator
and denominator separately over the full window; near-zero early-time terms therefore
contribute negligibly without forming unstable pointwise ratios.

Pair-space concentration uses `w_ij=sum_A(delta C_ij^AA)^2 / sum_{k<l,A}(delta C_kl^AA)^2`,
Shannon entropy `H=-sum w log w`, and effective pair number `exp(H)`.

## Baseline and endpoint validation

- Overall numerical audit: **PASS**
- state_distance_lambda1_vs_baseline: max error `4.59283e-08`, tolerance `5.74104e-08` -> PASS
- one_body_endpoint_vs_baseline: max error `7.13976e-07`, tolerance `8.9247e-07` -> PASS
- raw_two_body_endpoint_vs_baseline: max error `6.22127e-07`, tolerance `7.77658e-07` -> PASS
- connected_endpoint_vs_baseline: max error `5.4726e-07`, tolerance `6.84076e-07` -> PASS
- hamiltonian_lambda0_identity: max error `0`, tolerance `0` -> PASS
- hamiltonian_lambda1_identity: max error `0`, tolerance `0` -> PASS

Endpoint comparison tolerances are 1.25 times the corresponding sealed exact-vs-Trotter
audit maxima; they were not chosen after seeing this sweep's errors.

## Main numerical results

At lambda=1: max state distance `0.546934958021` at `t=3.462`, time RMS `0.393869262797`.

Time-integrated seam fractions at lambda=1:

- XX: `0.412739`
- YY: `0.282331`
- ZZ: `0.548788`
- all channels: `0.451198`
- integrated effective pair number: `4.639130`

At the pre-existing endpoint event `t=3.462`, lambda=1 minus lambda=0 for pair (0,3):

| channel | C(lambda=0) | C(lambda=1) | signed delta | q03 channel |
|---|---:|---:|---:|---:|
| XX | 0.478921565 | 0.00676474742 | -0.472156818 | 0.614966 |
| YY | 0.0486187109 | 0.316782501 | 0.268163791 | 0.380113 |
| ZZ | 0.0238690212 | 0.464558587 | 0.440689566 | 0.487685 |

The all-channel pointwise seam fraction there is `0.514835`.

## Bounded classification

For reporting only, 'disproportionate' means `q03 > 1/3`, twice the equal six-pair share `1/6`.
'Broadly robust' requires this for integrated Q03 at >= 75% of nonzero lambda values and at >= 50% of the numerically valid nonzero-lambda time grid.

- nonzero-lambda integrated fraction: `0.550`
- valid lambda-time grid fraction: `0.761`
- mechanical classification: **limited**

This classification is descriptive for this finite 6-pair observable space; it is not a
phase label, phase transition, transport result, or causal statement that the bond created
the observed correlations. Signed channel behavior and both endpoint values remain essential.

## Files

- `state_distance_timeseries.csv`
- `connected_correlation_difference_timeseries.csv`
- `seam_contribution_timeseries.csv`
- `lambda_summary.csv`
- `endpoint_validation.csv`
- `endpoint_t3p462_seam_values.csv`
- `numerical_audit.json`
- `figure_1_state_distance_summary.png` through `figure_4_signed_seam_delta.png`


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
