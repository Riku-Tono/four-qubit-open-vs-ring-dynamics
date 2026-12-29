# Signed versus squared connected-correlation differences

## Scope and input audit

This is a read-only reanalysis of the existing weak-link sweep CSV. No Hamiltonian construction, exact diagonalization, state evolution, or Trotter evolution was run. Conclusions are limited to selected connected-correlation observables in the finite N=4 sweep.

- input SHA-256: `226de197cebd2431eacb503332e6ad6b92564f690856547f9af27184d5caa5b2`
- rows: `697410`; lambda grid: 21 points `0.00..1.00`; time grid: 1845 points `0..3.688`, step `0.002`
- pairs: `01,02,03,12,13,23`; channels: `XX,YY,ZZ`
- signed delta: `connected_lambda - connected_lambda0`
- representative `(lambda=1,t=3.462,pair=03)`: XX `-0.472156818`, YY `0.268163791`, ZZ `0.440689566`
- input audit verdict: **PASS**

## Numerical convention

The inherited difference-norm floor `1e-8` is reused conservatively as the component sign threshold: positive if delta C > 1e-8, negative if delta C < -1e-8, and near-zero otherwise. It is above the recorded exact-diagonalization residual scale and avoids adding a tuned threshold. Fractions use the entire fixed time grid; sign changes are counted after removing near-zero samples, so near-zero numerical chatter is not counted. Integrals use the trapezoid rule on the full time window.

## Seam result

At lambda=1:

| channel | Q03 channel | signed integral I | absolute integral M | signed-balance P | positive fraction | negative fraction | near-zero fraction | sign changes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| XX | 0.412739 | -0.609628 | 0.609628 | -1.000000 | 0.000000 | 0.996206 | 0.003794 | 0 |
| YY | 0.282331 | 0.355200 | 0.385902 | 0.920442 | 0.844986 | 0.151220 | 0.003794 | 2 |
| ZZ | 0.548788 | 0.913784 | 0.913784 | 1.000000 | 0.979404 | 0.000000 | 0.020596 | 0 |

The large seam squared contribution does **not** come from a common signed direction: XX is predominantly negative, while YY and ZZ are predominantly positive. Thus `Q` (difference magnitude/concentration) and `P` (sign consistency/cancellation) describe different properties.

The `t=3.462` XX-negative / YY-positive / ZZ-positive structure is not an isolated point at lambda=1: the full-window fractions and P values above show finite-time persistence. The heatmaps show how that persistence varies over lambda; it is descriptive, not a flow or transfer statement.

## Cancellation and sign reversals

Maximum fractional cancellation (smallest `|P|` among M>0) is lambda `0.30`, pair `23`, channel `YY`: M `0.0496291`, P `-0.00503727`, Q-channel `0.0346808`, sign changes `3`. Its M rank is `309` of `360`; therefore it is strongly canceled fractionally but is not one of the largest-magnitude components.
`cancellation_candidates.csv` therefore reports M, |P|, and sign-change ranks separately and marks the `32` non-dominated magnitude-versus-cancellation cases; no weighted composite score is used.
The dominant squared components are not strongly canceled: among entries with Q-channel at least 0.1, the smallest observed |P| is about 0.662 (seam YY, lambda=0.05). This threshold is reported only as a transparent lookup, not as a classification boundary. Accordingly, the data contain cancellation, but do not support saying that the largest squared contributions are strongly canceled.

## Non-seam comparison

Pairs 02 and 13 agree to max signed residual `9.992e-16`, squared residual `6.106e-16`, integral residual `5.482e-16`, and P residual `1.554e-15`. Their matching signed and squared patterns confirm the expected reflection relation within numerical precision.

At lambda=1 (02 represents the symmetry-identical 13):

| pair | channel | Q-channel | I | M | P | sign changes |
|---|---|---:|---:|---:|---:|---:|
| 02 | XX | 0.018453 | 0.130891 | 0.133682 | 0.979119 | 2 |
| 02 | YY | 0.143072 | 0.303769 | 0.303769 | 1.000000 | 0 |
| 02 | ZZ | 0.208172 | 0.493604 | 0.493604 | 1.000000 | 0 |
| 12 | XX | 0.261923 | 0.464308 | 0.464395 | 0.999813 | 1 |
| 12 | YY | 0.316280 | -0.369301 | 0.369770 | -0.998733 | 1 |
| 12 | ZZ | 0.018806 | 0.142436 | 0.142436 | 1.000000 | 0 |

Thus 02/13 are mainly positive YY and ZZ at lambda=1; their XX component is small in Q and has two reversals. Pair 12 is mainly positive XX and negative YY, with small positive ZZ. The largest observed reversal count is three, occurring in reflection-related 01/23 YY; its P changes from positive at weak lambda to negative by lambda=0.30, while seam YY retains two reversals but remains net positive. These are changes in the sampled signed observable pattern, not transport events.

The 02/13 and 12 channel composition is recorded without causal language in the signed/squared heatmaps and summary CSVs. Sign reversal and cancellation change with lambda in several components; the pattern is not uniformly a smooth amplitude rescaling.

## Answers to the six central questions

1. No. Seam XX, YY, and ZZ do not share one signed direction; XX opposes YY/ZZ over the strong-lambda region.
2. Yes, at strong lambda it persists over finite portions of the sampled time window, with the exact fractions given above; it is not merely the single t=3.462 sample.
3. Sign-canceling components exist, but the strongest fractional example has only modest M/Q. The dominant squared components are not strongly canceled; the candidate table keeps these two facts separate.
4. Yes. Dominance in squared-difference space and alignment of signed response are distinct descriptions.
5. The 02/13 and 12 Pauli-channel signs, magnitudes, persistence, and P values are explicitly separated in the CSVs and Figures 5/7; 02 and 13 match by reflection.
6. It is not only smooth strengthening: sign-change counts and P vary with lambda, demonstrating changing reversal/cancellation structure in selected components.

## Claim boundary

These results do not establish correlation flow, information transport, causal transfer, entanglement, a phase transition, a topology-induced mechanism, or thermodynamic-limit behavior. An increased squared contribution is not restated as an increased correlation.

## Reproducibility and files

`analyze_signed_vs_squared.py` regenerates the analysis from the fixed source CSV. `verify_signed_vs_squared.py` independently regenerates into a temporary directory and compares the major scientific artifacts. `numerical_audit.json` records all identities, residuals, NaN handling, input hashes, and the source-artifact before/after manifest comparison.


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
