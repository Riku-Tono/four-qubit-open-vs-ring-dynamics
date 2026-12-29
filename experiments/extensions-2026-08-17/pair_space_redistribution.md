# Pair-space redistribution of weak-link connected-correlation differences

## Scope and input audit

This is a read-only reanalysis of the existing `connected_correlation_difference_timeseries.csv`.
No Hamiltonian construction, state evolution, Trotter propagation, or exact diagonalization was run.

- input rows: `697410`
- lambda grid: 21 points, `0.00,0.05,...,1.00`
- time grid: 1845 points, `0<=t<=3.688`, step `0.002`
- pairs: `01,02,03,12,13,23`
- channels: `XX,YY,ZZ`
- signed delta: `C(lambda)-C(lambda=0)`
- pointwise fractions undefined when the all-channel difference norm is <= `1.0e-08`
- numerical audit: **PASS**

## Definitions and claim boundary

`w_ij` is the fraction of the all-channel squared connected-correlation difference carried by pair `ij`.
The three group totals are seam `03`, seam-adjacent `01+23`, and remaining `12+02+13`.
Because their sizes are 1, 2, and 3, group totals and per-pair values are both reported.
Squared differences discard sign; signed XX/YY/ZZ values are retained separately.

## 1. Where the non-seam share goes when w03 < 1/3

Across all nonzero-lambda valid points satisfying the predeclared low-seam rule `w03<1/3`,
the energy-weighted conditional non-seam share is `0.170`
for the two seam-adjacent pairs and `0.830` for the three remaining pairs.

Energy-weighted conditional shares by pair:

- `01`: `0.0848`
- `23`: `0.0848`
- `12`: `0.2273`
- `02`: `0.3015`
- `13`: `0.3015`

The symmetry-related pairs are equal within the residuals reported below. Group size therefore matters:
a larger remaining-group total does not imply that each remaining pair exceeds each adjacent pair.

## 2. Lambda-systematics and integrated crossings

The integrated top-pair sequence on the sampled nonzero lambda grid is `0.05-0.15:02|13 -> 0.20-1.00:03`.
The integrated top-group-total sequence is `0.05-0.90:remaining -> 0.95-1.00:seam`.

Detected seam-versus-pair crossings (linear interpolation is only a descriptive estimate between sampled lambda values):

- `Q_03_equals_Q_02` in `[0.15,0.20]`, estimate `0.166`
- `Q_03_equals_Q_13` in `[0.15,0.20]`, estimate `0.166`

The previously noted `Q03=1/3` crossover lies in `[0.45,0.50]`
with linear estimate `0.452`.
The integrated seam-total/remaining-total crossing is later, in `[0.90,0.95]`
with linear estimate `0.926`.
The `Q03=1/3` event is therefore a fixed-threshold crossing, not a simultaneous crossing with another single pair;
the seam had already crossed the tied `02/13` curves near lambda 0.166.

## 3. Time-dependent dominance

Using the primary predeclared margin threshold `0.025`, the all-grid clear-dominant fraction is
`0.889` and the competitive/near-tie fraction is `0.111`.
Sensitivity across 0.010, 0.025, and 0.050:

- margin `0.010`: clear `0.908`, competitive `0.092`
- margin `0.025`: clear `0.889`, competitive `0.111`
- margin `0.050`: clear `0.857`, competitive `0.143`

Across nonzero lambda values, top-pair-set switch counts range from `0`
to `2` over time. Dominance therefore changes with time;
the categorical map records numerical tie sets rather than assigning arbitrary winners to reflection-related pairs.

## 4. Is there a simple seam -> adjacent -> remaining order?

No. The adjacent group is never the integrated top group on the sampled nonzero lambda grid.
At low seam share, the conditional non-seam mass is concentrated mainly in `02`, `13`, and then `12`, not in `01/23`.
The data do not license a temporal transfer sequence. Integrated and pointwise rankings can change,
and the groups contain different numbers of pairs. Any apparent 'movement' is shorthand for redistribution of squared
observable differences, not causal propagation. The pair and group curves should be read as concurrent partitions of one denominator.

## 5. Lambda=1 decomposition

At lambda=1 the seam carries `Q03=0.451198` and the non-seam remainder is `0.548802`.
The full integrated pair decomposition is:

| pair | Q_pair | share of non-seam remainder |
|---|---:|---:|
| 01 | 0.063122 | 0.115019 |
| 02 | 0.132206 | 0.240900 |
| 03 | 0.451198 | — |
| 12 | 0.158144 | 0.288163 |
| 13 | 0.132206 | 0.240900 |
| 23 | 0.063122 | 0.115019 |

## 6. Representative lambdas at t=3.462

Signed values below are `C(lambda)-C(0)`; positive and negative signs must not be replaced by an unsigned 'correlation increase' statement.

| lambda | pair | Q_pair (time integrated) | w_pair at t=3.462 | dC XX | dC YY | dC ZZ |
|---:|---|---:|---:|---:|---:|---:|
| 0.25 | 01 | 0.053137 | 0.034465 | 0.040080 | 0.015414 | 0.025588 |
| 0.25 | 02 | 0.249541 | 0.243739 | 0.008369 | 0.071763 | 0.111585 |
| 0.25 | 03 | 0.283006 | 0.321148 | -0.092696 | 0.094159 | 0.076320 |
| 0.25 | 12 | 0.111638 | 0.122445 | 0.075593 | -0.044517 | 0.034368 |
| 0.25 | 13 | 0.249541 | 0.243739 | 0.008369 | 0.071763 | 0.111585 |
| 0.25 | 23 | 0.053137 | 0.034465 | 0.040080 | 0.015414 | 0.025588 |
| 0.50 | 01 | 0.055403 | 0.037397 | 0.093654 | 0.011669 | 0.042856 |
| 0.50 | 02 | 0.209387 | 0.206856 | 0.011020 | 0.123822 | 0.209702 |
| 0.50 | 03 | 0.345270 | 0.386958 | -0.212405 | 0.174930 | 0.188291 |
| 0.50 | 12 | 0.125149 | 0.124535 | 0.144389 | -0.106189 | 0.060445 |
| 0.50 | 13 | 0.209387 | 0.206856 | 0.011020 | 0.123822 | 0.209702 |
| 0.50 | 23 | 0.055403 | 0.037397 | 0.093654 | 0.011669 | 0.042856 |
| 1.00 | 01 | 0.063122 | 0.049902 | 0.203375 | -0.061013 | 0.048155 |
| 1.00 | 02 | 0.132206 | 0.127661 | -0.006137 | 0.155615 | 0.311470 |
| 1.00 | 03 | 0.451198 | 0.514835 | -0.472157 | 0.268164 | 0.440690 |
| 1.00 | 12 | 0.158144 | 0.130040 | 0.238288 | -0.247783 | 0.073142 |
| 1.00 | 13 | 0.132206 | 0.127661 | -0.006137 | 0.155615 | 0.311470 |
| 1.00 | 23 | 0.063122 | 0.049902 | 0.203375 | -0.061013 | 0.048155 |

## 7. Symmetry sanity check

- `01=23`: signed-delta max residual `1.502e-15`, w max residual `2.211e-08`, integrated-Q max residual `1.027e-15`
- `02=13`: signed-delta max residual `9.992e-16`, w max residual `2.753e-12`, integrated-Q max residual `1.443e-15`

## What cannot be concluded

This finite N=4, six-pair analysis describes redistribution in a selected squared-difference observable space.
It does not establish information flow, transport, propagation, causation by the closing bond, entanglement,
a phase transition, or a thermodynamic-limit result. It also cannot infer signed channel behavior from `w` or `Q` alone.

## Output files

All requested CSV files, numerical audits, signed-channel references, sensitivity tables, and five figures are stored beside this report.


[August reproduction package](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0%2C2) · [Report index](../../README.md#18-extension-artifacts-audit-status-and-updated-boundary)
