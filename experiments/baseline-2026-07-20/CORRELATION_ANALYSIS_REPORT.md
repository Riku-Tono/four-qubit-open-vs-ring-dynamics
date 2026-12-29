# Two-body correlations in a four-qubit open chain and a closed ring without switching

The [four_qubit_direct_open_closed_two_body_correlation_reproducible_2026-07-20.zip](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0.1.0-n4-fixed) archive in release `v0.1.0-n4-fixed` contains the original Japanese report, code, and data.

## Definitions

For $A=X,Y,Z$, the one-body expectation is $\langle A_i\rangle$ and the raw two-body expectation is $\langle A_i A_j\rangle$. The connected correlation is

$$
C^{AA}_{ij}=\langle A_i A_j\rangle-\langle A_i\rangle\langle A_j\rangle.
$$

We set the diagonal to zero for display in the $4\times4$ maps and exclude it from comparisons. For each channel, `upper_L1` and `upper_L2` are the $L^1$ and $L^2$ distances between the six entries with $i<j$. For the symmetric zero-diagonal matrices, the Frobenius distance is $\sqrt{2}$ times `upper_L2`. We combine the three upper-triangle $L^2$ distances as

$$
D_{\rm corr}=\sqrt{D_{XX}^2+D_{YY}^2+D_{ZZ}^2}.
$$

## Main results for four sites over $0\le t\le3.688$

| Quantity | Maximum | Time |
|---|---:|---:|
| XX upper-triangle $L^2$ | 0.604701641381 | 3.340 |
| YY upper-triangle $L^2$ | 0.469912653201 | 3.190 |
| ZZ upper-triangle $L^2$ | 0.665558112764 | 3.688 |
| Combined $D_{\rm corr}$ | 0.988619981363 | 3.200 |
| State distance | 0.546934944036 | 3.462 |

At the maximum state distance, $D_{\rm corr}=0.974637690628$. The first saved time at which $D_{\rm corr}$ exceeded `1e-08` was $t=0.012$. Where the state distance exceeded 0.5, the mean channel distances were 0.564273 for XX, 0.40003 for YY, and 0.63102 for ZZ.

The table compares connected correlations at $t=3.462$. Differences are open minus closed.

| channel | pair | open | closed | open-closed |
|---|---:|---:|---:|---:|
| XX | 01 | -0.196609683 | 0.00676489627 | -0.203374579 |
| XX | 02 | -0.0235895718 | -0.0297264872 | 0.00613691543 |
| XX | 03 | 0.478921356 | 0.00676489627 | 0.47215646 |
| XX | 12 | -0.231523258 | 0.00676489627 | -0.238288154 |
| XX | 13 | -0.0235895718 | -0.0297264872 | 0.00613691543 |
| XX | 23 | -0.196609683 | 0.00676489627 | -0.203374579 |
| YY | 01 | 0.37779505 | 0.316782279 | 0.0610127711 |
| YY | 02 | 0.213084588 | 0.368699724 | -0.155615136 |
| YY | 03 | 0.0486186388 | 0.316782279 | -0.26816364 |
| YY | 12 | 0.56456502 | 0.316782279 | 0.247782741 |
| YY | 13 | 0.213084588 | 0.368699724 | -0.155615136 |
| YY | 23 | 0.37779505 | 0.316782279 | 0.0610127711 |
| ZZ | 01 | 0.416403264 | 0.464558696 | -0.0481554322 |
| ZZ | 02 | 0.145375256 | 0.456845621 | -0.311470366 |
| ZZ | 03 | 0.0238689717 | 0.464558696 | -0.440689725 |
| ZZ | 12 | 0.391416953 | 0.464558696 | -0.0731417431 |
| ZZ | 13 | 0.145375256 | 0.456845621 | -0.311470366 |
| ZZ | 23 | 0.416403264 | 0.464558696 | -0.0481554322 |

## Relationships between distances

Each row compares a distance time series with the state distance. The last column subtracts the time of the maximum state distance from the time of the row's maximum.

| Distance | Pearson | Spearman | Maximum | Time | Time offset |
|---|---:|---:|---:|---:|---:|
| `D_XX` | 0.904029 | 0.997396 | 0.604702 | 3.340 | -0.122 |
| `D_YY` | 0.941816 | 0.958606 | 0.469913 | 3.190 | -0.272 |
| `D_ZZ` | 0.952728 | 0.976435 | 0.665558 | 3.688 | 0.226 |
| `D_corr` | 0.953794 | 0.990560 | 0.98862 | 3.200 | -0.262 |
| `D_onebody` | 0.969556 | 0.998150 | 0.667066 | 3.688 | 0.226 |
| `D_ZZ_connected` | 0.952728 | 0.976435 | 0.665558 | 3.688 | 0.226 |
| `D_all_connected` | 0.953794 | 0.990560 | 0.98862 | 3.200 | -0.262 |
| `D_onebody_all_connected` | 0.981143 | 0.998150 | 1.18283 | 3.688 | 0.226 |

The [normalized local occupation distributions](LOCAL_RESPONSE_ANALYSIS_REPORT.md) differed most at $t=2.154$, which was 1.046 time units before $D_{\rm corr}$ peaked at $t=3.200$. Correlations describe how the time series vary together. They do not establish causation.

## Symmetry checks

| Quantity | Maximum residual or value |
|---|---:|
| `closed_nearest_rotation_residual` | 7.438e-15 |
| `XX_closed_nearest_rotation_residual` | 4.996e-15 |
| `closed_opposite_rotation_residual` | 5.773e-15 |
| `XX_closed_opposite_rotation_residual` | 5.176e-15 |
| `open_reflection_01_23_residual` | 7.161e-15 |
| `XX_open_reflection_01_23_residual` | 6.217e-15 |
| `open_reflection_02_13_residual` | 6.078e-15 |
| `XX_open_reflection_02_13_residual` | 3.220e-15 |
| `YY_closed_nearest_rotation_residual` | 6.634e-15 |
| `YY_closed_opposite_rotation_residual` | 5.773e-15 |
| `YY_open_reflection_01_23_residual` | 7.161e-15 |
| `YY_open_reflection_02_13_residual` | 3.761e-15 |
| `ZZ_closed_nearest_rotation_residual` | 7.438e-15 |
| `ZZ_closed_opposite_rotation_residual` | 4.774e-15 |
| `ZZ_open_reflection_01_23_residual` | 6.051e-15 |
| `ZZ_open_reflection_02_13_residual` | 6.078e-15 |

## Reconstruction from pairs of eigenspaces

Using projectors $P_E$ onto degenerate eigenspaces, we decomposed the one-body and raw two-body expectations into basis-independent contributions from pairs of eigenspaces. Connected correlations depend nonlinearly on the expectations. We reconstructed the raw two-body and one-body terms separately, then subtracted the product of the one-body terms from the raw two-body term.

The columns `k90`, `k95`, and `k99` give the numbers of ranked pairs needed for the 90%, 95%, and 99% reconstruction criteria. The explained fraction is one minus the squared relative reconstruction error. The ranking uses the root-mean-square effect of omitting one pair at a time. It does not imply a unique additive decomposition of the connected correlations.

| branch | channel | total pairs | k90 | k95 | k99 |
|---|---|---:|---:|---:|---:|
| open | XX | 55 | 11 | 14 | 23 |
| open | YY | 55 | 19 | 22 | 37 |
| open | ZZ | 55 | 15 | 25 | 31 |
| closed | XX | 21 | 7 | 7 | 11 |
| closed | YY | 21 | 11 | 12 | 14 |
| closed | ZZ | 21 | 8 | 8 | 14 |

## Interpretation

1. Where the state distance exceeds 0.5, ZZ has the largest mean distance. XX is close to ZZ, so several channels contribute appreciably.
2. At $t=3.462$, the normalized occupation $L^1$ distance is 0.0403536 while $D_{\rm corr}=0.974638$. The largest single component difference is 0.472156 for XX on pair 03.
3. The four nearest-neighbor pairs and two opposite pairs of the ring retain rotational symmetry within the residuals reported above.
4. In the chain, reflection-related pairs agree. Differences between pairs involving endpoints, interior pairs, and separated pairs remain visible in the correlation maps.
5. The channel maxima are XX 0.604702, YY 0.469913, and ZZ 0.665558. ZZ has the largest peak and also leads at $t=3.200$, when the combined distance peaks. XX is comparable at that time.
6. The peak of $D_{\rm corr}$ at $t=3.200$ is distinct from the peaks in state distance at $t=3.462$ and normalized occupation distance at $t=2.154$.
7. The 99% criterion requires 23–37 pairs for the chain and 11–14 for the ring. The chain in particular shows competition among many modes, so an account based on only a few pairs would be incomplete.
8. The Euclidean feature distance combining all one-body expectations and all connected correlations has a Pearson correlation of 0.981143 with the state distance. It reveals differences even when the normalized occupation distributions have similar shapes. These finite features do not reconstruct the full state.

## Numerical checks

| Quantity | Maximum residual or value |
|---|---:|
| `exact_onebody` | 7.140e-07 |
| `exact_raw_two_body` | 6.221e-07 |
| `exact_connected` | 5.473e-07 |
| `max_imaginary_exact` | 1.405e-16 |
| `max_expectation_bound_excess` | 8.882e-16 |
| `max_hermiticity_residual` | 0.000e+00 |
| `connected_raw_minus_product_identity` | 0.000e+00 |
| `global_phase_expectation_residual` | 2.225e-16 |
| `dt_onebody` | 5.355e-07 |
| `dt_raw_two_body` | 4.666e-07 |
| `dt_connected` | 4.104e-07 |
| `mode_raw_max_residual` | 6.661e-16 |
| `mode_onebody_max_residual` | 9.437e-16 |
| `connected_from_reconstructed_ingredients_max_residual` | 1.443e-15 |
| `dt002_max_norm_error` | 6.402e-13 |
| `dt001_max_norm_error` | 7.814e-13 |

The original run passed all 10/10 Rust tests and `cargo fmt --check`. Physical comparisons used only global-phase-invariant expectations, connected correlations, and distances.

## Scope

These numerical results concern fixed Hamiltonians at finite $N=4$ over a finite time interval. They do not establish a general transport law, phase transition, thermodynamic-limit behavior, a common mechanism with $N=7$ Lindblad backflow, or a causal claim that the ring moves the response maximum.
