# Local response and mode interference in a four-qubit open chain and a closed ring without switching

The [four_qubit_direct_open_closed_two_body_correlation_reproducible_2026-07-20.zip](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0.1.0-n4-fixed) archive in release `v0.1.0-n4-fixed` contains the original Japanese report, code, and data.

## 1. Findings

With the local occupation response $R_i(t)=\langle n_i\rangle$, we observed no circulation of the response maximum around the fixed ring.

- The fixed ring has a rotation-invariant Hamiltonian and initial state $\lvert0000\rangle$. All four sites responded identically at all 1,845 saved times. The maximum was always a four-way tie (`0|1|2|3`), with zero circuits of the ring.
- Reflection symmetry of the fixed chain gives $R_0=R_3$ and $R_1=R_2$ throughout. At $t=0.008$ the initial four-way tie under the chosen tolerance resolved into an endpoint tie (`0|3`) that persisted. We observed no move to the interior pair, reflection, or back-and-forth motion of the maximum.
- State distance peaked at $t=3.462$ and normalized local-response $L^1$ distance at $t=2.154$.
- At $t=3.462$, state distance was 0.546935 and normalized $L^1$ distance was 0.040354 (total variation 0.020177). The normalized distributions had relatively similar shapes, while the raw response $L^1$ difference of 0.474209 reflected a difference in total response.
- In the fixed chain, the leading six eigenspace pairs reconstructed 95% of the full local response and seven pairs reached 99%. For the spatially nonuniform component that determines site differences, four pairs reached 95% and 15 were needed for 99%. A few pairs dominate, but resolving the tail requires many more.
- In the fixed ring, the response is spatially uniform. No mode pair carries motion of the maximum.
- Reanalysis of the quench with the same $R_i$ gave the same maximum set `0|3` in both branches throughout $0\le\tau\le2$ after the switch, with zero moves. Earlier files lacked a site-resolved response definition. This observable did not reproduce the previously described pronounced movement of the maximum.

These findings describe finite $N=4$ over a finite time interval. They do not establish a general boundary mechanism or causation.

## 2. Definition of local response

The earlier quench source did not implement a site-resolved $R_i$. We introduced a common definition for the fixed and quenched systems.

$$
O_i=n_i=\lvert1_i\rangle\langle1_i\rvert=(I-Z_i)/2,
\qquad
R_i(t)=\langle\psi(t)\mid n_i\mid\psi(t)\rangle.
$$

The response is the probability that site $i$ is in state 1. It lies in $[0,1]$ and is invariant under global phase changes. Both systems use labels $0,1,2,3$. The ring has periodic boundaries with an additional bond $(3,0)$.

For nonzero total response, define $p_i=R_i/\sum_j R_j$. At $t=0$, all $R_i$ vanish. We recorded $p_i=0$ by convention and left the participation ratio (PR) and inverse participation ratio (IPR) undefined (`NaN` in the CSV).

- $\mathrm{IPR}=\sum_i R_i^2/(\sum_i R_i)^2$
- $\mathrm{PR}=1/\mathrm{IPR}$
- Raw $L^1$ distance is $\sum_i |R_i^{\rm open}-R_i^{\rm closed}|$.
- Raw $L^2$ distance is $\sqrt{\sum_i(R_i^{\rm open}-R_i^{\rm closed})^2}$.
- Normalized $L^1$ distance is $\sum_i |p_i^{\rm open}-p_i^{\rm closed}|$, ranging from 0 to 2.
- Total variation is half the normalized $L^1$ distance.
- Normalized $L^2$ distance is $\sqrt{\sum_i(p_i^{\rm open}-p_i^{\rm closed})^2}$.

The primary metric $D_{\rm response}$ is the normalized $L^1$ distance. We report raw distances alongside it to distinguish differences in distribution shape from differences in total response.

## 3. Maximizing sites and reliability of the ranking

We included all sites within $\max(10^{-10},10^{-8}|R_{\max}|)$ of the maximum. If the top two values differed by at most that tolerance we recorded `near_tie`. Otherwise we recorded `unique`.

Every saved time was a `near_tie` because of reflection symmetry in the chain and rotational symmetry in the ring. Both the exact calculation and time-step checks gave zero discrepancies in the maximizing sets, consistent with a symmetry origin for the ties.

| Condition | Time variable | Changes in maximizing set | Near ties | Four-way ties |
|---|---|---:|---:|---:|
| Fixed chain | $t$ | 1 | 100% | 4/1845 |
| Fixed ring | $t$ | 0 | 100% | 1845/1845 |
| Quench, open branch | $\tau$ | 0 | 100% | 0/1001 |
| Quench, closed branch | $\tau$ | 0 | 100% | 0/1001 |

The single change for the fixed chain occurred as the initial four-way tie at near-zero response resolved into the endpoint pair `0|3`. The maximum remained there afterward.

## 4. Relationship to state distance

| Event | Time | State distance | Normalized $L^1$ | Raw $L^1$ | Chain maxima | Ring maxima |
|---|---:|---:|---:|---:|---|---|
| Initial | 0.000 | 0 | 0 | 0 | All sites | All sites |
| First differing sets | 0.008 | 1.58e-5 | 4.41e-6 | 2.82e-10 | 0, 3 | All sites |
| State distance above 0.1 | 0.674 | 0.100172 | 0.025660 | 0.010756 | 0, 3 | All sites |
| State distance above 0.25 | 1.190 | 0.250207 | 0.066673 | 0.075171 | 0, 3 | All sites |
| Peak normalized $L^1$ | 2.154 | 0.461112 | **0.111999** | 0.297007 | 0, 3 | All sites |
| State distance above 0.5 | 2.494 | 0.500048 | 0.106085 | 0.348019 | 0, 3 | All sites |
| Peak state distance | 3.462 | **0.546935** | 0.040354 | 0.474209 | 0, 3 | All sites |
| Final | 3.688 | 0.544162 | 0.020227 | **0.529384** | 0, 3 | All sites |

At 168 saved times from $t=3.354$ to $3.688$, state distance exceeded 0.5 while normalized $L^1$ distance was below 0.05. The normalized occupation distributions can thus have similar shapes over an interval even when the global states differ substantially.

At 910 saved times from $t=0.674$ to $2.492$, the maximizing sets differed with state distance in the range 0.1 to 0.5. The ring always had a four-way tie and the chain an endpoint tie. Neither system had a unique highest-ranked site in this interval.

The correlation between state distance and normalized $L^1$ distance was 0.688010 (Pearson) and 0.439491 (Spearman). Normalized $L^2$ gave the same coefficients because the two norms are proportional under these symmetries. The correlations describe joint variation and do not establish causation.

## 5. Site responses at the maximum state distance, $t=3.462$

| Site | Fixed chain | Fixed ring | Open minus closed |
|---:|---:|---:|---:|
| 0 | 0.704891575 | 0.558997688 | +0.145893887 |
| 1 | 0.650208418 | 0.558997688 | +0.091210730 |
| 2 | 0.650208418 | 0.558997688 | +0.091210730 |
| 3 | 0.704891575 | 0.558997688 | +0.145893887 |

The chain response exceeded the ring response at every site. Its endpoints exceeded its interior by about 0.0546832. The ring response was uniform. State distance compares the whole state, including relative phases, correlations, and coherence as well as the local occupation profile.

## 6. Decomposition into eigenspace pairs

Using projectors $P_E$ onto energy eigenspaces, including degenerate ones, we computed $A_{EF,i}=\operatorname{Tr}(P_E\rho_0 P_F O_i)$. Each unordered pair with $E\ne F$ contributes $2\operatorname{Re}[A_{EF,i}\exp(-i(E-F)t)]$. For $E=F$ we counted the diagonal contribution once. The expression is independent of the choice of eigenvectors within degenerate subspaces.

| Branch | Full response 90% | 95% | 99% | Spatial contrast 90% | 95% | 99% | Interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| Open | 5 | 6 | 7 | 4 | 4 | 15 | A few pairs suffice through 95%. More are needed in the tail at 99%. |
| Closed | 5 | 5 | 7 | 0 | 0 | 0 | Spatially uniform with no movement of the maximum. |

We ranked pairs by the temporal root-mean-square (RMS) of their real contributions to the local response. For spatial contrast, we computed the RMS after subtracting the site mean. Energy weights $|c_E|^2$ did not determine the ranking. The reconstructed fraction is one minus the squared relative reconstruction error.

The leading spatial-contrast pair in the open chain had these parameters.

- $E=0.852392496$ and $F=2.185288024$
- $\Delta E=-1.332895528$
- Beat period 4.713936819
- Complex amplitudes with zero imaginary part, $-0.0155236934$ at sites 0 and 3 and $+0.0106737701$ at sites 1 and 2

Its opposite signs at the endpoints and in the interior contribute directly to the endpoint advantage. At $t=3.462$ the wrapped phase advance was $-1.668701$ rad. This pair alone contributed $+0.00303483$ at sites 0 and 3 and $-0.00208669$ at sites 1 and 2. The CSV records the phase advance, complex amplitude, and real contribution for every pair at every time.

The maximum residual between the sum of pair contributions and the exact local response was `9.99e-16` for the chain and `5.55e-16` for the ring.

## 7. Fixed and quenched systems

The quench clock $\tau$ measures time since the switch. The fixed clock $t$ measures time from the initial state. Equal numerical values of the clocks refer to different stages of evolution.

| Condition | Top 2 groups | Top 4 groups | Top 6 groups | Effective modes | Changes in maximizing set | Max. normalized response $L^1$ | Max. state distance | Pairs for 95% spatial contrast | Dominant frequency |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Fixed open | 0.6311 | 0.9177 | 0.9632 | 4.090 | 1* | 0.1120 | 0.5469 | 4 | 1.33290 |
| Fixed closed | 0.6324 | 0.9734 | 1.0000 | 3.590 | 0 | 0.1120 | 0.5469 | 0 | Uniform |
| Quench open | 0.6311 | 0.9177 | 0.9632 | 4.090 | 0 | 0.01747 | 0.4315 | 3 | 1.33290 |
| Quench closed | 0.6361 | 0.8827 | 0.9536 | 4.236 | 0 | 0.01747 | 0.4315 | 3 | 0.132357 |

\* The one change resolves the initial four-way tie.

The fixed ring preserves the rotational symmetry of $\lvert0000\rangle$. In the quenched closed branch the ring Hamiltonian takes over from the open chain at $t_{\rm switch}=1.688$. The state at the switch retains reflection symmetry but lacks rotational symmetry. The maximizing set in the quenched closed branch was `0|3`. The cumulative weight of the top six groups changed from 100% to 95.36% and the effective mode count from 3.59 to 4.24.

Both quench branches kept the same maximizing set `0|3` throughout $0\le\tau\le2$. This occupation observable showed no pronounced motion of the maximum. The peak normalized response difference was smaller for the quench (0.01747) than for the fixed comparison (0.1120).

In this finite example, the quench replaces the rotationally symmetric $\lvert0000\rangle$ entering the closed branch with a state evolved on the chain. This changes the mode weights, spatial symmetry, and phase origin. The states also separate without a quench, and the fixed system reaches a greater maximum state distance in its observation window. These results do not show that a quench generally amplifies separation or causes motion of the response maximum.

## 8. Numerical checks

| Check | Maximum residual or result |
|---|---:|
| `cargo fmt --check` | PASS |
| Rust tests | 10 passed / 0 failed |
| Norm error, `dt=0.002` | 6.40e-13 |
| Norm error, `dt=0.001` | 7.81e-13 |
| Exact vs. Trotter, local response | 2.82e-7 |
| Exact vs. Trotter, normalized distribution $L^1$ | 4.90e-7 |
| Time steps 0.002 vs. 0.001, local response | 2.12e-7 |
| Same steps, normalized distribution $L^1$ | 3.68e-7 |
| Same steps, distribution distance between branches | 3.68e-7 |
| Exact vs. Trotter, maximizing-set mismatches | 0 |
| Maximizing-set mismatches between time steps | 0 |
| State distance compared with exact evolution | 4.59e-8 |
| Mode sum, open | 9.99e-16 |
| Mode sum, closed | 5.55e-16 |
| Reproduction of earlier quench state distance | 3.17e-13 |
| Global phase invariance | Rust test PASS |

## 9. Answers to the research questions

1. **Does the ring maximum move without a switch?** No. All four sites remain equivalent, and the maximizing set is always `0|1|2|3`.
2. **How do the maximizing sites differ between topologies?** The ring retains a four-way tie. The chain's initial four-way tie resolves into the endpoint pair `0|3` at $t=0.008$ and stays there. We observed no circulation, reflection, or back-and-forth motion.
3. **Does a state distance near 0.54 imply a large difference in local response distributions?** The raw difference is large but the normalized shape difference is small. At $t=3.462$, raw $L^1$ is 0.474 and normalized $L^1$ is 0.0404.
4. **What differs at the maximum state distance, $t=3.462$?** The ring response is 0.558998 throughout. The chain reaches 0.704892 at the endpoints and 0.650208 in the interior, exceeding the ring everywhere and peaking at the endpoints.
5. **Can a few mode pairs explain the fixed systems?** Six pairs reconstruct 95% of the chain's full response, and four give 95% of its spatial contrast. The spatial contrast requires 15 pairs for 99%. The ring is uniform with no component moving its maximum.
6. **Can the fixed topology difference alone reproduce the previously described pronounced quench response?** For $R_i=\langle n_i\rangle$ neither the fixed nor the quenched system shows pronounced motion of the maximum. The earlier quench files lacked the same site-resolved response, so they cannot establish an earlier result for this observable.
7. **What does the quench add?** In this example it changes the spatial symmetry, mode weights, and phase origin of the initial state entering the closed branch. Separation also occurs under fixed topologies, with a larger maximum distance there.

## 10. Limits of the conclusions

This analysis records local occupation responses under fixed and quenched conditions and their basis-independent decomposition into interfering modes. It does not establish a general boundary mechanism, transport law, phase transition, thermodynamic-limit behavior, a shared mechanism with $N=7$ Lindblad backflow, or a causal claim that the ring moves the response maximum.
