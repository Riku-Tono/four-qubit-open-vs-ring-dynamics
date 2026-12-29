[日本語](REPORT_ja.md)

# Frequencies behind long-lived phase alignment on the four-site open chain and robustness to angle errors

10 November 2026. We used the time-independent open-chain Hamiltonian $H=\frac12\sum_i X_i+0.35\sum_{i=0}^{2}Z_i Z_{i+1}$. Our reference was the mirror-symmetric pure product state selected at the previous primary floor of 0.05. We used its saved local angles at full precision. Rounded values are $(\theta,\phi)=(1.028786494,-0.012330901)$ at the endpoints and $(0.848414368,-0.010692994)$ rad in the interior.

**A shared dominant angular frequency of $0.5023924962$ explains both the long-lived phase alignment and the lower bound on the envelope.** Weaker components determine the fluctuations and peak excursions of the actual phase difference. The largest contribution comes from the $1.761139176$ component, which occurs only in the interior. All 657 cases, including mirror-preserving errors and single-site offsets, passed all 24 previous windows at all three amplitude floors without reoptimization.

## Expansion in energy gaps

Let $n_i=(I-Z_i)/2$, $H|a\rangle=E_a|a\rangle$, and $s_a=\langle a|\psi_0\rangle$. We reconstructed the occupations as

$$
R_i(t)=\tfrac12+\operatorname{Re}\sum_{\omega>0}c_i(\omega)e^{i\omega t},\qquad
c_i(\omega)=2\!\sum_{E_a-E_b=\omega}s_a^*s_b\langle a|n_i|b\rangle.
$$

The global operator $\prod_iX_i$ commutes with $H$ and flips the sign of $Z_i$. Diagonal elements of $Z_i$ vanish in the parity basis, and transitions between opposite parities generate the nonconstant terms. Both parity blocks of $20H$ are integer matrices. Using the existing check with integer polynomials and rational intervals, we grouped 64 transitions into 20 distinct positive gaps and summed complex coefficients sharing a gap before analysis. This grouping is independent of finite-time FFT resolution. We calculated coefficients in floating point from eigenvectors and the saved initial angles. [spectrum.csv](spectrum.csv) lists complex coefficients for all sites and frequencies, and [transitions.csv](transitions.csv) lists individual transitions.

![Full spectrum, weaker components in detail, normalized coefficient differences between endpoints and interior sites, and phase fluctuations after adding or removing components.](spectrum.png)

## Why one spectral line dominates

Mirror symmetry gives $R_0=R_3$ and $R_1=R_2$. The period at $\omega_*=0.5023924962$ is 12.5065.

| Sites | Dominant amplitude $\lvert c_i(\omega_*)\rvert$ | Dominant phase | Dominant share of oscillatory power | Sum of other amplitudes $\rho_i$ | $\rho_i/\lvert c_i(\omega_*)\rvert$ |
|:--|--:|--:|--:|--:|--:|
| Endpoints 0, 3 | 0.255064705 | −179.223120° | 99.8786% | 0.0132761 | 5.205% |
| Interior 1, 2 | 0.336236987 | −179.221349° | 99.8261% | 0.0298587 | 8.880% |

Oscillatory power is proportional to the sum of squared coefficient magnitudes. The dominant amplitude in the interior is 1.318 times that at the endpoints. The phase difference (endpoint minus interior) is $-0.00177086^\circ$.

A single Majorana operator represents the endpoint operator $Z_0$. Defining $A_j=(\prod_{k<j}X_k)Z_j$ and $B_j=(\prod_{k<j}X_k)Y_j$ gives $H=(i/2)A^{\mathsf T}KB$ and $K=I-0.7L$, where $L$ is the lower shift matrix. The four singular values of $K$ give the fundamental angular frequencies $(0.50239,0.93064,1.33290,1.60465)$. Projecting the initial Majorana expectations for the endpoint onto the normal modes places **99.8299%** of the squared norm in the lowest-frequency pair. Only the four fundamental frequencies can appear at the endpoint, and three have small projections.

The interior operator $Z_1=iA_0B_0A_1$ is cubic. In addition to the four fundamentals, it allows 16 signed sums of three distinct fundamental frequencies. Four have no contributing transitions from the reflection-even reference state, leaving 16 observed lines in total. The other lines are weak. Some transitions at the same frequency partially cancel. At $1.33290$ in the interior the sum of transition magnitudes was 0.0014361, but the combined amplitude was 0.0005367. Coefficients computed independently from the linear and cubic Majorana expansions agreed with the energy-gap coefficients to within $2.8\times10^{-16}$. See the [Majorana decomposition and selection-rule checks](majorana.json).

## Phase alignment and fluctuations

Write the analytic signal as $u_i(t)=c_i(\omega_*)e^{i\omega_*t}+r_i(t)$ and define $\rho_i=\sum_{\omega\ne\omega_*}|c_i(\omega)|$. The triangle inequality gives $|u_i(t)|\ge |c_i(\omega_*)|-\rho_i$. The numerical lower bounds are **0.241788** at the endpoints and **0.306378** in the interior. They also apply to occupation half-amplitudes in windows spanning at least one dominant period. Maximizing the phase deviations due to the two residuals separately and adding them bounds the instantaneous endpoint–interior phase difference by **8.081°** in magnitude and the phase-locking value (PLV) from below by **0.990**. This estimate meets the amplitude, phase, and PLV criteria without using cancellation between frequencies. Subtracting the normalized residual shared by the endpoint and interior tightens the phase bound to 6.117°. These bounds use floating-point coefficients with a rounding allowance.

We can resolve the small phase difference by normalizing both residuals by their dominant lines. Let $d_\omega=c_0(\omega)/c_0(\omega_*)-c_1(\omega)/c_1(\omega_*)$. To first order, the varying part of the endpoint–interior phase difference is $\operatorname{Im}\sum_{\omega\ne\omega_*} d_\omega e^{i(\omega-\omega_*)t}$. The root-mean-square (RMS) approximation error over 24 windows was 0.0527°.

| Angular frequency | Endpoint amplitude | Interior amplitude | $\lvert d_\omega\rvert$ | Contribution to long-time phase variance at first order |
|--:|--:|--:|--:|--:|
| 1.761139 | 0 | 0.011390 | 0.033874 | 59.41% |
| 1.604652 | 0.003406 | 0.002373 | 0.020410 | 21.57% |
| 0.930636 | 0.007996 | 0.006553 | 0.011863 | 7.29% |
| 2.435155 | 0 | 0.003379 | 0.010049 | 5.23% |
| 1.332896 | 0.001874 | 0.000537 | 0.008037 | 3.34% |

The largest contribution comes from the interior-only combination $1.761139=\omega_2+\omega_3-\omega_1$, numbering the four fundamentals from 1 to 4 in ascending order. Removing this line reduces RMS fluctuations from 1.782° to 1.126°. Removing $0.930636$ reduces the RMS to 1.712° but raises the peak instantaneous difference from 3.985° to 4.456°. Interference among the smaller components affects both the detailed fluctuations and their maximum.

| Analytic signal | RMS endpoint–interior phase fluctuation | Max. instantaneous phase difference | Min. envelope | Min. PLV over 24 windows |
|:--|--:|--:|--:|--:|
| All components | 1.782° | 3.985° | 0.241902 | 0.999365 |
| Dominant line only | 0° | 0.00177° | 0.255065 | 1 |
| All except 1.761139 | 1.126° | 2.882° | 0.241902 | 0.999762 |
| All except 0.930636 | 1.712° | 4.456° | 0.249785 | 0.999379 |

We modified components only to diagnose the waveforms. For the following angle-error tests we evolved physical initial product states under the same Hamiltonian. See [all spectral comparisons](mode_ablation.csv).

## Angle errors

We followed the [protocol fixed before computation](PROTOCOL.md). To preserve mirror symmetry we independently varied the four endpoint and interior $\theta,\phi$ offsets over $\{-0.05,-0.01,0,0.01,0.05\}$ rad. We added 32 cases shifting only $\theta$ or $\phi$ at one site by $\pm0.01$ or $\pm0.05$ rad. All offsets refer to the previous reference angles. For each case we kept the initial state fixed and reused the 24 windows of width $8\pi$ covering $[64\pi,256\pi]$.

The amplitude floors remained **0.025, 0.05, and 0.10**. Each window required all half-amplitudes to reach the floor, simultaneous envelope coverage of at least 90%, circular mean phase differences within $\pm15^\circ$ for all six pairs, and PLV of at least 0.95. **All 657 cases passed 24/24 windows at each floor.** Coverage was 100% in every case even at 0.10. The worst phase difference, PLV, and envelope values in each row can come from different cases or windows.

| Error pattern | Max. error (rad) | Cases | Max. absolute mean phase difference | Min. PLV | Min. envelope | Fewest passes at each floor |
|:--|--:|--:|--:|--:|--:|:--:|
| Reference | 0 | 1 | 0.201° | 0.999365 | 0.241902 | 24/24 |
| One angle, mirror preserved | 0.01 | 8 | 0.270° | 0.999263 | 0.240149 | 24/24 |
| One angle, mirror preserved | 0.05 | 8 | 0.542° | 0.998007 | 0.231340 | 24/24 |
| Multiple angles, mirror preserved | 0.01 | 72 | 0.331° | 0.999013 | 0.237933 | 24/24 |
| Multiple angles, mirror preserved | 0.05 | 536 | 0.919° | 0.993658 | 0.215882 | 24/24 |
| One angle at one site | 0.01 | 16 | 0.301° | 0.999219 | 0.239527 | 24/24 |
| One angle at one site | 0.05 | 16 | 0.712° | 0.998120 | 0.229645 | 24/24 |

![Largest absolute mean phase difference, minimum PLV, and minimum envelope for mirror-preserving and single-site errors.](angle-robustness.png)

- The largest absolute mean phase difference and smallest envelope occurred at $(\delta\theta_{\rm end},\delta\phi_{\rm end},\delta\theta_{\rm inner},\delta\phi_{\rm inner})=(-0.05,-0.05,+0.05,+0.05)$. The changes from the reference were **+0.718°** and **−0.026020**, respectively. The maximum instantaneous phase difference rose from 3.985° to 12.737° in the same case. The lowest PLV of 0.993658 occurred at $(+0.05,-0.05,-0.05,+0.05)$, a change of **−0.005707**.
- Among single-site errors, shifting $\theta$ at endpoint 0 by $-0.05$ rad yielded both the largest absolute mean phase difference (0.712°) and the lowest PLV (0.998120). The smallest envelope (0.229645) occurred when $\theta$ at interior site 1 shifted by $-0.05$ rad.
- The numerical envelope lower bound from the shared dominant line was at least 0.21579 in every case. These results cover the specified finite grid and single-site errors. Arbitrary continuous errors and simultaneous mirror-breaking errors at multiple sites require separate tests.

## Reproduction and data

Run these commands in this directory with NumPy 2 and Matplotlib installed.

```text
python -B spectrum.py
python -B majorana.py
python -B robustness.py
python -B plot.py
```

[robustness_summary.csv](robustness_summary.csv) records each case's worst values across 24 windows and differences from the reference. [robustness_windows.csv.gz](robustness_windows.csv.gz) expands to 47,304 rows (657 cases × 24 windows × 3 floors) with phase differences, PLV, and Pearson correlations for six pairs, plus half-amplitudes and minimum envelopes by site. [robustness.json](robustness.json) and [spectral.json](spectral.json) contain summaries and numerical checks.

Occupations reconstructed from energy gaps agreed with state-vector probabilities to within $2.55\times10^{-13}$. Across 24 reference windows, minimum PLV differed by at most $4.5\times10^{-15}$ from the previous study. For 22 cases covering the reference and the worst case for each metric, halving the time step from about 0.002 to 0.001 left every classification unchanged. Changes in the maximum absolute mean phase difference were at most $1.7\times10^{-7}$ degrees and changes in minimum envelope were at most $1.3\times10^{-8}$.
