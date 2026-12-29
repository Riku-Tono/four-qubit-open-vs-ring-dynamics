[日本語](REPORT_ja.md)

# Occupations, amplitudes and phases from |1000⟩

On 10 November 2026 we compared a four-qubit open chain and ring with transverse field $\Omega=1$, initial state $\lvert1000\rangle$ and uniform couplings $J=0,\ 0.2,\ 0.5,\ 0.7,\ 1.0,\ 1.5,\ 2.0$. The open chain has $ZZ$ bonds $01,12,23$ and the ring adds $03$. Each existing bond has coefficient $J/2$ and the transverse field has coefficient $\Omega/2$. We retained the previous short observation window $0\le t\le3.688$ and also studied the full window $0\le t\le8\pi$ and its second half $4\pi\le t\le8\pi$. The duration $8\pi$ spans four oscillation periods at $J=0$.

## Metrics

- **Occupation spread.** With $R_i=\langle(I-Z_i)/2\rangle$, we use the temporal RMS of the standard deviation across the four sites, $\sqrt{\langle\sum_i(R_i-\bar R)^2/4\rangle_t}$.
- **Occupation amplitude.** We evaluate $(\max_t R_i-\min_t R_i)/2$ at each site within the window and average over the four sites. We also saved the individual values.
- **Oscillation phase.** We reconstruct $R_i(t)=R_i^{\rm dc}+\operatorname{Re}u_i(t)$ from the Hamiltonian energy gaps. The analytic signal $u_i(t)$ excludes the zero-frequency component and doubles the positive-frequency components. Its phase is $\phi_i=\arg u_i$ and its envelope amplitude is $\vert u_i\vert$. We used this same signal across all windows, without applying a finite-window FFT. [Earlier use of the analytic signal to measure phase](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.76.1804)

We retained times when the envelope amplitude was at least $0.05$ at every site. We recorded the retained fraction and the pairwise circular mean vector $L_{ij}=\langle e^{i(\phi_i-\phi_j)}\rangle$. The magnitude $\vert L_{ij}\vert$ is the phase-locking value (PLV) and $\arg L_{ij}$ is the mean phase difference. We measure alignment across all sites by $r=\vert \sum_i e^{i\phi_i}\vert /4$. We also checked envelope thresholds of $0.025,0.10$.

## Exact relations that prevent all four sites from oscillating in phase

At $J=0$, we have $R_0=(1+\cos t)/2$ and $R_{1,2,3}=(1-\cos t)/2$. All pairs have PLV 1, with site 0 in antiphase with the other three. At $t=\pi/2$, for example, all four occupations equal $1/2$.

| Topology | Occupation identities for all $J,t$ | Analytic signal identities |
|:---|:---|:---|
| Open chain | $R_0+R_3=1$ | $u_0=-u_3$ |
| Ring | $R_0+R_2=1$, $R_1=R_3$ | $u_0=-u_2$, $u_1=u_3$ |

The antiphase pair has a phase difference of $\pi$ whenever the envelope is nonzero. Whenever all four phases are defined, $r\le 1/2$ for the open chain and $r=1/2$ for the ring. In the ring, reflection symmetry preserving the initial state also fixes sites $1,3$ in phase.

**Open chain.** The Majorana operators $a_{2j}=(\prod_{\ell<j}X_\ell)Z_j$ and $a_{2j+1}=(\prod_{\ell<j}X_\ell)Y_j$ give $X_j=i a_{2j}a_{2j+1}$ and $Z_jZ_{j+1}=i a_{2j+1}a_{2j+2}$, so $H$ is quadratic. Thus $a_0(t)=Z_0(t)$ is a linear combination of the initial $a_m$. In a computational-basis product state the initial $\langle a_m\rangle$ is nonzero only for $m=0$. The expectation at the left endpoint is proportional to the sign of the initial $\langle Z_0\rangle$. Applying the same argument at the right endpoint using the reflected state gives $\langle Z_0(t)\rangle=-\langle Z_3(t)\rangle$ because the initial endpoint signs are opposite.

**Ring.** With the two-site rotation $P_2$ and complex conjugation $K$ in the computational basis, let $\Theta=P_2(\prod_i Z_i)X_0X_2K$. The operator $X_0X_2$ reverses the sign of every $ZZ$ bond and $\prod_i Z_i$ reverses the transverse-field terms. Hence $\Theta H\Theta^{-1}=-H$. By antiunitarity, $\Theta$ preserves $e^{-itH}$. The operator $\Theta$ preserves the initial state up to a global phase and maps $Z_0$ to $-Z_2$. Therefore $\langle Z_0(t)\rangle=-\langle Z_2(t)\rangle$. Reflection fixing sites 0 and 2 also gives $R_1=R_3$.

## Spread and amplitude in the short window

| $J$ | Open-chain spread | Open-chain amplitude | Ring spread | Ring amplitude |
|---:|---:|---:|---:|---:|
| 0 | 0.32409 | 0.50000 | 0.32409 | 0.50000 |
| 0.2 | 0.31204 | 0.48212 | 0.30607 | 0.47631 |
| 0.5 | 0.26343 | 0.40608 | 0.24259 | 0.38238 |
| 0.7 | 0.23108 | 0.34608 | **0.21726** | 0.32041 |
| 1.0 | **0.21094** | 0.27056 | 0.22444 | 0.29801 |
| 1.5 | 0.25450 | 0.22484 | 0.25503 | 0.29364 |
| 2.0 | 0.31472 | 0.23346 | 0.26636 | 0.27449 |

Among the seven points tested in the short window, the smallest occupation spread occurred at $J=1.0$ for the open chain and $J=0.7$ for the ring. In both cases the mean amplitude was also lower than at $J=0$. For the open chain at $J=2$, the spread returned close to the control value while the two endpoint amplitudes were each about $0.107$.

| Topology and $J$ | Pair $01$ PLV, short window | Pair $01$ PLV, second half | Fraction retained in second half |
|:---|---:|---:|---:|
| Open chain $J=1.0$ | 0.969 | 0.218 | 84.7% |
| Ring $J=0.7$ | 0.990 | 0.584 | 96.5% |

Under both conditions the phase difference of pair $01$ was relatively concentrated in the short window and more dispersed in the second half. The second-half PLV remained lower as the envelope threshold varied from $0.025$ to $0.10$. In the open chain at $J=1$ the second-half fraction retained was also sensitive to this threshold, so the table gives it alongside the PLV.

In the second half for the open chain at $J=0.2$, the occupation spread was $0.0464$, the amplitude was $0.0939$ and only $10.8\%$ of times allowed phase comparisons. The occupations were close and oscillations were weak. Over the full window from $0$ to $8\pi$, the smallest spreads among the seven points were at $J=0.7$ ($0.15132$) for the open chain and $J=0.5$ ($0.15790$) for the ring. The ring at $J=0.7$ was close at $0.15830$.

![Occupation spread, amplitude and phase difference time series for the open chain and ring.](phase-alignment.png)

## Reproduction and numerical checks

Run `python -B run.py` in this directory with NumPy 2 or later. Occupations reconstructed from the eigendecomposition agreed with direct calculations from state-vector probabilities within $1.8\times10^{-15}$. In all cases we checked the complementary occupations and opposite analytic signals to within $1.0\times10^{-14}$. Halving the time step from about $0.002$ changed the occupation spread by at most $1.8\times10^{-8}$, the mean amplitude by at most $7.6\times10^{-8}$ and the minimum pair PLV by at most $7.4\times10^{-4}$.

The file `summary.csv` compares all three windows. The file `results.json` lists PLVs and mean phase differences for every pair, retained fractions and threshold sensitivity. The file `waveforms.csv` gives occupations, envelope amplitudes and phases over the full window at intervals of about $0.02$. Phases are in radians. Absolute pairwise phase differences are in degrees and left blank outside the retained times. Run `python -B plot.py` with Matplotlib installed to regenerate the figure.
