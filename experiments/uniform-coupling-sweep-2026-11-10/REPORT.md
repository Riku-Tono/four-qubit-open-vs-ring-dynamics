[日本語](REPORT_ja.md)

# Uniform coupling and connected correlation differences between a four-qubit open chain and ring

On 10 November 2026 we used the initial state $\lvert0000\rangle$ and transverse field $\Omega=1$. The open chain has bonds $01,12,23$ and the ring adds $03$. Each bond present in either topology has coefficient $J/2$. We compared the open chain and ring at the same $J$. The Hamiltonian is constant throughout the evolution and the observation window is $0\le t\le3.688$.

$$
H=\frac{\Omega}{2}\sum_i X_i+\frac J2\sum_{(i,j)\,\in\,\text{bonds}} Z_i Z_j,\qquad
C_{ij}^{AA}=\langle A_i A_j\rangle-\langle A_i\rangle\langle A_j\rangle,\qquad
\Delta C_{ij}^{AA}=C_{ij,\mathrm{ring}}^{AA}-C_{ij,\mathrm{open}}^{AA}.
$$

We measured the magnitude for each pair and axis using $\sqrt{T^{-1}\int_0^T(\Delta C)^2\,dt}$. The combined temporal RMS is the square root of the sum of the 18 squared RMS values. For each axis we combined its six components in the same way. The percentages in the tables give each pair’s share of the sum of squares across all 18 components. We identified peaks on the saved grid with spacing $0.001$.

## Three coupling strengths

| $J$ | Combined RMS | XX RMS | YY RMS | ZZ RMS | Share of $03$ | Combined share of $01,12,23$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.7 | 0.612960 | 0.353766 | 0.271491 | 0.420550 | 45.12% | 28.44% |
| 1.0 | 0.605844 | 0.339735 | 0.290833 | 0.408709 | 37.31% | 36.41% |
| 2.0 | 0.522045 | 0.273532 | 0.354133 | 0.268889 | 8.17% | 80.02% |

Across these three points, increasing $J$ lowered the combined temporal RMS but raised the YY RMS. ZZ contributed the largest share of the sum of squares at $J=0.7,1.0$. At $J=2.0$, YY contributed the largest share (46.02%). The leading pair was $03$ at $J=0.7,1.0$, while the reflection-related pairs $01,23$ tied for the lead at $J=2.0$.

## Pairwise differences at $J=2$

| Pair | XX RMS | YY RMS | ZZ RMS | Share of the sum of squares across all 18 components |
|:---|---:|---:|---:|---:|
| 01, 23 (each) | **0.155102** | **0.204814** | 0.119619 | 29.47% each |
| 02, 13 (each) | 0.049752 | 0.058748 | 0.100803 | 5.90% each |
| 03 (bond closing the ring) | 0.087770 | 0.096805 | 0.072138 | 8.17% |
| 12 (central bond) | 0.118542 | 0.158867 | **0.134750** | 21.08% |

The table gives the signed difference of largest absolute magnitude for each axis.

| Axis | Pair | $t$ | Open-chain $C$ | Ring $C$ | $\Delta C$ |
|:---|:---|---:|---:|---:|---:|
| XX | 12 | 3.168 | −0.114992 | +0.133875 | +0.248867 |
| YY | 01, 23 | 1.879 | −0.229986 | +0.137515 | +0.367501 |
| ZZ | 12 | 3.657 | +0.363762 | +0.052266 | −0.311496 |

For the central pair $12$, the ZZ difference was still $-0.311062$ at the end of the interval, $t=3.688$. At the same endpoint, the YY difference for each of $01,23$ was $-0.185583$, opposite in sign to its positive peak.

At $t=3.301$, when the combined distance was largest, the open-chain occupations were $0.10926$ at the ends and $0.11272$ at the central sites. All ring sites had occupation $0.07517$. With a difference of about $0.00346$ between endpoint and central occupations in the open chain, the combined connected correlation distance reached $0.807011$.

![Signed connected correlation differences at J = 2. The columns show XX, YY and ZZ. The rows group pairs into four classes by reflection symmetry.](j2-waveforms.png)

## Reproduction and numerical checks

Run `python -B run.py` in this directory with NumPy 2 or later. We diagonalized the 16-dimensional Hamiltonian and reused the connected correlation calculation in `endpoint-field-six-qubit-2026-11-09/run.py`. The file `results.json` gives the temporal RMS, signed peak, connected correlations for both topologies at the peak and difference at the end of the interval for all 18 components. The file `waveforms.csv` contains correlation waveforms for both topologies sampled at intervals of $0.002$. Run `python -B plot.py` with Matplotlib installed to regenerate the figure.

Across all three conditions, state norm errors and correlation symmetry residuals under open-chain reflection and ring rotation were below $1.4\times10^{-15}$. Halving the trapezoidal integration step from $0.002$ to $0.001$ changed the RMS values by pair and axis by at most $7.5\times10^{-8}$. The combined distance at $J=0.7,\ t=3.462$ agreed with the earlier Trotter calculation within $3.4\times10^{-8}$.
