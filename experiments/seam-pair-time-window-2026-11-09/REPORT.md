[日本語](REPORT_ja.md)

# How the observation window affects the change in the all-pairs integral from four to six qubits

November 9, 2026. As before, we used $\Omega=1$, $J=0.7$, $\lambda=0.5$ (open-chain reference $\lambda=0$), and $\epsilon=0$. Initial state A is $\lvert1000\rangle$ for four qubits and $\lvert100000\rangle$ for six. We define the pair integrals and their sum by

$$
I_{ij}(T)=\int_0^T\sum_{a=x,y,z}\left[C_{ij}^{aa}(t,0.5)-C_{ij}^{aa}(t,0)\right]^2\,dt,
\qquad S(T)=\sum_{i<j}I_{ij}(T).
$$

Here $I_{ij}$ is the contribution before normalization by the total. We used the same eigendecomposition method as before to evolve the system through $t=4.688$, then calculated the integral at each $T$ by cumulative trapezoidal summation. For initial state B, the pair values are the left–right reflection of those for A. Both states give the same $S$ and the same sum for the two matched pairs on opposite sides.

## Which pair contributions fell at $T=3.688$?

We matched the two sites at each end, mapping sites $0,1,2,3$ in the four-qubit system to $0,1,4,5$ in the six-qubit system. We counted separately the nine additional pairs containing either of the two central sites $2,3$ of the six-qubit system. The correspondence $12\to14$ matches positions relative to the ends, so the separation between the sites changes.

| Four-qubit pair | Six-qubit pair | $I_4$ | $I_6$ | Contribution to the decrease, $I_4-I_6$ |
|:---|:---|---:|---:|---:|
| 01 | 01 | 0.070724 | 0.029086 | +0.041638 |
| **02** | **04** | **0.111023** | **0.021517** | **+0.089506** |
| 03 (seam) | 05 (seam) | 0.014125 | 0.014155 | −0.000030 |
| 12 | 14 | 0.008730 | 0.000347 | +0.008383 |
| **13** | **15** | **0.121227** | **0.026164** | **+0.095063** |
| 23 | 45 | 0.034457 | 0.018119 | +0.016339 |
| — | 9 pairs including a central site | — | 0.043993 | −0.043993 |
| All pairs | All pairs | **0.360287** | **0.153382** | **+0.206906** |

In both systems, the pairs matched by $02\to04$ and $13\to15$ have a two-edge path across the seam. Their combined contribution fell ($0.232251\to0.047682$), a drop of $0.184569$ that accounts for **89.20%** of the net decrease. All three channels contributed to the drop, with $XX$ contributing $0.049824$, $YY$ contributing $0.077706$, and $ZZ$ contributing $0.057039$.

The nine additional six-qubit pairs contributed $02$ at $0.004417$, $03$ at $0.003388$, $12$ at $0.007801$, $13$ at $0.005525$, $23$ at $0.000268$, $24$ at $0.002451$, $25$ at $0.003158$, $34$ at $0.000737$, and $35$ at $0.016250$, where each pair label precedes its value. These terms add to $S_6$ and partly offset the decline for the six matched pairs.

We also grouped all pairs at shortest distance two on the ring with the weak link, without matching them individually. Their total decreased ($0.232251\to0.076324$), accounting for **75.36%** of the net decrease. There are two such pairs for four qubits and six for six qubits. The two matched pairs retain a two-edge path across the seam, while their open-chain path grows from two to four edges. This breakdown measures how much each pair contributes to the decrease. How much of each correlation difference the change in path length explains remains a separate question.

## Varying the observation time

We shifted the observation time around the baseline $T=3.688$ by up to $1.0$ in either direction. The last column divides the combined drop for the two pairs across the seam by $S_4-S_6$.

| $T$ | $S_4$ | $S_6$ | $S_4-S_6$ | Drop for the two pairs | Share of net decrease |
|---:|---:|---:|---:|---:|---:|
| 2.688 | 0.102124 | 0.054678 | 0.047446 | 0.046372 | 97.74% |
| 3.188 | 0.207050 | 0.092238 | 0.114812 | 0.105448 | 91.84% |
| **3.688** | **0.360287** | **0.153382** | **0.206906** | **0.184569** | **89.20%** |
| 4.188 | 0.644601 | 0.235927 | 0.408674 | 0.397213 | 97.20% |
| 4.688 | 1.019495 | 0.345454 | 0.674041 | 0.683371 | 101.38% |

On the interval $2.688\le T\le4.688$ with step $0.001$, all 2,001 points had $S_6<S_4$, and the same two pairs showed the largest decreases. They exchanged ranks within $T\in[3.983,3.984]$ and $[4.101,4.102]$. Their combined share ranged from **88.68% to 101.38%**. Where the share exceeded 100%, the other pairs collectively offset part of their drop. For all pairs at distance two on the ring the corresponding share was **75.36% to 88.71%**. The ordering of the seam integrals themselves reversed within $T\in[3.694,3.695]$.

## Numerical checks and reproduction

At the baseline $T=3.688$, the all-pairs integral and seam integral agreed with the previous saved values to within $2.8\times10^{-16}$. Halving the step from $0.001$ to $0.0005$ changed individual pair integrals by at most $3.0\times10^{-8}$ and $S$ by at most $4.7\times10^{-8}$ over all times. We also checked the baseline pair integrals and $S$ by independent sparse-matrix Taylor propagation.

To regenerate `results.json`, run `python -B run.py` in this directory with NumPy 2.0 or later. The script uses the previous experiment directory `endpoint-field-six-qubit-2026-11-09`. The results include the integrals for all pairs and channels at the five tabulated times and differences between matched pairs at intervals in $T$ of $0.01$.
