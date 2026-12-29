[日本語](REPORT_ja.md)

# Couplings where the largest four-qubit correlation difference changes pairs

On 10 November 2026 we compared the open chain and ring at the same $J$. As before, we used $\Omega=1$, initial state $\lvert0000\rangle$ and observation window $0\le t\le T=3.688$. The open chain has bonds $01,12,23$ and the ring adds $03$. Every existing bond in either topology has coefficient $J/2$.

We ranked the pairs by the temporal RMS of the difference $\Delta C_{ij}^{AA}(t)=C_{ij,\mathrm{ring}}^{AA}(t)-C_{ij,\mathrm{open}}^{AA}(t)$ combined over all three axes for each pair.

$$
D_{ij}(J)=\sqrt{\frac1T\int_0^T\sum_{A=X,Y,Z}\left(\Delta C_{ij}^{AA}(t)\right)^2\,dt}.
$$

Reflection symmetry gives $D_{01}=D_{23}$ and $D_{02}=D_{13}$. We ranked the two outer pairs individually.

## The leading pair changes in the order $03\to12\to01,23$

| Range of $J$ | Pair with the largest $D_{ij}$ |
|:---|:---|
| $1.000$ to about $1.26765$ | $03$ (bond closing the ring) |
| About $1.26765$ to about $1.57203$ | $12$ (center of the open chain) |
| About $1.57203$ to $2.000$ | $01,23$ (outer pairs of the open chain, tied) |

Pairs in adjacent rows tie at the boundary. Their common RMS is $0.256011$ at the first crossover and $0.265580$ at the second. The outer pairs overtake $03$ at $J\simeq1.37671$. At that point the central pair $12$ has RMS $0.261833$, while each outer pair and $03$ have RMS $0.225547$. Thus $12$ remains in the lead.

By the first crossover the RMS of $03$ had fallen from its starting value ($0.370\to0.256$), while the change for $12$ was $0.262\to0.256$. For $03$ the largest declines were in $XX$ ($0.216\to0.132$) and $ZZ$ ($0.289\to0.195$).

The table gives the RMS by axis at the second crossover. The larger squared $ZZ$ difference of each outer pair offsets its smaller squared differences in $XX,YY$.

| Pair | $XX$ | $YY$ | $ZZ$ |
|:---|---:|---:|---:|
| $01,23$ (each) | 0.115469 | 0.163682 | 0.174378 |
| $12$ | 0.127900 | 0.167821 | 0.161277 |

## $YY$ for the two outer pairs

| $J$ | Temporal RMS of $YY$ difference (each pair) | Positive peak of $\Delta C^{YY}$ |
|---:|---:|---:|
| 1.00 | 0.115045 | +0.094269 |
| 1.23 | 0.100177 | +0.158093 |
| 1.50 | 0.146255 | +0.261579 |
| 1.60 | 0.169911 | +0.296115 |
| 1.80 | 0.199529 | +0.345893 |
| 1.95 | 0.205312 | +0.364453 |
| 2.00 | 0.204814 | +0.367501 |

The temporal RMS of the $YY$ difference fell until $J\simeq1.23$, then rose to about twice its minimum by $J\simeq1.95$. At $J=2$ the RMS decreased slightly while the positive peak continued to grow.

At $J=1.50$ the positive peak occurred at $t=2.203$, with $YY$ values of $-0.189,\ +0.073$ for the open chain and ring, respectively. At $J=2.00$ the peak occurred at $t=1.879$ with values of $-0.230,\ +0.138$. Comparing the respective peak times, the open-chain value became more negative and the ring value more positive, and the peak moved earlier.

![Combined temporal RMS by pair above and temporal RMS of the YY difference for each outer pair below.](crossover.png)

## Reproduction and numerical checks

Run `python -B run.py` in this directory with NumPy 2 or later. We reused the previous eigendecomposition and connected correlation calculation. We sampled 101 points at $J=1.00,1.01,\ldots,2.00$ and bisected the intervals bracketing each crossover. The time step was $0.001$. Crossovers computed at steps of $0.002,0.001,0.0005$ agreed with the $0.001$ reference within $1.6\times10^{-7}$. The pairwise RMS values by axis at $J=1,2$ matched the previous records.

The file `sweep.csv` gives results for all six pairs and three axes at 101 points. The file `results.json` contains the crossovers, grid extrema of $YY$ and numerical checks. Run `python -B plot.py` with Matplotlib installed to regenerate the figure. The ranges where each pair leads and the temporal RMS of $YY$ apply to the specified observation window.
