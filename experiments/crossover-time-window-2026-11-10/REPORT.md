[日本語](REPORT_ja.md)

# When the outer pairs overtake the central pair

On 10 November 2026 we compared a four-qubit open chain and ring at the same $J$, with transverse field $\Omega=1$ and initial state $\lvert0000\rangle$. The open chain has bonds $01,12,23$ and the ring adds $03$. Every existing bond has coefficient $J/2$. The reference observation window ends at $T=3.688$. The outer pairs $01,23$ give identical results by reflection symmetry. We consider each pair separately.

For each axis, define the connected correlation difference as $\Delta C_{ij}^{AA}=C_{ij,\mathrm{ring}}^{AA}-C_{ij,\mathrm{open}}^{AA}$. To locate intervals where an outer pair exceeds the central pair, we integrated the difference

$$
g_A(t,J)=(\Delta C_{01}^{AA})^2-(\Delta C_{12}^{AA})^2,\qquad
G_A(a,b;J)=\frac{1}{T}\int_a^b g_A(t,J)\,dt.
$$

We normalized all subinterval integrals by the same $T$. Summing over all intervals and three axes gives the difference $D_{01}^2-D_{12}^2$ between the squared combined RMS values from the previous study. Positive values favor the outer pairs.

## The outer pairs gain their $ZZ$ advantage between $t=2$ and $3$ at the crossover

| Time interval | $ZZ$ contribution at $J=1.55$ | $ZZ$ contribution at $J=1.572027$ | $ZZ$ contribution at $J=1.60$ | Change in three-axis total for $J=1.55\to1.60$ |
|:---|---:|---:|---:|---:|
| 0–1 | +0.000003 | +0.000003 | +0.000003 | +0.000309 |
| 1–2 | +0.001278 | +0.001354 | +0.001444 | +0.001094 |
| 2–3 | +0.005091 | **+0.004887** | +0.004593 | −0.000761 |
| 3–3.688 | −0.001668 | −0.001846 | −0.002101 | **+0.003178** |
| Full interval | +0.004704 | +0.004397 | +0.003939 | +0.003821 |

At $t=2.25$, the ring has $C^{ZZ}$ equal to $0.180601$ for both the central and outer pairs. In the open chain the central value $0.180453$ was close to the ring value, while the outer value was $0.329534$. Thus the ring minus open-chain differences were $-0.148933$ for an outer pair and $+0.000148$ for the central pair. After $t\simeq3.028$ the central pair has the larger squared $ZZ$ difference, partially offsetting the advantage the outer pairs gained in the middle of the window.

## The $XX,YY$ deficits shrink across the crossover

| $J$ | Full-window $XX$ contribution | Full-window $YY$ contribution | Full-window $ZZ$ contribution | Three-axis total |
|---:|---:|---:|---:|---:|
| 1.55 | −0.003883 | −0.002577 | +0.004704 | −0.001755 |
| 1.572027 | −0.003025 | −0.001372 | +0.004397 | ≈0 |
| 1.60 | −0.001963 | +0.000090 | +0.003939 | +0.002065 |

At the crossover the positive $ZZ$ contribution offsets the negative contributions from $XX,YY$. Over $J=1.55\to1.60$ the $ZZ$ advantage shrinks by $0.000766$, while the $XX,YY$ contributions increase by $0.001920,\ 0.002666$, respectively. About 83% of the total three-axis gain of $0.003821$ comes from the interval $t=3$ to $3.688$, where the gain in $YY$ is particularly large.

For the temporal RMS of $YY$ alone, the outer pairs overtake the central pair at **$J\simeq1.598245$**. Their common RMS there is about $0.169532$. The value of $J$ is about $0.0262$ higher than at the three-axis crossover.

## Dependence on the observation window

| End time $T$ | Sequence of leading pairs from $J=1$ to $2$ | Crossover values of $J$ |
|---:|:---|:---|
| 2.688 | $03\to01,23$ | 1.4851 |
| 3.188 | $03\to12\to01,23$ | 1.4214, 1.5308 |
| 3.588 | $03\to12\to01,23$ | 1.2901, 1.5742 |
| 3.688 | $03\to12\to01,23$ | 1.2677, 1.5720 |
| 3.788 | $03\to12\to01,23$ | 1.2492, 1.5747 |
| 4.188 | $03\to12\to01,23$ | 1.1970, 1.5947 |
| 4.688 | $03\to12\to01,23\to12$ | 1.1276, 1.6352, 1.8019 |

Moving the endpoint $T=3.688$ by $0.1$ in either direction shifts the crossover from the central pair to the outer pairs by about $0.0021$ to $0.0027$. Larger changes can alter the sequence of leading pairs. For example, at $T=2.688$ the central and outer pairs tie at $J\simeq1.3777$, but $03$ still leads there. The table ranks differences in correlations integrated over finite windows.

![ZZ waveforms and cumulative differences of squares at the reference crossover, and leading pairs by end time.](timing-and-window.png)

## Reproduction and numerical checks

Run `python -B run.py` in this directory with NumPy 2 or later. We reused the existing 16-dimensional eigendecomposition and connected correlation calculation. The grid covers $J=1.00$ to $2.00$ in steps of $0.01$ and $T=2.688$ to $4.688$ in steps of $0.02$. At each endpoint in the table, we bisected the intervals between adjacent values of $J$ where the leading pair changed. We refined the $YY$ crossover in the same way.

Halving the time step for trapezoidal integration from $0.001$ to $0.0005$ changed individual interval contributions by at most $4.0\times10^{-9}$. The $YY$ crossovers agreed within the bisection tolerance of $5\times10^{-8}$. The three-axis crossover for the reference window matched the previous calculation.

The file `waveforms.csv` contains the $ZZ$ waveforms for both topologies, differences of squares by axis and cumulative contributions. The file `windows.csv` records rankings and RMS values on the observation-window grid. The file `results.json` gives the breakdown at the reference crossover, a list of crossovers and numerical checks. Run `python -B plot.py` with Matplotlib installed to regenerate the figure.
