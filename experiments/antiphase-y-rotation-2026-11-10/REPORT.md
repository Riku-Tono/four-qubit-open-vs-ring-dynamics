[日本語](REPORT_ja.md)

# $Y$-axis rotation at site 0 and the antiphase constraint

We apply $R_y(\theta)=e^{-i\theta Y/2}$ only to site 0 of the initial state. The sites are numbered $0,1,2,3$ from left to right. We use the same transverse-field Ising Hamiltonian and occupations as in the [previous test](../antiphase-constraints-2026-11-10/REPORT.md).

$$
H=\frac{\Omega}{2}\sum_{j=0}^3 X_j+\frac{J}{2}\sum_{(j,k)\in E}Z_jZ_k,
\qquad R_j(t)=\frac{1-\langle Z_j\rangle_t}{2}.
$$

The open chain has edges $01,12,23$ and the ring adds $30$. Writing $c=\cos(\theta/2)$ and $s=\sin(\theta/2)$, the rotated state is

$$
\lvert\psi_\theta\rangle=c\lvert1000\rangle-s\lvert0000\rangle,
\qquad \langle X_0\rangle=-\sin\theta,\quad
\langle Y_0\rangle=0,\quad
\langle Z_0\rangle=-\cos\theta .
$$

## Conditions behind the original identity

**Open chain.** Previously, only the left-end Majorana operator $a_0=Z_0$ had a nonzero initial expectation. After rotation, $a_2=X_0Z_1$ also has $\langle a_2\rangle=-\sin\theta$. Among the strings starting from the right endpoint, only $Z_3$ still has a nonzero initial expectation, $+1$. With the Majorana evolution matrix $F(t)=e^{Mt}$ from the previous study, reflection symmetry gives the same factor $F_{00}(t)$ at the right endpoint, so $R_3(t;\theta)=R_3(t;0)$. The exact signed residual is

$$
\delta_{03}(t)=R_0(t)+R_3(t)-1
=-s^2F_{00}(t)+\frac{\sin\theta}{2}F_{02}(t).
$$

**Ring.** Recall the antiunitary operator $\Theta=P_2(\prod_j Z_j)X_0X_2K$. From $\Theta\lvert1000\rangle=-\lvert1000\rangle$ and $\Theta\lvert0000\rangle=\lvert1010\rangle$ we obtain

$$
\Theta\lvert\psi_\theta\rangle=-c\lvert1000\rangle-s\lvert1010\rangle .
$$

For a small nonzero rotation, this maps the state to a different ray, breaking the initial-state invariance used previously. Reflection exchanging sites 1 and 3 preserves both the Hamiltonian and the rotated state, so $R_1(t)=R_3(t)$ still holds exactly.

**Residual.** In fact $\delta_{0k}(0)=-\sin^2(\theta/2)$, so the sum starts below one for all nonzero angles tested in both topologies. Evaluating the Heisenberg equation $\ddot Z_i=-\Omega^2Z_i+\Omega J X_i\sum_{j\sim i}Z_j$ in the initial state gives

$$
\delta_{0k}(t)=-s^2+
\frac{\Omega^2(1-\cos\theta)+d_0\Omega J\sin\theta}{4}t^2+O(t^4)
$$

Here the degree of site 0 is $d_0=1$ for the open chain and $d_0=2$ for the ring. The Hamiltonian and initial state are real in the computational basis, so the occupations are even functions of $t$. For $J\ne0$, the initial offset is quadratic in the angle and the subsequent time dependence contains a term linear in the angle.

**Control at $J=0$.** We have $R_0=(1+\cos\theta\cos\Omega t)/2$ and $R_{1,2,3}=(1-\cos\Omega t)/2$, so $\delta_{0k}(t)=-s^2\cos\Omega t$. For small angles, only the amplitude of site 0 changes, by a factor of $\cos\theta$. The temporal RMS of the standard deviation across the four sites changes by a factor of $\cos^2(\theta/2)$. Pairs containing site 0 have a phase difference of $180^\circ$ and all other pairs have $0^\circ$. The phase-locking value (PLV) stays at 1 for every pair.

## Simulation settings and metrics

We used $\Omega=1$ and fixed the coupling at $J=0.7$ for both interacting systems, with $J=0$ as a control. The rotation angles were $\theta=0,0.025,0.05,0.10,0.20$ rad. We evaluated the short window $0\le t\le3.688$, long window $0\le t\le8\pi$ and extended window $0\le t\le256$ at intervals of about 0.002 including both endpoints. The spacing is a sampling interval because we evaluate each time directly from the eigendecomposition.

- We report the maximum absolute value and temporal RMS of the occupation residual $\delta_{0k}=R_0+R_k-1$, with $k=3$ for the open chain and $k=2$ for the ring.
- The spread is the temporal RMS of the standard deviation across the four sites at each time. The amplitude $A_i$ is half the difference between the maximum and minimum occupation of each site within the window.
- To form the analytic signal $u_i$ we doubled the positive-frequency components of the energy-gap expansion of the occupation and removed the zero-frequency component. The phase is $\phi_i=\arg u_i$. The main analysis retains times when all sites satisfy $\vert u_i\vert \ge0.05$. We also saved results for thresholds $0.025,0.10$ and for the intersection of retained times before and after rotation. [Analytic-signal definition of phase, Rosenblum et al. (1996)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.76.1804)
- For pair $ij$, the circular mean phase difference is the argument of $L_{ij}=\langle e^{i(\phi_i-\phi_j)}\rangle$ and the PLV is $\vert L_{ij}\vert$. To distinguish proximity to $0^\circ$ from proximity to $180^\circ$, we also report the time average of the absolute wrapped phase difference. For phase alignment across all four sites, we compare the time average of $r=\vert \sum_i e^{i\phi_i}\vert /4$.

## Occupation residuals, spread and amplitudes

Each cell gives the maximum absolute residual in the short / long / extended windows. For the control this maximum equals $\sin^2(\theta/2)$ for either topology and every window.

| $\theta$ (rad) | $J=0$ | Open chain $J=0.7$ | Ring $J=0.7$ |
|---:|---:|---:|---:|
| 0 | $<10^{-13}$ | $<10^{-13}$ | $<10^{-13}$ |
| 0.025 | 0.000156 | 0.006802／0.008140／0.010051 | 0.009560／0.009560／0.010060 |
| 0.050 | 0.000625 | 0.013654／0.016316／0.019983 | 0.019058／0.019058／0.020040 |
| 0.100 | 0.002498 | 0.027502／0.032760／0.039467 | 0.037850／0.037850／0.039738 |
| 0.200 | 0.009967 | 0.055730／0.065893／0.076749 | 0.074495／0.074495／0.077940 |

In the coupled systems the residual was approximately proportional to the angle over this range. At $J=0.7,\theta=0.20$ the signed residual changed from negative to positive between $t=0.514$ and $0.516$ for the open chain and between $t=0.374$ and $0.376$ for the ring. By continuity, each interval contains a time when the sum returns to one.

The table gives the site amplitudes and spread at $J=0.7$. Amplitudes appear in order from site 0 to site 3.

| Topology | Window | $\theta$ | Spread | $(A_0,A_1,A_2,A_3)$ |
|:---|:---|---:|---:|:---|
| Open chain | Short | 0 | 0.23108 | (0.3728, 0.3255, 0.3133, 0.3728) |
| Open chain | Short | 0.025 | 0.23120 | (0.3716, 0.3259, 0.3132, 0.3728) |
| Open chain | Short | 0.050 | 0.23125 | (0.3703, 0.3262, 0.3130, 0.3728) |
| Open chain | Short | 0.100 | 0.23119 | (0.3675, 0.3269, 0.3128, 0.3728) |
| Open chain | Short | 0.200 | 0.23034 | (0.3609, 0.3281, 0.3125, 0.3728) |
| Open chain | Long | 0 | 0.15132 | (0.4505, 0.3889, 0.3879, 0.4505) |
| Open chain | Long | 0.025 | 0.15156 | (0.4504, 0.3878, 0.3871, 0.4505) |
| Open chain | Long | 0.050 | 0.15177 | (0.4499, 0.3866, 0.3863, 0.4505) |
| Open chain | Long | 0.100 | 0.15210 | (0.4482, 0.3842, 0.3847, 0.4505) |
| Open chain | Long | 0.200 | 0.15237 | (0.4416, 0.3811, 0.3817, 0.4505) |
| Ring | Short | 0 | 0.21726 | (0.3064, 0.3344, 0.3064, 0.3344) |
| Ring | Short | 0.025 | 0.21805 | (0.3061, 0.3353, 0.3064, 0.3353) |
| Ring | Short | 0.050 | 0.21880 | (0.3059, 0.3362, 0.3064, 0.3362) |
| Ring | Short | 0.100 | 0.22015 | (0.3051, 0.3380, 0.3063, 0.3380) |
| Ring | Short | 0.200 | 0.22227 | (0.3027, 0.3412, 0.3062, 0.3412) |
| Ring | Long | 0 | 0.15830 | (0.4104, 0.3975, 0.4104, 0.3975) |
| Ring | Long | 0.025 | 0.15862 | (0.4107, 0.3967, 0.4118, 0.3967) |
| Ring | Long | 0.050 | 0.15890 | (0.4108, 0.3980, 0.4132, 0.3980) |
| Ring | Long | 0.100 | 0.15937 | (0.4106, 0.4005, 0.4159, 0.4005) |
| Ring | Long | 0.200 | 0.15989 | (0.4085, 0.4049, 0.4209, 0.4049) |

In the control, as $\theta=0\to0.20$ the amplitude of site 0 changed as $0.5000\to0.4900$ while the other three stayed at $0.5000$. The spread changed as $0.32409\to0.32086$ in the short window and $0.30619\to0.30313$ in the long window. With coupling, for example, in the short ring window the amplitude of site 0 decreased while the amplitudes of sites 1 and 3 and the spread increased. In both topologies the spread at $\theta=0.20$ exceeded its unrotated value in the long and extended windows.

## Phase differences and PLV for all pairs

For $J=0.7$, the table reports circular mean phase difference in degrees / PLV. Each column compares $\theta=0\to0.20$. The angles $180^\circ$ and $-180^\circ$ represent the same direction. [phases.csv](phases.csv) lists all angles, windows and controls.

| Topology | Pair | Short window | Long window |
|:---|:---|:---|:---|
| Open chain | 01 | 179.5 / 1.000 → 168.3 / 0.982 | −100.0 / 0.367 → −101.3 / 0.366 |
| Open chain | 02 | −162.8 / 0.976 → −170.9 / 0.992 | −143.2 / 0.692 → −155.1 / 0.698 |
| Open chain | 03 | 180.0 / 1.000 → 171.9 / 0.996 | 180.0 / 1.000 → 177.1 / 0.974 |
| Open chain | 12 | 17.7 / 0.972 → 20.6 / 0.951 | −43.0 / 0.560 → −45.4 / 0.580 |
| Open chain | 13 | 0.5 / 1.000 → 3.6 / 0.994 | −80.0 / 0.367 → −84.3 / 0.474 |
| Open chain | 23 | −17.2 / 0.976 → −17.2 / 0.977 | −36.8 / 0.692 → −32.3 / 0.748 |
| Ring | 01 | 165.9 / 0.990 → 155.7 / 0.976 | −163.7 / 0.613 → −167.1 / 0.601 |
| Ring | 02 | 180.0 / 1.000 → 171.2 / 0.998 | 180.0 / 1.000 → 175.4 / 0.991 |
| Ring | 03 | 165.9 / 0.990 → 155.7 / 0.976 | −163.7 / 0.613 → −167.1 / 0.601 |
| Ring | 12 | 14.1 / 0.990 → 15.4 / 0.987 | −16.3 / 0.613 → −19.3 / 0.603 |
| Ring | 13 | 0.0 / 1.000 → 0.0 / 1.000 | 0.0 / 1.000 → 0.0 / 1.000 |
| Ring | 23 | −14.1 / 0.990 → −15.4 / 0.987 | 16.3 / 0.613 → 19.3 / 0.603 |

Deviations of opposite sign can cancel in the circular mean, so we also checked the absolute wrapped phase difference for the original antiphase pair. At $\theta=0.20$, in short / long / extended window order, the mean absolute phase differences were $171.9^\circ/170.3^\circ/173.0^\circ$ for the open chain and $171.2^\circ/172.5^\circ/173.5^\circ$ for the ring. The corresponding PLVs were $0.996/0.974/0.986$ and $0.998/0.991/0.989$. Strong near-antiphase locking persists after the exact equality breaks down. The preexisting reflection symmetry accounts for the in-phase behavior of pair $13$ in the ring.

At threshold $0.05$ and using only times retained both before and after rotation, the changes at $\theta=0.20$ in the four-site alignment measure $r$ were $-0.00442/+0.00476/-0.00667$ for the open chain and $+0.01673/-0.00359/+0.00489$ for the ring in short / long / extended window order. For example, alignment in the ring increased in the short window ($0.5000\to0.5167$) but decreased in the long window ($0.5000\to0.4964$). When retained times were selected separately at each angle, varying the threshold over $0.025,0.05,0.10$ preserved the sign of the change for each ring window. In the long open-chain window, the sign depended on the threshold. At the main threshold, the fractions of all times retained in the long window changed as $70.6\%\to60.8\%$ for the open chain and $94.8\%\to93.2\%$ for the ring.

## Window-edge effects on phase extraction

We subtracted the known zero-frequency component from the same occupation samples and formed the imaginary part of an analytic signal by applying a finite-window FFT Hilbert transform. Because the FFT periodically joins the ends of the window, we omitted the right endpoint on a uniform grid and compared both methods at identical times. We kept only times when all sites passed the envelope threshold $0.05$ under both methods. [FFT definition of the analytic signal, SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.hilbert.html)

The comparison is for $\theta=0.20,\ J=0.7$. For each interval we averaged the absolute circular error in the instantaneous phase difference and report the largest such average across pairs. The edges comprise the first and last 10% of the window, and the center is the remaining 80%.

| Topology | Window | Phase difference error at edges | Phase difference error at center | Maximum PLV difference over full window |
|:---|:---|---:|---:|---:|
| Open chain | Short | $23.49^\circ$ | $11.67^\circ$ | 0.02793 |
| Open chain | Long | $8.14^\circ$ | $3.99^\circ$ | 0.01348 |
| Open chain | Extended | $2.16^\circ$ | $0.17^\circ$ | 0.00104 |
| Ring | Short | $18.81^\circ$ | $14.86^\circ$ | 0.04930 |
| Ring | Long | $5.87^\circ$ | $5.58^\circ$ | 0.01286 |
| Ring | Extended | $8.77^\circ$ | $0.47^\circ$ | 0.00260 |

Even after removing the edges, the finite-window FFT left mean phase difference errors of up to $14.86^\circ$ in the center of the short window. For the control at $J=0$, the long window spans exactly four periods and the analytic signals agreed within $5.89\times10^{-15}$. In the short control window all sites acquired the same absolute phase shift, preserving pairwise phase differences. The main phase analysis uses the energy-gap analytic signal defined before cutting out the windows, so differences between windows reflect differences in the times included.

## Reproduction and numerical checks

Run the following commands at the repository root using NumPy 2.3.5.

    python -B experiments/antiphase-y-rotation-2026-11-10/run.py
    python -B experiments/antiphase-y-rotation-2026-11-10/endpoint_audit.py

Occupations reconstructed from energy gaps agreed with direct state-vector calculations within $1.66\times10^{-14}$ and with the analytic expressions at $J=0$ within $1.21\times10^{-13}$. The change in $R_3$ under rotation for the open chain was at most $4.33\times10^{-15}$, and $R_1-R_3$ in the ring was at most $7.55\times10^{-14}$ in absolute value. Across all conditions, halving the sampling interval to about 0.001 changed the maximum residual by at most $5.0\times10^{-8}$, site amplitudes by at most $9.3\times10^{-8}$, PLV by at most $1.1\times10^{-4}$ and circular mean phase difference by at most $0.021^\circ$.

[results.json](results.json) contains residuals, amplitudes, spread, phases, threshold sensitivity and comparisons at common times for all conditions. [endpoint-audit.json](endpoint-audit.json) contains the window-edge checks for every condition.
