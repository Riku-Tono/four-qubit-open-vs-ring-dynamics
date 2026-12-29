[日本語](REPORT_ja.md)

# Endpoint fields and antiunitary symmetry in a four-qubit system

November 9, 2026. We compared transverse fields at the endpoints that preserve the antiunitary symmetry of §17.1 with fields that break it. We checked the short-time expansion of the occupations and tested whether the difference also appears in the integrated seam share.

## Setup and method

We retained $\Omega=1$, $J=0.7$, and $0\le t\le3.688$ from the earlier study. The main calculation used $\lambda=0.5$ and the reference used $\lambda=0$. We started from $A=|1000\rangle$ and $B=|0100\rangle$. Both values of $\lambda$ received the same perturbation, with $\epsilon(X_0+X_3)$ for parallel fields and $\epsilon(X_0-X_3)$ for antiparallel fields. We used $\epsilon=\pm0.05$.

We diagonalized the 16 × 16 real symmetric Hamiltonian in double precision and evaluated the state directly from the eigendecomposition at each time. We sampled uniform grids with spacings $\Delta t=0.002$ and $0.001$ and used the trapezoidal rule to compute $Q_{03}$ on each grid. The values and figures below use the finer grid.

## Occupation residual

We define $R_C(t)=\langle n_0\rangle_A(t)+\langle n_3\rangle_B(t)-1$ with $n_i=(1-Z_i)/2$. For parallel fields, $R_C(t)=0$ holds exactly. For antiparallel fields, we predicted $R_C(t)=-2\Omega\epsilon t^2+O(t^4)$.

![Occupation residual and theoretical short-time curves](occupation.png)

The table shows convergence at $\lambda=0.5$ as we repeatedly halve the observation time.

| $t$ | $R_C/t^2$, $\epsilon=+0.05$ | $R_C/t^2$, $\epsilon=-0.05$ | Maximum absolute deviation from the predicted coefficient |
|---:|---:|---:|---:|
| 0.160 | −0.099335949 | +0.099335949 | 6.64e−4 |
| 0.080 | −0.099833597 | +0.099833597 | 1.66e−4 |
| 0.040 | −0.099958375 | +0.099958375 | 4.16e−5 |
| 0.020 | −0.099989592 | +0.099989592 | 1.04e−5 |
| 0.010 | −0.099997398 | +0.099997398 | 2.60e−6 |
| 0.005 | −0.099999350 | +0.099999349 | 6.51e−7 |

The predicted coefficients are −0.1 and +0.1, respectively. The error fell by a factor of about four with each halving, consistent with $R_C/t^2=-2\Omega\epsilon+O(t^2)$.

## Two comparisons of the seam share

We computed the connected correlations $C_{ij}^{aa}=\langle\sigma_i^a\sigma_j^a\rangle-\langle\sigma_i^a\rangle\langle\sigma_j^a\rangle$ for each pair and each axis $a=x,y,z$. Following §14, we squared the differences between $\lambda=0.5$ and $0$ and divided the time integral for pair $03$ by the time integral over all six pairs and three channels. The threshold used for the pointwise weight $w_{03}$ is $10^{-8}$. We applied no threshold to the integral.

![Sign-reversal error and same-sign difference for antiparallel fields](q03-comparisons.png)

| Antiparallel field $\epsilon$ | $Q_{03}^{A}(\epsilon)$ | $Q_{03}^{B}(\epsilon)$ | Same-sign difference $A-B$ | $\lvert Q_{03}^A(\epsilon)-Q_{03}^B(-\epsilon)\rvert$ |
|---:|---:|---:|---:|---:|
| −0.05 | 0.0175213371 | 0.0750329967 | −0.0575116597 | 8.33e−16 |
| +0.05 | 0.0750329967 | 0.0175213371 | +0.0575116597 | 4.44e−16 |

The sign-reversed comparison agrees with the exact symmetry relation. The same-sign differences are observations for these parameters. For parallel fields, we also verified $Q_{03}^{A}(\epsilon)=Q_{03}^{B}(\epsilon)$, with a maximum absolute difference of 2.08e−15.

## Numerical checks

| Check | Maximum absolute value |
|---|---:|
| Parallel fields, $\lvert R_C\rvert$ at $\lambda=0.5$ | 2.78e−15 |
| Parallel fields, $\lvert R_C\rvert$ at $\lambda=0$ | 1.33e−15 |
| Deviation of the state norm from 1 across all cases and both grids | 1.55e−15 |
| Change in state amplitudes and $R_C$ at shared times, $\Delta t=0.002\to0.001$ | 0 (identical in double precision) |
| Change in $Q_{03}$ across all cases, $\Delta t=0.002\to0.001$ | 3.90e−8 |

Because we evaluated the state directly at each time, halving the step tests sampling and trapezoidal integration. An independent fourth-order Runge–Kutta calculation in JavaScript reproduced $Q_{03}$ for antiparallel fields to within about $5\times10^{-14}$.

To reproduce the results, run `python run.py` in this directory with NumPy 2.0 or later and Matplotlib installed. The original run used Python 3.14.5, NumPy 2.5.0, and Matplotlib 3.11.1. The file `results.json` contains the checks for each case.
