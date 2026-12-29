[日本語](REPORT_ja.md)

# Scaling of the seam share with antiparallel endpoint fields

November 9, 2026. We successively halved the antiparallel perturbation $\epsilon(X_0-X_3)$ from the previous experiment to see how closely the difference between initial states followed suit when both used the same sign of the perturbation.

We used the same four qubits, $\Omega=1$, $J=0.7$, $\lambda=0.5$ (reference $\lambda=0$), and integration interval $0\le t\le3.688$. The initial states were $A=|1000\rangle$ and $B=|0100\rangle$. We applied the same perturbation to the weak-link and reference systems in each of the six cases $\epsilon=\pm0.05,\pm0.025,\pm0.0125$. The quantities $Q_A,Q_B$ denote $Q_{03}$ for the two initial states. We computed them by trapezoidal integration of the squared differences in connected correlations over six pairs and three channels. The table and figure use $\Delta t=0.001$.

## Difference between initial states at the same field sign

We define $\Delta Q(\epsilon)=Q_A(\epsilon)-Q_B(\epsilon)$.

| $\lvert\epsilon\rvert$ | $\Delta Q(+\lvert\epsilon\rvert)$ | $\Delta Q(-\lvert\epsilon\rvert)$ | $\Delta Q/\epsilon$, both signs | Absolute difference relative to the previous row |
|---:|---:|---:|---:|---:|
| 0.0500 | +0.05751165968 | −0.05751165968 | 1.150233194 | — |
| 0.0250 | +0.03034506705 | −0.03034506705 | 1.213802682 | 52.76% |
| 0.0125 | +0.01537486595 | −0.01537486595 | 1.229989276 | 50.67% |

The increment in $\Delta Q/\epsilon$ fell from $0.06357$ to $0.01619$, about a fourfold decrease. The sign-reversal symmetry makes $\Delta Q$ odd, so this behavior is consistent with the expansion $\Delta Q/\epsilon=a+b\epsilon^2+O(\epsilon^4)$ near the origin. Extrapolating the two smallest field magnitudes in $\epsilon^2$ gives the slope estimate $a\approx1.2354$.

![Same-sign difference divided by epsilon above and sign-reversal error below](q03-scaling.png)

## Sign reversal and numerical checks

With opposite signs, the maximum of $\lvert Q_A(\epsilon)-Q_B(-\epsilon)\rvert$ was $1.08\times10^{-15}$, consistent with the exact symmetry relation. The lower panel shows the sign-reversal error.

Halving the integration step from $0.002$ to $0.001$ changed $\Delta Q$ by at most $2.19\times10^{-8}$ and $\Delta Q/\epsilon$ by at most $4.47\times10^{-7}$. For $\lvert\epsilon\rvert=0.05$, all four values of $Q_{03}$ matched the previous saved values in double precision. An independent time-evolution calculation in JavaScript also confirmed the same-sign differences in the table.

To reproduce the results, run `python run.py` in this directory with NumPy 2.0 or later and Matplotlib installed. Keep the previous experiment directory alongside this one so the script can reuse its Hamiltonian and observable functions. The file `results.json` contains $Q_A,Q_B$ for each sign and both integration steps.
