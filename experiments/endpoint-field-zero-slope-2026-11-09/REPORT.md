[日本語](REPORT_ja.md)

# Linear response of the seam share

November 9, 2026. We used four qubits with $\Omega=1$, $J=0.7$, $\lambda=0.5$ (reference $\lambda=0$), and integration interval $0\le t\le3.688$. We applied the antiparallel endpoint perturbation $\epsilon(X_0-X_3)$ to both systems and added the two field magnitudes $\lvert\epsilon\rvert=0.00625,0.003125$. For initial states A and B, $Q_A,Q_B$ refer to the respective values obtained from $A=|1000\rangle$ and $B=|0100\rangle$ for the seam share $Q_{03}$. We reused the eigendecomposition method for time evolution and trapezoidal integration of the connected-correlation differences over six pairs and three channels.

## Extrapolating the same-sign difference to zero field

We define $\Delta Q(\epsilon)=Q_A(\epsilon)-Q_B(\epsilon)$. The table and figure use the previous integration step $\Delta t=0.001$. Recalculating the three earlier points reproduced the saved values in double precision. Negative $\epsilon$ reverses the sign of $\Delta Q$. The plot shows the average of $\Delta Q/\epsilon$ over both signs.

| $\lvert\epsilon\rvert$ | $\epsilon^2$ | $\Delta Q$ for positive $\epsilon$ | $\Delta Q/\epsilon$, both signs |
|---:|---:|---:|---:|
| 0.050000 | 2.5e−3 | 0.057511659680 | 1.150233194 |
| 0.025000 | 6.25e−4 | 0.030345067045 | 1.213802682 |
| 0.012500 | 1.5625e−4 | 0.015374865953 | 1.229989276 |
| 0.006250 | 3.90625e−5 | 0.007712839001 | 1.234054240 |
| 0.003125 | 9.765625e−6 | 0.003859598828 | 1.235071625 |

![All five points and a close-up of the three nearest the origin](q03-zero-slope.png)

Sign reversal gives $\Delta Q(-\epsilon)=-\Delta Q(\epsilon)$. When we plot $\Delta Q/\epsilon$ against $x=\epsilon^2$, the intercept at $x=0$ therefore estimates $\Delta Q'(0)$.

| Extrapolation method | Intercept ($\Delta t=0.001$) | Intercept ($\Delta t=0.0005$) |
|---|---:|---:|
| Linear, nearest two points | 1.235410753 | 1.235410865 |
| Linear, nearest three points | 1.235409991 | 1.235410103 |
| Quadratic, nearest three points (shown) | 1.235410855 | 1.235410967 |
| Quadratic, all five points | 1.235410888 | 1.235411000 |

Over this range, we estimate $\Delta Q'(0)\approx1.23541$. Halving the integration step changed both $\Delta Q/\epsilon$ and the intercepts by at most about $1.12\times10^{-7}$. As an independent check, we differentiated the matrix exponential at $\epsilon=0$ and applied the chain rule through the ratio of integrals. This gave $1.23541085494$ at $\Delta t=0.001$.

## Sign-reversal error

We recorded the difference between $Q_A(\epsilon)$ and $Q_B(-\epsilon)$ separately from the same-sign difference used in the extrapolation. The maximum absolute error across all ten cases was $1.08\times10^{-15}$ at both step sizes. At the two added field magnitudes, the larger error across the two signs was $7.42\times10^{-16}$ and $2.71\times10^{-16}$, respectively, at $\Delta t=0.001$.

To reproduce the results, keep the two preceding experiment directories alongside this one and run `python run.py` here with NumPy 2.0 or later and Matplotlib installed. The file `results.json` contains the values for each sign and step size, along with the extrapolation coefficients.
