[日本語](REPORT_ja.md)

# Testing the short-window rotation axis in later windows

Of the held-out windows, **only window A of the open chain** favored the fixed axis chosen in the short window over the better of X and Y. The fixed axis performed worse in window B of the open chain and in both windows of the ring. This ranking held for the linear coefficient in the rotation angle, the total residual for each sign at $\theta=\pm0.10,\pm0.20$, and the total residual pooled over both signs.

## Setup and evaluation

We used $N=4,\Omega=1,J=0.7$ and the initial state $A=\vert 1000\rangle$. With the same transverse-field Ising Hamiltonian as in the preceding study, we rotated site 0 around an axis in the XY plane. The fixed axis angles, measured from X toward Y, were $58.58380869173219^\circ$ for the open chain and $33.01540214916281^\circ$ for the ring. We read the full-precision values from the short-window rows at $J=0.7$ in the previous CSV and kept them fixed across all three intervals. The reference axes were X ($0^\circ$) and Y ($90^\circ$). [Previous optimization](../antiphase-axis-optimization-2026-11-10/REPORT.md) · [Source CSV for the fixed axes](../antiphase-axis-optimization-2026-11-10/optima.csv)

| Interval | Time |
|:---|:---|
| Training | $0\le t\le3.688$ |
| Holdout A | $3.688<t\le8\pi$ |
| Holdout B | $8\pi<t\le16\pi$ |

The residual is $\delta=R_0+R_3-1$ for the open chain and $\delta=R_0+R_2-1$ for the ring. We normalized each time average by the window length and used $\mathrm{RMS}(f)=\sqrt{\langle f^2\rangle}$. For each metric and window we defined the improvement as $1-\mathrm{RMS}_{\rm fixed}/\min(\mathrm{RMS}_X,\mathrm{RMS}_Y)$. A positive value means the fixed axis gave a smaller RMS.

## Linear coefficient in the held-out windows

| Topology and window | Fixed axis | X | Y | Improvement over the better of X and Y |
|:---|---:|---:|---:|---:|
| Open chain, training | **0.068484** | 0.259974 | 0.167793 | **+59.19%** |
| Open chain, A | **0.149640** | 0.154855 | 0.154402 | **+3.08%** |
| Open chain, B | 0.181878 | 0.197351 | **0.174280** | −4.36% |
| Ring, training | **0.097438** | 0.167691 | 0.231534 | **+41.89%** |
| Ring, A | 0.105333 | **0.096585** | 0.139648 | −9.06% |
| Ring, B | 0.133724 | **0.114596** | 0.180024 | −16.69% |

The improvement changed across the three windows as $+59.19\%\to+3.08\%\to-4.36\%$ for the open chain and $+41.89\%\to-9.06\%\to-16.69\%$ for the ring. The fixed axis still gave a smaller RMS than Y in both held-out windows of the ring, but X performed better in both. In window B of the open chain, the fixed-axis RMS was higher than Y and lower than X. [Linear coefficient RMS for all axes](linear.csv)

![Fixed axis, X and Y in three windows for both topologies. The left column shows the RMS of the linear coefficient. The other two show the total residual RMS pooled over both signs at 0.10 and 0.20 rad.](rms-comparison.png)

## Post hoc optimal axes and regret

After scoring the fixed axis, we calculated the axis that minimized the linear coefficient RMS in each window as a diagnostic. Regret is the fixed-axis RMS minus this post hoc minimum. Angular separation is the shortest distance accounting for the $180^\circ$ periodicity of the axis.

| Topology and window | Post hoc optimum | Post hoc minimum RMS | Regret | Angle from fixed axis |
|:---|---:|---:|---:|---:|
| Open chain, training | $58.584^\circ$ | 0.068484 | 0 | $0^\circ$ |
| Open chain, A | $46.202^\circ$ | 0.149126 | 0.000514 | $12.382^\circ$ |
| Open chain, B | $92.818^\circ$ | 0.174220 | 0.007658 | $34.234^\circ$ |
| Ring, training | $33.015^\circ$ | 0.097438 | 0 | $0^\circ$ |
| Ring, A | $7.548^\circ$ | 0.095639 | 0.009694 | $25.467^\circ$ |
| Ring, B | $3.151^\circ$ | 0.114340 | 0.019384 | $29.864^\circ$ |

The fixed axis came close to the post hoc minimum in window A of the open chain. In both held-out windows of the ring, the post hoc axis lay close to X. In window B of the open chain, the mean product $G_{XY}$ of the X and Y linear responses became positive ($+0.000423$). It had been negative during training and in window A. Because the fixed axis mixes X and Y with the same sign, the cross term now increases the squared residual in B. [Post hoc diagnostics and regret pooled over both signs](regret.csv)

![Axis sweeps in held-out windows A and B, showing the axis fixed during training and each window’s post hoc optimum.](holdout-axis-sweep.png)

## Total residual at finite angles

Let $B=\vert 0000\rangle$, $D=-(Z_0+Z_k)/2$ and $D(t)=e^{itH}De^{-itH}$. The previously established complementarity relation gives $\langle A\vert D(t)\vert A\rangle=0$. For axis angle $\beta$, write the linear coefficient in the rotation angle as $L_\beta$ and set $b(t)=\langle B\vert D(t)\vert B\rangle$. We can decompose the residual for positive and negative angles as

$$
e(t)=\sin^2(\theta/2)b(t),\qquad o(t)=\sin\theta\,L_\beta(t),\qquad
\delta(\pm\theta,t)=e(t)\pm o(t)
$$

The mean square of the total residual for each sign is therefore $\langle e^2\rangle+\langle o^2\rangle\pm2\langle eo\rangle$. Pooling both signs as $\sqrt{(\langle\delta(+\theta)^2\rangle+\langle\delta(-\theta)^2\rangle)/2}$ cancels the cross term. The even component is independent of the axis, so for the nonzero angles tested here, the pooled ranking of axes exactly matches the ranking by linear coefficient. We also evaluated each sign separately because the cross term survives in those cases.

Each cell gives the fixed-axis RMS of the total residual and the percentage improvement over the better of X and Y for that metric.

| Topology and window | $\lvert\theta\rvert$ (rad) | Positive angle | Negative angle | Both signs pooled |
|:---|---:|---:|---:|---:|
| Open chain, training | 0.10 | 0.007936 (+52.67%) | 0.005855 (+65.25%) | 0.006973 (+58.51%) |
| Open chain, training | 0.20 | 0.018139 (+46.05%) | 0.010057 (+70.37%) | 0.014666 (+56.59%) |
| Open chain, A | 0.10 | 0.014770 (+2.86%) | 0.015152 (+1.99%) | 0.014962 (+3.07%) |
| Open chain, A | 0.20 | 0.029145 (+2.61%) | 0.030664 (+0.63%) | 0.029914 (+3.05%) |
| Open chain, B | 0.10 | 0.017989 (−4.66%) | 0.018386 (−4.04%) | 0.018189 (−4.34%) |
| Open chain, B | 0.20 | 0.035584 (−4.94%) | 0.037161 (−3.72%) | 0.036381 (−4.30%) |
| Ring, training | 0.10 | 0.010587 (+40.31%) | 0.008955 (+43.25%) | 0.009805 (+41.59%) |
| Ring, training | 0.20 | 0.022921 (+38.61%) | 0.016499 (+44.19%) | 0.019970 (+40.70%) |
| Ring, A | 0.10 | 0.010349 (−4.88%) | 0.010768 (−13.20%) | 0.010561 (−8.97%) |
| Ring, A | 0.20 | 0.020443 (−0.88%) | 0.022093 (−17.10%) | 0.021284 (−8.71%) |
| Ring, B | 0.10 | 0.012966 (−12.43%) | 0.013804 (−20.61%) | 0.013392 (−16.56%) |
| Ring, B | 0.20 | 0.025186 (−8.00%) | 0.028506 (−24.04%) | 0.026897 (−16.18%) |

For each sign the fixed axis won or lost as predicted by the linear coefficient, but the margin depended on the sign. For negative angles in window A of the open chain, X replaced Y as the better reference for the total residual. In window A of the ring, the fixed-axis RMS exceeded X by $0.88\%$ at $+0.20$ and by $17.10\%$ at $-0.20$. With no rotation, the residual is exactly zero for both topologies. [Total residual, even and odd RMS values, and cross terms for all axes and angles](finite.csv)

## Oscillation amplitude and residual decomposition

For each site we computed the half-range $(\max R_i-\min R_i)/2$ and the temporal standard deviation $\sigma_i$ about the window mean. Across all sites and nonzero angles, the fixed-axis half-ranges were **90.53–106.98%** of the unrotated values for the same site and window. The standard deviations were **91.72–105.71%** of the corresponding values. Some amplitudes increased, and the occupations continued to oscillate in every window. [Half-ranges and temporal standard deviations by site](sites.csv)

We decomposed the mean squared pair residual into a bias in the window means, a mismatch in standard deviations and a departure from perfect anticorrelation. Here $\rho$ is the Pearson correlation between the two occupation time series.

$$
\langle\delta^2\rangle=(\langle R_0\rangle+\langle R_k\rangle-1)^2+
(\sigma_0-\sigma_k)^2+2\sigma_0\sigma_k(1+\rho).
$$

In window A of the open chain at $\theta=-0.20$, switching from X to the fixed axis reduced the half-range at site 0 ($0.390853\to0.375597$) and left it at $0.391741$ at site 3. The temporal standard deviation changed at site 0 ($0.166441\to0.158923$) and stayed at $0.166234$ at site 3, widening the gap between the two standard deviations. Nevertheless, the anticorrelation strengthened ($\rho=-0.982847\to-0.983453$) and the total residual fell ($0.030858\to0.030664$).

In this example, the anticorrelation term fell by $7.49\times10^{-5}$. Applying $\Delta(ab)=\bar a\,\Delta b+\bar b\,\Delta a$ attributes $4.21\times10^{-5}$ of this change to a smaller product of standard deviations and $3.28\times10^{-5}$ to stronger anticorrelation. The other two terms rose by a combined $6.30\times10^{-5}$, exceeding the reduction due to amplitude alone. When we pooled both signs in window A of the open chain at $\lvert\theta\rvert=0.20$ and compared the fixed axis with Y, the three terms fell by $1.48,2.20,2.03$, respectively, in units of $10^{-5}$. [Squared residual decomposition and correlations by sign](pair_moments.csv)

## Numerical checks and reproduction

We integrated the frequency components obtained from energy gaps in continuous time to calculate RMS values, means and standard deviations for each window. The average of $e^{i\nu t}$ on $[a,b]$ is $e^{i\nu(a+b)/2}\operatorname{sinc}(\nu(b-a)/2)$, where $\operatorname{sinc}x=\sin(x)/x$ with the continuous extension at zero frequency. Including or excluding the endpoints makes no difference to a continuous-time average. We estimated half-ranges by sampling the closure of each window at intervals of about 0.001. Continuity ensures that the supremum and infimum for an open lower endpoint equal the extrema on the closure.

A separate check using direct state-vector evolution and trapezoidal integration agreed within $2.3\times10^{-9}$ for the entries of the linear coefficient Gram matrix, $2.9\times10^{-9}$ for the total residual RMS and $6.2\times10^{-9}$ for site standard deviations. Half-ranges changed by at most $2.2\times10^{-7}$ relative to a step of about 0.002. The three-term decomposition of the squared residual agreed within $8.2\times10^{-16}$. We saved the sweep curves at $0.25^\circ$ intervals and computed the diagnostic axes from eigenvectors of the $2\times2$ Gram matrix. These comparisons apply to the three specified windows and rotation angles. [Verification errors and imported axis values](audit.json) · [Axis sweeps for the held-out windows](sweep.csv)

Run the following commands at the repository root with NumPy and Matplotlib installed.

~~~sh
python -B experiments/antiphase-axis-holdout-2026-11-10/run.py
python -B experiments/antiphase-axis-holdout-2026-11-10/plot.py
~~~
