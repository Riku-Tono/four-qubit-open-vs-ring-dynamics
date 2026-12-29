[日本語](REPORT_ja.md)

# Time dependence of the optimal rotation axis for antiphase pairs

The advantage of the axis optimized in a short window did not persist throughout the specified held-out intervals. For the open chain, the improvement in linear coefficient RMS over the better of X and Y was $+59.19\%$ in training, $+3.08\%$ in holdout A and $-4.36\%$ in holdout B. For the ring, the corresponding figures were $+41.89\%$, $-9.06\%$ and $-16.69\%$. We examine **how the observation time affects the axis that minimizes the residual in the occupation sum** of an antiphase pair. [Previous holdout test](../antiphase-axis-holdout-2026-11-10/REPORT.md)

We used $N=4,\Omega=1,J=0.7$ with the initial state $A=\vert 1000\rangle$ and rotated site 0 about an axis in the XY plane. We measure the axis angle $\beta$ from X toward Y. The residual is $\delta=R_0+R_3-1$ for the open chain and $\delta=R_0+R_2-1$ for the ring. Our metric is the RMS of $\left.\partial_\theta\delta\right\vert _{\theta=0}$ over time.

## Optimal axis in the long-time average

The matrix entries are ordered X, Y. We define the improvement in each window as $1-\mathrm{RMS}_{\min}/\min(\mathrm{RMS}_X,\mathrm{RMS}_Y)$.

| Topology | $G_{\infty,XX}$ | $G_{\infty,XY}$ | $G_{\infty,YY}$ | Optimal axis | Minimum RMS | Improvement |
|:---|---:|---:|---:|:---|---:|---:|
| Open chain | 0.032691791673 | 0 (exact) | 0.025944196291 | Y ($90^\circ$) | **0.161072022** | 0% |
| Ring | 0.013911035299 | 0 (exact) | 0.024768418390 | X ($0^\circ$) | **0.117945052** | 0% |

In the limit, the RMS values for X and Y, respectively, are $0.180808716,\,0.161072022$ for the open chain and $0.117945052,\,0.157379854$ for the ring. In both topologies the long-time optimum coincides with one of the two reference axes. [Limiting values and eigenvalues](limits.csv)

## Energy gaps and frequency cancellations

Let $B=\vert 0000\rangle$, $S=Z_0+Z_k$ and $C(t)=\langle A\vert e^{itH}S e^{-itH}\vert B\rangle$. The linear coefficient is $f_X(t)\cos\beta+f_Y(t)\sin\beta$, where $f_X=-\operatorname{Im}C/2$ and $f_Y=\operatorname{Re}C/2$. We use $G(T)=T^{-1}\int_0^T f(t)f(t)^{\mathsf T}\,dt$ with $f=(f_X,f_Y)^{\mathsf T}$. We expand $C(t)$ in energy gaps and **sum the coefficients of terms with the same signed gap before** averaging products of the time series.

The global spin flip $P=\prod_j X_j$ commutes with $H$ and anticommutes with $S$. Only transitions between different $P$ sectors can therefore contribute to $C$. Let $K_\pm$ denote the $P=\pm1$ blocks of the integer matrix $K=20H$. The eigenvalues of $K_+\otimes I-I\otimes K_-$ give the gaps in one direction. Its integer characteristic polynomial is even in the gap variable $g$ and has a nonzero constant term. As a polynomial of degree 32 in $g^2$, its greatest common divisor with its derivative has degree 12 for the open chain and 17 for the ring. Thus there are exactly **20 distinct positive gaps** for the open chain and **15** for the ring. Numerical eigenvalues guided the placement of rational intervals. We checked the counts and multiplicities of the block eigenvalues using polynomial signs. The number of grouped gap intervals equals the degree of the square-free part, so each group contains exactly one distinct gap. There is no zero-frequency gap.

For the open chain the endpoint Majorana identity $C=F_{02}+iF_{01}$ restricts the surviving positive frequencies to the four positive modes of $iM$. For the ring the half-turn $P_2=(02)(13)$ commutes with $H,S$ and satisfies $P_2B=B$, so the $P_2=-1$ component vanishes. The $\pm20$ eigenspaces of $K_-$ lie entirely in the $P_2=-1$ sector. Removing them leaves ten positive frequencies in the ring. For each topology we verified that every remaining mode has a nonzero coefficient by evaluating, modulo a prime, the determinant of a Hankel matrix of integer moments representing time derivatives. [Operator identity for the open chain](../antiphase-xy-rotation-2026-11-10/REPORT.md) · [Pfeuty’s transformation for the transverse-field Ising chain](https://www.math.ucdavis.edu/~bxn/pfeuty1970.pdf) · [Grouped frequencies and coefficients](spectral_modes.csv) · [Integer arithmetic proof record](audit.json)

For a real Hamiltonian, $C(-t)=C(t)^*$. After grouping, we can write $f_X(t)=\sum_\nu x_\nu\sin(\omega_\nu t)$ and $f_Y(t)=\sum_\nu y_\nu\cos(\omega_\nu t)$. Products of terms at different frequencies vanish in the long-time average. Even at the same frequency, the product of $\sin$ and $\cos$ averages to zero. Hence

$$
G_\infty=\frac12
\begin{pmatrix}
\sum_\nu x_\nu^2 & 0\\
0 & \sum_\nu y_\nu^2
\end{pmatrix}.
$$

We also obtained the diagonal entries as rational numbers from the integer moments. Let $q_\nu=(20\omega_\nu)^2$ be the distinct squared gaps and $V_{r\nu}=q_\nu^r$ the Vandermonde matrix. The even and odd integer moment sequences are $4V y$ and $-4V\operatorname{diag}(\sqrt{q_\nu})x$, respectively. Forming $VV^{\mathsf T}$ and $V\operatorname{diag}(q_\nu)V^{\mathsf T}$ from Newton sums and evaluating quadratic forms with their inverses gives the sums of squared coefficients in rational arithmetic. The exact diagonal entries are

$$
\begin{aligned}
\text{Open chain}\quad &\left(\frac{318475}{9741742},\,\frac{758225}{29225226}\right),\\
\text{Ring}\quad &\left(\frac{3290125}{236511872},\,\frac{5858025}{236511872}\right).
\end{aligned}
$$

These values agree with the double-precision frequency expansion to within $2.8\times10^{-17}$. Squaring the contributions from the same gap separately would give $(0.016674,0.017917)$ for the open chain, incorrectly reversing the choice of optimal axis.

## Convergence of finite-window estimates

The table gives results for cumulative windows $[0,T]$. Here $\Delta\lambda$ is the difference between the two eigenvalues of $G(T)$. The axis angle has period $180^\circ$.

| Topology | $T$ | Optimal axis angle | Minimum RMS | Improvement | $\Delta\lambda$ |
|:---|:---|---:|---:|---:|---:|
| Open chain | $8\pi$ | $56.346^\circ$ | 0.140610 | 10.1178% | 0.015309 |
| Open chain | $16\pi$ | $68.740^\circ$ | 0.161653 | 2.3833% | 0.009823 |
| Open chain | $32\pi$ | $79.157^\circ$ | 0.160195 | 0.5155% | 0.007535 |
| Open chain | $64\pi$ | $83.843^\circ$ | 0.160539 | 0.1428% | 0.006411 |
| Open chain | $\infty$ | $90^\circ$ | 0.161072 | 0% | 0.006748 |
| Ring | $8\pi$ | $20.444^\circ$ | 0.100408 | 8.6677% | 0.016429 |
| Ring | $16\pi$ | $11.060^\circ$ | 0.109452 | 2.5284% | 0.017107 |
| Ring | $32\pi$ | $12.758^\circ$ | 0.109664 | 2.9720% | 0.015339 |
| Ring | $64\pi$ | $12.429^\circ$ | 0.113696 | 2.2754% | 0.013146 |
| Ring | $\infty$ | $0^\circ$ | 0.117945 | 0% | 0.010857 |

![Optimal axes and improvements for cumulative windows in the open chain and ring. Circles mark the four specified endpoints and dashed lines show the long-time limits.](long-time-convergence.png)

The limiting eigenvalue gap as a fraction of the trace is $11.51\%$ for the open chain and $28.07\%$ for the ring. Both limiting axes are unique. The open-chain axis is more sensitive to matrix perturbations of comparable size. Among the $T$ values sampled for the figure, this ratio fell to $6.98\%$ at $T=14.125\pi$ for the open chain. In the ring, the tilt of the optimal axis through $64\pi$ is mainly due to a finite-time cross term in $G_{XY}$. The eigenvalues remain well separated. The two ring frequencies $\omega=0.34698748,\ 0.36127247$ are distinct gaps. Their difference of $0.01428499$ corresponds to a beat period of about $439.85$. At $T=64\pi$ the difference frequency of this pair alone contributes $-0.00240558$, about 87% of $G_{XY}=-0.00276309$.

Each nonzero sum or difference frequency contributes a window average of order $O(T^{-1})$. Because the limiting eigenvalue gap is positive, the angular deviation is $O(T^{-1})$ and the RMS improvement over the better reference axis is $O(T^{-2})$ for sufficiently long windows. Oscillatory terms persist in finite windows, allowing the improvement to increase, as it does for the ring from $16\pi$ to $32\pi$. [Four specified endpoints](convergence.csv) · [Data for the plotted curves](curve.csv)

## Testing the limiting axes in the second half of the longest window

Before this calculation, we chose the second half of the longest cumulative window, $32\pi<t\le64\pi$, as the evaluation interval. We fixed the axes at their limiting values, Y for the open chain and X for the ring, and compared the RMS of the linear coefficient over this interval.

| Topology | Fixed axis | Fixed axis RMS | X RMS | Y RMS | Improvement over the better of X and Y |
|:---|:---|---:|---:|---:|---:|
| Open chain | Y | **0.160511075** | 0.176888200 | 0.160511075 | 0% |
| Ring | X | **0.119572545** | 0.119572545 | 0.155916812 | 0% |

In both cases the limiting axis was the reference axis with the lower RMS in the second half. [Late-window data for the fixed, X and Y axes](late_holdout.csv)

## Numerical checks and reproduction

We averaged frequency terms over each finite window $[a,b]$ using $e^{i\nu(a+b)/2}\operatorname{sinc}(\nu(b-a)/2)$, where $\operatorname{sinc}x=\sin x/x$ takes the value 1 at zero frequency. For the four specified cumulative windows and the late window, the resulting Gram matrices agreed within $7.5\times10^{-16}$ with those computed directly from the 16-dimensional spin matrices before grouping frequencies. We evaluated finite-window optima in double precision. We used integer and rational arithmetic and symmetry to determine which gaps are equal, which modes vanish and how the limiting eigenvalues are ordered. The figure samples cumulative windows from $T/\pi=8$ to 64 in steps of $0.125$.

Run the following commands at the repository root with NumPy and Matplotlib installed.

~~~sh
python -B experiments/antiphase-axis-long-time-2026-11-10/run.py
python -B experiments/antiphase-axis-long-time-2026-11-10/plot.py
~~~
