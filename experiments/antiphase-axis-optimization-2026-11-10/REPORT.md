[日本語](REPORT_ja.md)

# Rotation axis that minimizes the residual of an antiphase pair

We rotated site 0 of the initial state $A=\vert 1000\rangle$ with $\Omega=1$. Using the same transverse-field Ising Hamiltonian as before, we simulated the open chain and ring at $J=0,0.7$. We used $\delta=R_0+R_3-1$ for the open chain and $\delta=R_0+R_2-1$ for the ring. The short window was $[0,3.688]$ and the long window was $[0,8\pi]$. [Previous X and Y comparison and Hamiltonian definition](../antiphase-xy-rotation-2026-11-10/REPORT.md)

## Optimal axes and improvements by window

The axis angle $\beta$ is measured from X toward Y in the XY plane. The relative phase is $\phi=-90^\circ-\beta\pmod{360^\circ}$. The table reports both $\beta,\phi$ modulo $180^\circ$. All RMS values refer to the linear coefficient of the residual in the rotation angle, averaged in the root-mean-square sense over time. The reference for each reduction is the lower of the X and Y RMS values for the same topology and window.

| $J=0.7$ | Optimal axis $\beta_*$ | Optimal phase $\phi_*$ | X RMS | Y RMS | Minimum RMS | Absolute reduction | Relative reduction |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Open chain, short | $58.584^\circ$ | $31.416^\circ$ | 0.259974 | 0.167793 | **0.068484** | 0.099309 | **59.19%** |
| Open chain, long | $56.346^\circ$ | $33.654^\circ$ | 0.174295 | 0.156438 | **0.140610** | 0.015828 | **10.12%** |
| Ring, short | $33.015^\circ$ | $56.985^\circ$ | 0.167691 | 0.231534 | **0.097438** | 0.070253 | **41.89%** |
| Ring, long | $20.444^\circ$ | $69.556^\circ$ | 0.109937 | 0.156545 | **0.100408** | 0.009529 | **8.67%** |

The reference axis was Y for the open chain and X for the ring. In the longer window the improvement diminished for both topologies and the optimal axis moved toward X by $2.24^\circ$ for the open chain and $12.57^\circ$ for the ring. At $J=0$, Y is exactly optimal for both topologies and windows, with a minimum RMS of zero. The X RMS is $0.331591$ in the short window and $0.353553$ in the long window. Because the reference RMS is also zero in this control, the relative reduction is blank in the CSV.

![Axis sweep from 0 to 180 degrees showing the optimum and X and Y references. Rows show the open chain, ring and uncoupled control. Columns show the short and long windows.](axis-rms-sweep.png)

## Formula for the continuous sweep

Let $B=\vert 0000\rangle$, $S(t)=e^{itH}(Z_0+Z_k)e^{-itH}$ and $C(t)=\langle A\vert S(t)\vert B\rangle$. Applying the rotation operator $e^{-i\theta(\cos\beta X_0+\sin\beta Y_0)/2}$ to $A$ gives $B$ a coefficient of $-i e^{-i\beta}\sin(\theta/2)$. The linear coefficient is therefore

$$
L_\beta(t)=f_X(t)\cos\beta+f_Y(t)\sin\beta,\qquad
f_X=-\tfrac12\operatorname{Im}C,\quad f_Y=\tfrac12\operatorname{Re}C.
$$

With $v_\beta=(\cos\beta,\sin\beta)^{\mathsf T}$ and $f=(f_X,f_Y)^{\mathsf T}$, define the window Gram matrix as $G(T)=T^{-1}\int_0^T f(t)f(t)^{\mathsf T}\,dt$. Let $\lambda_{\min}$ and $\lambda_{\max}$ be its smallest and largest eigenvalues. The minimum RMS is $\sqrt{\lambda_{\min}}$, and the axis angle $\beta_*$ is the direction of the eigenvector for the smallest eigenvalue. The full sweep curve satisfies

$$
\mathrm{RMS}(\beta)^2=v_\beta^{\mathsf T}G(T)v_\beta
=\lambda_{\min}+(\lambda_{\max}-\lambda_{\min})\sin^2(\beta-\beta_*)
$$

We sampled this curve at $0.25^\circ$ intervals for the plot and CSV. The plotted optimum uses the angle obtained from the eigenvector. [Variational principle for the Rayleigh quotient](https://math.mit.edu/~stevenj/18.303/minmax.pdf)

All four conditions at $J=0.7$ satisfy $G_{XY}=\langle f_X f_Y\rangle_t<0$. Mixing X and Y components of the same sign makes the cross term $2G_{XY}\sin\beta\cos\beta$ in the squared RMS negative. The values of $G_{XY}$ for the open chain were $-0.038416$ in the short window and $-0.007062$ in the long window. The corresponding values for the ring were $-0.028665$ and $-0.005377$. This cancellation weakened in the long window for both topologies.

## Conditions for exact cancellation and extension to finite angles

At $J=0$, we have $f_Y=0$ and $f_X=-\sin(\Omega t)/2$. Thus $\mathrm{RMS}(\beta)=\mathrm{RMS}(X)\vert \cos\beta\vert$, which vanishes exactly for Y. For $\Omega J\ne0$, however, $f_X=-\Omega t/2+O(t^3)$ and $f_Y=d_0\Omega Jt^2/4+O(t^4)$, with $d_0=1$ for the open chain and $2$ for the ring. The two functions are linearly independent on both observation windows, so every fixed axis has a positive RMS.

At any angle, the odd component of the signed residual is $\delta_{\rm odd}=\sin\theta\,L_\beta(t)$. Thus the optimal axis and relative reduction for its RMS at the previously tested nonzero angles are also those in the table. Pooling the total residual over positive and negative angles as $\sqrt{\langle(\delta(+\theta,t)^2+\delta(-\theta,t)^2)/2\rangle_t}$ cancels the cross term between the even and odd components. Because the even component is independent of the axis, the optimum is unchanged. The pooled total RMS includes the even component, so the reductions in the table apply specifically to the linear coefficient and the odd component.

## Numerical checks and reproduction

We expanded $f_X,f_Y$ in energy gaps and integrated their products in continuous time. For a frequency $\nu$ in the product, the window average of its exponential is $e^{i\nu T/2}\operatorname{sinc}(\nu T/2)$. We used $\operatorname{sinc}x=\sin x/x$ with value 1 at $\nu=0$.

As an independent check, we applied trapezoidal integration to state-vector time series at intervals of about 0.002. The Gram matrix entries agreed within $2.1\times10^{-8}$. Halving the step reduced the discrepancy to at most $5.1\times10^{-9}$. For finite angles $\theta=\pm0.025,\pm0.05,\pm0.10,\pm0.20$, we evolved the states directly for X, Y and the optimal axis. The odd component agreed with the formulas above within $1.7\times10^{-16}$, and the mean square pooled over both signs agreed within $3.0\times10^{-18}$.

Run the following commands at the repository root with NumPy and Matplotlib installed.

~~~sh
python -B experiments/antiphase-axis-optimization-2026-11-10/run.py
python -B experiments/antiphase-axis-optimization-2026-11-10/plot.py
~~~

[Optimal axes and improvements for all conditions](optima.csv) · [Continuous sweep data](sweep.csv) · [Verification errors](audit.json)
