[日本語](REPORT_ja.md)

# Separating antiphase pair residuals with positive and negative $Y$ rotations

We applied $R_y(\theta)=e^{-i\theta Y_0/2}$ to site 0 alone in the initial state and used the same transverse-field Ising Hamiltonian as before. We set $\Omega=1$, used $J=0.7$ for both topologies and took $J=0$ as the control. The angles were $0,\pm0.025,\pm0.05,\pm0.10,\pm0.20$ rad. As before, we sampled the short window $0\le t\le3.688$, long window $0\le t\le8\pi$ and extended window $0\le t\le256$ at intervals of about 0.002 including both endpoints. [Previous rotation study](../antiphase-y-rotation-2026-11-10/REPORT.md)

## Even and odd components

Define $\delta(\theta,t)=R_0(\theta,t)+R_k(\theta,t)-1$ with $k=3$ for the open chain and $k=2$ for the ring. For angle magnitude $\alpha>0$ we computed the following quantities from the signed waveforms.

$$
\delta_{\rm even}(\alpha,t)=\frac{\delta(+\alpha,t)+\delta(-\alpha,t)}{2},
\qquad
\delta_{\rm odd}(\alpha,t)=\frac{\delta(+\alpha,t)-\delta(-\alpha,t)}{2}
$$

We formed the sum and difference directly, without subtracting the computed zero-rotation result.

**Open chain.** Let $F(t)=e^{Mt}$, where $M$ generates the Majorana evolution and has superdiagonal entries $M_{m,m+1}=\Omega,J,\Omega,J,\Omega,J,\Omega$ and their negative transpose on the subdiagonal. Separating the previously derived expression by parity in angle gives

$$
\delta_{\rm even}=-\sin^2(\alpha/2)F_{00}(t),\qquad
\delta_{\rm odd}=\frac{\sin\alpha}{2}F_{02}(t).
$$

**Ring.** Set $A=\vert 1000\rangle$, $B=\vert 0000\rangle$, $S=Z_0+Z_2$ and $S(t)=e^{itH}S e^{-itH}$. The rotated state is $\cos(\theta/2)A-\sin(\theta/2)B$. The antiunitary symmetry established previously gives $\langle A\vert S(t)\vert A\rangle=0$. The remaining diagonal and cross terms yield

$$
\delta_{\rm even}=-\frac{\sin^2(\alpha/2)}{2}\langle B|S(t)|B\rangle,\qquad
\delta_{\rm odd}=\frac{\sin\alpha}{2}\operatorname{Re}\langle A|S(t)|B\rangle.
$$

The ring cross term vanishes at $t=0$. Because $H,S,A,B$ are real in the computational basis, the real part of the cross term is even in $t$. In the second time derivative of $S$, the term $\Omega J X_0(Z_1+Z_3)$ has a matrix element of $2\Omega J$ between $A,B$. All other terms have zero matrix element. Hence

$$
\operatorname{Re}\langle A|S(t)|B\rangle=\Omega Jt^2+O(t^4),
\qquad
\delta_{\rm odd}=\frac{\Omega J}{2}\sin\alpha\,t^2+O(\sin\alpha\,t^4).
$$

For the ring with $\Omega J\ne0$, the odd component starts at first order in angle. The coefficient varies in time and vanishes, for example, at $t=0$. In both topologies, at $t=0$ we have $\delta(+\alpha,0)=\delta(-\alpha,0)=-\sin^2(\alpha/2)$, and $\vert \delta_{\rm even}\vert$ reaches its maximum over every window at this time. At $J=0$ the odd component vanishes identically and the even component equals $-\sin^2(\alpha/2)\cos(\Omega t)$.

## Averages and low amplitudes in the phase analysis

We expanded each site occupation in energy gaps and included all terms satisfying $\vert E_a-E_b\vert \le10^{-10}$ in $R_i^{\rm dc}$, including contributions between degenerate eigenstates. The sample mean $\langle R_i\rangle_{[0,T]}$ for an individual window can include low-frequency oscillations, so we excluded it from phase centering. We doubled the amplitudes at positive gaps $E_a-E_b>10^{-10}$ to form the complex analytic signal $u_i$, with $R_i=R_i^{\rm dc}+\operatorname{Re}u_i$ and $\phi_i=\arg u_i$. The signed residual waveforms retain all occupation components. [Analytic-signal definition of phase, Rosenblum et al. (1996)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.76.1804)

For phase summaries we kept times when the envelope amplitude satisfied $\vert u_i\vert \ge0.05$ at all four sites. Comparisons of positive and negative rotations at identical times use the intersection of the two retained sets. We averaged the unit phasors $e^{i(\phi_i-\phi_j)}$ over valid times with trapezoidal weights. The argument gives the circular mean phase difference and the magnitude gives the phase-locking value (PLV). We separately recorded the mean absolute wrapped instantaneous phase difference.

For example, in the ring at $J=0.7,\theta=+0.20$, the spectral DC at site 0 was $0.500000$ and the short-window mean occupation was $0.649943$. The spectral DC of the occupation-sum residual rounds to zero, but its signed short-window mean was $+0.031857$ at $\theta=+0.20$ and $-0.037021$ at $-0.20$.

## Signed waveforms and maximum residuals

![Signed residuals for open chain and ring by row and short and long windows by column. Colors indicate angle magnitudes. Solid, dashed and dotted gray lines show positive, negative and zero rotation, respectively.](signed-residual-waveforms.png)

The vertical axis shows the signed residual. Reversing the rotation reverses the odd component and leaves the even component unchanged. For each angle magnitude, the midpoint of the two curves at a given time is the even component and the half-difference is the odd component. The table gives the maximum absolute residual at $J=0.7$, with each cell ordered $+\alpha/-\alpha$.

| $\alpha$ (rad) | Open chain, short | Open chain, long | Open chain, extended | Ring, short | Ring, long | Ring, extended |
|---:|---:|---:|---:|---:|---:|---:|
| 0.025 | .006802/.006751 | .008140/.008099 | .010051/.010164 | .009560/.009617 | .009560/.009617 | .010060/.010179 |
| 0.050 | .013654/.013450 | .016316/.016153 | .019983/.020434 | .019058/.019286 | .019058/.019286 | .020040/.020523 |
| 0.100 | .027502/.026688 | .032760/.032112 | .039467/.041270 | .037850/.038763 | .037850/.038763 | .039738/.041680 |
| 0.200 | .055730/.052515 | .065893/.063318 | .076749/.083946 | .074495/.078142 | .074495/.078142 | .077940/.085688 |

At zero rotation the maximum residual was at most about $9.68\times10^{-14}$ across all conditions. At $J=0$, for either sign and in order of $\alpha=0.025,0.05,0.10,0.20$, the maximum residuals were $0.000156242,0.000624870,0.002497917,0.009966711$. The maximum odd component was $2.22\times10^{-15}$. With coupling, the size of the even component bounds the difference between the two signs’ maximum absolute residuals by $2\sin^2(\alpha/2)$.

## Parity checks and small-angle orders

For the open chain, we compared the even and odd components from the 16-dimensional spin state at every sample with independent expressions evaluated from the eight-dimensional matrix $e^{Mt}$. Maximum absolute errors were $5.45\times10^{-14}$ for the even component and $1.16\times10^{-14}$ for the odd component. For the ring we evolved $\vert 1000\rangle,\vert 0000\rangle$ separately to evaluate the diagonal and cross terms. The even and odd components agreed within $9.66\times10^{-14}$ and $4.23\times10^{-15}$, respectively.

For both topologies and all windows, the maximum absolute even component is $\sin^2(\alpha/2)$. Dividing the odd component by $\sin\alpha$ yielded the same waveform at every angle. The table gives its maximum absolute value.

| Topology and $J=0.7$ | Short window | Long window | Extended window |
|:---|---:|---:|---:|
| Open chain | 0.271062 | 0.324802 | 0.404336 |
| Ring | 0.383559 | 0.383559 | 0.403918 |

In the short ring window, the maximum absolute odd components at the four angles were $0.009588,0.019170,0.038292,0.076201$. For the smallest doubling of the angle, $0.025\to0.05$, the $\log_2$ of the ratio of maxima was $1.999775$ for the even component and $0.999549$ for the odd component. Both topologies gave these values. They decreased slightly with increasing angle, following the curvature of the sine function. In the ring at $t=0.002$ we obtained $\delta_{\rm odd}/(\sin\alpha\,t^2)=0.34999954$, consistent with the short-time coefficient $\Omega J/2=0.35$.

## Original antiphase pair

At $J=0.7,\vert \theta\vert =0.20$, we retained common times satisfying the envelope criterion for both signs. Each cell lists $+\alpha/-\alpha$.

| Topology | Window | Mean absolute phase difference | PLV | Common fraction retained |
|:---|:---|:---|:---|---:|
| Open chain | Short | $171.86^\circ/170.99^\circ$ | 0.9961/0.9942 | 98.3% |
| Open chain | Long | $170.92^\circ/171.52^\circ$ | 0.9780/0.9856 | 53.3% |
| Open chain | Extended | $172.99^\circ/172.91^\circ$ | 0.9859/0.9865 | 80.4% |
| Ring | Short | $171.21^\circ/168.22^\circ$ | 0.9981/0.9949 | 100.0% |
| Ring | Long | $172.63^\circ/170.70^\circ$ | 0.9915/0.9860 | 91.8% |
| Ring | Extended | $173.66^\circ/171.38^\circ$ | 0.9894/0.9807 | 93.2% |

In the short open-chain window the four-site alignment measure was $0.4855$ at $+\alpha$ and $0.5105$ at $-\alpha$. In the long window the corresponding values were $0.3885,0.3884$. For the ring, $+\alpha$ gave the higher value in the short window and $-\alpha$ in the long window. Both signs showed strong antiphase locking alongside deviations in the occupation sum. The change in four-site alignment depended on the window.

## Reproduction

Run `python -B experiments/antiphase-y-signed-2026-11-10/run.py` at the repository root using NumPy 2.3.5. All samples at intervals of about 0.002 entered the numerical maxima and formula checks. For plotting, we saved waveforms from the short and long windows at intervals of about 0.01. Run `plot.py` in the same experiment directory with Matplotlib installed to regenerate the figure.

[Summaries and verification errors for all conditions](results.json) · [CSV of signed waveforms and even and odd components](waveforms.csv)
