[日本語](REPORT_ja.md)

# X- and Y-axis rotations of qubit 0

We start from $\lvert1000\rangle$, label the sites $0,1,2,3$ from left to right, and use the same Hamiltonian and occupations as in the [signed Y-rotation study](../antiphase-y-signed-2026-11-10/REPORT.md).

$$
H=\frac{\Omega}{2}\sum_{j=0}^3 X_j+\frac J2\sum_{(j,l)\in E}Z_jZ_l,\qquad
R_j(t)=\frac{1-\langle Z_j(t)\rangle}{2}.
$$

The open chain has edges $01,12,23$. The ring adds $30$. We used $\Omega=1$, $J=0,0.7$ and $\theta=0,\pm0.025,\pm0.05,\pm0.10,\pm0.20$ rad. The short window $[0,3.688]$ contained 1,845 points and the long window $[0,8\pi]$ contained 12,567 points. Both included the endpoints and had a spacing of about 0.002. We evaluated the evolution directly from the eigendecomposition at each time.

## Initial state and general relative phase

Let $A=\lvert1000\rangle$, $B=\lvert0000\rangle$, $c=\cos(\theta/2)$ and $s=\sin(\theta/2)$. For the standard Pauli matrices, $X\lvert1\rangle=\lvert0\rangle$ and $Y\lvert1\rangle=-i\lvert0\rangle$, so

$$
e^{-i\theta X_0/2}A=cA-i sB,\qquad
e^{-i\theta Y_0/2}A=cA-sB.
$$

Writing $\psi_{\theta,\phi}=cA+e^{i\phi}sB$ gives $\phi=-\pi/2$ for X and $\phi=\pi$ for Y. We define $\phi$ as the phase multiplying the signed quantity $s$. For $\theta<0$, taking the magnitude of the amplitude of $B$ as positive introduces an additional relative phase shift of $\pi$.

Set $k=3$ for the open chain and $k=2$ for the ring. With $S(t)=e^{itH}(Z_0+Z_k)e^{-itH}$, $S_A=\langle A\vert S(t)\vert A\rangle$, $S_B=\langle B\vert S(t)\vert B\rangle$ and $C=\langle A\vert S(t)\vert B\rangle$, the signed residual is

$$
\delta=R_0+R_k-1=-\frac12\left[c^2 S_A+s^2 S_B+
\sin\theta\,\operatorname{Re}(e^{i\phi}C)\right].
$$

For both topologies, $S_A=0$ holds exactly. The derivation below gives the half-sum and half-difference of the residuals at positive and negative angles as

$$
\delta_{\mathrm{even}}=-\frac{\sin^2(\theta/2)}2 S_B,\qquad
\delta_{\mathrm{odd}}=-\frac{\sin\theta}2
    \left(\cos\phi\,\operatorname{Re}C-\sin\phi\,\operatorname{Im}C\right).
$$

The linear coefficient in the angle is therefore

$$
L_\phi(t)=\left.\partial_\theta\delta\right|_{\theta=0}
=-\frac12\left(\cos\phi\,\operatorname{Re}C(t)-\sin\phi\,\operatorname{Im}C(t)\right).
$$

**The linear coefficients are $-\operatorname{Im}C/2$ for X and $+\operatorname{Re}C/2$ for Y.** The full odd component is $\sin\theta\, L_\phi(t)$. At a time when $C\ne0$, choosing $\phi+\arg C=\pi/2\bmod\pi$ cancels the odd component to all orders at that time. If $C=0$, it vanishes for every phase. Within this family of initial states there is no case where just the linear term vanishes and the expansion begins at cubic order in the angle. The even component is independent of the rotation axis. Since $\vert S_B\vert \le2$ and $S_B(0)=2$, its maximum absolute value in both windows is exactly $\sin^2(\theta/2)$.

## Symmetries and leading orders

**Open chain.** Let $a_{2j}=(\prod_{l<j}X_l)Z_j$ and $a_{2j+1}=(\prod_{l<j}X_l)Y_j$. The Majorana operators evolve linearly as $a(t)=F(t)a(0)$ with $F(t)=e^{Mt}$. The superdiagonal of $M$ is $(\Omega,J,\Omega,J,\Omega,J,\Omega)$ and the subdiagonal is its negative transpose. The terms in $Z_0(t)$ at the left endpoint that connect $A,B$ are $F_{01}Y_0$ and $F_{02}X_0 Z_1$. In the equivalent expansion from the right endpoint, every string except the leading $Z_3$ flips at least one of sites $1,2,3$. In both $A,B$ these sites are in $\lvert0\rangle$, so the two diagonal matrix elements at the right endpoint equal $F_{00}$ and the cross term vanishes. For $A,B$ the left-endpoint diagonal entries are $-F_{00},+F_{00}$, respectively. Thus

$$
S_A=0,\qquad S_B=2F_{00},\qquad C=F_{02}+iF_{01},\qquad
R_3=(1-F_{00})/2
$$

for all $t,\theta,\phi$. [Previous endpoint derivation](../antiphase-constraints-2026-11-10/REPORT.md) · [Pfeuty’s fermionic transformation for the transverse-field Ising chain](https://www.math.ucdavis.edu/~bxn/pfeuty1970.pdf)

**Ring.** Using the half-turn $P_2=(02)(13)$ and complex conjugation $K$ in the computational basis, define $\Theta=P_2(\prod_j Z_j)X_0X_2 K$. The operator $X_0X_2$ reverses the sign of $ZZ$ on every edge, and $\prod_j Z_j$ reverses the sign of every $X_j$. The half-turn $P_2$ permutes edges. Hence $\Theta H\Theta^{-1}=-H$. The antiunitarity of $\Theta$ then implies that it preserves $e^{-itH}$. We also have $\Theta A=-A$ and $\Theta(Z_0+Z_2)\Theta^{-1}=-(Z_0+Z_2)$. The resulting real expectation equals its own negative, so $S_A=0$.

**Both topologies.** Since $H,S(0),A,B$ are real in the computational basis, $C(-t)=C(t)^*$. Thus the component odd in angle is odd in time for X and even in time for Y. At the initial time we also have

$$
\dot Z_i=\Omega Y_i,\qquad
\ddot Z_i=-\Omega^2 Z_i+\Omega J X_i\sum_{j\sim i}Z_j.
$$

We have $\langle A\vert Y_0\vert B\rangle=i$ and $\langle A\vert X_0\sum_{j\sim0} Z_j\vert B\rangle=d_0$, and the cross terms at site $k$ vanish for both derivatives. With $d_0=1$ for the open chain and $2$ for the ring, we obtain

$$
\operatorname{Im}C=\Omega t+O(t^3),\qquad
\operatorname{Re}C=\frac{d_0\Omega J}{2}t^2+O(t^4).
$$

The leading term of the X odd component is $-(\Omega/2)\sin\theta\,t$. All even powers of time, including the quadratic term, vanish exactly for X, but the linear term in the angle survives for both $J=0,0.7$. The Y odd component at $J=0.7$ starts with $(d_0\Omega J/4)\sin\theta\,t^2$. When $\Omega J\ne0$, no fixed $\phi$ makes the linear response in angle vanish identically in either window. Canceling the term linear in time requires $\sin\phi=0$, leaving $\cos\phi=\pm1$ in the quadratic coefficient.

To examine reversal of the coupling, note that $Q=\prod_j Z_j$ satisfies $QH(J)Q=-H(-J)$, $QA=-A$ and $QB=B$. Consequently $C_J(t)=-C_{-J}(t)^*$. The real part is odd in $J$ and the imaginary part is even in $J$. At fixed time, the Y odd component is at least first order in $J$, and coupling corrections to the X odd component are at least second order in $J$.

## Numerical comparison of signed residuals

![Signed residuals for the open chain, ring and uncoupled control. Blue and orange denote X and Y. Solid and dashed curves denote positive and negative angles.](xy-residuals.png)

The table gives sampled maxima at $J=0.7$. The odd component is evaluated at $\vert \theta\vert =0.20$. Each signed peak is the value of $\delta$ at the time of maximum absolute residual. The order in each peak column is $+0.20/-0.20$. For every angle and sign, [residuals.csv](residuals.csv) lists the minimum and maximum, their times, the mean and the RMS.

| Topology and window | $\max\lvert\operatorname{Im}C\rvert$ / $\max\lvert\operatorname{Re}C\rvert$ | Maximum absolute odd component, X / Y | Signed peak, X | Signed peak, Y |
|:---|---:|---:|---:|---:|
| Open chain, short | 0.832137 / 0.542124 | 0.082660 / 0.053852 | −0.085897 / +0.080055 | +0.055730 / −0.052515 |
| Open chain, long | 0.832137 / 0.649603 | 0.082660 / 0.064528 | −0.085897 / +0.080055 | −0.065893 / +0.063318 |
| Ring, short | 0.604655 / 0.767118 | 0.060063 / 0.076201 | −0.066297 / +0.054131 | +0.074495 / −0.078142 |
| Ring, long | 0.604655 / 0.767118 | 0.060063 / 0.076201 | −0.066297 / +0.054131 | +0.074495 / −0.078142 |

At $\vert \theta\vert =0.025,0.05,0.10,0.20$ the maxima of the even component in absolute value are $0.000156242,0.000624870,0.002497917,0.009966711$, respectively. Dividing the half-difference by $\sin\vert \theta\vert$ gave the same waveform at every angle. Components extracted directly from the signed waveforms agreed with the formulas in terms of $S_B,C$ within $9.0\times10^{-15}$ for the even component and $7.2\times10^{-16}$ for the odd component. The zero-angle residual and the Y odd component at $J=0$ vanish exactly. Their numerical roundoff residuals were at most $9.1\times10^{-15}$ and $6.7\times10^{-16}$, respectively. For example, in the open chain at $J=0.7,\theta=+0.20$ the X residual averaged $-0.037091$ in the short window and $-0.003578$ in the long window. Even with the smaller mean magnitude in the long window, the peak odd component remained about $0.082660$ in both windows.

## Phase and amplitude of the original antiphase pair

As before, we treated $\vert E_a-E_b\vert \le10^{-10}$ as DC and constructed the analytic signal $u_i$ by doubling the complex coefficients at positive energy gaps $E_a-E_b>10^{-10}$. Then $R_i=R_i^{\mathrm{dc}}+\operatorname{Re}u_i$. We measured the phase difference $\arg u_0-\arg u_k$ at times when $\vert u_i\vert \ge0.05$ held for all four sites. We took a trapezoidally weighted mean of the unit phasors for these differences. Its argument gives the circular mean and its magnitude gives the phase-locking value (PLV). We also averaged the absolute instantaneous phase difference after wrapping it to $[-180^\circ,180^\circ]$. All components, including DC, contributed to the residuals. [Previous implementation and definitions](../antiphase-y-signed-2026-11-10/REPORT.md) · [Analytic-signal definition of phase, Rosenblum et al.](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.76.1804)

The table compares X / Y at $J=0.7$ using only times at which both axes passed the amplitude criterion for the same signed angle. The angles $180^\circ$ and $-180^\circ$ represent the same direction.

| Topology and window | $\theta$ | Common fraction retained | Circular mean phase difference (°) | Mean absolute phase difference (°) | PLV |
|:---|---:|---:|---:|---:|---:|
| Open chain, short | +0.20 | 97.10% | −169.05 / +171.98 | 169.05 / 171.98 | 0.999997 / 0.996181 |
| Open chain, short | −0.20 | 99.86% | +170.20 / −170.77 | 170.20 / 170.76 | 0.999910 / 0.993803 |
| Open chain, long | +0.20 | 60.35% | −169.75 / +177.11 | 169.58 / 170.33 | 0.997269 / 0.974525 |
| Open chain, long | −0.20 | 63.17% | +168.86 / −174.96 | 168.84 / 170.16 | 0.996337 / 0.979750 |
| Ring, short | +0.20 | 100% | −176.25 / +171.21 | 175.37 / 171.21 | 0.997540 / 0.998100 |
| Ring, short | −0.20 | 100% | +176.69 / −168.22 | 175.73 / 168.22 | 0.997768 / 0.994878 |
| Ring, long | +0.20 | 92.93% | −176.78 / +175.40 | 174.37 / 172.57 | 0.994067 / 0.991046 |
| Ring, long | −0.20 | 91.79% | +177.82 / −174.07 | 175.43 / 170.72 | 0.995647 / 0.985657 |

At $\theta=0$, $u_0=-u_k$ holds exactly, giving a phase difference of $180^\circ$ and PLV of 1 at the retained times. For all eight nonzero angles, X had higher PLV in both open-chain windows and in the long ring window. In the short ring window Y had higher PLV only at $+0.10,+0.20$. The mean absolute phase difference was closer to $180^\circ$ for X at all eight angles in both ring windows, and for Y at all eight angles in the short open-chain window. PLV measures concentration of the phase difference, so it can approach 1 even with a constant offset from antiphase. The common fraction retained drops in the long open-chain window, as shown above.

As before, we compared amplitudes using the occupation half-range $(\max R_i-\min R_i)/2$ over the full window. The table gives the half-ranges at $J=0.7$ in site order $(0,k)$. The file [phases.csv](phases.csv) also gives the mean envelope amplitude at the times retained for phase analysis.

| Topology and window | $\theta$ | X half-ranges $(0,k)$ | Y half-ranges $(0,k)$ |
|:---|---:|---:|---:|
| Open chain, short | +0.20 | (0.36871, 0.37277) | (0.36087, 0.37277) |
| Open chain, short | −0.20 | (0.37306, 0.37277) | (0.37719, 0.37277) |
| Open chain, long | +0.20 | (0.44558, 0.45052) | (0.44155, 0.45052) |
| Open chain, long | −0.20 | (0.45043, 0.45052) | (0.44171, 0.45052) |
| Ring, short | +0.20 | (0.29806, 0.30914) | (0.30273, 0.30619) |
| Ring, short | −0.20 | (0.30855, 0.30400) | (0.30804, 0.30646) |
| Ring, long | +0.20 | (0.41065, 0.42502) | (0.40846, 0.42091) |
| Ring, long | −0.20 | (0.40559, 0.39019) | (0.40285, 0.39686) |

The matching partner-site amplitudes in the open chain follow from the identity for $R_3$ above. Since $F'=FM$ gives $F'_{00}=-\Omega F_{01}$, we have $R_0^X=(1+\cos\theta F_{00}+(\sin\theta/\Omega)F'_{00})/2$ for the open chain. Each positive frequency $\omega$ of the unrotated site-0 signal acquires a factor $\cos\theta+i(\omega/\Omega)\sin\theta$. The expression gives a time shift of $\theta/\Omega$ to first order in angle and shows that the phase shift depends on frequency in the coupled system.

For both topologies at the tested values of $J$, the spectral DC component of every occupation is exactly $1/2$. The global spin flip $P=\prod_j X_j$ commutes with $H$ and anticommutes with $Z_i$, so a DC contribution to $Z_i$ requires a common eigenvalue across different $P$ sectors. At $J=0$ the two spectra are $\{-2,0,2\}$ and $\{-1,1\}$. At $J=0.7$ we have $20H=10\sum_j X_j+7\sum_{(j,l)}Z_jZ_l$. Using sums and differences of complementary computational basis states as sector bases gives integer matrices. Modulo 7 the $ZZ$ terms disappear. The $X$ eigenbasis is still invertible modulo 7, so the sector spectra reduce to the residues of $\{-40,0,40\}$ and $\{-20,20\}$, respectively, with no common root. Because the monic integer characteristic polynomials are coprime modulo 7, the two original sectors share no eigenvalue.

## Control at $J=0$

For both topologies, $C=i\sin(\Omega t)$ and $S_B=2\cos(\Omega t)$. The general linear coefficient is $L_\phi(t)=\tfrac12\sin\phi\sin(\Omega t)$, so the odd component vanishes identically at $\phi=0,\pi\bmod 2\pi$. The X and Y residuals are

$$
\delta_X=-\sin(\theta/2)\sin(\Omega t+\theta/2),\qquad
\delta_Y=-\sin^2(\theta/2)\cos(\Omega t).
$$

At $\vert \theta\vert =0.20$, the continuous-time maximum absolute residuals in both windows are $0.0998334$ for X and $0.0099667$ for Y. The long window spans exactly four periods, so both residuals have an exact continuous-time mean of zero. The X odd component persists within the window.

The analytic signals are $u_0^X=e^{i(\Omega t+\theta)}/2$, $u_0^Y=\cos\theta\,e^{i\Omega t}/2$ and $u_k=-e^{i\Omega t}/2$. All times pass the amplitude criterion and the PLV is exactly 1 for both axes. The circular mean phase difference is $\pi+\theta\bmod2\pi$ for X and $\pi$ for Y. At site 0 the envelope amplitudes are $1/2$ for X and $\tfrac12\cos\theta$ for Y. At the partner site the amplitude is $1/2$. The half-ranges are the same except for positive X rotations in the short window, where the site-0 maximum lies outside the window and the half-range is $(1+\cos\theta)/4$. X and Y differ even without coupling. The Y odd component and multifrequency phase fluctuations appeared with coupling.

## Scope of verification and reproduction

- **Analytic results.** We derived the linear coefficient for a general phase, axis independence of the even component, complementarity without rotation, the time and coupling parities for X and Y, and the uncoupled residuals, phases and amplitudes.
- **Numerical checks.** We compared signed residuals, even and odd components, phase differences, PLVs and amplitudes for all angles and conditions. Spectral reconstruction and direct state-vector calculations agreed within $1.5\times10^{-15}$ for occupations. The open-chain Majorana cross term agreed within $9.2\times10^{-15}$. A separate test of the general-phase formula at $\phi=\pi/4,\theta=\pm0.20$ agreed within $1.6\times10^{-15}$. Compared with the saved Y-rotation results, maximum absolute residuals and window means agreed within $4.5\times10^{-16}$, and phase summaries on each condition’s retained times agreed to the recorded precision. Halving the step changed the maximum absolute residual by at most $5.0\times10^{-8}$, the half-range by $2.0\times10^{-7}$, the circular mean phase difference by $0.0037^\circ$ and PLV by $1.6\times10^{-5}$.
- **Open questions.** We have not derived analytic extrema within the windows at $J=0.7$ or established whether the PLV and phase-difference rankings persist for other couplings, windows or envelope thresholds. The table reports sampled extrema.

Run the following commands at the repository root with NumPy 2.3.5. Regenerating the figure also requires Matplotlib.

~~~sh
python -B experiments/antiphase-xy-rotation-2026-11-10/run.py
python -B experiments/antiphase-xy-rotation-2026-11-10/plot.py
~~~

[Signed residuals and half-ranges](residuals.csv) · [Even and odd components versus formulas](parity.csv) · [Phases and envelopes](phases.csv) · [Signed waveforms and cross matrix elements](waveforms.csv) · [Verification errors and sampling details](audit.json)

In the phase CSV, $\texttt{native}$ denotes the times retained for each condition, $\texttt{axis_common}$ the intersection across axes at the same angle, and $\texttt{sign_common}$ the intersection across signs for the same axis. The waveform CSV contains both endpoints of each window and samples about 0.01 apart. The summaries use every point at intervals of about 0.002.
