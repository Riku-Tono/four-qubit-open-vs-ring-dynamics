[日本語](REPORT_ja.md)

# Verifying the antiphase constraints for four qubits

We start from $\lvert1000\rangle$ and label the sites $0,1,2,3$ from left to right. We use the same transverse-field Ising Hamiltonian as in the [phase analysis](../phase-alignment-2026-11-10/REPORT.md).

$$
H=\frac{\Omega}{2}\sum_{j=0}^3 X_j
  +\frac{J}{2}\sum_{(j,k)\in E} Z_jZ_k,\qquad
R_j(t)=\frac{1-\langle Z_j\rangle_t}{2}.
$$

The edge set is $E=\{01,12,23\}$ for the open chain and $E=\{01,12,23,30\}$ for the ring. All edges have the same coupling $J$, and we set $\hbar=1$. The proof holds for all real $J,\Omega,t$. The numerical checks use $\Omega=1$ as before.

## Endpoints of the open chain

With open boundaries, define Majorana operators using Jordan–Wigner strings from the left. This transformation expresses the transverse-field Ising chain as a quadratic form in fermionic operators. [Pfeuty (1970), §II.A](https://www.math.ucdavis.edu/~bxn/pfeuty1970.pdf)

$$
a_{2j}=\left(\prod_{\ell<j}X_\ell\right)Z_j,\qquad
a_{2j+1}=\left(\prod_{\ell<j}X_\ell\right)Y_j.
$$

These operators satisfy $\{a_m,a_n\}=2\delta_{mn}I$, $X_j=i a_{2j}a_{2j+1}$ and $Z_jZ_{j+1}=i a_{2j+1}a_{2j+2}$. Thus

$$
H=\frac{i}{2}\sum_{m=0}^6 c_m a_m a_{m+1},\qquad
(c_0,\ldots,c_6)=(\Omega,J,\Omega,J,\Omega,J,\Omega).
$$

The commutator gives $i[H,a_m]=c_m a_{m+1}-c_{m-1}a_{m-1}$, omitting missing terms at the ends. The vector of Majorana operators therefore evolves as $a(t)=e^{Mt}a(0)$. The nonzero entries of $M$ are $M_{m,m+1}=c_m$ and $M_{m+1,m}=-c_m$. In any computational-basis product state $\lvert b\rangle$, every $a_m$ except $a_0=Z_0$ contains an $X$ or a $Y$ and therefore has zero expectation. It follows that

$$
\langle Z_0(t)\rangle_b=(e^{Mt})_{00}\langle Z_0\rangle_b.
$$

The reflection $P=(03)(12)$ exchanges the endpoints, preserves $H$ and satisfies $P\lvert1000\rangle=\lvert0001\rangle$. Hence $\langle Z_3(t)\rangle_{1000}=\langle Z_0(t)\rangle_{0001}$. The initial sign of $Z_0$ on the right is $+1$, whereas in $\lvert1000\rangle$ it is $-1$. Both acquire the same factor $(e^{Mt})_{00}$. This gives $\langle Z_0(t)+Z_3(t)\rangle_{1000}=0$ and therefore $R_0+R_3=1$.

## Opposite sites of the ring

Let $P_2=(02)(13)$ be the half-turn and $K$ denote complex conjugation in the computational basis. Consider the antiunitary operator

$$
\Theta=P_2\left(\prod_{j=0}^3 Z_j\right)X_0X_2K.
$$

Every edge connects an even site in $\{0,2\}$ to an odd site in $\{1,3\}$. Conjugation by $X_0X_2$ therefore reverses the sign of every $ZZ$ term. Conjugation by $\prod_j Z_j$ changes the sign of all transverse-field terms. The operation $K$ preserves the real matrix $H$, and $P_2$ permutes terms with the same coefficients. Thus $\Theta H\Theta^{-1}=-H$. Antiunitary conjugation also changes the sign of $i$, giving

$$
\Theta e^{-itH}\Theta^{-1}=e^{+it(-H)}=e^{-itH}.
$$

We have $X_0X_2\lvert1000\rangle=\lvert0010\rangle$. The operator $\prod_j Z_j$ supplies a minus sign, and $P_2$ restores the original bit string. Thus $\Theta\lvert1000\rangle=-\lvert1000\rangle$, and the same relation holds for the evolved state. We also have $\Theta Z_0\Theta^{-1}=-Z_2$. The expectation of a Hermitian operator is real, so complex conjugation in the antiunitary transformation leaves the expectation unchanged. This gives $\langle Z_0\rangle_t=-\langle Z_2\rangle_t$ and hence $R_0+R_2=1$.

## Consequence for the phase

For $k=3$ in the open chain or $k=2$ in the ring, we have $R_0(t)-1/2=-(R_k(t)-1/2)$. As before, we remove the zero-frequency term and construct analytic signals from the positive-frequency components. Then $u_0=-u_k$, so the phase difference is $\pi$ wherever the envelope amplitude is nonzero.

## Numerical checks over a long window

The interval $0\le t\le256$ spans about 10.2 times the previous long window of $8\pi$ and about 40.7 periods at $J=0$. We tested ten conditions for each topology by adding $J=-2,-0.7,4$ to the previous seven points. The finest grid contained 51,201 points including both endpoints. Coarser grids were subsets of this grid.

For the eigendecomposition we evaluated $e^{-itH}\lvert1000\rangle$ directly at each time, so $\Delta t$ is the sampling interval. To study the effect of an actual integration step we also used Strang splitting. With transverse-field and coupling terms $H_X$ and $H_{ZZ}$, respectively, one step is

$$
S(\Delta t)=e^{-i\Delta t H_{ZZ}/2}
            e^{-i\Delta t H_X}
            e^{-i\Delta t H_{ZZ}/2}
$$

At each time we divided the probabilities by the squared state norm to determine the occupations. The residuals in the table are the maxima of $\lvert R_0+R_k-1\rvert$ over all values of $J$ and all sampled times. The waveform errors are the maxima of $\lvert R_i^{\rm Strang}-R_i^{\rm eig}\rvert$ over all values of $J$, times and sites.

| $\Delta t$ | Eigen residual, chain | Eigen residual, ring | Strang residual, chain | Strang residual, ring | Strang waveform error, chain | Strang waveform error, ring |
|---:|---:|---:|---:|---:|---:|---:|
| 0.080 | 8.45e−14 | 1.90e−13 | 5.91e−14 | 6.44e−15 | 1.56e−1 | 2.70e−1 |
| 0.040 | 8.45e−14 | 1.91e−13 | 1.42e−13 | 4.66e−15 | 3.97e−2 | 7.02e−2 |
| 0.020 | 8.70e−14 | 1.91e−13 | 1.59e−13 | 5.33e−15 | 9.91e−3 | 1.74e−2 |
| 0.010 | 8.70e−14 | 1.92e−13 | 3.94e−13 | 4.66e−15 | 2.47e−3 | 4.35e−3 |
| 0.005 | 8.70e−14 | 1.92e−13 | 6.79e−13 | 7.22e−15 | 6.18e−4 | 1.09e−3 |

Halving the step left the maximum eigendecomposition residual almost unchanged. The maxima occurred at $J=1.5$ for the open chain and $J=4$ for the ring. At $J=0$, the occupations agreed with $R_0=(1+\cos t)/2$ and $R_{1,2,3}=(1-\cos t)/2$ to within $1.17\times10^{-13}$ at all times.

For the open chain, $H_X,H_{ZZ}$ are both reflection-symmetric quadratic forms in Majorana operators. For the ring, the exponential of each term preserves $\Theta$. Strang splitting therefore preserves the occupation sum in exact arithmetic. In the numerical calculation, the residual in the sum stayed small while the errors in individual occupations fell by a factor of about four each time we halved the step. Before normalization, the maximum residuals at the finest step were $8.82\times10^{-14}$ for the open chain and $1.92\times10^{-13}$ for the ring with eigendecomposition, and $2.25\times10^{-11}$ and $4.39\times10^{-12}$, respectively, with Strang splitting. The maximum values of $\lvert\lVert\psi\rVert^2-1\rvert$ for Strang splitting were $2.20\times10^{-11}$ and $4.39\times10^{-12}$, respectively.

Run `python -B experiments/antiphase-constraints-2026-11-10/run.py` at the repository root using NumPy 2.3.5 to regenerate [results.json](results.json), which includes residuals and norm errors for each $J$ and step size.
