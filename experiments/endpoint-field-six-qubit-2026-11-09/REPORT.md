[日本語](REPORT_ja.md)

# Linear response of the seam share for six qubits

November 9, 2026. We extended the four-qubit endpoint-field experiment to six qubits. At both sizes we used $\Omega=1$, $J=0.7$, and $0\le t\le3.688$. We set $\lambda=0.5$ for the weak link and $\lambda=0$ for the open-chain reference, adding the same perturbation $\epsilon(X_0-X_{N-1})$ to both.

## Mapping between initial states

$$
H_{\lambda,\epsilon}=\frac{\Omega}{2}\sum_{i=0}^{N-1} X_i
+\frac{J}{2}\left(\sum_{i=0}^{N-2}Z_iZ_{i+1}+\lambda Z_{N-1}Z_0\right)
+\epsilon(X_0-X_{N-1}).
$$

Following the [four-qubit construction](../../README.md#171-exact-symmetry-explanation), let $R$ denote site reflection $r(i)=N-1-i$ and $K$ complex conjugation in the computational basis. Define $\Gamma_N=(\prod_i Z_i)(\prod_{i\text{ even}}X_i)$ and $\Theta_N=R\Gamma_N K$. Under $\Gamma_N$, each $X_i$ changes sign, and exactly one factor in each $Z_iZ_j$ bond changes sign. For even lengths, the seam also connects an even site to an odd site. Reflection $R$ exchanges the endpoint fields, so the real matrix $H_{\lambda,\epsilon}$ satisfies

$$
\Theta_N H_{\lambda,\epsilon}\Theta_N^{-1}=-H_{\lambda,-\epsilon},
\qquad
\Theta_N e^{-itH_{\lambda,\epsilon}}\Theta_N^{-1}=e^{-itH_{\lambda,-\epsilon}}.
$$

In the second identity, $i\mapsto-i$ from antiunitarity cancels the overall sign change of the Hamiltonian. Taking site 0 at the left end, we have $X_0X_2X_4\lvert100000\rangle=\lvert001010\rangle$ for six qubits. The product of all $Z$ operators gives a phase of $+1$, and reflection then yields $\Theta_6\lvert100000\rangle=\lvert010100\rangle$. The same steps give $\Theta_4\lvert1000\rangle=-\lvert0100\rangle$.

For the connected correlation $C^{aa}_{ij}=\langle\sigma_i^a\sigma_j^a\rangle-\langle\sigma_i^a\rangle\langle\sigma_j^a\rangle$ of each pair, define the difference between the weak-link system and the reference as $D_{ij}^a=C_{ij}^{aa}(\lambda=0.5)-C_{ij}^{aa}(\lambda=0)$.

$$
I_{ij}=\int_0^{3.688}\sum_{a=x,y,z}(D_{ij}^a)^2\,dt,
\qquad Q_{0,N-1}=\frac{I_{0,N-1}}{\sum_{i<j} I_{ij}}.
$$

The transformation $\Theta_N$ maps each Pauli operator to the same channel at the reflected site, up to a sign. The transformation is the same for both values of $\lambda$, so the sign disappears when we square the difference. Reflection preserves the sum over all pairs and maps the seam $(0,N-1)$ to itself. Thus $Q_A(\epsilon)=Q_B(-\epsilon)$ holds exactly. The same-sign difference $\Delta Q(\epsilon)=Q_A(\epsilon)-Q_B(\epsilon)$ is odd, so extrapolating $\Delta Q/\epsilon$ in $\epsilon^2$ gives an intercept corresponding to $\Delta Q'(0)$.

## Slope of the same-sign difference

We diagonalized the real symmetric Hamiltonians of dimensions 16 and 64 in double precision to obtain the state at each time. We evaluated the evolution separately for each sign of $\epsilon$ and computed $Q$ by trapezoidal integration on a uniform grid. The table shows the results at $\Delta t=0.001$, averaging $\Delta Q/\epsilon$ over both signs.

| $\lvert\epsilon\rvert$ | Four qubits, $Q_{03}$ | Six qubits, $Q_{05}$ |
|---:|---:|---:|
| 0.050000 | 1.150233194 | 1.955430840 |
| 0.025000 | 1.213802682 | 2.168024213 |
| 0.012500 | 1.229989276 | 2.224275523 |
| 0.006250 | 1.234054240 | 2.238535430 |
| 0.003125 | 1.235071625 | 2.242112764 |

| $\Delta t$ | Method | $\Delta Q'_4(0)$ | $\Delta Q'_6(0)$ |
|---:|:---|---:|---:|
| 0.001 | Quadratic extrapolation in $\epsilon^2$ using the three points nearest the origin | 1.235410855 | 2.243306307 |
| 0.001 | Direct differentiation at $\epsilon=0$ | 1.235410855 | 2.243306307 |
| 0.0005 | Direct differentiation at $\epsilon=0$ | 1.235410967 | 2.243306467 |

For direct differentiation we used the Fréchet derivative of the matrix exponential to obtain $\partial_\epsilon\lvert\psi\rangle$, then applied the chain rule to the expectations, connected correlations, and ratio of integrals in turn. For six qubits, extrapolation and direct differentiation agreed to within $8.3\times10^{-10}$. Halving the integration step changed the direct derivative by $1.60\times10^{-7}$. An independent implementation of Taylor propagation and the tangent equation at $\Delta t=0.001$ gave $2.243306307339$.

Under these conditions, the six-qubit slope is **1.81584 times** the four-qubit slope. The normalization includes six pairs for four qubits and 15 pairs for six qubits. For initial state A at $\epsilon=0$, the derivative of the seam integral fell from $0.21316$ to $0.19190$, while the integral over all pairs fell from $0.36029$ to $0.15338$. We compare the response of the share normalized by each system's own integral over all pairs, with the same observation time and the same choice of left-end excitation.

## Error under field reversal

Separately from the slope, we checked $E(\epsilon)=Q_A(\epsilon)-Q_B(-\epsilon)$. Across all ten six-qubit cases, the maximum absolute value at $\Delta t=0.001$ was at most $6.3\times10^{-15}$, and at $\Delta t=0.0005$ it was at most $6.6\times10^{-15}$. Every matrix element of $\Theta_N H_{\lambda,\epsilon}\Theta_N^{-1}+H_{\lambda,-\epsilon}$ vanished in double precision. The largest amplitude difference between the transformed six-qubit state and its partner was $2.3\times10^{-15}$.

To regenerate `results.json`, run `python run.py` in this directory with NumPy 2.0 or later. The script reads the existing four-qubit file `endpoint-field-zero-slope-2026-11-09/results.json` as a cross-check and reproduces $Q_{03}$ at both integration steps.
