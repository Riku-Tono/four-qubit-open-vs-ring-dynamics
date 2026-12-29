[日本語](REPORT_ja.md)

# Short-time expansions for two pairs across the seam

November 9, 2026. With the same $\Omega=1$, $J=0.7$, and $\epsilon=0$ as before, we compared the weak-link system $\lambda=0.5$ with the open chain $\lambda=0$. The initial states $\lvert1000\rangle$ and $\lvert100000\rangle$ have only the leftmost site excited. We studied the matched pairs $02\to04$ and $13\to15$ through the connected correlations $C_{ij}^{aa}(t)=\langle\sigma_i^a\sigma_j^a\rangle-\langle\sigma_i^a\rangle\langle\sigma_j^a\rangle$.

## First nonzero terms

For an expansion $C(t)=a t^p+O(t^{p+2})$, each entry gives $a t^p$. We computed the coefficients exactly as rational numbers.

| System / pair | $\lambda$ | $XX$ | $YY$ | $ZZ$ |
|:---|---:|:---|:---|:---|
| 4 / 02 | 0.5 | $-\frac{49}{600}t^6$ | $-\frac{2401}{153600}t^8$ | $-\frac{2401}{3840000}t^{10}$ |
| 4 / 02 | 0 | $-\frac{49}{900}t^6$ | $-\frac{2401}{960000}t^8$ | $-\frac{2401}{24000000}t^{10}$ |
| 6 / 04 | 0.5 | $-\frac{49}{1800}t^6$ | $-\frac{26411}{3840000}t^8$ | $-\frac{26411}{96000000}t^{10}$ |
| 6 / 04 | 0 | $+\frac{2401}{3240000000}t^{14}$ | $-\frac{18941489}{4976640000000000}t^{16}$ | $-\frac{40353607}{671846400000000000}t^{18}$ |
| 4 / 13 | 0.5 | $+\frac{49}{600}t^6$ | $+\frac{98441}{19200000}t^8$ | $+\frac{2401}{19200000}t^{10}$ |
| 4 / 13 | 0 | $+\frac{49}{900}t^6$ | $-\frac{31213}{14400000}t^8$ | $-\frac{26411}{216000000}t^{10}$ |
| 6 / 15 | 0.5 | $+\frac{49}{1800}t^6$ | $+\frac{21609}{6400000}t^8$ | $+\frac{31213}{288000000}t^{10}$ |
| 6 / 15 | 0 | $+\frac{2401}{1012500000}t^{14}$ | $-\frac{280828163}{74649600000000000}t^{16}$ | $-\frac{40824203}{671846400000000000}t^{18}$ |

Setting $M=40H$, we calculated the integer vectors $v_k=M^k\lvert A\rangle$ through order 20. The coefficient of $t^n$ in each expectation is

$$
[t^n]\langle O\rangle_t=\frac{i^n}{40^n n!}\sum_{k=0}^{n}(-1)^k\binom{n}{k}\langle v_{n-k}|O|v_k\rangle.
$$

We subtracted the product of the one-body expectations as a series and verified that all coefficients below the tabulated orders vanish. For a real Hamiltonian and real initial state, same-axis two-body expectations are even in $t$. The one-body expectations of $X,Z$ are even and that of $Y$ is odd, so the same-axis connected correlations are also even. We independently checked the leading terms in all 24 cases using nested commutators of Pauli operators.

## Effect of changing the paths

In the open chain, each pair has a unique connecting path. Removing any bond on the path separates the two sites into different components. Since the initial state is a product state, the connected correlation would then vanish identically. Every nonzero series term must therefore involve every bond on the path. When the open-chain path grew from two to four edges, the leading orders of $XX,YY,ZZ$ each increased by eight. For the open chain, the leading $XX$ coefficient also changed from negative for pair 02 to positive for 04. In the weak-link system a two-edge path crosses the seam, and the orders remained $(6,8,10)$.

In the four-qubit weak-link system, each pair has two paths of two edges each. For $XX$ at order $t^6$, removing the central bond $12$ leaves only the path through the seam and gives $\mp49/1800$. Removing the seam leaves only the open-chain path and gives $\mp49/900$. Their sum is $\mp49/600$, the value with both paths present. The upper sign corresponds to 02 and the lower to 13. This check used a separate four-qubit calculation with the central bond removed.

Thus, for the difference $D=C_{0.5}-C_0$, **the leading XX coefficient is the same for four and six qubits**. For $02\to04$ it is $-49/1800$, and for $13\to15$ it is $+49/1800$, in both cases at order $t^6$. For four qubits, subtraction cancels the open-chain path contribution. For six qubits, the open-chain XX series starts at $t^{14}$. For both matches, the leading YY and ZZ coefficients of the difference have smaller magnitudes for six qubits. Explaining the change in the integrated squared XX difference through $T=3.688$ also requires terms beyond the leading $t^6$.

## Numerical checks at finite times

Independently of the series calculation, we evaluated finite-time states using a Chebyshev expansion of the exponential operator. We computed the exponential to 80 digits and directly evaluated connected correlations at $t=0.4,0.2,0.1,0.05,0.025,0.0125$. Raising the precision to 96 digits and the polynomial degree from 64 to 80 changed the waveforms by at most $2.4\times10^{-35}$ in relative terms. At the times shared with the earlier double-precision waveforms, the maximum absolute difference was less than $1.0\times10^{-15}$. See [Chebyshev propagation by Tal-Ezer and Kosloff](https://cris.huji.ac.il/en/publications/an-accurate-and-efficient-scheme-for-propagating-the-time-depende/).

| $t$ | Maximum of $\lvert C(t)/(a t^p)-1\rvert$ over all 24 cases |
|---:|---:|
| 0.1 | $1.0744\times10^{-2}$ |
| 0.05 | $2.6965\times10^{-3}$ |
| 0.025 | $6.7478\times10^{-4}$ |
| 0.0125 | $1.6874\times10^{-4}$ |

Halving the time reduced the error by a factor of about four, consistent with $C(t)/(a t^p)=1+O(t^2)$. At $t=0.025$, the open-chain ZZ correlation for six-qubit pair 04 is $-8.74\times10^{-40}$, so we subtracted the product of one-body expectations from the two-body expectation at high precision. The effective order $\log_2|C(0.025)/C(0.0125)|$ from the two smallest times was within $7.4\times10^{-4}$ of the exact order in all 24 cases.

Run `python -B run.py` using only the Python standard library. The script reads the preceding `seam-neighbor-waveforms-2026-11-09` directory and saves the exact coefficients through order 20, finite-time waveforms, and checks of the system differences and paths in `results.json`.
