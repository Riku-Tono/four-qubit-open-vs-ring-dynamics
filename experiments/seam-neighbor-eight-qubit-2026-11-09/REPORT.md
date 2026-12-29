[日本語](REPORT_ja.md)

# Path length and leading orders of connected correlations for eight qubits

November 9, 2026. We used the same transverse-field Ising model with $\Omega=1$, $J=0.7$, $\epsilon=0$, and initial state $\lvert10000000\rangle$. We compared the open chain $\lambda=0$ with a system in which a weak bond connects endpoints $0\!-\!7$ at $\lambda=0.5$. We studied the same-axis connected correlations $C_{ij}^{aa}(t)=\langle\sigma_i^a\sigma_j^a\rangle-\langle\sigma_i^a\rangle\langle\sigma_j^a\rangle$.

## Leading terms for pairs 06 and 17

The pair correspondences are $02\to04\to06$ and $13\to15\to17$. In the eight-qubit open chain, both pairs are six edges apart. With the weak link, the two-edge paths are $0\to7\to6$ and $1\to0\to7$, respectively. Each cell shows the first nonzero term in $C(t)=a t^p+O(t^{p+2})$.

| Pair | System | $XX$ | $YY$ | $ZZ$ |
|:---|:---|:---|:---|:---|
| 06 | Open | $+\frac{109531219}{79388100000000000000}t^{22}$ | $-\frac{93257185777}{922310737920000000000000000}t^{24}$ | $-\frac{28126464079}{35970118778880000000000000000}t^{26}$ |
| 17 | Open | $+\frac{5764801}{3721317187500000000}t^{22}$ | $-\frac{93176478563}{922310737920000000000000000}t^{24}$ | $-\frac{309633226511}{395671306567680000000000000000}t^{26}$ |
| 06 | Weak link | $-\frac{49}{1800}t^6$ | $-\frac{26411}{3840000}t^8$ | $-\frac{26411}{96000000}t^{10}$ |
| 17 | Weak link | $+\frac{49}{1800}t^6$ | $+\frac{21609}{6400000}t^8$ | $+\frac{31213}{288000000}t^{10}$ |

In the open chain, as the system grows from four to six to eight qubits, each additional two edges on the path raise the leading order by eight on each axis. With the weak link, the leading orders stay at $(6,8,10)$. For both pairs and all three axes, the leading terms of the difference $C_{0.5}-C_0$ agree exactly between six and eight qubits. For $XX$, the coefficient of $t^6$ agrees for four, six, and eight qubits.

## All pairs grouped by distance

For all 28 pairs in each system, we defined $d$ as the number of edges in a shortest path in that system. Distance four in the weak-link system includes pairs with two shortest paths. Every pair in a row had the indicated orders.

| $d$ | Open-chain pairs | Weak-link pairs | $p_{XX}$ | $p_{YY}$ | $p_{ZZ}$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 8 | 4 | 4 | 6 |
| 2 | 6 | 8 | 6 | 8 | 10 |
| 3 | 5 | 8 | 10 | 12 | 14 |
| 4 | 4 | 4 | 14 | 16 | 18 |
| 5 | 3 | 0 | 18 | 20 | 22 |
| 6 | 2 | 0 | 22 | 24 | 26 |
| 7 | 1 | 0 | 26 | 28 | 30 |

In this range, $d\ge2$ gives $(p_{XX},p_{YY},p_{ZZ})=(4d-2,4d,4d+2)$. For adjacent pairs, the second-order coefficient of $XX$ vanishes, and the series starts at fourth order. This three-axis check of the distance law is a finite-size result for the stated initial state and couplings.

## General $XX$ formula for the two matched pairs on the open chain

For open-chain $XX$, we can derive the leading orders of the two matched pairs for the family of initial states $\lvert10\ldots0\rangle$, uniform nonzero $\Omega,J$, and even $N\ge4$ using the Jordan–Wigner transformation. See [Pfeuty, 1970](https://doi.org/10.1016/0003-4916%2870%2990270-8).

Set $d=N-2$, $m=2d$, $B=2^{m-2}$, and $F=\Omega^{2d}J^{2d-2}/[m((m-1)!)^2]$. Then

$$
\begin{aligned}
[t^{4d-2}]\, C_{0,N-2}^{XX} &= FB\bigl[B-(m^2-3m+4)\bigr],\\
[t^{4d-2}]\, C_{1,N-1}^{XX} &= FB^2 .
\end{aligned}
$$

Define the Majorana operators $a_{2k}=(\prod_{\ell<k}X_\ell)Z_k$ and $a_{2k+1}=(\prod_{\ell<k}X_\ell)Y_k$. Since $X_k=i a_{2k}a_{2k+1}$ and $Z_kZ_{k+1}=i a_{2k+1}a_{2k+2}$, time evolution reduces to nearest-neighbor motion along the Majorana chain, with edge weights $u_{2k}=\Omega$ and $u_{2k+1}=J$. Mixing the initial state and its global spin flip in equal proportions preserves the expectations of $XX$ and one-body $X$, both even under the global flip. The mixture fixes the occupations of neighboring Majorana pairs $(2k+1,2k+2)$ and leaves the mode formed by the two ends maximally mixed, so Wick's theorem applies.

Set $\Gamma_{rs}(t)=\frac{i}{2}\langle[a_r(t),a_s(t)]\rangle$. Initially, for odd $q$, only edges of the form $(q,q+1)$ are correlated. For $g_q=\Gamma_{q,q+1}(0)$, the case $q=1$ gives $-1$, and the others give $+1$. Thus for $r<s$, the expansion of $\Gamma_{rs}(t)$ begins no earlier than order $s-r-1$. Summing all shortest moves gives the coefficient at that order,

$$
[t^{s-r-1}]\Gamma_{rs}
=\frac{(-1)^s\prod_{\ell=r}^{s-1}u_\ell}{(s-r-1)!}
\sum_{\substack{r\le q<s\\q\ {\rm odd}}}
\frac{g_q}{u_q}\binom{s-r-1}{q-r}.
$$

Wick's theorem yields $C_{ij}^{XX}=\Gamma_{2i,2j+1}\Gamma_{2i+1,2j}-\Gamma_{2i,2j}\Gamma_{2i+1,2j+1}$. Each product is of order at least $4d-2$. Substituting the binomial sums above gives the two general formulas. For even $N\ge4$, either $m=4$ or $m\ge8$, and neither coefficient vanishes. The formulas matched the exact series coefficients for $N=4,6,8$.

## Checks and reproduction

- We used integer powers of $40H$ to expand through order 30, then subtracted products of one-body expectations as exact rational series. For the 12 cases involving the two matched pairs, an independent calculation with nested commutators in the Pauli basis reproduced all coefficients through order 28.
- We also evaluated these two pairs by Chebyshev propagation. Raising the precision from 110 to 130 decimal digits and the degree from 80 to 96 produced a maximum relative change of $3.81\times10^{-42}$. At $t=0.0125$, the maximum relative deviation from the leading term was $1.69\times10^{-4}$, and at $t=0.025$ it was $6.75\times10^{-4}$. Halving the time reduced the deviation by a factor of about four, consistent with an $O(t^2)$ correction after division by the leading term. See [Tal-Ezer and Kosloff, 1984](https://doi.org/10.1063/1.448136).
- Run `python -B run.py` with the Python standard library. The script reads calculation routines and reference coefficients from the preceding short-time expansion directory. It saves the leading terms for all pairs, the exact series for the two matched pairs, and their finite-time correlations in `results.json`. This calculation concerns short-time correlations.
