[日本語](REPORT_ja.md)

# Short-time distance law for the open Ising chain

November 9, 2026. Label the sites $0,\ldots,N-1$ and take

$$
H=\frac{\Omega}{2}\sum_{j=0}^{N-1}X_j+\frac{J}{2}\sum_{j=0}^{N-2}Z_jZ_{j+1},
\qquad
\lvert z\rangle=\lvert10\ldots0\rangle
$$

Here $\Omega,J$ are uniform nonzero real parameters. Define the connected correlation $C^{aa}_{ij}(t)=\langle \sigma_i^a(t)\sigma_j^a(t)\rangle-\langle\sigma_i^a(t)\rangle\langle\sigma_j^a(t)\rangle$. On an open chain of length $N\ge3$, every pair at distance $d=j-i\ge2$ satisfies

$$
(p_{XX},p_{YY},p_{ZZ})=(4d-2,\;4d,\;4d+2).
$$

Here $p_{aa}$ is the first nonzero order of $C^{aa}_{ij}(t)$. The proof applies to both odd and even $N$. We first give closed forms for the two pairs matched in the previous study, then derive the coefficients for all pairs. This report covers the earlier weak-link system only within the range of finite sizes checked.

## Leading coefficients for the two matched pairs

Let $L=(0,N-2)$ and $R=(1,N-1)$, and set $d=N-2$, $m=2d$, $M=m+1$, and $B=2^{m-2}$. The $XX$ coefficients are

$$
\begin{aligned}
[t^{4d-2}] C_L^{XX}
 &=\frac{\Omega^{2d}J^{2d-2}}{m((m-1)!)^2}B\bigl[B-(m^2-3m+4)\bigr],\\
[t^{4d-2}] C_R^{XX}
 &=\frac{\Omega^{2d}J^{2d-2}}{m((m-1)!)^2}B^2 .
\end{aligned}
$$

Set $S_Z=(M+2)2^{M-2}$ and $S_Y=M\,2^{M-4}(3M^2+7M-2)$. For each remaining coefficient, multiply the numerator in the appropriate column by the common factor on the right.

| Term | Numerator for $L$ | Numerator for $R$ | Common factor |
|:---|:---|:---|:---|
| $[t^{4d}]C^{YY}$ | $4M(2M-1)-S_Y$ | $2M^2(M+1)-S_Y$ | $\Omega^{2d}J^{2d}/[(M+1)!M!]$ |
| $[t^{4d+2}]C^{ZZ}$ | $4M-S_Z$ | $2(M+1)-S_Z$ | $\Omega^{2d+2}J^{2d}/[(M+1)!M!]$ |

## Formula and nonvanishing for $XX$

With $a_{2j}=(\prod_{k<j}X_k)Z_j,\ a_{2j+1}=(\prod_{k<j}X_k)Y_j$, we have $H=(i/2)\sum_{r=0}^{2N-2}u_r a_r a_{r+1}$, where $u_{2j}=\Omega,\ u_{2j+1}=J$. Under Heisenberg differentiation, $a_r$ moves right with weight $u_r$ and left with weight $-u_{r-1}$. Since $P=\prod_j X_j$ commutes with $H$, we can evaluate observables even under $P$ in the equal mixture of $\lvert z\rangle$ and $P\lvert z\rangle$. This is a Gaussian state in which the independent modes $i a_{2k+1}a_{2k+2}=Z_kZ_{k+1}$ are fixed and only the remaining mode formed by the two ends is maximally mixed. Wick's theorem therefore applies. See [Pfeuty, 1970](https://doi.org/10.1016/0003-4916%2870%2990270-8).

For $\Gamma_{rs}=(i/2)\langle[a_r(t),a_s(t)]\rangle$, the only initial correlations occur at odd $q$ on the edges $(q,q+1)$. The value of $g_q=\Gamma_{q,q+1}(0)$ at $q=1$ is $-1$, and elsewhere it is $+1$. For $r<s$, at least $s-r-1$ moves are necessary. Only initial edges with $r\le q<s$ are reachable in that many moves. Summing the shortest sequences yields

$$
[t^{s-r-1}]\Gamma_{rs}
=\frac{(-1)^s\prod_{\ell=r}^{s-1}u_\ell}{J(s-r-1)!}
\sum_{\substack{r\le q<s\\q\ {\rm odd}}}g_q\binom{s-r-1}{q-r}.
$$

With $x=2i,\ y=2j$, we have $C_{ij}^{XX}=\Gamma_{x,y+1}\Gamma_{x+1,y}-\Gamma_{x,y}\Gamma_{x+1,y+1}$. Both products start at order $4d-2$ or higher. For the four index pairs $(x,y+1),(x+1,y),(x,y),(x+1,y+1)$ in that order, the binomial sums above for $i\ge1$ are $2B,B/2,B,B$. For $i=0$ they are $2B-2m,B/2-2,B-2(m-1),B-2$. Substitution shows that for any pair with $i=0$ the formula for $L$ applies, and for $i\ge1$ the formula for $R$ applies. In the $L$ formula, the bracket is negative at $m=4,6$ and positive at $m=8$. For $m\ge8$, increasing $m$ by one doubles $B$, whereas $f(m)=m^2-3m+4$ satisfies $f(m+1)<2f(m)$. Thus neither coefficient vanishes.

## Lowest possible orders for $YY,ZZ$

The operator $Z_v$ is $i^v$ times an ordered Majorana product with initial index set $P_v=\{0,\ldots,2v\}$. For $Y_v$, replace the last index $2v$ by $2v+1$. Heisenberg differentiation moves occupied indices to adjacent positions. Terms in which the target is occupied cancel in pairs.

In the computational basis, the connected correlation is $\sum_{z'\ne z}\langle z|\sigma_i^a(t)|z'\rangle\langle z'|\sigma_j^a(t)|z\rangle$. Thus only terms in which the two Majorana products flip the same nonempty set of spins contribute. For final index set $S_v$, define the net number of rightward moves across the cut just after index $r$ by
$$
F_v(r)=|P_v\cap[0,r]|-|S_v\cap[0,r]|
$$
Since $P_v$ fills consecutive positions from the left end, $F_v\ge0$. The count is nondecreasing up to $2v$ and nonincreasing thereafter, with neighboring values differing by at most one. The Taylor order is at least $\sum_r F_v(r)$ over all cuts, with equality when every move is rightward. Whether spin $k$ flips depends on the parity of the number of occupied indices to the right of $2k$. The initial $Z_v$ is diagonal, so the final flip is determined by the parity of $F_v(2k)$.

Set $\ell=2i,\ r_*=2j$. At least one even cut has both $F_i,F_j$ odd. By monotonicity, at least one count is positive at each cut throughout $[\ell,r_*]$. At even cuts the parities match, so the sum is at least two. If the sum is one at an odd cut, the only possible sequences including the neighboring even cuts are the following.

- $(2,0)\to(1,0)\to(1,1)$. This requires $F_i(\ell)\ge2$, hence at least one move at $\ell-1$ outside the interval.
- $(1,1)\to(0,1)\to(0,2)$. This requires $F_j(r_*)\ge2$, hence at least one move at $r_*+1$ outside the interval.

By monotonicity each pattern occurs at most once. If an endpoint lacks the required exterior cut, the corresponding pattern cannot occur. The exterior moves therefore compensate for any deficits at odd cuts, giving at least $2(2d+1)=4d+2$ moves in total across both operators. For $YY$, each initial set has already made the first rightward move of the corresponding $ZZ$ sequence. Subtracting two from the same lower bound gives a minimum order of $4d$.

## Coefficients at the lowest possible order for all pairs

Equality requires $F_i+F_j=2$ at each even cut in the interval. From left to right, the states occur in the order $(2,0),(1,1),(0,2)$, each in a contiguous block. Let the spin interval where $(1,1)$ occurs be $[a,b]\subseteq[i,j]$. The only moves outside the interval can occur at the two positions that compensate for the odd-cut deficits above. Neither produces a spin flip. Thus $[a,b]$ is nonempty. If another state precedes or follows $[a,b]$, one deficit of the corresponding type must occur at an odd cut to offset the exterior move. This uniquely determines the final index sets at equality.

- On the left, start from $P_i$, remove $2i$ and add $2b+1$. If $a>i$, also replace $2i-1$ by $2a-1$.
- On the right, start from $P_j$, remove $2a$ and add $2j+1$. If $b<j$, also replace $2b+2$ by $2j+2$.
- If $i=0$, then $a=i$ is required. If $j=N-1$, then $b=j$ is required.

Set $m=2d,\ p=2(a-i),\ q=2(b-i)$. At the lowest order all moves are rightward, and the product of their weights is $\Omega^{2d+2}J^{2d}$. To see this, assign two moves to each cut in the interval. Each of the two possible deficits shifts a move from one odd cut to another. On the left, the final two particles make $p,q+1$ moves, respectively. We use the reflection principle to count sequences in which the left particle never overtakes the right. Dividing by the Taylor factorial gives
$$
\frac{1}{p!(q+1)!}-\frac{1}{(p-1)!(q+2)!}
=\frac{q-p+2}{p!(q+2)!}.
$$
A term with a negative factorial in the denominator counts as zero. For $p=0$ only one particle moves. On the right, among the indices from $2a$ to $2j$, the first $q-p+1$ move once and the remaining $m-q$ move twice. Counting sequences in which the cumulative number of second moves never exceeds the number of first moves gives the coefficient $(q-p+2)/[(m-p+2)!(m-q)!]$ after division by the factorial. The contribution of interval $[a,b]$ to $ZZ$ is therefore the common factor $\Omega^{2d+2}J^{2d}$ multiplied by
$$
W_{pq}=\frac{(q-p+2)^2}{p!(q+2)!(m-p+2)!(m-q)!}
$$
The first rightward move on each side is unique. Removing these moves gives all shortest sequences for $YY$. From the ratio of the Taylor factorials, the $YY$ weight is $\Omega^{2d}J^{2d}$ times $W_{pq}(p+q+1)(2m-p-q+1)$.

**Sign.** Canceling the intersection of the two final index sets leaves $d$ adjacent Majorana pairs. They initially correspond to the bonds from $i$ to $j$, a total of $d$ bonds. If $a>i$, replace bond $(a-1,a)$ by $(i-1,i)$. If $b<j$, replace $(b,b+1)$ by $(j,j+1)$. Reordering the Majorana product contributes the sign $(-1)^i$. For each left index $s$, count the right indices less than $s$. The contribution from the left prefix $\{0,\ldots,2i-1\}$ has the parity of $i$. If $a>i$, removing $2i-1$ and adding $2a-1$ leaves the parity unchanged because each counts an odd number. The last left index $2b+1$ counts $2b$ indices. Combining the original phase $\mathrm{i}^{i+j}$ with the phase from $a_{2k+1}a_{2k+2}=-\mathrm{i}Z_kZ_{k+1}$ on each bond, the final sign is the product over the selected $d$ bonds of $z_kz_{k+1}$.

**Absence of cancellation.** Only bond $(0,1)$ is negative in the initial state.

- For $i\ge2$ all terms are positive.
- For $i=0$ we have $p=0$. Only the $q=0$ term is positive when allowed, and all others are negative. Since $W_{0,2}/W_{0,0}=m(m-1)/3\ge4$, the negative terms dominate. The extra factor for $YY$ also increases as $q=0$ changes to two.
- For $i=1$ only $p=0$ gives positive terms. For each $q\ge2$, the absolute ratio of the negative $p=2$ term to the positive $p=0$ term in $ZZ$ is $(q/(q+2))^2(m+2)(m+1)/2\ge15/4$. For $YY$, the ratio of the extra factors is at least $1-4/(m+1)^2\ge21/25$, so the full ratio exceeds three. Even if $q=0$ is allowed, the net negative contribution at $q=2$ outweighs the positive term at $q=0$.

Thus the leading orders attain the lower bounds for every pair. Evaluating this sum gives the closed forms for the two matched pairs. For $L$ set $p=0,\ n=q+1$, and for $R$ set $q=m,\ n=m-p+1$. Both give $W_{pq}=(n+1)\binom{M}{n}/[(M+1)!M!]$, with the additional $YY$ factor $n(2M-n)$. For $L$ only $n=1$ has a positive sign, and for $R$ only $n=M$ does. Summing the weights over odd $n$ via the factorial moments of the binomial coefficients gives $S_Z,S_Y$. Incorporating the signs then yields the coefficient table.

## Independent checks

- Independently of the closed-form derivation, `verify.py` iterates nested commutators of Majorana operators using integers and subtracts the product of the one-body expectations. For $N=4,\ldots,12$, all 54 cases covering both pairs and three axes had zero coefficients below the leading order and leading coefficients matching the formulas. We repeated the check for four sizes with $\Omega=3/4,\ J=-2/3$.
- For $N=4,\ldots,9$, all 36 cases also agreed with an existing computational-basis expansion of $H^k\lvert z\rangle$ that does not use the Jordan–Wigner transformation. Every coefficient through order $4d+2$ matched at each size, as did the 18 saved coefficients for $N=4,6,8$.
- We checked the all-pairs formulas against a computational-basis expansion for $N=3,\ldots,9$. The 84 pairs at distance $d\ge2$ gave 252 cases across three axes. Every leading order and coefficient agreed.
- To reproduce both checks, run `python -B verify.py` in this directory with the Python standard library and the files from the earlier experiments.

## Comparison with prior work

| Primary source | Points of agreement and differences in assumptions |
|:---|:---|
| [Pfeuty (1970)](https://doi.org/10.1016/0003-4916%2870%2990270-8) and [Calabrese, Essler and Fagotti (2012), §3.2, Eq. (49)](https://arxiv.org/pdf/1204.3911) | The free-fermion mapping of the transverse-field Ising chain and the evaluation of correlations by Wick's theorem or Pfaffians are established methods. The latter paper mainly analyzes intermediate- and long-time limits and distinguishes them from the short-time limit at fixed distance in §1.3. |
| [Kaneko and Danshita (2023), Eqs. (6), (18)](https://arxiv.org/pdf/2301.01407) | Their transverse connected correlation uses the same four-Majorana Wick decomposition as $XX$ here. Their initial state is polarized along the transverse field, so the initial Majorana correlations and resulting coefficients differ. |
| [Iglói and Rieger (2000), Eqs. (8), (9), (11)](https://www.rieger.uni-saarland.de/Paper/PRL85.3233.pdf) | For a uniformly ordered initial state on the open chain, they express the longitudinal connected correlation between the ends as the squared modulus of a Majorana propagation amplitude. Expanding their propagator at short times gives, in our notation, distance $d=N-1$ and leading order $4d+2$. |
| [Lienhard et al. (2018), §V.B, Appendix E.1, Eqs. (E5)–(E7)](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.8.021070) | For a Rydberg sweep starting with all atoms in the ground state, their short-time expansion using an average Hamiltonian gives the connected density correlation at distance $d$ a leading power of $T^{4d+2}$. The connected correlation of density $n_j=(1-Z_j)/2$ is $C^{ZZ}/4$, so this is a direct precedent for the same order law. |
| [Eisler, Maislinger and Evertz (2016), §§II and VII](https://arxiv.org/pdf/1610.01540) | They study the dynamics of an ordered open chain after local Majorana excitations or strings of spin flips. They focus on one-body magnetization and entropy, mentioning two-body correlations in the conclusion as a subject for future comparison. |

We can also compare coefficients with Lienhard et al. For a uniform chain of coordination number two, set the interaction to $U=2J$ and the constant detuning to $\delta=U$. The detuning then cancels the one-body $Z$ term from the density interaction. Substituting into Eqs. (E5)–(E7) with $\Omega=1,\ J=0.7$, we find that for distances $1,2,3$ the leading coefficients of $C^{ZZ}/4$ are $49/3600,\ 2401/13500000,\ 2401/4050000000$, respectively. An exact series for a uniform eight-site ring with every site in $\lvert0\rangle$ gave the same three coefficients. This application of the formulas assumes a static, uniform system, whereas our chain has open boundaries and one endpoint flipped. See [Lienhard et al. (2018), Appendix E](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.8.021070).

This survey found precedents for the $ZZ$ distance exponent and the Wick decomposition used to compute $XX$. Within the sources surveyed, we did not identify a combined formula for the three-axis distance laws and leading coefficients of an open chain with one endpoint flipped. Novelty remains undetermined.
