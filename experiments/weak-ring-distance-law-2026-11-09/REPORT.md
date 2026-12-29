[日本語](REPORT_ja.md)

# Short-time distance law and two-path cancellation on a ring with a weak link

November 9, 2026. Take initial state $\lvert10\ldots0\rangle$, uniform transverse field $\Omega/2$, ordinary $ZZ$ coupling $J/2$, and seam $(N-1,0)$ coupling $\lambda J/2$. Here $\Omega,J$ are nonzero real numbers. The distance on the ring is $d=\min(j-i,N-j+i)$, and $p_{aa}$ is the first nonzero Taylor order of the same-axis connected correlation $C_{ij}^{aa}$. Since the Hamiltonian and initial state are real, the one-body expectations of $X,Z$ are even under time reversal, and those of $Y$ are odd. The same-axis two-body expectations and products of one-body expectations are even for all three axes, so the connected correlations are also even.

**For the previously studied value $\lambda=1/2$, the following holds for every $N\ge3$ and every pair.**

| Distance | $p_{XX}$ | $p_{YY}$ | $p_{ZZ}$ |
|:---|---:|---:|---:|
| $d=1$ | 4 | 4 | 6 |
| $d\ge2$ | $4d-2$ | $4d$ | $4d+2$ |

This includes antipodal pairs for even $N=2d$. The proof combines a uniform bound for large $d$, an exhaustive check of finitely many integer coefficients for $d<400$, and exact calculations for small special cases. **Varying the strength of the weak link can cancel the leading term.** We give an example below.

## Terms spanning the entire ring and decomposition into two paths

Treating every bond as an independent variable makes each Taylor coefficient a polynomial in the transverse field and the couplings. We can evaluate each monomial on the graph containing only the bonds that appear in it. If the measured sites belong to separate components, the connected correlation vanishes. If they belong to the same component, the other components factor out of the expectation. Thus any monomial omitting at least one bond reduces to an open-chain calculation.

A monomial containing all bonds requires at least $N$ bond commutators. We obtain an additional lower bound on transverse-field commutators by expanding the connected correlation in products of two Heisenberg operators and tracking the spin flips in each Pauli product.

1. For a product state, only terms in which the two operators flip the same nonempty set of spins survive in the connected correlation. For each operator, the set of sites ever flipped grows as a connected region from the measured site. Before another site can first flip, a $ZZ$ commutator must transfer a $Z$ factor to it from a neighbor that is already flipped. An $X$ commutator must then act there.
2. Since the final flip sets share a site, the union of all sites ever flipped contains a path between the two measured sites. It therefore contains at least $d+1$ sites.
3. For $XX,YY$, each operator initially flips a different measured site. Thus the total number of $X$ commutators across both operators is odd at each measured site and even elsewhere. Each other site ever flipped requires at least two, giving at least $2d$ in all. For $ZZ$, both initial flip sets are empty, so every site ever flipped requires at least two, giving at least $2d+2$ in all.

Consequently, $XX$ has no term containing every bond through order $4d-2$. For $YY,ZZ$ with $N>2d$, the same holds through orders $4d,4d+2$, respectively. For an antipodal pair with $N=2d$, a term containing every bond at those orders would require precisely $d+1$ sites ever flipped, filling a single shortest path. When $d\ge3$, two neighboring sites on the opposite arc remain unflipped, so the $ZZ$ bond between them cannot appear in a commutator. The only exception to this argument occurs at $N=4,d=2$ for $YY,ZZ$.

The open-chain lower bound does not require uniform couplings. For a shortest path of $d$ edges, any contributing open-chain monomial up to the candidate order contains those $d$ edges. In the previous open-chain formulas, $XX$ uses only the path edges, whereas $YY,ZZ$ may also use the one edge immediately outside each measurement site. Thus if the opposite arc has length at least three, cutting one of its interior edges isolates the contribution of the path including both exterior edges. When there are two shortest paths, any monomial covering both would require every bond. Except for the $N=4$ case above, **the coefficient at the candidate order is therefore the sum of the two path contributions**.

## Exact coefficients for each path at $d\ge2$

Take one shortest path $P=(v_0,\ldots,v_d)$, with exterior vertices $v_-$ and $v_+$. Let $z_v$ denote the initial eigenvalue of $Z_v$. For each edge $e=(u,v)$ define $\kappa_e=J_e/J$, $g_e=z_u z_v$, and $b_e=g_e/\kappa_e$, and set $\Pi=\prod_{e\in P}\kappa_e^2$. We treat $N=4,d=2$ separately because the path and the two exterior edges cover the entire ring.

### $XX$

Set $m=2d$. Associate edge $k$ of the path with $r=2k+1$ for $k=0,\ldots,d-1$, and define $w_r=b_e\binom{m}{r}$. Substitution of the shortest moves into the four open-chain Majorana correlations yields
$$
[t^{4d-2}]C_P^{XX}
=\frac{\Omega^{2d}J^{2d-2}\Pi}{m^2((m-1)!)^2}
\sum_{\substack{r<s\\r,s\ \mathrm{odd}}}w_r w_s(s-r)^2 .
$$
This form follows by rewriting the four binomial coefficients in terms of the common $\binom{m}{r}$. The difference of the two Wick terms is proportional to $(\sum_r w_r)(\sum_r r^2 w_r)-(\sum_r r w_r)^2$.

### $YY,ZZ$

Set $\ell=2d+2$. Associate edge $k$ of the path with $r=2k+2$ and the exterior edges on the left and right with $r=0,\ell$, respectively. Define $w_r=b_e\binom{\ell}{r}$. Denote the two exterior edges by $e_-,e_+$ and set $A=\Pi\kappa_{e_-}\kappa_{e_+} z_{v_-}z_{v_+}$. Then
$$
\begin{aligned}
[t^{4d}] C_P^{YY}
 &=\frac{\Omega^{2d}J^{2d}A}{(\ell!)^2}
 \sum_{\substack{r<s\\r,s\ \mathrm{even}}}w_rw_s(s-r)^2\big[(\ell-1)^2-(r+s-\ell)^2\big],\\
[t^{4d+2}] C_P^{ZZ}
 &=\frac{\Omega^{2d+2}J^{2d}A}{(\ell!)^2}
 \sum_{\substack{r<s\\r,s\ \mathrm{even}}}w_rw_s(s-r)^2.
\end{aligned}
$$

In the earlier sum over the common interval of flipped spins, setting $r=p,\ s=q+2$ gives the move weight $(s-r)^2\binom{\ell}{r}\binom{\ell}{s}/(\ell!)^2$. For the product of couplings, first use every path edge twice. If $p>0$, replace one occurrence by the left exterior edge. If $q<2d$, replace one occurrence by the right exterior edge. The same two substitutions apply to the signs from the initial spins. Factoring out the exterior signs and couplings leaves the two reciprocal factors from the substitutions in $w_r w_s$. To obtain $YY$, remove the first transverse-field commutator on each side of $ZZ$. This removes $\Omega^2$ and introduces the factorial ratio $(r+s-1)(2\ell-r-s-1)$.

## Nonvanishing at $\lambda=1/2$

For each axis, the sum uses binomial coefficients of one parity and a nonnegative kernel for each pair of indices. The edge factor $b_e$ normally equals $+1$, but it is $-1$ for the ordinary edge incident on flipped site 0 and $-2$ for the seam. Thus at most two entries differ from $b_e=1$, with a total decrease of at most five.

**Bound for $d\ge400$.** Let $L$ denote the binomial order (for $XX$ use $L=2d$, and for $YY,ZZ$ use $L=2d+2$). Before changing the weights, the total for one parity is $W=2^{L-1}$. In the pair sum with kernel $(s-r)^2$, the fraction contributed by pairs containing index $k$ at offset $x=k-L/2$ from the center is $\binom{L}{k}(1+4x^2/L)/W$. This follows from the conditional binomial variance $L/4$. For $YY$ the weighted mean of the extra factor over pairs is $(L-1)(L-3/2)$, and its maximum is $(L-1)^2$. Multiplying the same upper bound on the fraction by $10/9$ therefore suffices.

For $h=L/2$, the central binomial coefficient satisfies $\binom{2h}{h}/4^h\le(3h+1)^{-1/2}$. This follows by induction from $h=0$ using the ratio $(2h+1)/(2h+2)$ of successive normalized central coefficients. The ratio of the coefficient at offset $x$ to the central coefficient is at most $\exp[-2x^2/(L+1)]$, obtained by bounding each factor of the product with $(1-u)/(1+u)\le e^{-2u}$. Since $(1+4x^2/L)\exp[-2x^2/(L+1)]<3/2$, the fraction for one index in $XX,ZZ$ is at most $3/\sqrt{3h+1}$, and for $YY$ it is at most $10/9$ times that bound.

Let $S_0>0$ be the original pair sum and $\eta$ the sum of the fractions for changed indices weighted by their respective decreases. For $d\ge400$ we have $\eta\le50/(3\sqrt{3h+1})<1$. Writing the change for each pair as a linear decrease and a nonnegative quadratic term gives the positive lower bound $(1-\eta)S_0$ on the new sum. Thus a single path gives a nonzero contribution, and for two paths $XX$ is a sum of positive contributions.

For $YY,ZZ$ the two paths have opposite signs only when site 0 lies inside the arc containing the seam, immediately adjacent to a measured site. Site 0 is then exterior to the arc without the seam, so for that arc $A$ is negative with $|A|\ge1/2$. Only one exterior end weight changes on this arc, giving $\eta\le (20/3)(1+L)/2^{L-1}<1/5$. On the arc containing the seam, $A=1/4$. The only pair whose weight increases is the one containing both $-1,-2$, and the increase equals its original weight. This is at most $\eta S_0/5$, so the sum for the arc containing the seam is less than $6S_0/5$. The first contribution therefore has magnitude greater than $2S_0/5$, and the second has magnitude less than $3S_0/10$. Cancellation is impossible.

**Exhaustive check for $2\le d<400$.** A path coefficient depends only on the path and its two exterior edges. With a unique shortest path, the other arc has at least three edges. Varying the starting point on a ring of size $N=2d+1$ therefore covers all placements in which site 0 affects the coefficient. If site 0 is outside this range, all weights and exterior signs are positive. With two shortest paths, we sum the two arcs for every antipodal pair at $N=2d$. The script `coefficients.py` evaluated the integer sums after removing common factors and verified nonvanishing in 479,988 single-path cases and 239,391 two-path cases. The two-path check covers $d\ge3$.

## Adjacent pairs and antipodal pairs on four sites

Let $K$ be the bond strength for an adjacent pair and $K_-,K_+$ the exterior strengths on its left and right. Write the corresponding initial $ZZ$ eigenvalues as $g,g_-,g_+$. With $\tau=g(K_-g_-+K_+g_+)/K$, the candidate leading coefficients are
$$
-\frac{\Omega^2 K^2(6+5\tau)}{24},\qquad
\frac{g\Omega^2 K^2(6+5\tau)}{24},\qquad
\frac{g\Omega^4 K^2(2+3\tau)}{72}
$$
for $XX,YY,ZZ$ at orders $4,4,6$, respectively. The $YY,ZZ$ formulas follow from the three possible common flip intervals in the open chain. For $XX$ there are too few bond commutators at second order. At fourth order the common flip set contributes $+\Omega^2 K^2/4$ if it contains both measured sites and $-\Omega^2 K^2/4-5\Omega^2K K_\pm gg_\pm/24$ for each choice of a single measured site. Summing gives the stated formula. Each candidate order permits at most two bond commutators, so even a triangle has no term spanning the entire ring. At $\lambda=1/2$, $\tau$ is a multiple of one half, so neither parenthesis vanishes.

We handle $N=4,d=2$ by an exact state-vector expansion. The table shows the results for $\Omega=1,J=0.7,\lambda=1/2$. At each given order the powers of $\Omega,J$ are fixed for each axis, so nonvanishing extends to arbitrary uniform nonzero $\Omega,J$.

| Pair | $XX$ at $t^6$ | $YY$ at $t^8$ | $ZZ$ at $t^{10}$ |
|:---|---:|---:|---:|
| $02$ | $-49/600$ | $-2401/153600$ | $-2401/3840000$ |
| $13$ | $+49/600$ | $+98441/19200000$ | $+2401/19200000$ |

After subtracting the terms assigned to the two paths, the residual from the entire ring is zero for $XX$, and for $YY$ it is $\mp2401/230400$, while for $ZZ$ it is $\mp2401/5760000$ (negative in the first row). This residual must be included for four sites.

## Cancellation by tuning the coupling

For $N=8$, antipodal pair $(0,4)$ has one ordinary four-edge path and another four-edge path through the seam. The coefficients are
$$
\begin{aligned}
[t^{16}] C_{04}^{YY} &= \frac{\Omega^8 J^8}{348364800}(745\lambda^2-302\lambda-23),\\
[t^{18}] C_{04}^{ZZ} &= \frac{\Omega^{10} J^8}{6718464000}(185\lambda^2-78\lambda-7).
\end{aligned}
$$

| Axis | Weak-link strength $\lambda$ at cancellation | Candidate power | First surviving power at the root ($\Omega=1,J=0.7$) |
|:---|---:|---:|---:|
| $YY$ | $0.470926088522\ldots$ | $t^{16}$ | $t^{18}$ |
| $ZZ$ | $0.497654035923\ldots$ | $t^{18}$ | $t^{20}$ |

Each value is the positive root of its quadratic, with $YY$ giving $(151+32\sqrt{39})/745$ and $ZZ$ giving $(39+16\sqrt{11})/185$. Even at $\lambda=1/2$, the $ZZ$ path contributions have opposite signs. The path through the seam contributes $-85/86$ times the ordinary path contribution, leaving $1/86$ of the ordinary contribution in the sum. Short-time expansions for Rydberg systems provide a precedent for several shortest paths contributing to a correlation. The signs and cancellation points here are for an initial state with one endpoint flipped and a static weak link. See [Wang et al., 2024](https://arxiv.org/abs/2311.01785).

For antipodal pairs, the leading $XX$ term survives for every $0<\lambda\le1$. If site 0 lies inside the arc containing the seam, all weights on the ordinary arc are positive. Aligning the coordinates of the two arcs multiplies each pair coefficient by $1+\lambda^2b_rb_s$. On the seam arc, $b_r$ takes one of the values $1,-1,-1/\lambda$, so this factor is always nonnegative and is positive for the pair of negative weights. If site 0 is itself measured, start both arc coordinates at site 0. Let $V_0$ be the pair sum with all weights positive and $D_0$ the partial sum for pairs containing the first index. The total over the two arcs is proportional to $(1+\lambda^2)V_0-(2+\lambda+\lambda^2)D_0$. The ratio $D_0/V_0=(m^2-3m+4)/2^{m-1}$ for $d=2,3$ takes the values $1,11/16$, respectively, and for $d\ge4$ it is at most $11/32$. Meanwhile $(1+\lambda^2)/(2+\lambda+\lambda^2)$ is greater than $2/5$ and at most $1/2$, so the ratios cannot coincide.

## Independent checks

- `python -B coefficients.py` runs the finite part of the general proof.
- `python -B verify.py` uses the existing direct computational-basis expansion in powers of the integer-scaled Hamiltonian. For $\lambda=1/2$ and $N=3,\ldots,12$ it checks all pairs and three axes exactly, covering 855 cases including 60 antipodal cases. For $N=5,\ldots,12$ with $d\ge2$, all 624 cases also agreed with the path formulas. For antipodal pairs at $N=4,6,8,10$ it separately computes systems with a bond cut to check the sum over paths and the residual from the entire ring.
- For the cancellation example, we used 21 rational values of $\lambda$ to determine the coefficients exactly through order 20. The coefficient of $t^n$ has degree in $\lambda$ at most $n$. The candidate leading quadratic is irreducible over the rationals, and dividing the coefficient of the next even order by this quadratic leaves a nonzero remainder. Thus the next even order in the table is the exact leading order at the root.
