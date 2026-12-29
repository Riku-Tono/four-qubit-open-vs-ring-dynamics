[日本語](REPORT_ja.md)

# Weak links that cancel the leading term for antipodal pairs

November 9, 2026. Consider a transverse-field Ising ring of even size $N=2d\ge4$. Starting from $\lvert10\ldots0\rangle$ with only site 0 flipped, evolve with transverse field $\Omega/2$, ordinary bond strength $J/2$, and seam $(N-1,0)$ strength $\lambda J/2$. The parameters $\Omega,J$ are uniform and nonzero. Write each antipodal pair as $(i,i+d)$ with $0\le i<d$. The coefficients at the orders predicted by the distance law are $A_{YY}=[t^{2N}]C_{i,i+d}^{YY}$ and $A_{ZZ}=[t^{2N+2}]C_{i,i+d}^{ZZ}$.

## Classification

| Antipodal pair | Roots in $0<\lambda<1$ for $A_{YY}=0$ and $A_{ZZ}=0$ |
|:---|:---|
| $(0,d)$ | For $N=4,6$, neither axis has a root. For even $N\ge8$, each axis has one simple root. |
| $(d-1,N-1)$ | For even $N\ge4$, each axis has one simple root. |
| All other pairs | Neither axis has a root. |

Whenever a pair has roots, $\lambda_{YY}<\lambda_{ZZ}$, so the two axes never cancel at the same $\lambda$ for that pair. For each position and axis the root decreases strictly as $N$ increases in steps of two. For $N\ge8$, comparing the same axis and size, the root for $(0,d)$ exceeds that for $(d-1,N-1)$. The $XX$ coefficient at order $t^{2N-2}$ has no root for any antipodal pair in $0<\lambda\le1$.

| $N$ | Pair | $\lambda_{YY}$ | $\lambda_{ZZ}$ |
|---:|:---|---:|---:|
| 4 | $(1,3)$ | 0.141049295 | 0.231823244 |
| 6 | $(2,5)$ | 0.050191310 | 0.062533422 |
| 8 | $(0,4)$ | 0.470926089 | 0.497654036 |
| 8 | $(3,7)$ | 0.013492741 | 0.016852776 |
| 10 | $(0,5)$ | 0.012253477 | 0.016005605 |
| 10 | $(4,9)$ | 0.004323916 | 0.005385489 |
| 12 | $(0,6)$ | 0.001948496 | 0.002507194 |
| 12 | $(5,11)$ | 0.001345929 | 0.001686903 |

## Coefficient formulas for arbitrary even $N$

For $N\ge6$ the preceding path decomposition assigns each term at the candidate order to one of the two shortest paths. For $YY,ZZ$ the path contribution also includes the edges immediately outside the two measured sites. Set $L=N+2$ and define the following kernels for even $r,s\in[0,L]$.
$$
\begin{aligned}
K_{ZZ}(r,s)&=\binom Lr\binom Ls(s-r)^2,\\
K_{YY}(r,s)&=K_{ZZ}(r,s)\big[(L-1)^2-(r+s-L)^2\big].
\end{aligned}
$$
For each axis set $T=\sum_{r<s}K(r,s)$ and $R_r=\sum_s K(r,s)$. With the quadratics $P(\lambda)=a\lambda^2+b\lambda+c$ below, we have $A_{YY}=\Omega^N J^N P_{YY}/(L!)^2$ and $A_{ZZ}=\Omega^{N+2}J^N P_{ZZ}/(L!)^2$.

**Pair $(0,d)$.** Set $U=K(0,2)$. Then
$$
\boxed{P(\lambda)=(T-2R_0-R_2+2U)\lambda^2
 +(T-R_0-3R_2+4U)\lambda-R_0+2U.}
$$
Starting the ordinary arc at site 0 assigns the weights $-1/\lambda,-1$ to the exterior seam and the first ordinary edge, respectively, with overall factor $\lambda$. Starting the arc through the seam at site 0 interchanges these two weights and gives the overall factor $\lambda^2$. For each arc we subtract the two row adjustments from $T$ and correct for the pair containing both indices. This gives the expression above.

**Pairs $(i,i+d)$ with $1\le i\le d-1$.** Set $h=2(d-i)$ and $U_h=K(h,h+2)$. The contribution of the arc through the seam is
$$
Q_h(\lambda)=(T-R_h-2R_{h+2}+2U_h)\lambda^2+(-R_h+2U_h)\lambda.
$$
The weak link and the ordinary bond touching site 0 correspond to the even indices $h,h+2$. Adding the contribution of the ordinary arc, including its exterior edges, gives $P$.

| $i$ | Ordinary arc contribution $P-Q_h$ |
|:---|:---|
| $1$ | $-T+2R_0$ |
| $1<i<d-1$ | $T$ |
| $d-1$ | $R_0+(R_0-T)\lambda$ |

We can also eliminate the sums. Set $W=2^{L-1}$, $v=L/4$, $m_4=(3L^2-2L)/16$, $x=r-L/2$, and $D=(L-1)(L-3/2)$. Then
$$
\begin{aligned}
T_{ZZ}&=W^2v,& T_{YY}&=D T_{ZZ},\\
R_r^{ZZ}&=W\binom Lr(v+x^2),&
R_r^{YY}&=W\binom Lr\big[(L-1)^2(v+x^2)-(m_4-2v x^2+x^4)\big].
\end{aligned}
$$
These formulas follow from the second and fourth central moments $v,m_4$ of the binomial distribution restricted to even indices, together with $(s-r)^2(r+s-L)^2=((s-L/2)^2-(r-L/2)^2)^2$. The root at an upward sign change is $-2c/(b+\sqrt{b^2-4ac})$, and the root at a downward sign change is $2c/(-b+\sqrt{b^2-4ac})$.

**Terms spanning the entire ring at $N=4$.** For this size, $YY,ZZ$ include terms that go all the way around the ring, so we use an exact Taylor calculation in place of the two-path formula. The columns give $A_{YY}/(\Omega^4J^4)$ and $A_{ZZ}/(\Omega^6J^4)$, respectively.

| Pair | $YY$ | $ZZ$ |
|:---|:---|:---|
| $(0,2)$ | $-(\lambda^2+10\lambda+1)/96$ | $-(\lambda^2+10\lambda+1)/2400$ |
| $(1,3)$ | $(-13\lambda^2+94\lambda-13)/1440$ | $(-11\lambda^2+50\lambda-11)/21600$ |

At these orders, each bond occurs at most twice in a path term and once in a term spanning the entire ring. Three rational coupling values therefore determine the quadratic exactly. For pair $(1,3)$, the $YY$ root is $(47-2\sqrt{510})/13$ and the $ZZ$ root is $(25-6\sqrt{14})/11$.

## Proof of the conditions for roots

Assume $N\ge6$ throughout this section.

- **Pair $(0,d)$.** We have $R_0>2K(0,2)$, hence $P(0)<0$. Indeed, $K(0,4)>K(0,2)$. For $L\ge10$ we have $2(R_0+R_2)/T<1$ and therefore $P(1)>0$. For $ZZ$, the ratio $(R_0+R_2)/T$ equals $(L^3-8L^2+25L-14)/(2W)$. Starting at $L=10$ with value $218/512$, the ratio decreases each time the size increases by two. The ratio for $YY$ is at most that for $ZZ$ multiplied by $10/9$, so it satisfies the same inequality. Thus there is one root for $N\ge8$. At $N=6$ the $YY,ZZ$ polynomials, up to positive factors, are $91\lambda^2-486\lambda-25$ and $43\lambda^2-210\lambda-13$. Both have positive quadratic coefficients and are negative at both endpoints, so they remain negative throughout the interval.
- **Pairs $(d-1,N-1)$ and $(1,d+1)$.** At $\lambda=1$, reflection gives both pairs the same value $P(1)=2(R_0-R_2-R_4+2K(2,4))<0$. The sum $R_2+R_4-2K(2,4)$ contains $K(0,2),K(0,4)$, and for each remaining even $s\ge6$ we can bound $K(0,s)$ above by the larger $K(2,s)$. The ratio for $ZZ$ is at least $\binom L2\cdot4/9$, and for $YY$ it is at least $(L-3)/(L-1)$ times that bound. The first pair has $P(0)=R_0>0$ and hence one root. The second has $P(0)=-T+2R_0<0$, and its linear coefficient satisfies $-R_4+2K(2,4)\le0$ because $K(4,6)\ge K(2,4)$. If its quadratic coefficient is nonnegative, the negative endpoint values exclude a root. If negative, the polynomial decreases throughout, again excluding a root.
- **All other pairs.** The ordinary arc contributes a sum of positive terms $K(r,s)$. Aligning the coordinates and adding the arc through the seam gives a factor $1+\lambda^2 b_r b_s$ for each pair of indices. The seam-arc weights $b_r$ take the values $1,-1,-1/\lambda$, so for $0<\lambda\le1$ this factor is nonnegative and is positive for the pair of negative weights. Thus there is no root.

## Ordering of the roots and dependence on size

Normalize by setting $r_j=R_j/T$ and $u=K(0,2)/T$. For $ZZ,YY$ the respective values of $r_0$ are
$$
r_0^Z=\frac{L+1}{W},\qquad r_0^Y=\frac{3L^2+L-6}{2(2L-3)W}.
$$
For a given axis, both roots are asymptotic to $r_0$. In the normalized quadratic for $(0,d)$, we have $a,b\to1,\ c\sim-r_0$, and for $(d-1,N-1)$ we have $a\to1,\ b\to-1,\ c=r_0$. For each fixed index, $R_j/T$ is a rational function of $L$ multiplied by $W^{-1}$, and $u/r_0\to0$. The quadratic formula or the polynomial itself therefore gives
$$
\lambda_{ZZ}\sim\frac{N+2}{2^{N+1}},\qquad
\lambda_{YY}\sim\frac34\frac{N+2}{2^{N+1}}
$$
At both positions, the ratio $\lambda_{YY}/\lambda_{ZZ}$ between the two axes tends to $3/4$.

**Ordering by axis for $(0,d)$.** Set $\delta_j=r_j^Z-r_j^Y$ and $\delta_u=u^Z-u^Y$. The moment formulas give
$$
\delta_j=\frac{\binom Lj[x^4-(L-1/2)x^2+L^2/16]}{WvD},
\quad
\delta_0=\frac{L(L-3)}{2(2L-3)W},
\quad
\delta_u=\frac{8(L-3)}{W^2}.
$$
For $L\ge10$ we have both $\delta_0>4\delta_u$ and $\delta_2>0$. To prove the latter, substitute $L=10$ directly, and for $L\ge12$ use $x^2\ge L-1/2$. The coefficients of the normalized difference $P_Y-P_Z$, starting with the constant term, are $\delta_0-2\delta_u,\ \delta_0+3\delta_2-4\delta_u,\ 2\delta_0+\delta_2-2\delta_u$, all positive. Thus at the root for $ZZ$ the polynomial for $YY$ is positive, giving $\lambda_{YY}<\lambda_{ZZ}$.

**Monotonicity for $(0,d)$.** For $L\ge10$ we have $r_2^Z(L+2)/r_2^Z(L)\le11/18$ by substitution of $r_2^Z=(L-1)(L^2-7L+16)/(2W)$. The moment formulas yield $3r_2^Z/4\le r_2^Y\le10r_2^Z/9$, so $r_2^Y$ also decreases strictly. For the lower bound use $x=r-L/2,\ r=2$ and $(m_4-2v x^2+x^4)/(v+x^2)\le x^2+m_4/v=(L^2-5L+14)/4$. The bounds $3L/(4W)\le r_0\le(L+1)/W$ imply that under $L\to L+2$ the decrease in $r_0$ is at least $(2L-3)/(4W)>4u$. Here $u^Z=8(L-1)/W^2,\ u^Y=16/W^2$. Thus all three coefficients of $P/T$ increase with $L$, and the upward-crossing root decreases strictly.

**Ordering and monotonicity for $(d-1,N-1)$.** For $L\ge20$ we have $c=r_0<0.01$ and $x=r_2<0.01$. In the normalized polynomial, the quadratic coefficient lies in $[-2,1]$ and the linear coefficient in $[-1-x,-1+c+2x]$. Consequently $P(0.95c)>0>P(1.05c)$. Since $r_0^Y/r_0^Z<0.85$, we have $1.05r_0^Y<0.95r_0^Z$. Furthermore, $r_0(L+2)/r_0(L)\le(L+3)/(3L)<0.4$, so the roots for both axes decrease strictly with size. For the remaining finite set of comparisons, `formulas.py` places a rational number between the two roots and checks the signs of the quadratics exactly.

**Ordering by position at fixed size.** For $L\ge20$ set $c=r_0,\ x=r_2,\ y=r_4,\ e=K(0,2)/T,\ w=K(2,4)/T$. The sum of the normalized polynomials for the two positions is
$$
2e+(-4x+4e+2w)\lambda+(2-2c-2x-2y+2e+2w)\lambda^2.
$$
The moment formulas give $e/(xc)<0.01,\ x/c\ge4$. Indeed, for $ZZ$ the first ratio is $16/[(L+1)(L^2-7L+16)]$, and for $YY$ it is at most $16/9$ times that value. For the second inequality use $x^Y\ge3x^Z/4,\ c^Y\le c^Z$ and $x^Z/c^Z=(L-1)(L^2-7L+16)/(2(L+1))$. Applying $w\le x,y$ and $e\le c$ shows that the sum is negative for $\lambda\in(0.95c,1.05c)$. In particular, at the root for $(d-1,N-1)$, the polynomial for $(0,d)$ is negative, so the latter root is larger. We also confirmed the position comparisons for $10\le L<20$ by rational sign checks.

## Why the leading $XX$ term survives

For $XX$ the exterior edges do not enter the leading term. If site 0 is not measured, the ordinary arc has only positive weights. Adding the two arcs gives the same factor $1+\lambda^2 b_r b_s$ per pair of indices as above. The pair of negative weights leaves a strictly positive contribution.

If site 0 is measured, start both arcs there. In the signed binomial sum for $XX$, let $V$ be the pair sum when all weights are positive, and $D_0$ the part containing the first edge. The signed sum is $(1+\lambda^2)V-(2+\lambda+\lambda^2)D_0$. Setting $m=2d$ gives $D_0/V=(m^2-3m+4)/2^{m-1}$. For $d=2,3$ this ratio is $1,11/16$, respectively, and for $d\ge4$ it is at most $11/32$. On the other hand, for $0<\lambda\le1$ we have $(1+\lambda^2)/(2+\lambda+\lambda^2)\in(2/5,1/2]$. The ratios cannot coincide at any size.

## Independent checks

- `python -B formulas.py` obtains the roots from the quadratics and checks the finite part of the ordering proof using rational arithmetic.
- `python -B verify.py` expands the state vector in the computational basis for every antipodal pair at $N=4,6,8,10,12$. For each axis and pair we determined the exact coefficients at $\lambda=0,1/2,1,3/2$ and checked the quadratic interpolated from the first three points against the fourth. All 40 expressions for $YY,ZZ$ matched the general formulas above. Including $XX$ gives 60 expressions in total. The results also matched the saved cancellation example for $N=8$.
