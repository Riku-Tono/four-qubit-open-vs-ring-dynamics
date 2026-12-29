# Checking the 5% readout-error bounds

[Experiment report](REPORT.md) · [Download the certificate and replay scripts](Codex/four_qubit_p5_99_audit.zip)

These English notes explain how the final audit establishes $53\le N_\star\le99$. The ZIP preserves the original Japanese notes, witness files and checksums. Use the [three replay commands](REPORT.md#replay-the-99-shot-design-and-the-lower-bound) for the main result. The searches below explain how the witnesses were chosen.

## Searching for a measurement schedule

The 100-shot design used 89 Z measurements at $t=2.122$ and 11 at $t=3.531$. The first 99-shot candidate removed one shot at the earlier time. The search rounded 64 times the log likelihood to integer scores and adjusted a fixed bias for each of the 11 graph orbits under site permutations.

For budgets of 99, 98 and 97 shots, the search also varied the first time to 2.104 or 2.140 and the second to 3.477 or 3.585. It tried 10–13 shots at the later time, scales of 32, 48, 64, 96 and 128, and some setting-specific scales. Pairwise tails and sampled overlaps guided the bias adjustments. The 99-shot screening used 120,000 samples per representative and seed 2026111324.

| Shots | Z times and counts | Scale | Sample-based error estimate |
| ---: | --- | ---: | ---: |
| 99 | 2.122 × 88 and 3.531 × 11 | 64 | 4.670149% |
| 98 | 2.122 × 87 and 3.531 × 11 | 64 | 4.840175% |
| 98 | 2.122 × 87 and 3.531 × 11 | 32 | 4.892929% |
| 97 | 2.122 × 86 and 3.477 × 11 | 64 | 4.985067% |

These estimates rank candidates. Only the 99-shot design has a certificate here. To repeat the initial screening in a fresh copy of the extracted directory, run

```sh
python search_hunter99.py --prefix u99_screen --trials 120000 --rounds 4 --block 1
```

## Upper bound from overlapping failure events

Fix the true graph $g$. Let $E_h$ be the event that rival $h$ ties or beats $g$. Rational Taylor expansions with remainder bounds give lower bounds on outcome probabilities. One-dimensional integer convolutions bound the individual failure probabilities from above. For the 99-shot candidate their union bound is $15841294299634/2^{48}$, about 5.627958%.

Choose a forest $F$ on the rivals. If $k\ge1$ rival events occur, at most $k-1$ edges have both endpoints present. Taking expectations gives

$$
P_g\left(\bigcup_h E_h\right)
\le \sum_h P_g(E_h)-\sum_{(h,j)\in F}P_g(E_h\cap E_j).
$$

For each selected edge, a two-dimensional convolution gives a lower bound on the joint probability. At each setting, for integer score difference $d$, shift $s$ and bin width $b$, use $q=\lfloor(d-s)/b\rfloor$. The inequality $d\ge bq+s$ ensures that only outcomes certified to meet both thresholds count. Width 1 preserves the differences exactly. A reversible integer change of coordinates $(x,y)\mapsto(x,y-kx)$ can reduce the grid size. The final test uses the two original thresholds.

The single-shot lower bounds have denominator $2^{22}$ and accumulated cell masses have denominator $2^{42}$. Products round down and mass outside the chosen window is discarded. Every numerator product is strictly below $2^{64}$, and the sum of the nonnegative accumulated cell numerators is at most $2^{42}$. Floating-point exponential tilting helped choose windows at search time. Replay reads the stored integer plans directly.

The verifier checks score and bias equivariance under the 24 site permutations. For fixed $g$, rival pairs related by a permutation preserving $g$ have the same probability. The 11 representative bounds therefore cover all 64 graphs. The worst upper bound occurs at representative 3 and is $14071113279104/2^{48}$. The integer check is $20\cdot14071113279104\le2^{48}$.

## Lower bound over continuous time

Requiring 95% success in every row of the same confusion matrix gives a necessary condition on the schedule,

$$
\sum_s W(s)\ge D=1.507657959936564,
$$

where $W$ is a weighted mean of the Bhattacharyya distances of seven pairs of graphs. Let $M$ bound $W$ over all times and bases. The number of shots with $W(s)<\tau<M$ is at most $\lfloor(NM-D)/(M-\tau)\rfloor$. For two thresholds $\tau_1<\tau_2$ the counts $k_1,k_2$ in the low and middle bands must satisfy

$$
k_1(M-\tau_1)+k_2(M-\tau_2)\le NM-D.
$$

### Between neighboring grid points

Subtract the initial mean energy from the Hamiltonian to define $A=H-\langle0000|H|0000\rangle I$. Then $\lVert A\psi\rVert^2=1$ and

$$
\lVert A^2\psi\rVert^2=\frac52+\frac{49}{400}\sum_i\deg(i)^2\le6.91.
$$

By Cauchy–Schwarz and completeness of the measurement with readout noise, $\sum_x|p_x''(t)|\le 2+2\sqrt{6.91}<8$. On a cell of width $h=1/1000$, linear interpolation between endpoints thus has error at most $h^2$ for each outcome. Subtract $h^2$ from the rational Taylor lower bounds at the endpoints before rounding down to integers. The true probabilities dominate the interpolated lower bounds. Concavity of the geometric mean and the decreasing convex function $-\log$ then bound $W$ by the larger of the two endpoint upper bounds.

### Six disjoint wrong answers

Take graph 31 as the true graph. It is missing only edge 23. Averaging the decoder over site permutations preserves the per-graph success constraint. Under permutations fixing 31, graph 47 represents four rivals and graphs 63 and 62 each represent one. Treat “output $h$” as a binary test. It needs at least 95% power when $h$ is true. When 31 is true the six disjoint outputs must together have probability at most 5%.

For each basis and time cell, build a more informative binary experiment. At either endpoint retain the lower probability mass for each ordinary observation. Assign the remainder to a distinct, perfectly identifying symbol for each hypothesis. Interpolation and randomized redistribution of those symbols can reproduce the actual observation anywhere in the cell. The upper convex hull of the endpoint ROC curves within a band yields an experiment dominating every setting in that band. The equivalence between ROC ordering and stochastic post-processing is the binary case of [Blackwell's theorem, Theorem 2 in the cited reference](https://academic.oup.com/jrsssb/article/84/1/3/7056089).

Split each finite likelihood ratio on the hull between adjacent integer powers of $41/40$, preserving both hypothesis masses. This refinement can only increase information. Products of ratios now become sums of integer scores, so independent shots can be combined by downward-rounded integer convolution. Handle zero and infinite likelihood ratios separately.

For a likelihood-ratio threshold $r>0$, let $T$ denote the high-ratio side. Power $\beta$ and false-positive probability $a$ satisfy

$$
\beta\le ra+P_h(T)-rP_{31}(T).
$$

An upper bound on $P_h(T)$ and a lower bound on $P_{31}(T)$ give a lower bound on $a$. Minimize over the allowed counts in each band, then weight by orbit size.

| Rival representative | Multiplicity | Lower bound per rival at 52 shots |
| ---: | ---: | ---: |
| 47 | 4 | 1.114397925448% |
| 63 | 1 | 0.7827060236327% |
| 62 | 1 | 0.0333942029931% |

The exact calculation gives a combined lower bound of **5.2736919284178%**. This exceeds 5%, so 52 shots are impossible. Any schedule using fewer shots could be padded to 52 by ignoring extra observations.

## Independent check with several Rényi orders

A second argument gives a weaker lower bound of 51 shots. Pool unused output labels and average the confusion matrix $C$ over site permutations. Every diagonal success probability remains at least $19/20$. For $0<\alpha<1$ write $A_\alpha(p,q)=\sum_x p_x^\alpha q_x^{1-\alpha}$. Data processing, concavity and independence imply

$$
\sum_s -\log A_\alpha(P_{a,s},P_{b,s})\ge-\log A_\alpha(C_a,C_b).
$$

Use several orders and pairs against the same matrix. For $\alpha=k/d$ and positive rational $u,z$ the certificate uses

$$
x^\alpha y^{1-\alpha}\le\alpha u^{d-k}x+(1-\alpha)u^{-k}y,
\qquad -\log A\ge 1-\log z-A/z.
$$

A positive-term series bounds $-\log z$ from below. After reserving $19/20$ for the correct answer in each row, maximize the linear expression by placing the remaining $1/20$ at the largest coefficient per permutation multiplicity. The required weighted total distance is at least 1.483369472960. The continuous-time argument above, using the interpolation error in the 1-norm and $p_x\ge(1/20)^4$ to bound the affinity derivatives, yields $D/M\ge50.256053$. Thus $N\ge51$ independently of the ROC test. The rational witnesses can be verified without assuming convergence or optimality of the floating-point searches.

Run these additional checks in the extracted directory. The first explores the earlier ROC thresholds. The second verifies the mixed-order witness.

```sh
python verify_roc_lower_p5.py joint_confusion_refined_m1_witness.json roc.extras.json 50:0.030 51:0.0275 51:0.028 51:0.0285 51:0.029 51:0.0295 52:0.027 52:0.0275 52:0.028 52:0.0285
python verify_joint_renyi.py joint_renyi_mix99_witness.json renyi.replay.json
```
