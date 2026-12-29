[Original proof audit ZIP](../Codex/four_qubit_proof_reaudit.zip) · [Study overview and later bounds](../REPORT.md)

# Additional proof audit of all 64 four-qubit graphs

2026-11-13 JST

This is the English version of `re_audit_notes.txt`, followed by the independent weak-link proof from `weak_lower_exact_proof.txt`. The reported bounds describe this stage of the study.

## Model

Each shot starts in $\lvert0000\rangle$ and uses

$$
H=\frac12\sum_i X_i+\frac{7}{20}\sum_{ij\in G} Z_iZ_j.
$$

Measure all four sites in a common X, Y or Z basis at a continuous time $0\le t\le3.688$. Each bit flips independently with known probability $p$. The measurement allocation is fixed in advance. The criterion is at least 95% probability of recovering all edges correctly for each of the 64 labeled graphs.

## Required shot count

| $p$ | Continuous-time lower bound | Certified upper bound |
| ---: | ---: | ---: |
| 0% | 17 | 97 |
| 2% | 22 | 130 |
| 5% | 29 | 103 |

At $p=5\%$, the 103-shot design uses 90 Z measurements at $t=2.104$ and 13 Z measurements at $t=3.036$. For each graph, add its stored integer bias to the integer scores of all observations. Return the graph with the unique highest score. Ties count as failures. The score table is indexed by `[graph ID][setting ID][integer value of the observed bit string]`. Bits 0–5 of the graph ID encode edges `01, 02, 03, 12, 13, 23`. The X setting with 0 shots makes no contribution.

The worst-case error upper bound is $14006838555731/281474976710656$, about 4.976229%. A 104-shot integer-score rule is also certified with a worst-case error bound of about 4.808805%. For graph ID 31, the worst case in both certificates, an independent implementation of state evaluation and convolution recomputed all 63 rival comparisons individually and confirmed an error bound at most 5% in each case.

This ruled out optimality of 105 shots when arbitrary decoders are allowed. At this stage, feasibility below 103 shots remained open.

## Proof for the integer-score rule

A rational Taylor expansion with a remainder bound gives a lower bound on the true probability of each observation. For true graph $g$ and rival $h$, the score difference is an integer-valued random variable. Convolve its distribution one shot at a time. Rounding each one-shot mass and every product downward gives a lower bound on the true mass at each total score. Subtracting the lower bound for a strict win by $g$ over $h$ from 1 gives an upper bound on pairwise failure, including ties. The sum of the 63 upper bounds bounds the error probability for $g$.

We checked equivariance of the score table under all 24 site permutations. For permutations fixing the true graph, we evaluated rival orbits with their multiplicities. The search selected the integer scores and biases. The proof uses the resulting fixed integer tables.

## Independent-seed check for 104 shots

We fixed 5 X shots at $t=2.260$, 89 Z shots at $t=2.104$ and 10 Z shots at $t=3.036$, then tested the original maximum-likelihood decoder in 1,000,000 trials per graph. We converted probabilities from rational Taylor calculations to floating point. A success required a likelihood margin above `1e-9`. The worst case was graph ID 51 with 951252/1000000 successes and a one-sided 95% simultaneous lower confidence bound of 95.056725%. The Bonferroni correction covered all 64 graphs. The accompanying CSV includes counts of near ties. This simulation is separate from the integer-score certificate.

## Continuous-time lower bound

If both graphs in a pair have error probabilities at most 5%, the Bhattacharyya coefficient of their observation sequences is at most $2\sqrt{0.05\cdot0.95}$. Reduce the decoder output to whether it chose one particular graph. By Cauchy–Schwarz, the observation coefficient cannot exceed the coefficient after this reduction. Since the coefficient for independent shots is a product, the sum of the per-shot quantities $B=-\log(\text{coefficient})$ is at least $D=-\log(0.19)/2$. Normalize the integer weights chosen from the previous linear program exactly and take a weighted average over graph pairs. An upper bound $M$ on weighted $B$ for all times and bases implies $N\ge D/M$.

For each observation, the square root of its probability is the norm of a vector of measurement amplitudes weighted by square roots of readout probabilities. The reverse triangle inequality and unit column sums of the readout matrix imply that the distance $d$ between square-root probability vectors is at most the distance between the corresponding state vectors. Removing global phase using each state’s initial mean energy gives a speed equal to the energy standard deviation, 1. The ZZ terms are diagonal on the initial state, and the X terms create four orthogonal amplitudes of $1/2$ each. Thus the pair distance $d$ is 2-Lipschitz in time.

On a grid of spacing $1/1000$, adding $1/1000$ to $d$ at the nearest point covers all intermediate times. We bounded $B=-\log(1-d^2/2)$ from above by a positive-term series with a remainder bound. At grid points we evaluated the states by repeated application of a fifth-degree short-time Taylor polynomial using integer fixed-point arithmetic. We used rational bounds on the operator-norm Taylor remainder, integer rounding at each step and square-root rounding. For $p=0\%,2\%,5\%$, respectively, $D/M$ rounded down gives 16.106756, 21.341731 and 28.421111. The integer lower bounds are 17, 22 and 29. [Reference on statistical divergence](https://doi.org/10.1109/TIT.2014.2320500)

## Weak-link bounds

With the open-chain edges `01, 12, 23` known, compare the absence of edge `03` with its presence at known strength $\lambda J/2$. Each hypothesis requires error at most 5%.

| $p$ | $N$ | Any allocation fixed in advance | Allocation fixed to the original 64-way design |
| ---: | ---: | ---: | ---: |
| 0% | 62 | (0.327234, 0.43] | (0.417381, 0.55] |
| 2% | 80 | (0.338718, 0.44] | (0.542382, 0.69] |
| 5% | 105 | (0.355619, 0.46] | (0.549776, 0.69] |
| 5% | 106 | (0.353955, 0.46] | (0.547621, 0.69] |

Every strength from zero through the left endpoint is infeasible. At the right endpoint a specific rule achieves the target. We covered all time and strength cells, using the Duhamel estimate $(7/20)t\lvert\Delta\lambda\rvert$ for changes in strength. We evaluated grid probabilities and rounding using an integer calculation independent of the earlier one. We established infeasibility by showing that the squared Bhattacharyya coefficient of the observation sequences strictly exceeds $19/100$.

For the upper endpoints we took the saved integer scores and thresholds as inputs and bounded the errors under both hypotheses using an independent 48-bit integer convolution with downward rounding. We also verified the earlier lower bounds and exponential upper bounds for the nine additional conditions at 1,000, 10,000 and 100,000 shots. Full results are in `weak_lower_exact_complete.json` and `independent_upper_bounds.json`. A separate rational Taylor implementation reproduced the original union bounds for 97, 130 and 173 shots.

## Reproducing the additional audit

Extract the ZIP and run these commands in the directory containing all the files. The original audit used Python 3.12.14, NumPy 2.3.5 and SciPy 1.16.3. The first two scripts require only the Python standard library.

```sh
python exact_topology_lower.py exact_topology_lower.json
python verify_weak_lower_exact.py math_bounds.json weak_lower_exact_complete.json --scaling
python audit_upper_independent.py --score weak_link_score_upper_certificates.csv --union audit_union_designs.json --chernoff math_bounds.json --output independent_upper_bounds.json
python certify_p5_integer_design.py --candidate p5_integer_candidate_103.json --output p5_integer_certificate_103.json
python certify_p5_integer_design.py --candidate p5_integer_candidate_104.json --output p5_integer_certificate_104.json
python recheck_p5_worst_graph.py p5_integer_certificate_103.json recheck_p5_worst_graph_103.json
python recheck_p5_worst_graph.py p5_integer_certificate_104.json recheck_p5_worst_graph_104.json
python audit_p5_holdout.py --design p5_design_104.json --output p5_104_success_counts.csv --seed 2026111306
```

---

## Independent integer verification of the weak-link lower certificates

The following proof was already in English in `weak_lower_exact_proof.txt`.

### Scope

The known graph is the labeled open chain `01, 12, 23`. The two hypotheses are $\lambda=0$ and a specified $\lambda$ on edge `03`. Each shot starts in $\lvert0000\rangle$, uses

$$
H=\frac12\sum_i X_i+\frac{7}{20}\left(Z_{01}+Z_{12}+Z_{23}+\lambda Z_{03}\right)
$$

and measures all four qubits in a common X, Y or Z basis. Times lie in $[0,461/125]$. Readout flips each bit independently with the stated probability $p$. The budget $N$ and each setting are fixed in advance. The test may be randomized.

### Necessary affinity

Write $\rho(P,Q)=\sum_x\sqrt{P(x)Q(x)}$. For two independent-shot laws, the affinity of the full outcomes is the product of the one-shot affinities. Any decoder coarsens the outcomes, possibly after attaching independent random bits. Cauchy–Schwarz on each decoder outcome implies that this coarsening can only increase affinity. If both error probabilities are at most $1/20$, the affinity of the binary decoder outputs is at most $2\sqrt{(1/20)(19/20)}$, whose square is $19/100$. For example, if the errors are $a$ and $b$, the binary affinity is

$$
\sin\left(\arcsin\sqrt{a}+\arcsin\sqrt{b}\right),
$$

which increases in both arguments over this error range. A certified squared affinity strictly above $19/100$ therefore rules out the target. A bound uniform over all deterministic schedules also applies to a randomized schedule chosen in advance. With the setting draws recorded, the affinity is the average of the conditional affinities.

### Time and strength enclosures

For a common measurement and readout matrix $F$, $\sqrt{P_y}$ is the norm of the block $(\sqrt{F_{yx}}(U\psi)_x)_x$. The reverse triangle inequality in each block and $\sum_y F_{yx}=1$ give contraction of Euclidean distance from state vectors to square-root probability vectors. The same inequality holds for the unnormalized approximate states used in the computation.

A global phase leaves probabilities unchanged. Rephasing a state with its initial mean energy gives a time speed equal to the energy standard deviation. At $\lvert0000\rangle$, the ZZ part is diagonal and the four X flips are orthogonal, so this speed is 1 for either hypothesis. The Hellinger chord $d=\lVert\sqrt P-\sqrt Q\rVert$ is consequently 2-Lipschitz in time. Duhamel’s formula bounds its change in $\lambda$ by $(7/20)t$ times the absolute change in $\lambda$.

A time cell is bounded by the average of the two endpoint cones. A strength cell is covered by the center value plus its radius times $7/20$ times $t$, or times $461/125$ in place of $t$ for a uniform time bound. Each partition covers every $\lambda$ from zero through its stated limit.

### Pointwise and arithmetic enclosures

The maximum absolute row sum of $tH$ is less than 13. Since $H$ is symmetric, this also bounds the operator norm. The degree-72 Taylor remainder has norm at most

$$
\frac{13^{73}}{73!\,(1-13/74)} < 2^{-60}.
$$

With $x=t/(461/125)$, round each Taylor coefficient of each real and imaginary component down to an integer multiple of $2^{-60}$. Horner evaluation also rounds down after every multiplication. All multipliers $x$ or $x^2$ lie in $[0,1]$, so each local rounding error adds at most one unit to each component. The code uses a conservative $6(2\cdot72+3)+1$ units for the state norm, covering all 32 real components and the Taylor remainder.

The Walsh transform and phase gates act as exact signed integer transforms with an exact power-of-two denominator. Bit-flip mixing uses exact rational weights. An integer square root rounds each square-root probability down, adding at most four units to the root-vector norm error. The chord bounds add the errors of both states and round the distance upward.

An upper chord bound $d$ gives the affinity lower bound $1-d^2/2$. Affinities, products and powers are computed in units of $2^{-96}$ by integer downward rounding. The checker compares the resulting lower bound on squared affinity with the exact rational number $19/100$. For an arbitrary fixed schedule it uses a one-shot lower bound uniform over all three bases and continuous times. For a specified schedule it uses the separate affinity at each setting with the exact shot count.

### Reproducing the independent lower-bound check

From a directory containing both files, run this command with Python 3.10 or later. No third-party Python packages are required.

```sh
python verify_weak_lower_exact.py math_bounds.json weak_lower_exact.json --scaling
```

The old JSON supplies only proposed $\lambda$ endpoints and a partition. The checker verifies that the proposed cells tile the complete interval and independently recomputes the time subdivisions, all point values, the error enclosures and the final inequality.
