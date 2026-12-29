[Original audit ZIP](../Codex/four_qubit_audit.zip) · [Study overview and later bounds](../REPORT.md)

# Reproduction audit of all 64 four-qubit graphs

2026-11-13 JST

This is the English version of `README_ja.txt` from the first audit. Its bounds describe that stage of the study.

## Model and environment

The finite-shot calculation uses

$$
H=\frac{\Omega}{2}\sum_i X_i+\frac{J}{2}\sum_{ij\in G} Z_iZ_j,
\qquad \Omega=1,\quad J=0.7.
$$

Each shot starts in $\lvert0000\rangle$. At a time $0\le t\le3.688$, measure all four sites in a common X, Y or Z basis. Each bit flips independently with known probability $p$. The shot allocation is fixed in advance. For each of the 64 labeled graphs, the criterion is at least 95% probability of correctly identifying all six edge indicators.

We ran the audit on Windows with Python 3.12.14, NumPy 2.3.5, SciPy 1.16.3 and one OpenBLAS thread. We copied both supplied scripts unchanged into the working directory and ran the full procedure. The archive contains the source code in `sources/` and the new logs in `replay/`. Use `sha256.txt` to verify the files.

The script `verify_64_graphs.py` uses the convention $H=\Omega\sum X+J\sum ZZ$. At identical parameter values, time $t$ in this script corresponds to time $2t$ in the finite-shot calculation. Starting from $\lvert0000\rangle$, the one-body XYZ observables distinguish 54 classes and the two-body connected correlations distinguish 64. For the 54 one-body classes, a lower bound from exact coefficients through order 12 matches an upper bound from site permutation symmetry. The leading order of $C_{03}^{XX}$ is $t^{10}$ for the open chain and $t^4$ for the closed ring.

## Replay and verification

| Readout flip probability $p$ | 0% | 2% | 5% |
| --- | ---: | ---: | ---: |
| Multiple settings, supplied log, $N$ | 62 | 80 | 106 |
| Multiple settings, replay selection, $N$ | 62 | 80 | 105 |
| Single setting, replay selection, $N$ | 70 | 84 | 108 |
| Necessary shots over continuous time | 17 | 22 | 29 |
| Mathematically certified sufficient shots | 97 | 130 | 173 |
| Upper bound on error with the certified allocation | 4.812459% | 4.822218% | 4.907811% |

For the replay allocations, 100,000 trials per graph gave minimum simultaneous lower confidence bounds of 94.99455%, 95.21693% and 95.01197% for multiple settings and 94.81224%, 94.94948% and 94.96382% for a single setting, in order of $p=0\%,2\%,5\%$. The 62- and 80-shot allocations matched the supplied log. In a further 500,000 trials per graph, simultaneous lower bounds covering four multiple-setting designs × 64 graphs were 95.13131%, 95.41091%, 95.18387% and 95.34156% for 62, 80, 105 and 106 shots, respectively. The optimum lies between the mathematical lower and upper bounds in the table.

## Weak-link threshold intervals

The parameter $\lambda$ is the ratio of the weak coupling to a regular coupling.

| $p$ | $N$ | Any allocation fixed in advance | Integer allocation fixed to the 64-way design |
| ---: | ---: | ---: | ---: |
| 0% | 62 | (0.327234, 0.43] | (0.417381, 0.55] |
| 2% | 80 | (0.338718, 0.44] | (0.542382, 0.69] |
| 5% | 106 | (0.353955, 0.46] | (0.547621, 0.69] |
| 5% | 105 | (0.355619, 0.46] | (0.549776, 0.69] |

## Reading the CSV

`graph_success_counts.csv` has one row per design and true graph. Bits 0–5 of `graph_id` correspond to edges `01, 02, 03, 12, 13, 23`. The field `settings_basis_time_shots` is an array of `[basis, time, shots]` triples. The ratio `successes / trials` is the success rate over independent trials. We counted a success only when the true graph’s log-likelihood exceeded the highest rival log-likelihood by more than `1e-9`, excluding borderline cases sensitive to rounding. We also saved the count using the original strict floating-point test `>0` and the count of absolute margins at most `1e-9`.

The field `probability_oracle` specifies the probability evaluation method. For `rational_taylor_float`, we calculated Taylor approximations to the probabilities in rational arithmetic and converted the results to floating point at the end.

| `audit_batch` | `root_seed` | Trials per graph | Scope of simultaneous inference |
| --- | ---: | ---: | --- |
| `published` | 2026111302 | 100,000 | 6 supplied designs × 64 |
| `published_confirmation` | 2026111303 | 500,000 | 3 supplied multiple-setting designs × 64 |
| `replay` | 2026111304 | 100,000 | 6 replay designs × 64 |
| `replay_p5_confirmation` | 2026111305 | 500,000 | Replay 105-shot design × 64 |

Within each batch we used the one-sided Clopper–Pearson lower bound `beta.ppf(0.05/m, k, n-k+1)`, where $m$ is the number of designs in the row times 64, $k$ the success count and $n$ the number of trials. For $k=0$ the lower bound is 0. The Bonferroni correction gives at least 95% coverage for all lower bounds in the batch simultaneously. Each design summary reports the smallest lower bound among its 64 rows. Each batch used an independent random seed.

The simultaneous coverage of `cp_simultaneous_lower_95` applies to each batch separately. The field `cp_joint_500k_lower_95` uses a one-sided correction of $0.05/256$ for the four designs × 64 graphs across both 500,000-trial batches. [Original Clopper–Pearson reference](https://doi.org/10.1093/biomet/26.4.404)

## Mathematical bounds

Define

$$
B(P,Q)=-\log\sum_x\sqrt{P(x)Q(x)},\qquad
D=-\log\bigl(2\sqrt{0.05\cdot0.95}\bigr).
$$

If the error probability is at most 5% for every true graph, then the sum of the per-shot distances $B$ for any two graphs must be at least $D$. This follows because coarse-graining to a binary decision can only increase the Bhattacharyya coefficient. Average the pairs using dual weights $q$ from the linear program. If the maximum single-shot $q$-weighted distance over continuous time is at most $M$, then $N\ge D/M$ is necessary.

To cover the intervals between sampled times we used the distance between square-root probability vectors. Measurement and readout contract the distance between pure states. After removing global phase, the state speed is the standard deviation of $H$ in the initial state, $\Omega=1$. To cover all cells we allowed $2\lvert\Delta t\rvert$ for a time displacement of $\Delta t$ across both hypotheses and $(J/2)\cdot3.688\cdot\lvert\Delta\lambda\rvert$ for a change in weak-link strength. We enclosed grid-point values using subdivided Taylor evaluation and rounding margins. The file `bounds/math_bounds.json` contains the dual weights, continuous-time corrections and intervals used for the weak-link lower bounds.

For the 64-way upper bound, fix the true graph. For each rival we bounded the probability that its likelihood equals or exceeds the true graph’s likelihood by the product of per-setting Bhattacharyya coefficients over all shots. We summed the bounds over the 63 rivals. We expanded the fixed-time state by Taylor series using rational arithmetic and rounded the remainder and square-root bounds upward to evaluate the union bound. The file `bounds/union_bounds.json` contains integer shot allocations and error bounds rounded upward.

### Weak-link certificates

The two hypotheses are the known open chain with edges `01, 12, 23` and the same chain with a link at the known position `03` of known strength $\lambda J/2$. The maximum permitted error is 5% under each hypothesis. The lower bounds rule out every $\lambda$ from zero through the value shown. At the upper endpoint the specified decision rule is feasible.

The rules in `bounds/weak_link_score_upper_certificates.csv` assign an integer score to each combination of setting and observed bit string. Sum the scores and declare the weak link present if the total exceeds `threshold`. We bounded each outcome probability from below using a rational Taylor expansion with a remainder bound and rounded the probability mass of the score distribution downward at each convolution step. For each hypothesis we computed a lower bound on the probability of a correct decision and subtracted it from 1 to obtain the error upper bound. Scores follow outcome order `0000` through `1111`. For the additional budgets of 1,000, 10,000 and 100,000 shots, see the continuous-time lower bounds and exponential upper bounds in `math_bounds.json`.

## Audit findings

- The original shot-count search draws fresh random numbers for each trial and recomputes the integer allocation for each total shot count by the largest remainder method. Neither the test outcome nor the allocation is guaranteed to vary monotonically. Treat the shot counts found by the search as candidates. The search’s $2\sigma$ test cannot serve as a simultaneous lower bound.
- The model has site permutation symmetry. In the confusion table, `argmax` breaks ties in favor of the smaller graph ID. Treating confusion rates as identical over permutation orbits for this decoder can distort the ranking. As a check, take true graph ID 0, a single Z setting with 70 shots and counts `[0,4,0,0,1,2,1,9,1,2,1,9,2,0,6,32]`. The data are invariant under swapping sites 0 and 1, and graph IDs 2 and 8 tie for maximum likelihood.
- The original weak-link search selects the threshold and estimates its error rate on the same trials. Its bisection assumes monotonicity in $\lambda$. If the dedicated design fails at 1, the downstream code cannot handle `None`. The saved certificates provide the mathematical bounds.
- The shot count for the $t^4$ method is the original code’s estimate at a single time and fixed threshold.

## Reproduction

Extract the ZIP and use `sources/` as the working directory with Python, NumPy and SciPy installed. In Windows PowerShell, first set the following environment variables.

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:PYTHONIOENCODING='utf-8'
```

```sh
python -u verify_64_graphs.py
python -u finite_shot_topology.py
python audit_mc.py --seed 2026111302 --output published.csv
python audit_mc.py --multiple-only --trials 500000 --seed 2026111303 --output confirmation.csv
python audit_mc.py --replay finite_shot_results.json --exact-taylor --seed 2026111304 --output replay.csv
python audit_mc.py --replay finite_shot_results.json --multiple-only --p-flip 0.05 --trials 500000 --seed 2026111305 --exact-taylor --output replay-p5-confirmation.csv
python verify_union_bound.py audit_union_designs.json union_bounds.json
python audit_math_bounds.py
python weak_score_certificate.py --replay finite_shot_results.json --output weak_link_score_upper_certificates.csv
```
