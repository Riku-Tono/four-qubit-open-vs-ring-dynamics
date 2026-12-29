[Original Japanese notes, scripts and certificates (ZIP)](../Codex/four_qubit_p5_bounds.zip) · [Experiment report](../REPORT.md)

# Shot bounds at 5% readout error

These three notes document the stage at which the necessary and sufficient shot counts were 50 and 100, respectively. The [experiment report](../REPORT.md) also covers the later, tighter bounds.

## Searching over 100–102 shots and strengthening the lower bound

*13 November 2026 JST · `p5_101_102_notes.txt`*

### Problem

We considered all 64 labeled graphs on four qubits, with Hamiltonian

$$
H_G=\frac{1}{2}\sum_i X_i+\frac{7}{20}\sum_{ij\in G} Z_i Z_j.
$$

Each independent shot starts in $\lvert0000\rangle$. Measure all four sites in the same basis, X, Y or Z. Each bit flips independently with known probability $1/20$. Fix the measurement settings and shot allocation in advance. Any real measurement time in $0\le t\le 3.688$ is allowed. The decoder must recover all six edge indicators with probability at least 95% for each possible true graph.

### Search and certified guarantees

The original 103-shot design used 90 Z measurements at $t=2.104$ and 13 at $t=3.036$. We searched nearby allocations for totals of 101 and 102 shots. For each total, we tried all 11 integer allocations from 8 to 18 shots at the second time. We based the integer scores on rounded log likelihoods, varying the scale for integer conversion, the relative scale between settings and the rounding offset. For each candidate score table we reoptimized fixed biases shared by graphs in the same isomorphism class.

We also searched over measurement times. We saved the selected integer scores, biases and shot allocations in JSON and passed these fixed inputs to the rigorous verification step.

| Shots | First Z measurement (time × shots) | Second Z measurement (time × shots) | Worst-case error upper bound | Tie rule |
| ---: | ---: | ---: | ---: | --- |
| 102 | 2.104 × 91 | 3.036 × 11 | 4.999295369% | Count ties as failures |
| 102 | 2.104 × 91 | 3.036 × 11 | 4.993041084% | Break ties by observation order |
| 102 | 2.122 × 92 | 3.260 × 10 | 4.905001283% | Count ties as failures |
| 101 | 2.128 × 90 | 3.516 × 11 | 4.962834359% | Count ties as failures |
| 100 | 2.122 × 89 | 3.531 × 11 | 4.999343685% | Count ties as failures |

For 101 shots at the original two times, the rigorously computed union bound over pairwise comparisons exceeded 5% for the integer-score candidate with a 90-to-11 split. That bound alone leaves the actual error probability undetermined. Changing the measurement times gave a certificate for 101 shots. We then certified 100 shots by accounting for overlaps between rival events. At this stage, the optimal count lay between **50 and 100 shots**.

### Using the decoder

Bits 0–5 of the graph ID correspond to edges `01, 02, 03, 12, 13, 23` in that order. Index the score array as `[graph ID][measurement setting index][observed bit string as an integer]`. For each graph, add its integer bias once, then add the integer score for each shot. Return the graph with the highest total. For every allocation listed above, we obtained a proof counting ties as failures.

An alternative rule for 102 shots at the original times also records the sequence of outcomes at the first setting. On a tie, compare that sequence lexicographically with its reverse. If the original sequence is less than or equal to its reverse, return the smallest ID among the graphs tied for the highest score. Otherwise return the largest such ID.

### Mathematical upper bounds

For each time, basis and graph, we bounded outcome probabilities from below using a remainder bound for a rational Taylor expansion of the state. For a true graph $g$ and a rival $h$, we convolved the distribution of the integer score difference one shot at a time, rounding down. This gave a lower bound on the probability that $g$ strictly beats $h$. Subtracting from one gives an upper bound on the failure probability for this comparison, including ties.

A union bound over the 63 rivals gives an error bound for each $g$. We verified that the integer score tables and biases are equivariant under all 24 site permutations, grouping equivalent comparisons by multiplicity. For the worst-case graphs of the 101- and 102-shot designs with revised times, we also recomputed all 63 rivals separately using an independent Horner expansion and integer convolution.

For 100 shots and for 102 shots at the original times, we also used overlaps between comparison failures. Choose any forest whose vertices are the rivals. Subtract the joint failure probabilities along its edges from the sum of the individual failure probabilities to obtain an upper bound on their union. Indeed, if $k\ge1$ failure events occur for an outcome, at most $k-1$ forest edges join vertices where both events occur. To bound the joint failure probabilities from below, we quantized two score differences downward and used two-dimensional integer convolution.

For the 102-shot tie rule at the original times, pair each outcome sequence with its reverse within each histogram. Except for palindromes, one sequence in each pair favors each side of a tied comparison. We first bounded pairwise error with a fair tie break only on palindromes. Replacing that rule by the deterministic one costs at most half the upper bound on the palindrome probability. At the first setting, two independent outcomes coincide with probability at most $1/4$ for every graph. The probability of a palindrome in 91 shots is therefore at most $(1/4)^{45}$, giving a correction of at most $2^{-91}$.

### Information-theoretic lower bound of 50 shots

Let $C_g$ be the row of decoder output probabilities when $g$ is true. Then $C_{gg}\ge0.95$. By data processing, the Bhattacharyya coefficient for observations under a pair of graphs is at most the coefficient $\mathrm{BC}(C_g,C_h)$ for the decoded outputs. For independent shots the coefficients multiply.

We can merge some output labels into a common “other” category and average the confusion matrix over site permutations. Each observation coefficient is invariant under these permutations. By concavity of the output coefficient, it still bounds the observation coefficient from above after averaging.

We assigned weights to seven representative graph pairs and proved a lower bound on their weighted sum of $-\log\mathrm{BC}$. For each output term we used

$$
\sqrt{xy}\le\frac{ux+y/u}{2},
\qquad
-\log\mathrm{BC}\ge1-\log z-\frac{\mathrm{BC}}{z},
$$

where $u,z$ are saved positive rational numbers. In this linear bound, errors assigned to different rivals in the same row of the confusion matrix share a total budget of 5%. Enforcing this common constraint gives the lower bound on the weighted sum.

A positive-term series and rational arithmetic give the required total distance $D\ge1.5076579599365$. To bound the same weighted distance per shot, we enclosed the state at grid points using integer arithmetic and bounded the change in the distance between square-root probability vectors over time. This proved $M\le0.0305360020070$ over the entire continuous time interval. Exact fractions give $D/M\ge49.373128$, hence $N\ge50$.

Floating-point optimization suggested the weights and tangent bounds. The conclusion of 50 shots can be checked using only the saved rational inputs and integer arithmetic. We also conducted an auxiliary numerical search using Fano's inequality. For the candidates selected, the shared confusion matrix gave the stronger lower bound.

See [the reference on data processing and additivity for independent products](https://arxiv.org/html/1206.2459).

### Recalculation

Extract the ZIP and run these commands in the directory containing all its files. The original verification used Python 3.12.14 and NumPy 2.3.5. The lower-bound verification requires only the Python standard library.

```text
python verify_joint_confusion_lower.py joint_confusion_refined_m1_witness.json joint_confusion_refined_m1_lower.json
python certify_p5_integer_design.py --candidate time_frozen_candidate_101.json --output time_certificate_101.json
python certify_p5_integer_design.py --candidate time_candidate_102.json --output time_certificate_102.json
python certify_p5_random_ties.py --candidate p5_near_fixed_102_s64.json --output p5_near_cert_102_s64.json
python certify_p5_order_ties.py --half-certificate p5_near_cert_102_s64.json --output p5_near_cert_102_order.json
python certify_p5_integer_design.py --candidate p5_near_fixed_102_strict.json --output p5_near_union_102.json
python certify_hunter_p5.py --candidate p5_near_fixed_102_strict.json --union p5_near_union_102.json --output p5_near_hunter_102_recheck.json --block 16 --verify-forest p5_near_hunter_102.json
python recheck_p5_worst_graph.py time_certificate_101.json time_recheck_101.json
python recheck_p5_worst_graph.py time_certificate_102.json time_recheck_102.json
python certify_p5_integer_design.py --candidate hunter_tuned_candidate_100.json --output hunter_tuned_union_100.json
python certify_hunter_p5.py --candidate hunter_tuned_candidate_100.json --union hunter_tuned_union_100.json --output hunter_replay_100.json --block 4 --verify-forest hunter_tuned_certificate_100.json
```

## Multiple-hypothesis lower bound at 5% readout error

*`joint_confusion_proof.txt`*

Consider all 64 labeled graphs with initial state $\lvert0000\rangle$, a common X, Y or Z basis, continuous measurement times in $[0,3.688]$, known independent bit-flip probability $1/20$ and a fixed measurement allocation. For each true graph, the probability of identifying all edges correctly must be at least $19/20$.

Let $A_{ij}$ denote the Bhattacharyya coefficient for the observation sequences, and let $C_i$ be the row distribution of decoded outcomes. Cauchy–Schwarz gives $A_{ij}\le\mathrm{BC}(C_i,C_j)$. Since the coefficients multiply for independent shots,

$$
-\log A_{ij}=\sum_s n_s B_s(i,j),
$$

where $B_s(i,j)$ is the one-shot Bhattacharyya distance at setting $s$.

Apply all 24 site permutations to both graphs of each pair used by the certificate. Merge outputs outside the resulting set into a single “other” category. This preserves the required success probabilities for the retained graphs and can only increase the coefficient. Next average confusion matrices with rows and columns permuted together. Joint concavity of the Bhattacharyya coefficient in the two distributions and invariance of the measurement scheme and observation coefficients under site permutations give $\mathrm{BC}(C_i,C_j)\ge A_{ij}$ after averaging. Thus all graph pairs can share one permutation-symmetric confusion matrix.

Use the saved positive rationals $u_{ij,o}$ and $z_{ij}$. For each output $o$, write $u=u_{ij,o}$ and use

$$
\sqrt{C_i(o) C_j(o)}\le\frac{u C_i(o)+C_j(o)/u}{2}.
$$

Sum over outputs and apply $\log x\le\log z+x/z-1$ with $z=z_{ij}$. For graph-pair weights $w_{ij}$ this gives an affine upper bound in $C$ on $\sum_{ij} w_{ij}\log\mathrm{BC}(C_i,C_j)$. Row and column entries belonging to the same orbit share a variable. Divide each orbit variable's coefficient by its output multiplicity to obtain the coefficient per unit of probability mass. The maximum of the linear expression in each row can then be evaluated rationally by assigning at least $19/20$ to the diagonal and allocating the remaining $1/20$ to the largest coefficient.

Use the positive-term series $\sum_{h=1}^{100}(1-z)^h/h$ as a lower bound on $-\log z$. This gives

$$
\sum_{ij}w_{ij}[-\log\mathrm{BC}(C_i,C_j)]\ge D.
$$

At the time-grid points we evaluate the one-shot probabilities by integer Taylor propagation, accounting for the Taylor remainder and rounding bounds and using integer square roots. The distance between square-root probability vectors is 2-Lipschitz in time. Adding $1/1000$ to the chord distance at the nearest grid point therefore covers every continuous time. Let $M$ be the rational maximum of the upper bound on the weighted one-shot distance over all bases and grid points. Then

$$
N M \ge \sum_{ij}w_{ij}[-\log A_{ij}] \ge D.
$$

We compute $D/M$ without floating-point arithmetic. The saved certificate uses seven graph-pair orbits and gives $D/M\ge49.373128$, so the integer shot total must be at least **50**.

### Reproduction

```text
python verify_joint_confusion_lower.py joint_confusion_refined_m1_witness.json joint_confusion_refined_m1_lower.json
```

Keep `verify_joint_confusion_lower.py` and `exact_topology_lower.py` in the same directory. The certificate fixes only the weights and tangency points selected by the SciPy search. The verifier needs only the Python standard library.

## Recomputing the 100-shot error upper bound

*`hunter_p5_proof.txt`*

The inputs in `hunter_tuned_candidate_100.json` are the shot allocation, integer score tables and fixed bias for each graph ID. For true graph $g$, let $E_h$ be the event that a rival $h$ scores at least as highly as $g$. Counting ties as failures, the error event is the union of all 63 events $E_h$.

The script `certify_p5_integer_design.py` bounds each term of the simple union bound. It obtains a lower bound on each observation probability from the remainder of a rational Taylor expansion and convolves the probability masses of the integer score differences with downward rounding. Subtracting the lower bound on the probability of a strict win by the true graph from one gives the pairwise error upper bound.

Now fix a forest on the 63 rival vertices. If $k\ge1$ events $E_h$ occur for a particular observation sequence, at most $k-1$ forest edges connect vertices whose events occurred. Thus the sum of the individual event indicators minus the sum of the intersection indicators along forest edges bounds the indicator of at least one failure from above. Taking expectations, we can subtract the sum of lower bounds on $P_g(E_h\cap E_j)$ for the selected edges from the sum of the individual upper bounds.

### Lower bounds on joint probabilities

For each shot, replace the two integer score differences $d_i$ by

$$
q_i=\left\lfloor\frac{d_i-s_i}{4}\right\rfloor.
$$

Round the thresholds upward, allowing for the fixed integers $s_i$ chosen for each setting and rival. Since $4q_i+s_i\le d_i$, meeting both rounded thresholds implies $E_h\cap E_j$.

Convolve the bivariate distribution of score differences with integer probabilities rounded downward. Discard cells outside the computational window, so each retained cell remains a lower bound on the true mass. Sum the cells at or above both thresholds to obtain the lower bound on $P_g(E_h\cap E_j)$. The integer probability masses have denominator $2^{48}$ and the one-shot probability coefficients have denominator $2^{32}$. Splitting the calculation into high and low bits avoids forming products wider than 64 bits.

The verifier checks that the integer scores are equivariant under simultaneous site permutations of graphs and observations. Rival pairs related by a permutation that fixes the true graph have identical joint probabilities and can share a lower bound. This equivariance extends the bounds for 11 representative graphs to all 64 graphs.

### Reproduction and checks

Search simulations helped select candidate forests and biases. Replaying the proof from the fixed inputs below requires no simulation.

```text
python certify_p5_integer_design.py --candidate hunter_tuned_candidate_100.json --output hunter_tuned_union_100.json
python certify_hunter_p5.py --candidate hunter_tuned_candidate_100.json --union hunter_tuned_union_100.json --verify-forest hunter_tuned_certificate_100.json --block 4 --output hunter_replay_100.json
```

We checked the bivariate convolution and threshold rounding against exhaustive enumeration of 243 cases with rational probabilities and three shots. When combining the partial calculations, we also check that the forest has no cycles, all 11 representatives are covered, and the numerators agree for each subtraction.
