[日本語](REPORT_ja.md)

# How many shots identify a four-qubit graph?

13 November 2026

There are six possible edges between four labeled sites, giving 64 simple graphs. We extended the open-chain versus ring comparison to the task of recovering all six edge indicators. With independent readout errors of 5% per bit, a schedule fixed in advance and a required success probability of at least 95% **for each graph**, the optimal shot count lies between **53 and 99**. Its exact value remains open.

## Measurement model

Each independent shot starts in $\lvert0000\rangle$ and evolves under

$$
H_G=\frac{1}{2}\sum_i X_i+\frac{7}{20}\sum_{ij\in G} Z_i Z_j.
$$

At a chosen time $0\le t\le 3.688$, measure all four sites in the same basis, X, Y or Z. Each readout bit flips independently with known probability $p$. The times, bases and shot counts are fixed before any observations. Both bounds apply to this nonadaptive measurement class.

## Bounds at 5% readout error

| Audit stage | Necessary shots | Sufficient shots |
| --- | ---: | ---: |
| [Initial finite-shot audit](Codex/four_qubit_audit.zip) | 29 | 173 |
| [Integer-score decoder](Codex/four_qubit_proof_reaudit.zip) | 29 | 103 |
| [Search over 100–102 shots and a multiple-hypothesis lower bound](Codex/four_qubit_p5_bounds.zip) | 50 | 100 |
| [99-shot design and exclusion of 52 shots](Codex/four_qubit_p5_99_audit.zip) | **53** | **99** |

Read the English notes for the [initial audit](notes/initial.md), [integer scores and weak-link test](notes/reaudit.md), [100–102-shot study](notes/p5-bounds.md) and [final certificates](AUDIT.md). The four ZIPs preserve the original scripts and Japanese notes.

### Why 99 shots suffice

Measure in the Z basis 88 times at $t=2.122$ and 11 times at $t=3.531$. For each graph, add its fixed bias to the integer scores for all observed four-bit strings. Return the graph with the unique highest total. Bits 0–5 of the graph ID encode edges `01, 02, 03, 12, 13, 23` in that order.

The certificate counts ties as failures. A Taylor expansion with rational arithmetic and a remainder bound encloses the outcome probabilities. Integer convolution gives an upper bound on the probability that each rival ties or beats the true graph. To account for overlap, construct a forest with the rivals as vertices. Subtract a lower bound on the joint failure probability for each forest edge from the sum of the individual upper bounds.

The score tables and biases transform consistently under all site permutations. This reduces the check to 11 graph representatives, covering all 64 graphs. The worst-case error bound is $14071113279104/281474976710656$, or **at most 4.999064%** rounded upward. The searches at 98 and 97 shots have yet to produce a guarantee for all 64 graphs.

### Why 52 shots cannot suffice

The same confusion matrix must satisfy the success constraints for several graph pairs. This restricts how many shots can be assigned to each class of measurement settings. Bounds on the time variation of the probabilities cover the full continuous time interval.

Suppose the true graph contains every edge except `23`. With 52 shots, meeting the success constraint on six particular rival graphs would force their combined output probability under the true graph to be at least **5.2736919284%**. The six outputs are mutually exclusive, so their total alone exceeds the 5% error budget. The same argument rules out fewer shots because the decoder could ignore extra observations.

[English proof notes and additional checks](AUDIT.md) cover the continuous-time bounds and the integer calculations.

## Numerical experiments and earlier audits

- [Noiseless identification](Fable/verify_64_graphs.py) gives 54 classes of graphs from one-body XYZ time series and 64 from connected two-body correlations for $\lvert0000\rangle$. The Hamiltonian coefficients in this script are twice those in the finite-shot model. Time $t$ in this script corresponds to $2t$ above.
- The [finite-shot search](Fable/finite_shot_topology.py) uses Monte Carlo simulations to screen candidate designs. See the [English transcript](Fable/finite_shot_results.txt), [original output in Japanese](Fable/finite_shot_results_ja.txt), [successes and trials for every graph](Codex/graph_success_counts.csv) and [independent-seed check at 104 shots](Codex/p5_104_success_counts.csv). The table above gives certified bounds. The simulated success rates describe the search candidates.
- At 0% and 2% readout error, the initial audit bounds the optimum by 17–97 and 22–130 shots, respectively. For the binary test of a weak link at the known position `03` on the open chain, see `re_audit_notes.txt` and the certificates in the [second audit](Codex/four_qubit_proof_reaudit.zip).

In the archived CSVs, `{}(辺なし)` denotes the empty graph. The two scripts below have English comments and output. Their original Japanese versions are in `sources/` in the initial audit ZIP.

To run the two exploratory scripts from the `Fable` directory, use Python with NumPy and SciPy.

```sh
python -B verify_64_graphs.py
python -B finite_shot_topology.py
```

## Replay the 99-shot design and the lower bound

Extract the [final audit ZIP](Codex/four_qubit_p5_99_audit.zip) into a separate working directory. Run the commands below from the directory containing `p5_99_notes.txt`. The original environment used Python 3.12.14, NumPy 2.3.5 and SciPy 1.16.3. Replay uses the saved integer grids and requires no random search.

```sh
python -B certify_p5_integer_design.py --candidate u99_screen_candidate_0.json --output union.replay.json
python -B certify_hunter_tilted.py --candidate u99_screen_candidate_0.json --union union.replay.json --forest u99_tilted_final_mixed.json --output upper.replay.json --replay
python -B verify_roc_row_lower_p5.py joint_confusion_refined_m1_witness.json roc_p5_row_cases.json lower.replay.json
```

The upper bound passes when `20 × worst_numerator ≤ 2^48` in `upper.replay.json`. The lower-bound verifier reports the minimum error forced by the constraints and whether it excludes 52 shots. The original proof notes, auxiliary commands and checksums are in `p5_99_notes.txt`, `tilted_hunter_proof.txt` and `sha256.txt` inside the ZIP.
