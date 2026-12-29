[日本語](REPORT_ja.md)

# Searching for in-phase occupations with local rotations at four sites

10 November 2026. We compared the four occupations $R_i(t)=\langle(I-Z_i)/2\rangle_t$ under a time-independent Hamiltonian with $N=4,\ \Omega=1,\ J=0.7$. The transverse field is $\Omega X_i/2$ and the interaction is $J Z_iZ_j/2$. The open chain has bonds $01,12,23$. The ring adds bond $03$.

**On the ring, the four-site rotation selected in the short window maintained a phase difference of $0^\circ$ and PLV of 1 for all six pairs through the extended window.** The existing $\lvert0000\rangle$ state also had identical phases. The main gains from rotation were larger amplitudes and more valid time in long windows. **On the open chain, the largest absolute mean phase difference in the short window fell to $0.048^\circ$.** When we evaluated that same state outside the short window, the minimum phase-locking value (PLV) and valid-time fraction fell below their thresholds.

![Occupations in the short and held-out windows for |1000⟩ (left), |0000⟩ (center), and four-site rotations (right).](occupations.png)

## Criteria and selection

We fixed the [criteria](PROTOCOL.md) before the search. The floors for the half-amplitude $A_i=(\max R_i-\min R_i)/2$ were 0.025, **0.05**, and 0.10. We constructed the analytic signal $u_i(t)$ by summing twice the positive-frequency components from energy gaps and defined $\phi_i=\arg u_i$. We computed $L_{ij}=\langle e^{i(\phi_i-\phi_j)}\rangle$ only when $|u_i|\ge g$ at all sites. The circular mean phase difference is $\arg L_{ij}$ and PLV is $|L_{ij}|$. We computed Pearson correlations on raw occupations over the full window without filtering by amplitude. See [the definition and properties of PLV](https://pmc.ncbi.nlm.nih.gov/articles/PMC3674231/).

A passing state required $A_i\ge g$ at all four sites, valid time of at least 90%, and $|\arg L_{ij}|\le15^\circ$ and PLV $\ge0.95$ for all six pairs. Among passing states, we maximized $\min_{i<j}\operatorname{Re} L_{ij}$ to improve the least aligned pair.

Selection used only the short window $[0,3.688]$. We then held the initial state fixed and evaluated the full window $[0,8\pi]$, the held-out window $[3.688,8\pi]$, the second half $[4\pi,8\pi]$, and the extended window $[8\pi,64\pi]$. The held-out window shares the boundary point with the short window. None of these four evaluation windows informed the selection.

## Reassessment of 37 earlier cases for each topology

We tested the basis states $\lvert0000\rangle,\lvert1000\rangle,\lvert0100\rangle$ and 34 rotations of site 0 in $\lvert1000\rangle$. These included the X and Y axes, the oblique axes from earlier short- and full-window studies, and axes used to check XY rotations. [baseline.csv](baseline.csv) records the case names, rotation angles and axes, four half-amplitudes, and phase differences, PLV, and Pearson correlations for six pairs.

- For unrotated $\lvert1000\rangle$, pair $03$ on the chain and pair $02$ on the ring had a phase difference of $180^\circ$ and PLV of 1. At the primary floor of 0.05, the smallest maximum phase difference among the 34 single-site rotations in the short window was $169.05^\circ$ on the chain and $171.21^\circ$ on the ring.
- The best earlier case at every floor was $\lvert0000\rangle$ for both topologies. In the short window, the chain had a maximum phase difference of $17.65^\circ$, minimum PLV of 0.976, and minimum Pearson correlation of 0.994. The ring had a phase difference of $0^\circ$ with PLV and Pearson correlation both 1. On the ring, $\lvert0000\rangle$ passed all windows at 0.05. At 0.10, its held-out valid fraction was 87.2%.

## Search over four-site rotations

Each pure local state was $\cos(\theta_i/2)\lvert0\rangle+e^{i\phi_i}\sin(\theta_i/2)\lvert1\rangle$, with $\theta_i\in[0,\pi]$ and $\phi_i\in[-\pi,\pi)$. The local rotation $R_z(\phi_i)R_y(\theta_i)$ prepares this state from $\lvert0\rangle$ up to a global phase. For each topology we sampled the following families uniformly on the Bloch sphere with random seed 41070.

| Product-state family | Free angles | Random candidates | Axial candidates |
|:--|--:|--:|--:|
| Independent sites | 8 | 32,768 | 256 |
| Mirror-symmetric $\lvert a,b,b,a\rangle$ | 4 | 8,192 | 16 |
| Identical sites $\lvert a,a,a,a\rangle$ | 2 | 1,024 | 4 |

For each floor and family, we refined the eight leading short-window candidates for 60 local search steps, testing 11 neighbors per candidate per step. The coarse time step was about 0.02. We compared the original top 12 candidates and the eight refined candidates at a step of about 0.002 to make the final selection. The independent-site search also found passing short-window states for both topologies. At all three floors, a mirror-symmetric candidate ranked first on the chain and an identical-site candidate ranked first on the ring.

The table gives angles in radians for the selections at the primary floor of 0.05. [selection.json](selection.json) contains full-precision values and the best state from each family.

| Topology | Sites | $\theta$ | $\phi$ |
|:--|:--|--:|--:|
| Open chain | 0, 3 | 1.544881 | 1.568569 |
| Open chain | 1, 2 | 1.534200 | 1.141044 |
| Ring | 0, 1, 2, 3 | 0.558032 | 0.853965 |

## Four waveforms and six pairs

![Phase differences, PLV, Pearson correlations, and site amplitudes in the short and held-out windows.](pair-metrics.png)

These results are for the chain state selected at the primary floor of 0.05. We subtract the phase at site $j$ from that at site $i$. For the selected ring state, all six pairs in both windows had phase difference $0^\circ$, PLV 1, and Pearson correlation 1.

| Pair | Short phase difference | Short PLV | Short Pearson | Held-out phase difference | Held-out PLV | Held-out Pearson |
|:--|--:|--:|--:|--:|--:|--:|
| 01 | −0.0479° | 0.999992 | 0.996789 | +4.6067° | 0.931149 | 0.979169 |
| 02 | −0.0479° | 0.999992 | 0.996789 | +4.6067° | 0.931149 | 0.979169 |
| 03 | 0° | 1 | 1 | 0° | 1 | 1 |
| 12 | 0° | 1 | 1 | 0° | 1 | 1 |
| 13 | +0.0479° | 0.999992 | 0.996789 | −4.6067° | 0.931149 | 0.979169 |
| 23 | +0.0479° | 0.999992 | 0.996789 | −4.6067° | 0.931149 | 0.979169 |

| Topology and window | Max. absolute mean phase difference | Min. PLV | Min. Pearson | Valid time | Selected half-amplitudes $(A_0,A_1,A_2,A_3)$ |
|:--|--:|--:|--:|--:|:--|
| Chain, short | 17.65° → 0.048° | 0.9761 → 0.99999 | 0.9941 → 0.9968 | 100% → 100% | (0.2852, 0.2412, 0.2412, 0.2852) |
| Chain, held out | 11.39° → 4.61° | 0.8744 → 0.9311 | 0.9498 → 0.9792 | 70.87% → 77.99% | (0.3504, 0.2677, 0.2677, 0.3504) |
| Ring, short | 0° → 0° | 1 → 1 | 1 → 1 | 100% → 100% | (0.2597, 0.2597, 0.2597, 0.2597) |
| Ring, held out | 0° → 0° | 1 → 1 | 1 → 1 | 95.08% → 100% | (0.4352, 0.4352, 0.4352, 0.4352) |

Values before the arrows refer to the best earlier case, $\lvert0000\rangle$. On the chain, the maximum absolute mean phase difference in the held-out window fell by $6.79^\circ$, minimum PLV rose by 0.0568, and valid time increased by 7.12 percentage points. The minimum half-amplitude fell from 0.3259 to 0.2677. On the ring, the minimum half-amplitude rose from 0.4121 to 0.4352 in the held-out window and fell from 0.2952 to 0.2597 in the short window. Compared with $\lvert1000\rangle$, the largest absolute mean phase difference in the short window fell from $180^\circ$ to $0.048^\circ$ on the chain and from $180^\circ$ to $0^\circ$ on the ring.

## Held-out performance and sensitivity to the amplitude floor

For each floor we selected a state in the short window alone and evaluated it in each window. The last two columns describe the held-out window.

| Topology | Floor | Short | Full | Held out | Second half | Extended | Held-out valid time | Held-out min. PLV |
|:--|--:|:--:|:--:|:--:|:--:|:--:|--:|--:|
| Chain | 0.025 | Pass | Fail | Fail | Fail | Pass | 72.65% | 0.9350 |
| Chain | 0.05 | Pass | Fail | Fail | Pass | Fail | 77.99% | 0.9311 |
| Chain | 0.10 | Pass | Fail | Fail | Fail | Fail | 50.38% | 0.9850 |
| Ring | 0.025 | Pass | Pass | Pass | Pass | Pass | 100% | 1 |
| Ring | 0.05 | Pass | Pass | Pass | Pass | Pass | 100% | 1 |
| Ring | 0.10 | Pass | Pass | Pass | Pass | Pass | 100% | 1 |

We also kept the state selected at the primary floor fixed and varied only the evaluation floor. For the chain in the held-out window, a floor of 0.025 gave 97.74% valid time and minimum PLV of 0.924. At 0.10, minimum PLV rose to 0.986 and valid time fell to 50.68%. Changing the valid-time filter alone yielded no pass at any of these three floors. The primary ring state passed every window at all three floors without reselection.

In the primary chain analysis, every held-out half-amplitude was at least 0.2677, but at least one envelope fell below 0.05 from approximately $t=4.80$ to 9.10 and 23.30 to 23.72. The fraction of time satisfying the amplitude condition and all instantaneous phase differences within $\pm30^\circ$ fell from 100% in the short window to 65.9% in the held-out window. In the extended window, the largest absolute mean phase difference recovered to $0.29^\circ$ and minimum PLV to 0.976, but 89.58% valid time fell short of 90%.

## Symmetry and the chain's held-out failures

The ring Hamiltonian commutes with a one-site translation and the selected state is translation invariant. Hence $R_0=R_1=R_2=R_3$ exactly at all times. The phases coincide whenever the envelopes reach the floor. The same symmetry holds at $J=0$, so the initial preparation and translation symmetry explain the identical ring waveforms.

Mirror symmetry of the selected chain state gives $R_0=R_3$ and $R_1=R_2$ exactly. The endpoints and interior sites retain different spectral weights. For instance, at positive frequency $\omega\simeq0.10013$ the analytic signal coefficient had magnitude zero within numerical precision at the endpoints and 0.03035 in the interior. Superposition of multiple frequencies makes the endpoint–interior phase difference and envelopes vary over time. The chain states selected by this short-window optimization failed the held-out window at all three floors. This finite search leaves open whether another initial state can meet the long-window criteria.

## Reproduction

Run the following commands in this directory with NumPy 2 and Matplotlib installed.

```text
python -B baseline.py
python -B run.py select
python -B run.py evaluate
python -B plot.py
```

`select` creates [selection.json](selection.json) using only the short window. `evaluate` keeps the saved states fixed and writes [all comparisons](comparison.csv), [occupation waveforms](waveforms.csv), and [window summaries and checks](results.json). [baseline.csv](baseline.csv) and [baseline_waveforms.csv](baseline_waveforms.csv) hold the evaluations and waveforms for the earlier cases.

Occupations from the analytic signals differed from direct state-vector calculations by at most $9.5\times10^{-14}$. Halving the time step from about 0.002 to 0.001 for the selected states left every window's classification unchanged. The largest changes in maximum absolute mean phase difference and minimum PLV were $0.0028^\circ$ and $1.2\times10^{-5}$, respectively. The largest difference between site waveforms for the selected ring state was $1.2\times10^{-15}$. [baseline_audit.json](baseline_audit.json) compares the results with previously saved phase metrics.
