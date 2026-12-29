[日本語](REPORT_ja.md)

# How long do occupations stay in phase on the four-site open chain?

10 November 2026. We used the previous time-independent open-chain Hamiltonian $H=\frac12\sum_{i=0}^3 X_i+\frac{0.7}{2}\sum_{i=0}^2 Z_iZ_{i+1}$ and occupations $R_i(t)=\langle (I-Z_i)/2\rangle_t$.

**The initial product state selected across multiple windows passed all 24 held-out windows from $64\pi$ to $256\pi$.** At the primary floor of 0.05, the largest absolute mean phase difference across 24 windows and six pairs was $0.2011^\circ$ and the minimum phase-locking value (PLV) was 0.9993648. The minimum instantaneous envelope over the four sites was 0.241902. It never dropped below 0.05. The same state passed at 0.025 and 0.10.

![Occupations from the earlier short-window selection and the current multi-window selection. The bottom panels compare the minimum envelope over the four sites with the amplitude floor.](occupations-envelope.png)

## Separating selection from validation

We searched eight windows of width $8\pi$ covering $[0,64\pi]$. After selection, we evaluated the long windows $[64\pi,128\pi]$ and $[128\pi,256\pi]$ in full and as 24 subwindows of width $8\pi$. We revisited the previous short window $[0,3.688]$ for comparison. Adjacent windows share an endpoint.

We retained amplitude floors of 0.025, 0.05, and 0.10. In each window, the half-amplitude $A_i=(\max R_i-\min R_i)/2$ had to reach the floor at every site. All four analytic signal envelopes had to reach the floor simultaneously for at least 90% of the time. We computed $L_{ij}=\langle e^{i(\phi_i-\phi_j)}\rangle$ at these common valid times and required mean phase differences $\arg L_{ij}$ within $\pm15^\circ$ and PLV $|L_{ij}|$ of at least 0.95 for all six pairs. To determine the longest continuous interval below the envelope floor, we linearly interpolated threshold crossings between adjacent samples. We computed Pearson correlations over all samples in each window.

We maximized the smallest margin across eight windows and four criteria (half-amplitude, valid fraction, phase difference, and PLV). The [protocol fixed before the search](PROTOCOL.en.md) specifies the objective and windows. The original [Japanese protocol](PROTOCOL.md) stays at its original path because `run.py` verifies its SHA-256 against the frozen selection. We used the previous short-window state for comparison and as a starting point.

| Family | Free angles | Uniform on sphere | Concentrated near X axis | Combinations of six axial directions |
|:--|--:|--:|--:|--:|
| Independent sites | 8 | 16,384 | 8,192 | 1,296 |
| Mirror symmetry | 4 | 8,192 | 4,096 | 36 |
| Identical sites | 2 | 2,048 | 1,024 | 6 |

We added the three previous short-window selections and one candidate from a spectral calculation to each family, adapting them to the family's symmetry. For each family and floor we refined the top six candidates over 52 steps, evaluating nine neighbors per step. The random seed was 47051. We refined the time step from about 0.12 to 0.02 and then 0.002, and saved the selected initial states to [selection.json](selection.json). The validation output records the SHA-256 of this file.

## Selected initial product state

All three floors yielded mirror-symmetric product states with identical endpoints and identical interior sites. For the primary floor of 0.05 each local state is $\cos(\theta_i/2)\lvert0\rangle+e^{i\phi_i}\sin(\theta_i/2)\lvert1\rangle$. Angles below are in radians. [selection.json](selection.json) gives the full precision.

| Sites | $\theta_i$ | $\phi_i$ |
|:--|--:|--:|
| 0, 3 | 1.028786494 | −0.012330901 |
| 1, 2 | 0.848414368 | −0.010692994 |

## Long-window results with the selection fixed

These results use the primary floor of 0.05. Each row gives the worst phase difference and PLV across six pairs and the minimum amplitude across four sites. For the 24 subwindows we report the worst value of each metric separately.

| Interval | Max. absolute mean phase difference | Min. PLV | Min. half-amplitude | Min. envelope | Valid time | Longest interval below floor |
|:--|--:|--:|--:|--:|--:|--:|
| Worst of eight search windows | 0.18244° | 0.9993846 | 0.25539 | 0.24191 | 100% | 0 |
| Validation A $[64\pi,128\pi]$ | 0.01215° | 0.9995143 | 0.26518 | 0.24253 | 100% | 0 |
| Validation B $[128\pi,256\pi]$ | 0.00900° | 0.9995174 | 0.26597 | 0.24190 | 100% | 0 |
| Worst of 24 validation subwindows | 0.20105° | 0.9993648 | 0.25273 | 0.24190 | 100% | 0 |

The half-amplitudes $(A_0,A_1,A_2,A_3)$ were $(0.26518,0.35922,0.35922,0.26518)$ for A and $(0.26597,0.35871,0.35871,0.26597)$ for B. Endpoint and interior waveforms differ in amplitude. The table gives signed phase differences ($\phi_i-\phi_j$) and PLV for all six pairs.

| Pair | Phase difference A | PLV A | Phase difference B | PLV B |
|:--|--:|--:|--:|--:|
| 01 | +0.01215° | 0.9995143 | −0.00900° | 0.9995174 |
| 02 | +0.01215° | 0.9995143 | −0.00900° | 0.9995174 |
| 03 | 0° | 1 | 0° | 1 |
| 12 | 0° | 1 | 0° | 1 |
| 13 | −0.01215° | 0.9995143 | +0.00900° | 0.9995174 |
| 23 | −0.01215° | 0.9995143 | +0.00900° | 0.9995174 |

Under the same criteria the earlier short-window selection passed nine of the 24 validation windows, and unrotated $\lvert0000\rangle$ passed three. Switching from the short-window selection to the new state reduced the largest absolute mean phase difference from $7.602^\circ$ to $0.201^\circ$, increased minimum PLV from 0.939657 to 0.999365, and raised the lowest valid fraction from 68.14% to 100%. The longest continuous interval below the floor fell from 6.583 to 0. Minimum half-amplitude fell from 0.27480 to 0.25273, while the smallest instantaneous envelope rose from 0.000229 to 0.241902. In the original short window $[0,3.688]$ alone, the maximum phase difference rose from $0.0479^\circ$ to $0.2517^\circ$.

![Six pairs in the eight search windows, validation intervals A and B, and representative subwindows.](pair-metrics.png)

## Sensitivity to the amplitude floor

We evaluated the state selected for each floor using only the search windows for selection. All three candidates passed all eight search windows, both long validation windows, and all 24 subwindows. The table reports the worst values across the 24 validation subwindows.

| Floor | Subwindows passed | Max. absolute mean phase difference | Min. PLV | Min. envelope | Longest interval below floor |
|--:|:--:|--:|--:|--:|--:|
| 0.025 | 24/24 | 0.18998° | 0.9993688 | 0.24309 | 0 |
| 0.05 | 24/24 | 0.20105° | 0.9993648 | 0.24190 | 0 |
| 0.10 | 24/24 | 0.20144° | 0.9993728 | 0.24256 | 0 |

Keeping the primary state selected at 0.05 fixed and applying the other floors also gave 100% valid time and a pass in every window. For the primary state, all six instantaneous phase differences were simultaneously within $\pm30^\circ$ at every search and validation sample.

## Why the phase alignment persists

Mirror symmetry gives $R_0=R_3$ and $R_1=R_2$. The same angular frequency $\omega_*=0.5023924962$ dominates both endpoints and interior sites, with period approximately 12.5065. In the primary state's analytic signal $u_i=c_i e^{i\omega_*t}+r_i(t)$, the magnitude $|c_i|$ is about 0.25506 at the endpoints and 0.33624 in the interior. The corresponding sums $\rho_i$ of magnitudes at other frequencies are 0.01328 and 0.02986.

The triangle inequality gives $|u_i(t)|\ge |c_i|-\rho_i$. Factoring out the shared oscillation allows an upper bound on relative phase from the difference between the two residuals. The [spectral check](certificate.py) gives conservative estimates for the primary state. At all times, envelopes are **at least 0.24178** and instantaneous phase differences across all six pairs are **at most 6.12°** in magnitude. PLV is **at least 0.9943** in any time window. For windows covering at least one period of the dominant component, the occupation half-amplitude is also at least $|c_i|-\rho_i$. These estimates evaluate inequalities with floating-point spectral coefficients and a rounding allowance of $10^{-10}$.

## Reproduction and data

Run these commands in this directory with NumPy 2 and Matplotlib installed.

```text
python -B run.py select
python -B run.py evaluate
python -B plot.py
```

- The [CSV for all 35 windows and six pairs](comparison.csv) contains phase differences, PLV, Pearson correlations, and each site's half-amplitude and fraction of time below the floor.
- [Window summaries and spectral bounds](results.json) include the longest intervals below the floor, time-step checks, and the selection file hash.
- `python -B run.py evaluate` generates `waveforms.csv` with occupations and envelopes from $0$ to $256\pi$ at steps of approximately 0.02. We computed the metrics at steps of approximately 0.002.

Occupations reconstructed from analytic signals differed by at most $5.9\times10^{-13}$ from direct state-vector probabilities. Reevaluation of the fixed states at a step of about 0.001 gave the same classifications. The largest changes were $1.5\times10^{-7}$ degrees in the maximum absolute mean phase difference and $2.8\times10^{-11}$ in minimum PLV.
