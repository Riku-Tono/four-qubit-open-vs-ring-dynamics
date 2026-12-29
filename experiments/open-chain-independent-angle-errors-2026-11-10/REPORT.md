[日本語](REPORT_ja.md)

# Independent initial-angle errors in the in-phase oscillations of a four-site open chain

10 November 2026. We used the time-independent open-chain Hamiltonian $H=\frac12\sum_i X_i+0.35\sum_{i=0}^2 Z_i Z_{i+1}$ and the pure product state selected at the previous primary floor of 0.05. The reference local angles are $(\theta,\phi)=(1.028786494,-0.012330901)$ at the endpoints and $(0.848414368,-0.010692994)$ rad in the interior. Computations used the saved full-precision values.

## Error model and criteria

We perturbed all eight angles simultaneously without reoptimizing the initial state. For each half-width $r$, we independently assigned $\pm r$ to the eight components and excluded the 16 mirror-preserving vertices, leaving 240 vertices. We also tested 256 uniform samples with independent components drawn from $[-r,r]$. Each step used the same error directions. For uniform samples the actual maximum offset $\lVert\delta\rVert_\infty$ was smaller than the half-width. The CSV records both. The combined rate for vertices and uniform samples describes only the points tested.

We reused the 24 windows of width $8\pi$ covering $[64\pi,256\pi]$. For each floor $g=0.025,0.05,0.10$, all occupation half-amplitudes had to reach $g$ and all four envelopes had to reach $g$ simultaneously for at least 90% of the window. Over these valid times, all six pairs needed circular mean phase differences within $\pm15^\circ$ and phase-locking values (PLV) of at least 0.95. Near thresholds we refined the time step from about 0.01 to 0.002. [PROTOCOL.md](PROTOCOL.md) specifies the sequence of half-widths, candidate selection, and refinement criteria.

We tracked the dominant line $\omega_*=0.502392496$ in every case. For each site we saved the complex coefficient's magnitude and phase, and its share of the sum of squared positive-frequency coefficient magnitudes, $\lvert c_i(\omega_*)\rvert^2/\sum_{\omega>0}\lvert c_i(\omega)\rvert^2$. We subtract the phase at the higher-numbered site from the phase at the lower-numbered site.

## First failures at vertices with offsets of ±0.10 rad

**At ±0.01, ±0.05, and ±0.075 rad, all 496 cases at each step passed 24/24 windows at all three floors.** The first observed failures at all three floors occurred at **±0.10 rad**. PLV fell below 0.95 at six mirror-breaking vertices. At this step, every case and window had 100% envelope coverage, and mean phase differences and half-amplitudes met their criteria. The first failure among uniform samples was `w0.125-u125` at half-width 0.125 rad. Its actual maximum angle offset was 0.12340 rad. It passed 22/24 windows with a minimum PLV of 0.94908.

| Half-width (rad) | Vertices passing all 24 windows / 240 | Uniform samples passing all 24 / 256 | Combined fraction | Max. absolute mean phase difference | Min. PLV | Min. envelope |
|--:|--:|--:|--:|--:|--:|--:|
| 0.010 | 240 | 256 | 100% | 0.479° | 0.998816 | 0.234386 |
| 0.050 | 240 | 256 | 100% | 2.382° | 0.984502 | 0.202029 |
| 0.075 | 240 | 256 | 100% | 3.675° | 0.965375 | 0.181678 |
| 0.100 | 234 | 256 | 98.79% | 5.093° | 0.939033 | 0.159302 |
| 0.125 | 182 | 255 | 88.10% | 6.685° | 0.905865 | 0.136528 |
| 0.150 | 128 | 250 | 76.21% | 8.579° | 0.866316 | 0.113527 |
| 0.175 | 66 | 237 | 61.09% | 10.833° | 0.820847 | 0.088584 |
| 0.200 | 22 | 212 | 47.18% | 13.542° | 0.762230 | 0.061422 |
| 0.250 | 10 | 136 | 29.44% | 26.238° | 0.539045 | 0.006169 |
| 0.300 | 4 | 84 | 17.74% | 63.946° | 0.174680 | 0.000049 |

The counts passing every window agreed across the three floors. The phase difference, PLV, and envelope columns give the worst values across all candidates and windows at the primary floor of 0.05. These values can come from different candidates or windows. Because we saw failures at all floors by 0.30 rad, we omitted the optional 0.40 and 0.50 rad steps. The pass at 0.075 rad and first failure at 0.10 rad apply only to the tested half-widths and 496 directions. They provide no guarantee over a continuous eight-dimensional region.

![Fraction passing all windows, phase difference, PLV, envelope, and coverage as the fixed error directions are scaled.](sweep.png)

## Phase fluctuations from weaker components explain the first failures

Among the six first failures, `w0.100-c090` had the fewest passing windows. Its angle errors are listed in order from site 0 to 3.

| Site | $\delta\theta$ (rad) | $\delta\phi$ (rad) | Dominant amplitude | Dominant phase | Dominant power fraction |
|--:|--:|--:|--:|--:|--:|
| 0 | −0.10 | +0.10 | 0.250962 | −179.3601° | 94.14% |
| 1 | −0.10 | +0.10 | 0.330875 | −179.0669° | 98.71% |
| 2 | +0.10 | −0.10 | 0.332090 | −178.6157° | 99.06% |
| 3 | +0.10 | −0.10 | 0.252591 | −178.5376° | 95.42% |

At 0.075 rad this direction passed 24/24 windows with minimum PLV of 0.965375. At 0.10 rad it passed **7/24 windows** at each floor. The fine grid gave a maximum absolute mean phase difference of 5.093°, minimum envelope of 0.172268, minimum half-amplitude of 0.259639 across four sites, and 100% coverage. Pair 03 had the lowest PLV of **0.939033** in $[104\pi,112\pi]$ (`holdout_06`).

The largest phase difference between dominant lines alone was 0.822°. Rotating each site's entire analytic signal to align dominant phases left both envelopes and PLV unchanged, with 7/24 passing windows. Adding a constant phase at each site rotates the circular mean over the original valid times and preserves its length, the PLV. Restoring only the dominant amplitudes to reference values gave a minimum PLV of 0.940627 and 11/24 passes. **Two modifications each gave 24/24 passes.** One kept only the dominant line. The other retained the perturbed dominant line and restored the relative complex coefficients of weaker components to reference values.

The largest increase occurred at angular frequency **0.930636**. The reference amplitude of 0.007996 at both endpoints rose to 0.06136 at site 0 and 0.05340 at site 3. The phase difference of this line between endpoints was about 162.5°. After normalization by the dominant line, the magnitude of the coefficient difference for pair 03 rose from 0 to 0.4501. Removing this component gave **24/24 passes** and a minimum PLV of 0.997019. Keeping only this component and the dominant line gave 14/24 passes and a minimum PLV of 0.945351. Independent errors amplified weaker components in different directions at the endpoints, causing the strongest relative phase fluctuations there. See the [first-failure waveforms](waveforms-first-failure.png) and [spectrum](spectrum-first-failure.png).

## Larger errors also reduce envelope coverage and increase mean phase differences

| Failed criterion | First failure at floor 0.025 (rad) | First failure at floor 0.05 (rad) | First failure at floor 0.10 (rad) |
|:--|--:|--:|--:|
| PLV 0.95 | 0.10 | 0.10 | 0.10 |
| Mean phase difference ±15° | 0.25 | 0.25 | 0.20 |
| Envelope coverage 90% | None observed | 0.30 | 0.20 |
| Half-amplitude | None observed | None observed | None observed |

At floor 0.10, coverage first failed at 0.20 rad in 14 cases. The case with the lowest coverage, `w0.200-c122`, had a worst-window coverage of 85.85% across 24 windows and minimum envelope of 0.06142. The minimum dominant amplitude was 0.21962. The dominant line alone gave 100% coverage and passed every window. Interference with weaker components drove the envelope below 0.10. Restoring the dominant amplitude to its reference value raised minimum coverage to 98.39%, but minimum PLV was 0.82374 and every window failed. Restoring the complex coefficient ratios of weaker components to the dominant line gave 24/24 passes for both phase and amplitude. See the [first coverage failure waveforms](waveforms-first-coverage.png) and [spectrum](spectrum-first-coverage.png).

The worst overall case at the primary floor of 0.05 was `w0.300-c175`. Its offsets $(\delta\theta,\delta\phi)$ were $(+0.30,-0.30)$ rad at sites 0 and 1, and $(+0.30,+0.30)$ rad at sites 2 and 3. On the fine grid it passed **0/24 windows** with a maximum absolute mean phase difference of 63.94°, minimum PLV of 0.17445, and minimum coverage of 79.63%. The dominant line weakened relative to the reference but still passed every window alone, with minimum amplitude 0.16050 and maximum phase difference 7.637°. Restoring only its amplitude returned coverage to 100%, with minimum PLV of 0.66053. Restoring the relative coefficients of the weaker components gave 24/24 passes while retaining the perturbed dominant amplitude and phase.

![Occupations, envelopes, and instantaneous phase differences for six pairs in the reference state and worst case at floor 0.05.](waveforms-worst-g005.png)

![Spectrum of the worst case at floor 0.05. The 0.930636 component has grown relative to the dominant line.](spectrum-worst-g005.png)

Through 0.30 rad, the tracked 0.502392496 component remained the largest at each site for every candidate. In isolation its minimum amplitude was at least 0.16050 and its largest pairwise phase difference was below 10.786° across all candidates. Each window of width $8\pi$ exceeded the dominant period. All observed failures required contributions from weaker components. At larger errors the dominant line weakened, and interference with the growing secondary components produced additional dips in the envelope. Removing only 0.930636 restored 24/24 passes in the first coverage failure and 20/24 in the worst overall case.

Dominant phase differences can also push an already large mean phase difference across its threshold. For pair 03 in `holdout_03` at 0.20 rad (`w0.200-c175`) and floor 0.10, aligning the dominant phases reduced the absolute mean phase difference from 15.056° to 12.066° over the same valid times. PLV remained at 0.84736, so this window still failed. See [failed criteria and spectral metrics](failure-criteria.png).

## Reproduction and data

Run these commands in this directory with NumPy 2 and Matplotlib installed.

```text
python -B sweep.py
python -B diagnostics.py
python -B plot.py
```

- The [case summary](case_summary.csv) covers 4,961 cases including the reference, each at three floors. It records pass counts and rates, phase and amplitude metrics, dominant amplitudes, phases and power fractions at four sites, and all eight actual offsets.
- `python -B sweep.py` generates `window_metrics.csv.gz` with 357,192 rows. It includes signed mean phase differences and PLV for all six pairs, half-amplitudes, minimum envelopes and coverage by site, common coverage, and failed criteria.
- The [sweep summary](sweep_summary.csv) and [threshold summary](sweep.json) list pass rates by half-width and sample type and the first failure of each criterion.
- The [spectra](diagnostic_spectrum.csv), [waveforms](diagnostic_waveforms.csv), and [window comparisons](diagnostic_windows.csv) cover frequency coefficients, time series, and spectral modifications across all 24 windows for the reference and representative cases. [Diagnostic cases](diagnostic_cases.json) identifies the cases and windows plotted. The [diagnostic summary](diagnostics.json) gives numerical values.

Reference results agreed with the previous study to within $4.5\times10^{-15}$. The maximum discrepancy between spectral reconstruction and direct state-vector calculation was $6.4\times10^{-13}$. Refining 2,536 near-threshold case–window combinations to a step of about 0.002 changed no classifications. We independently checked 12 cases using the previous evaluation code at a step of about 0.001. These included the six first failures, the worst case, the first coverage failure, the reference, and cases with the lowest PLV at small errors. All classifications agreed across 24 windows and three floors.
