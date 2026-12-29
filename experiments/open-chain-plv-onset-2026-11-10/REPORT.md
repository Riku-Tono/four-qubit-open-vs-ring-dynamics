[日本語](REPORT_ja.md)

# First tested error half-width at which PLV falls below 0.95 on the four-site open chain

10 November 2026. We used the time-independent open-chain Hamiltonian with $N=4,\Omega=1,J=0.7$ and the full-precision local angles of the previously selected initial product state. We scaled each of the same 496 directions (240 mirror-breaking vertices and 256 uniform samples) by error half-widths from 0.075 to 0.100 rad in steps of 0.001 rad without reoptimization.

**Every case passed through 0.090 rad. At 0.091 rad the endpoint pair 03 failed in one window for each of four directions.** The other 492 directions passed all windows at that half-width. Results agreed across amplitude floors 0.025, 0.05, and 0.10.

## First four failing directions, pair, and windows

We reused the 24 windows of width $8\pi$ covering $[64\pi,256\pi]$. For each half-width, direction, and window we computed circular mean phase differences and phase-locking values (PLV) for all six pairs, half-amplitudes at all four sites, and the minimum envelope. Passing required all envelopes to reach the floor simultaneously for at least 90% of the window, each half-amplitude to reach the floor, and all pairs to have mean phase differences within $\pm15^\circ$ and PLV of at least 0.95.

| Error directions | Pair | Time window | PLV at 0.090 rad | PLV at 0.091 rad | Windows passed at 0.091 rad |
|:--|:--:|:--|--:|--:|--:|
| `c090`, `c165` | 03 | `holdout_06`, $[104\pi,112\pi]$ | 0.9504118587 | **0.9493238650** | 23/24 each |
| `c015`, `c240` | 03 | `holdout_12`, $[152\pi,160\pi]$ | 0.9506327957 | **0.9495509865** | 23/24 each |

The two directions in each row are mirror images. They yield identical PLV and opposite signs of the mean phase difference for pair 03. The table uses a time step of approximately 0.00025.

| Direction | $(\delta\theta,\delta\phi)$ at sites 0 and 1 | $(\delta\theta,\delta\phi)$ at sites 2 and 3 |
|:--|:--|:--|
| `c090` | $(-r,+r)$ | $(+r,-r)$ |
| `c165` | $(+r,-r)$ | $(-r,+r)$ |
| `c015` | $(-r,-r)$ | $(+r,+r)$ |
| `c240` | $(+r,+r)$ | $(-r,-r)$ |

Here $r$ is the error half-width. In the failing windows at 0.091 rad, the absolute mean phase difference for pair 03 was 0.836° or 0.633° and common coverage was 100%. Across all candidates and windows at 0.091 rad, the minimum envelope was 0.16741 and the minimum half-amplitude was 0.22652. PLV alone failed at the first failing step for all three floors.

![Minimum PLV and failure counts at each 0.001 rad step, and PLV for endpoint pair 03 near the first failures.](plv-onset.png)

## The 0.930636 line contributes most, and two smaller endpoint components help cross the threshold

We reevaluated the failing pairs and windows at 0.091 rad with analytic signal coefficients from the same energy gaps. We changed the components only to diagnose their contributions and computed PLV at the original waveform's valid times.

| Spectral modification | Pair 03 for `c090` and `c165` | Pair 03 for `c015` and `c240` |
|:--|--:|--:|
| All components | 0.949324 | 0.949551 |
| Align dominant phases | 0.949324 | 0.949551 |
| Remove 0.930636 | **0.997769** | **0.997730** |
| Keep only the dominant line and 0.930636 | 0.954651 | 0.955004 |
| Remove only 1.332896 | 0.953545 | 0.953646 |
| Remove only 1.604652 | 0.950413 | 0.950902 |
| Restore only the dominant amplitudes to reference values | 0.950433 | 0.950636 |

Removing 0.930636 improved PLV more than removing any other single secondary component. For `c090`, endpoint amplitudes at 0.930636 increased from 0.007996 each to **0.05657 and 0.04829**. The absolute phase difference of that component between endpoints was about 162°. For `c015`, the amplitudes reached **0.05841 and 0.04562** and the absolute phase difference was about 168°.

Waveforms with just the dominant line and 0.930636 retained PLV of at least 0.95. Adding the two smaller endpoint components at 1.332896 and 1.604652 pushed PLV below threshold at this half-width. Restoring the dominant amplitudes to reference values also slightly improved PLV near the boundary. Phase fluctuations in the combined signal caused the failures. Envelopes stayed above the floor in all cases. When we reevaluated all 24 windows for the four directions at 0.091 rad, removing 0.930636 raised each pass count from 23/24 to 24/24. Retaining just the dominant line and 0.930636 also gave a pass in every window. See [spectral modifications across 24 windows](mechanism_windows.csv).

![PLV in the first failing windows with spectral components added or removed.](onset-ablations.png)

## Numerical checks and reproduction

For all 12,896 states, subtracting the sum of the magnitudes of all other frequency coefficients from the dominant amplitude gave a numerical envelope lower bound of at least 0.15829 at every site. Thus the valid times for phase calculations were identical across amplitude floors. Half-amplitudes and mean phase differences met their criteria in every case and window.

The main grid used a time step of approximately 0.02. After removing the dominant rotation from the analytic signals we bounded the second derivative of the pairwise phase factor and estimated a maximum trapezoidal integration error of $6.91\times10^{-5}$ in the complex mean. Both the envelope lower bound and error estimate use floating-point spectral coefficients. We recomputed 130 case–window combinations with PLV within 0.001 of 0.95 at a step of about 0.001. No classifications changed. The smallest refined PLV margin, $1.90\times10^{-5}$, exceeded the estimated complex-mean error of $1.73\times10^{-7}$ for that step. We checked all 992 per-direction pass counts at 0.075 and 0.100 rad against the previous results. All agreed.

This boundary applies to the same 496 directions on the 0.001 rad half-width grid. The test gives no guarantee over the full angle space.

```text
python -B scan.py
python -B diagnostics.py
python -B plot.py
```

- [Pass counts and PLV by half-width](width_summary.csv) and [angles and metrics by direction](direction_summary.csv) cover all 26 steps.
- [First failures and the preceding step](first_witnesses.csv), [all failing pairs and windows](violations.csv), and [spectral modifications](mechanism.csv) detail the boundary. `python -B scan.py` generates `all_windows.npz` containing complex circular means for every case, window, and pair, plus amplitudes by site. The axes of `locking` are half-width, direction, window, and pair in that order. Its magnitude is PLV and its argument is the signed mean phase difference. The same values apply to all three floors.
- The [protocol](PROTOCOL.md) and [numerical checks](scan.json) give the classification method and cross-checks.
