[日本語](REPORT_ja.md)

# Correlation waveforms and a decomposition of the integrated squared differences for two pairs across the seam

November 9, 2026. As before, we used $\Omega=1$, $J=0.7$, $\epsilon=0$, and $T=3.688$. From the initial states $\lvert1000\rangle$ and $\lvert100000\rangle$, each with only the leftmost site excited, we evolved the weak-link system $\lambda=0.5$ and the open chain $\lambda=0$ separately. We matched the two pairs $02\to04$ and $13\to15$ by position relative to the ends.

## Squared terms and the cross term

For a given pair and channel, denote the connected correlations of the weak-link system and open chain by $C_L(t)$ and $C_0(t)$, respectively. We evaluated all integrals below over $[0,3.688]$ by the trapezoidal rule with step $0.001$.

$$
U=\int C_L^2\,dt,\qquad V=\int C_0^2\,dt,\qquad W=-2\int C_L C_0\,dt,\qquad
I=\int(C_L-C_0)^2\,dt=U+V+W.
$$

When $W<0$, same-sign overlap dominates the time integral, reducing the squared difference. When $W>0$, opposite-sign overlap dominates, increasing the squared difference. We also saved $\rho=-W/(2\sqrt{UV})$ to measure overlap independently of waveform magnitude.

| Match | System / pair | Channel | Weak link $U$ | Open chain $V$ | Cross term $W$ | Squared difference $I$ |
|:---|:---|:---|---:|---:|---:|---:|
| 02→04 | N4 / 02 | XX | 0.419386866 | 0.176758904 | −0.540178217 | 0.055967553 |
| | N6 / 04 | XX | 0.010137658 | 0.007485870 | +0.002437418 | 0.020060947 |
| | N4 / 02 | YY | 0.042862950 | 0.001213611 | −0.010138241 | 0.033938320 |
| | N6 / 04 | YY | 0.000442746 | 0.000002201 | +0.000006767 | 0.000451713 |
| | N4 / 02 | ZZ | 0.049063670 | 0.007417338 | −0.035363390 | 0.021117618 |
| | N6 / 04 | ZZ | 0.001027776 | 0.000006756 | −0.000030089 | 0.001004443 |
| 13→15 | N4 / 13 | XX | 0.299859926 | 0.137008503 | −0.404107640 | 0.032760789 |
| | N6 / 15 | XX | 0.053483966 | 0.018523313 | −0.053163598 | 0.018843681 |
| | N4 / 13 | YY | 0.030783846 | 0.011530561 | +0.007900280 | 0.050214687 |
| | N6 / 15 | YY | 0.006228749 | 0.000002920 | −0.000236830 | 0.005994839 |
| | N4 / 13 | ZZ | 0.079489157 | 0.009606899 | −0.050844241 | 0.038251815 |
| | N6 / 15 | ZZ | 0.001534503 | 0.000007701 | −0.000216226 | 0.001325979 |

| Match | $\Delta U$ | $\Delta V$ | $\Delta W$ | $\Delta I$ |
|:---|---:|---:|---:|---:|
| 02→04, all three channels | −0.499705 | −0.177895 | +0.588094 | −0.089506 |
| 13→15, all three channels | −0.348886 | −0.139612 | +0.393435 | −0.095063 |
| Total for both pairs | **−0.848591** | **−0.317507** | **+0.981529** | **−0.184569** |

Here $\Delta$ denotes the six-qubit value minus the four-qubit value. Summed over both matched pairs, $U,V$ each fell by about 92%, with $0.921446\to0.072855$ and $0.343536\to0.026029$, respectively. The cross term moved closer to zero ($-1.032731\to-0.051203$), offsetting about 84% of the drop in the two squared terms. This left a net decrease in $I$ of $0.232251\to0.047682$.

## Differences in the waveforms

- **XX for 02→04.** For four qubits, the largest excursions of both waveforms were negative. The weak-link minimum was $-0.537$ at $t=2.872$ and the open-chain minimum was $-0.337$ at $t=2.537$. For six qubits, the weak-link minimum shrank in magnitude to $-0.0945$ at $t=2.093$, while the open chain reached $+0.1370$ at the end of the interval. The overlap $\rho$ changed as $+0.992\to-0.140$, and the cross term $W$ as $-0.54018\to+0.00244$. The squared terms fell enough that $I$ decreased even as the cross term began to widen the difference.
- **YY and ZZ for 02→04.** The squared weak-link term fell by about 99% for YY and 98% for ZZ. The squared open-chain term also shrank. The decrease in $I$ was $0.033487$ for YY and $0.020113$ for ZZ. XX accounted for about 93% of the remaining $I$ for six-qubit pair 04.
- **XX for 13→15.** Same-sign overlap dominated the time integral at both sizes, with $\rho=+0.997\to+0.845$. The squared terms fell sharply. The magnitude of the negative cross term also fell, leaving a net decrease in $I$ of $0.013917$.
- **YY and ZZ for 13→15.** These two channels accounted for about 85% of the drop for this match. At the end of the four-qubit interval, YY had opposite signs for the weak link ($+0.174$) and open chain ($-0.154$), with $W=+0.007900$. The six-qubit open-chain magnitude stayed at or below $0.002520$ throughout, and the cross term changed to $W=-0.000237$. For YY, this change reinforced the net decrease. For ZZ, the squared terms accounted for most of the drop, partly offset by the smaller magnitude of the negative cross term.

## Numerical checks and reproduction

The directly integrated $I$ differed from $U+V+W$ by at most $9.6\times10^{-16}$. The values of $I$ for each pair and channel agreed with the previous results to within $1.4\times10^{-16}$. Halving the step to $0.0005$ changed each term by less than $2.9\times10^{-8}$. We also checked each term by independent sparse-matrix Taylor propagation.

Run `python -B run.py` with NumPy 2.0 or later. The calculation uses the earlier directories `endpoint-field-six-qubit-2026-11-09` and `seam-pair-time-window-2026-11-09`. The file `waveforms.csv` contains all 24 waveforms at step $0.001$. The file `results.json` contains the integrals, step-halving results, and subsampled waveforms for plotting.
