# Run results for a four-qubit open chain and a closed ring without switching

The [four_qubit_direct_open_closed_two_body_correlation_reproducible_2026-07-20.zip](https://github.com/Riku-Tono/four-qubit-open-vs-ring-dynamics/releases/tag/v0.1.0-n4-fixed) archive in release `v0.1.0-n4-fixed` contains the original Japanese report, code, and data.

## Simulation conditions

- Four sites ($N=4$), transverse field $\Omega=1.0$, and coupling $J=0.7$.
- Initial state $\lvert0000\rangle$ and time interval $0\le t\le3.688$.
- Open chain with bonds $(0,1),(1,2),(2,3)$.
- Closed ring with the same bonds plus $(3,0)$.
- Both systems evolve from $t=0$ with fixed Hamiltonians. There is no bond switching or quench.
- Main time step `dt=0.002` and audit time step `dt=0.001`.

## Main results

| Quantity | Value |
|---|---:|
| State distance between branches at $t=3.688$ | 0.544161993982 |
| Fidelity at $t=3.688$ | 0.725808344260 |
| Maximum state distance in the observation window | 0.546934944036 |
| Time of maximum distance | 3.462 |

The state distance is invariant under global phase changes.

$$
D_{\rm state}=\sqrt{2-2\left|\langle\psi_{\rm open}\mid\psi_{\rm closed}\rangle\right|}.
$$

## Numerical checks

- The Rust test suite recorded `10 passed / 0 failed`. The formatting check `cargo fmt --all -- --check` passed.
- Norm errors stayed below the test threshold of `1e-12` at every saved time in both branches.
- Between `dt=0.002` and `dt=0.001` the maximum state differences were `4.8514666e-7` for the chain and `7.2695678e-7` for the ring.
- Compared with exact diagonalization, the interbranch distance at `dt=0.002` had a maximum residual of `4.5928342e-8` over all times and a residual of `2.0181747e-8` at $t=3.688$.

## Leading energy groups in the initial state

| System | Cumulative weight of top 2 groups | Top 4 groups | Top 6 groups |
|---|---:|---:|---:|
| Open chain | 0.6311218463 | 0.9177016961 | 0.9631678324 |
| Closed ring | 0.6324346727 | 0.9733806992 | 1.0000000000 |

We grouped degenerate eigenvalues into a single eigenspace. The weights are therefore independent of the choice of eigenvectors within each degenerate subspace.

## Additional local-response analysis

We introduced the site-resolved response $R_i=\langle n_i\rangle$ and used it for both the fixed and quenched systems. The fixed ring had a uniform response at all four sites throughout. After an initial tie, endpoints 0 and 3 shared the maximum in the fixed chain and retained it thereafter. See the [local-response and mode-interference analysis](LOCAL_RESPONSE_ANALYSIS_REPORT.md).

## Scope

This finite $N=4$ calculation directly compares fixed open and closed boundaries from a common initial state. The existing local-quench experiment with `t_switch=1.688` is a separate study. These results do not establish a general boundary mechanism, transport law, phase transition, thermodynamic-limit behavior, or a shared mechanism with $N=7$ Lindblad backflow.
