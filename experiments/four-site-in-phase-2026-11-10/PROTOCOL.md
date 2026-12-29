[日本語](PROTOCOL_ja.md)

# Criteria for finding in-phase occupations at all four sites

We fixed these criteria before the search. We used the existing four-site Hamiltonian with transverse field $\Omega=1$, uniform $ZZ$ coupling $J=0.7$, and zero endpoint fields. We treated the open chain and ring separately.

- Search and select candidates only in the short window $[0,3.688]$. Hold the selected state fixed and evaluate it in the full window $[0,8\pi]$, the held-out window $[3.688,8\pi]$ sharing only the boundary with the short window, the second half $[4\pi,8\pi]$, and the extended window $[8\pi,64\pi]$. Use trapezoidal endpoint weights.
- Use amplitude floors $g$ of 0.025, 0.05 (primary analysis), and 0.10. Require a half-amplitude $(\max R_i-\min R_i)/2$ of at least $g$ at each site. All four analytic signal envelopes must simultaneously reach at least $g$ for at least 90% of the window. Use this common set of valid times for phase and phase-locking value (PLV). Compute Pearson correlations from raw occupations over the entire window.
- Classify the sites as in phase in a window if the circular mean phase difference is within $\pm15^\circ$ and PLV is at least 0.95 for all six pairs. Also record the fraction of the window in which all six instantaneous phase differences are simultaneously within $\pm30^\circ$ and the envelope condition holds.
- Give priority to states meeting the amplitude and phase criteria in the short window. Maximize $\min_{i<j}\mathrm{Re}\langle e^{i(\phi_i-\phi_j)}\rangle$. Break ties by maximizing the smaller of the minimum half-amplitude and the 10th percentile of the minimum envelope. If no state passes, maximize the same phase score among those meeting the amplitude criteria.
- Sample independent pure states for all four sites over their full Bloch spheres. Search mirror-symmetric product states and product states with identical sites separately. Compare leading candidates on a finer time grid in the short window before finalizing the selection. Use the longer windows only after this step.
