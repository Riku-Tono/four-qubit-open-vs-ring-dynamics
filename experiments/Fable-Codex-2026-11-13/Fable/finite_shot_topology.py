#!/usr/bin/env python3
"""
Finite-shot identification of 64 four-qubit graphs with readout error
====================================================================

Model assumptions
  H_G = (Omega/2) sum_i X_i + (J/2) sum_{(i,j) in G} Z_i Z_j  (README section 14)
  Omega = 1, J = 0.7, initial state |0000>, 0 <= t <= 3.688
  Each shot evolves to time t, then measures all sites in one basis (X, Y or Z).
  Each bit flips independently with known probability p = 0, 2% or 5%.
  Perfect preparation, timing and gates. Only the six edges are unknown (2^6 = 64 graphs).
  Recover all six edges with probability >= 95% for every graph.
  All shot allocations are fixed in advance (nonadaptive).

Outputs
  1. Maximin Bhattacharyya design (LP) and shot estimate with maximum likelihood (Monte Carlo)
  2. Lower bound for any fixed allocation and decoder via order-1/2 Renyi data processing
  3. Hardest of 2,016 graph pairs and where the open chain vs ring ranks
  4. Equal-budget comparison with a threshold on the short-time XX coefficient of t^4
  5. Weakest detectable link lambda at a fixed shot budget

Requires NumPy and SciPy (linprog). Run python3 finite_shot_topology.py (about 15 minutes).
"""
import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import linprog

# Parameters
N_SITE = 4
OMEGA, JJ, T_MAX = 1.0, 0.7, 3.688
P_FLIPS = [0.0, 0.02, 0.05]
EPS = 0.05                        # Allowed error probability (95% success)
DT_DESIGN = 0.004                 # Design time grid
DT_CERT = 0.0005                  # Finer grid for checking the lower bound
T_MC = 50_000                     # Monte Carlo validation trials per graph
SEED = 20261113

PAIRS = list(itertools.combinations(range(N_SITE), 2))
GRAPHS = [tuple(p for k, p in enumerate(PAIRS) if m >> k & 1) for m in range(64)]
OPEN = ((0, 1), (1, 2), (2, 3))
RING = ((0, 1), (0, 3), (1, 2), (2, 3))
GP = list(itertools.combinations(range(64), 2))                  # 2,016 graph pairs
GI = np.array([a for a, _ in GP])
GJ = np.array([b for _, b in GP])
BASES = "XYZ"


def gname(g):
    return "{" + ",".join(f"{a}{b}" for a, b in g) + "}" if g else "{}(no edges)"


# Model
_I2 = np.eye(2)
_X = np.array([[0.0, 1.0], [1.0, 0.0]])
_Z = np.diag([1.0, -1.0])


def _embed(d):
    m = np.array([[1.0]])
    for i in range(N_SITE):
        m = np.kron(m, d.get(i, _I2))
    return m


def _kron_all(u):
    m = np.array([[1.0 + 0j]])
    for _ in range(N_SITE):
        m = np.kron(m, u)
    return m


XSUM = sum(_embed({i: _X}) for i in range(N_SITE))
ZZ = {p: _embed({p[0]: _Z, p[1]: _Z}) for p in PAIRS}
_HAD = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
ROT = {"X": _kron_all(_HAD), "Y": _kron_all(_HAD @ np.diag([1, -1j])), "Z": _kron_all(np.eye(2))}
# Bit 0 gives eigenvalue +1. Site i is the ith bit from the most significant end.
SIGN = np.array([[1 - 2 * ((x >> (N_SITE - 1 - i)) & 1) for i in range(N_SITE)] for x in range(16)])


def hamiltonian(graph, weak=None):
    """Pass weak = {(i,j): lam} to add the indicated edge with strength lam*J/2."""
    h = OMEGA / 2 * XSUM
    for b in graph:
        h = h + JJ / 2 * ZZ[b]
    for b, lam in (weak or {}).items():
        h = h + lam * JJ / 2 * ZZ[b]
    return h


def flip_matrix(p):
    f = np.array([[1 - p, p], [p, 1 - p]])
    m = np.array([[1.0]])
    for _ in range(N_SITE):
        m = np.kron(m, f)
    return m


def outcome_probs(h, ts, p):
    """Return P[basis, time, one of 16 bit strings] including readout noise."""
    w, v = np.linalg.eigh(h)
    psi = v @ (np.exp(-1j * np.outer(w, ts)) * v[0].conj()[:, None])       # |0000> is basis vector 0
    f = flip_matrix(p)
    return np.array([(f @ np.abs(ROT[b] @ psi) ** 2).T for b in BASES])


def grid_probs(ts, p, graphs=GRAPHS):
    """Shape (graphs, 3*len(ts), 16). Setting index s = basis index * len(ts) + time index."""
    return np.array([outcome_probs(hamiltonian(g), ts, p).reshape(-1, 16) for g in graphs])


def setting_probs(settings, p):
    """Map settings = [(basis, time), ...] to an array of shape (64, K, 16)."""
    out = np.empty((64, len(settings), 16))
    for k, (b, t) in enumerate(settings):
        for g in range(64):
            out[g, k] = outcome_probs(hamiltonian(GRAPHS[g]), np.array([t]), p)[BASES.index(b), 0]
    return out


def bhattacharyya(P):
    """Map P (64,S,16) to B[s, pair] = -ln sum_x sqrt(P_G P_G')."""
    sq = np.sqrt(P)
    bc = np.einsum("psx,psx->sp", sq[GI], sq[GJ])
    return -np.log(np.clip(bc, 1e-300, 1.0))


# Design by linear programming
def maximin_design(B):
    """Maximize min_pair sum_s w_s B[s,pair]. Return w, value v and dual distribution q over pairs."""
    S, M = B.shape
    c = np.zeros(S + 1)
    c[-1] = -1.0
    a_ub = np.hstack([-B.T, np.ones((M, 1))])
    a_eq = np.ones((1, S + 1))
    a_eq[0, -1] = 0.0
    r = linprog(c, A_ub=a_ub, b_ub=np.zeros(M), A_eq=a_eq, b_eq=[1.0],
                bounds=[(0, None)] * S + [(None, None)], method="highs")
    q = -r.ineqlin.marginals
    return r.x[:S], r.x[-1], q / q.sum()


def merge_close(settings, w, tol=3 * DT_DESIGN):
    """Merge nearby times in the same basis when the LP splits weight across adjacent grid points."""
    out = []
    for (b, t), wk in sorted(zip(settings, w)):
        if out and out[-1][0] == b and t - out[-1][1] <= tol:
            _, t0, w0 = out[-1]
            out[-1] = (b, round((t0 * w0 + t * wk) / (w0 + wk) / DT_DESIGN) * DT_DESIGN, w0 + wk)
        else:
            out.append((b, t, wk))
    return [(b, float(t)) for b, t, _ in out], np.array([x[2] for x in out])


_PERM_MAPS = []
for _pi in itertools.permutations(range(N_SITE)):
    _idx = [PAIRS.index(tuple(sorted((_pi[a], _pi[b])))) for a, b in PAIRS]
    _PERM_MAPS.append([sum(1 << _idx[k] for k in range(6) if m >> k & 1) for m in range(64)])


def orbit_key(a, b):
    """Canonical key for graph pairs related by site permutations."""
    return min(tuple(sorted((pm[a], pm[b]))) for pm in _PERM_MAPS)


def allocate(w, n_total):
    """Round to integer shots by the largest remainder method."""
    w = np.asarray(w, float) / np.sum(w)
    x = w * n_total
    n = np.floor(x).astype(int)
    n[np.argsort(-(x - n))[: n_total - n.sum()]] += 1
    return n


# Decoding and Monte Carlo simulation
_MARG = np.zeros((6 * 4, 16))                         # Projection onto two-bit marginals
for _k, (_i, _j) in enumerate(PAIRS):
    for _x in range(16):
        _a, _b = (SIGN[_x, _i] < 0), (SIGN[_x, _j] < 0)
        _MARG[4 * _k + 2 * _a + _b, _x] = 1.0


def log_weights(P, decoder):
    """Per-shot scores W[g,k,x] for the decoder. Total score = sum_k counts_k · W[g,k]."""
    if decoder == "ml":            # Full likelihood, including three- and four-body correlations
        return np.log(np.clip(P, 1e-300, None))
    if decoder == "pair":          # Composite likelihood of two-bit marginals only
        return np.log(np.clip(P @ _MARG.T, 1e-300, None)) @ _MARG
    raise ValueError(decoder)


def success_prob(P, ns, trials, rng, decoder="ml", confusion=False):
    """For each true graph, estimate how often it is the unique winner."""
    W = log_weights(P, decoder)
    ok = np.zeros(64)
    conf = np.zeros((64, 64))
    for g in range(64):
        score = np.zeros((trials, 64))
        for k, n in enumerate(ns):
            if n:
                counts = rng.multinomial(n, P[g, k] / P[g, k].sum(), size=trials)
                score += counts @ W[:, k, :].T
        own = score[:, g].copy()
        score[:, g] = -np.inf
        win = own > score.max(axis=1)                 # Count ties as failures.
        ok[g] = win.mean()
        if confusion:
            conf[g] = np.bincount(score.argmax(axis=1)[~win], minlength=64) / trials
    return (ok, conf) if confusion else ok


def required_shots(P, w, rng, lo=8, hi=4096):
    """Estimate the smallest budget reaching 95% success on the worst graph.
    After coarse bisection, choose the first N with estimate - 2σ >= 0.95 in T_MC trials."""
    def worst(n, trials):
        return success_prob(P, allocate(w, n), trials, rng).min()
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if worst(mid, 6000) >= 1 - EPS:
            hi = mid
        else:
            lo = mid
    n = max(hi - 4, 1)
    while True:
        s = worst(n, T_MC)
        if s - 2 * math.sqrt(s * (1 - s) / T_MC) >= 1 - EPS:
            return n, s
        n += 1


def binary_minimax_error(P0, P1, ns, trials, rng):
    """Minimize the larger of type I and II errors over binary likelihood-ratio thresholds."""
    l0 = np.zeros(trials)
    l1 = np.zeros(trials)
    for k, n in enumerate(ns):
        if n:
            llr = np.log(np.clip(P1[k], 1e-300, None)) - np.log(np.clip(P0[k], 1e-300, None))
            l0 += rng.multinomial(n, P0[k] / P0[k].sum(), size=trials) @ llr
            l1 += rng.multinomial(n, P1[k] / P1[k].sum(), size=trials) @ llr
    cand = np.unique(np.concatenate([l0, l1]))
    a = 1 - np.searchsorted(np.sort(l0), cand, side="right") / trials      # P0(llr > tau)
    b = np.searchsorted(np.sort(l1), cand, side="right") / trials          # P1(llr <= tau)
    return np.maximum(a, b).min()


# Lower bound
D_HALF = -math.log(2 * math.sqrt(EPS * (1 - EPS)))    # = 0.8303 (eps = 5%)


def lower_bound(p, q, ts_design):
    """
    Any test distinguishing G from G' with both errors <= eps must satisfy
        sum_s n_s B_s(G,G') >= -ln(2 sqrt(eps(1-eps)))
    by data processing for Renyi divergence of order 1/2.
    Averaging over graph pairs with weights q gives N * max_s sum_pair q B_s >= the same constant.
    Use the LP dual solution q and reevaluate max_s on a finer time grid.
    """
    ts = np.arange(0, T_MAX + 1e-12, DT_CERT)
    act = np.where(q > 1e-9)[0]
    need = sorted(set(GI[act]) | set(GJ[act]))
    pos = {g: i for i, g in enumerate(need)}
    P = np.sqrt(grid_probs(ts, p, [GRAPHS[g] for g in need]))
    f = np.zeros(P.shape[1])
    for k in act:
        f += q[k] * -np.log(np.clip((P[pos[GI[k]]] * P[pos[GJ[k]]]).sum(1), 1e-300, 1))
    return D_HALF / f.max(), f.max(), len(act)


# Threshold on the t^4 coefficient
def c4_exact(graph, pair):
    """Connected XX coefficient of t^4 for the Omega/2, J/2 convention. An edge contributes
    -(1/4 + 5k/24) Omega^2 J^2 for k other edges sharing an endpoint. Nonedges give zero."""
    if pair not in graph:
        return 0.0
    k = sum(1 for b in graph if b != pair and (set(b) & set(pair)))
    return -(0.25 + 5 * k / 24) * OMEGA ** 2 * JJ ** 2


C4_THRESHOLD = -0.125 * OMEGA ** 2 * JJ ** 2         # Half the weakest edge coefficient (-1/4)


def xx_connected(counts, p):
    """Convert X-basis counts to readout-corrected connected correlations (trials, 6)."""
    n = counts.sum(axis=1, keepdims=True)
    m1 = counts @ SIGN / n / (1 - 2 * p)
    out = []
    for i, j in PAIRS:
        m2 = counts @ (SIGN[:, i] * SIGN[:, j]) / n[:, 0] / (1 - 2 * p) ** 2
        out.append(m2 - m1[:, i] * m1[:, j])
    return np.stack(out, axis=1)


def t4_success(PX, t, n_total, p, trials, rng):
    """Use all shots in X at t. Declare an edge if c4 = C/t^4 is below the threshold."""
    ok = np.zeros(64)
    for g in range(64):
        counts = rng.multinomial(n_total, PX[g] / PX[g].sum(), size=trials)
        est = xx_connected(counts, p) / t ** 4 < C4_THRESHOLD
        truth = np.array([pr in GRAPHS[g] for pr in PAIRS])
        ok[g] = (est == truth).all(axis=1).mean()
    return ok


def t4_noise_free_margin(PX0, t):
    """Return noiseless classification success and the range of C/(c4*t^4) on true edges."""
    ok = True
    ratio = []
    for g in range(64):
        c = xx_connected(PX0[g][None, :] * 1e12, 0.0)[0] / t ** 4
        for k, pr in enumerate(PAIRS):
            ok &= (c[k] < C4_THRESHOLD) == (pr in GRAPHS[g])
            if pr in GRAPHS[g]:
                ratio.append(c[k] / c4_exact(GRAPHS[g], pr))
    return ok, min(ratio), max(ratio)


def t4_required_shots(PX, t, p, rng, cap=10 ** 9):
    lo, hi = 1, 64
    while t4_success(PX, t, hi, p, 1500, rng).min() < 1 - EPS:
        lo, hi = hi, hi * 2
        if hi > cap:
            return None
    while hi / lo > 1.03:
        mid = int(math.sqrt(lo * hi))
        if t4_success(PX, t, mid, p, 1500, rng).min() >= 1 - EPS:
            hi = mid
        else:
            lo = mid
    return hi


# Weakest link
def weak_link_probs(settings, p, lam, base=OPEN, bond=(0, 3)):
    h = hamiltonian(base, {bond: lam})
    return np.array([outcome_probs(h, np.array([t]), p)[BASES.index(b), 0] for b, t in settings])


def weakest_link(get_design, p, rng, trials=20_000):
    """Find the smallest known lambda distinguishable from zero with both errors <= 5%.
    get_design(lam) -> (settings, ns) may choose a different design for each lambda."""
    def err(lam):
        settings, ns = get_design(lam)
        return binary_minimax_error(weak_link_probs(settings, p, 0.0), weak_link_probs(settings, p, lam),
                                    ns, trials, rng)
    lo, hi = 1e-3, 1.0
    if err(hi) > EPS:
        return None
    for _ in range(14):
        mid = math.sqrt(lo * hi)
        if err(mid) <= EPS:
            hi = mid
        else:
            lo = mid
    return hi


def weak_link_bhatta(p, ts, lam, base=OPEN, bond=(0, 3)):
    """Per-setting B_s between lambda=0 and lambda."""
    a = np.sqrt(outcome_probs(hamiltonian(base), ts, p).reshape(-1, 16))
    b = np.sqrt(outcome_probs(hamiltonian(base, {bond: lam}), ts, p).reshape(-1, 16))
    return -np.log(np.clip((a * b).sum(1), 1e-300, 1))


def fisher_per_shot(p, ts, base, bond, h=0.02):
    """Classical Fisher information F_s ≈ 8 B_s(h)/h^2 at lambda=0 for each setting."""
    return 8 * weak_link_bhatta(p, ts, h, base, bond) / h ** 2


# ==================================================================== main
def main():
    rng = np.random.default_rng(SEED)
    out = {}
    print(__doc__)

    # Check the closed form for the t^4 coefficient.
    errs = []
    for t0 in (0.02, 0.01):
        px = grid_probs(np.array([t0]), 0.0)[:, 0, :]
        errs.append(max(abs(xx_connected(px[g][None, :] * 1e12, 0.0)[0][k] / t0 ** 4 - c4_exact(GRAPHS[g], pr))
                        for g in range(64) for k, pr in enumerate(PAIRS)))
    print(f"[Check] Maximum gap between the closed form -(1/4+5k/24)Ω²J² and numerical C(t)/t^4 at t=0.02 is {errs[0]:.1e}, "
          f"at t=0.01 it is {errs[1]:.1e} (decreases as t²)")
    print(f"       threshold {C4_THRESHOLD:.5f}, weakest edge coefficient {-0.25 * JJ ** 2:.5f}")

    ts = np.arange(0, T_MAX + 1e-12, DT_DESIGN)
    nt = len(ts)
    i_open, i_ring = GRAPHS.index(OPEN), GRAPHS.index(RING)
    k_or = GP.index((min(i_open, i_ring), max(i_open, i_ring)))

    for p in P_FLIPS:
        res = out[f"p={p}"] = {}
        print("\n" + "#" * 78 + f"\n# Readout flip probability p = {p:.0%}\n" + "#" * 78)

        # 1. Design
        B = bhattacharyya(grid_probs(ts, p))
        w, v, q = maximin_design(B)
        sup = np.where(w > 1e-5)[0]
        settings, wd = merge_close([(BASES[s // nt], float(ts[s % nt])) for s in sup], w[sup])
        wd = wd / wd.sum()
        best1 = B.min(axis=1).argmax()
        print(f"\n[1] Design maximizing the minimum Bhattacharyya distance (time grid dt={DT_DESIGN}, LP)")
        print(f"    Worst-pair distance per shot v* = {v:.5f}"
              f"   (Best single setting: {BASES[best1 // nt]} basis, t={ts[best1 % nt]:.3f}, {B.min(axis=1).max():.5f})")
        P = setting_probs(settings, p)
        n_star, s_star = required_shots(P, wd, rng)
        ns = allocate(wd, n_star)
        ok, conf = success_prob(P, ns, 2 * T_MC, rng, confusion=True)
        print(f"    Estimated shot count N* = {n_star}   (worst-graph success {ok.min():.4f} ± "
              f"{math.sqrt(ok.min() * (1 - ok.min()) / (2 * T_MC)):.4f}, mean over 64 graphs {ok.mean():.4f}, trials {2 * T_MC})")
        print("    Basis  Time    Weight    Shots")
        for (b, t), wk, nk in zip(settings, wd, ns):
            print(f"      {b}    {t:6.3f}   {wk:6.3f}   {nk:5d}")
        print(f"    Graph with the lowest success rate: {gname(GRAPHS[ok.argmin()])}")
        # Union bound for maximum likelihood, without Monte Carlo sampling
        Bd = bhattacharyya(P)
        n_ub = n_star
        while True:
            e = np.exp(-(allocate(wd, n_ub) @ Bd))
            if (np.bincount(GI, e, 64) + np.bincount(GJ, e, 64)).max() <= EPS:
                break
            n_ub += 1
        set1 = [(BASES[best1 // nt], float(ts[best1 % nt]))]
        n_single, s_single = required_shots(setting_probs(set1, p), [1.0], rng)
        print(f"    Single setting, all shots in {set1[0][0]} at t={set1[0][1]:.3f}, N = {n_single}"
              f" (worst graph {s_single:.4f})")
        res.update(N_single_setting=n_single, single_setting=set1[0])
        print(f"    Reference shot count from the union bound sum_G' exp(-sum n_s B_s) <= 5%, N = {n_ub}")
        res.update(design=[(b, t, int(n)) for (b, t), n in zip(settings, ns)], N_star=n_star,
                   worst_success=float(ok.min()), N_union_bound=n_ub, v_star=float(v))

        # 2. Lower bound
        lb, fmax, nact = lower_bound(p, q, ts)
        print(f"\n[2] Lower bound estimate (any fixed allocation and decoder): N >= {D_HALF:.4f} / {fmax:.5f} = {lb:.2f}"
              f"  →  N >= {math.ceil(lb - 1e-9)}")
        print(f"    (Dual weights on {nact} pairs. Rechecked the maximum on a fine grid with dt={DT_CERT})")
        print(f"    Ratio of N* to the rounded lower bound = {n_star / math.ceil(lb - 1e-9):.2f}")
        res.update(lower_bound=lb, lower_bound_int=math.ceil(lb - 1e-9))

        # 3. Hard pairs
        d_pair = (ns @ Bd) / n_star                               # Per-shot distance after integer allocation
        sym = conf[GI, GJ] + conf[GJ, GI]
        order = np.lexsort((d_pair, -sym))
        print(f"\n[3] Hard pairs (N*={n_star}, 64-way maximum likelihood. Confusion = P(G→G') + P(G'→G))")
        orbits = {}
        for k, (ga, gb) in enumerate(GP):
            orbits.setdefault(orbit_key(ga, gb), []).append(k)
        stat = sorted(((sym[ks].mean(), d_pair[ks].mean(), ks) for ks in orbits.values()), key=lambda x: -x[0])
        print(f"    Pairs related by site permutations have equal true confusion. Averaged over {len(orbits)} orbits.")
        print("    Rank  Confusion (mean ± σ)   D/shot   Orbit size   Representative pair")
        hard = []
        for r, (c, d, ks) in enumerate(stat[:6], 1):
            k = ks[int(np.argmax(sym[ks]))]
            ga, gb = GRAPHS[GI[k]], GRAPHS[GJ[k]]
            diff = ",".join(f"{x}{y}" for x, y in sorted(set(ga) ^ set(gb)))
            print(f"    {r:>3d}   {c:.5f} ± {math.sqrt(c / (2 * T_MC * len(ks))):.5f}   {d:.5f}   {len(ks):>6d}      "
                  f"{gname(ga)} vs {gname(gb)}  (different edges: {diff})")
            hard.append(dict(a=ga, b=gb, confusion=float(c), D=float(d), orbit_size=len(ks),
                             orbit=[(GRAPHS[GI[x]], GRAPHS[GJ[x]]) for x in ks]))
        print("    All pairs in the top-ranked orbit:")
        for x in stat[0][2]:
            print(f"        {gname(GRAPHS[GI[x]])} vs {gname(GRAPHS[GJ[x]])}")
        n_edge_diff = np.array([len(set(GRAPHS[a]) ^ set(GRAPHS[b])) for a, b in GP])
        print(f"    D for the 192 pairs differing by one edge, minimum {d_pair[n_edge_diff == 1].min():.5f}, median "
              f"{np.median(d_pair[n_edge_diff == 1]):.5f}, maximum {d_pair[n_edge_diff == 1].max():.5f}"
              f" / minimum for pairs differing by at least two edges {d_pair[n_edge_diff > 1].min():.5f}")
        rank_d = int((d_pair < d_pair[k_or] - 1e-12).sum()) + 1
        rank_d1 = int((d_pair[n_edge_diff == 1] < d_pair[k_or] - 1e-12).sum()) + 1
        c_or = next(c for c, _, ks in stat if k_or in ks)
        rank_c = next(r for r, (_, _, ks) in enumerate(stat, 1) if k_or in ks)
        e_or = binary_minimax_error(P[i_open], P[i_ring], ns, 200_000, rng)
        print(f"    Open chain vs ring: D = {d_pair[k_or]:.5f} (increasing rank among 2,016 pairs = {rank_d}, among 192 one-edge differences = {rank_d1}), "
              f"orbit-averaged confusion {c_or:.5f} ({len(orbits)} orbits, rank {rank_c})")
        print(f"       Binary test, N*={n_star}, minimax error = {e_or:.5f}")
        # Shot counts for the binary open-chain vs ring task
        b_or = B[:, k_or]
        s_or = b_or.argmax()
        set_or = [(BASES[s_or // nt], float(ts[s_or % nt]))]
        p_or = setting_probs(set_or, p)
        n2 = 1
        while binary_minimax_error(p_or[i_open], p_or[i_ring], [n2], 40_000, rng) > EPS:
            n2 += 1
        n2d = 1
        while binary_minimax_error(P[i_open], P[i_ring], allocate(wd, n2d), 40_000, rng) > EPS:
            n2d += 1
        print(f"       Best binary setting {set_or[0][0]} at t={set_or[0][1]:.3f} (B={b_or.max():.4f}/shot) needs {n2} shots vs "
              f"{n2d} shots with 64-way weights for 95% success on each graph")
        res.update(hardest=hard, open_ring=dict(D=float(d_pair[k_or]), rank_D=rank_d, rank_D_among_single_edge=rank_d1, confusion=float(c_or),
                                                 rank_confusion=rank_c, binary_error_at_Nstar=float(e_or),
                                                 shots_binary_best=n2, shots_binary_design=n2d))

        # 4. Compare with the t^4 coefficient method.
        print(f"\n[4] Equal budget N*={n_star} (success on worst graph / mean over 64 graphs)")
        okp = success_prob(P, ns, T_MC, rng, decoder="pair")
        print(f"    LP design + full four-bit likelihood (all orders)    : {ok.min():.4f} / {ok.mean():.4f}")
        print(f"    LP design + composite likelihood (two-bit marginals) : {okp.min():.4f} / {okp.mean():.4f}")
        rows = []
        print("    --- All shots in X at one time t_s ---")
        print("     t_s   Noiseless OK  C/(c4 t^4) range   t^4 threshold     ML, same data       N for 95% (t^4)")
        for t_s in (0.25, 0.5, 0.75, 0.9, 1.0, 1.5, 2.0, 3.0):
            PXs = setting_probs([("X", t_s)], p)
            PX0 = setting_probs([("X", t_s)], 0.0)[:, 0, :]
            valid, rmin, rmax = t4_noise_free_margin(PX0, t_s)
            a = t4_success(PXs[:, 0, :], t_s, n_star, p, 10_000, rng)
            m = success_prob(PXs, [n_star], 10_000, rng)
            need = t4_required_shots(PXs[:, 0, :], t_s, p, rng) if valid else None
            print(f"    {t_s:5.2f}   {'yes' if valid else 'no':^10}   {rmin:6.3f} – {rmax:6.3f}    "
                  f"{a.min():.4f} / {a.mean():.4f}    {m.min():.4f} / {m.mean():.4f}    "
                  f"{need if need else 'unattainable'}")
            rows.append(dict(t=t_s, valid=bool(valid), ratio=(rmin, rmax), t4=(float(a.min()), float(a.mean())),
                             ml=(float(m.min()), float(m.mean())), t4_required=need))
        res.update(pair_decoder=(float(okp.min()), float(okp.mean())), t4_table=rows)

        # 5. Weakest link
        print(f"\n[5] Weakest link, H_open + λ (J/2) Z0 Z3 vs λ=0 (N*={n_star}, each error <= 5%)")
        F = fisher_per_shot(p, ts, OPEN, (0, 3))
        f_design = sum(wk * F[BASES.index(b) * nt + int(round(t / DT_DESIGN))] for (b, t), wk in zip(settings, wd))
        s_f = F.argmax()
        set_f = [(BASES[s_f // nt], float(ts[s_f % nt]))]
        zq = 2 * 1.6448536269514722                              # Gaussian approximation for 5% error on either side, sqrt(N F) λ = 2 z_0.95
        tw = ts[::2]

        def dedicated(n):
            def get(lam):
                sb = int(weak_link_bhatta(p, tw, lam).argmax())
                return [(BASES[sb // len(tw)], float(tw[sb % len(tw)]))], [n]
            return get
        lam_a = weakest_link(lambda lam: (settings, ns), p, rng)
        lam_b = weakest_link(dedicated(n_star), p, rng)
        set_b = dedicated(n_star)(lam_b)[0][0]
        print(f"    (a) Keep the 64-way design  : λ_min = {lam_a:.3f}   [F = {f_design:.3f}/shot, "
              f"Gaussian estimate {zq / math.sqrt(n_star * f_design):.3f}]")
        print(f"    (b) Best setting for this λ : λ_min = {lam_b:.3f}   [{set_b[0]} at t={set_b[1]:.3f}]")

        def floor(n):                       # Impossible for any fixed allocation if N * max_s B_s(λ) < D_HALF
            lo, hi = 1e-4, 1.0
            for _ in range(40):
                mid = math.sqrt(lo * hi)
                lo, hi = (lo, mid) if n * weak_link_bhatta(p, tw, mid).max() >= D_HALF else (mid, hi)
            return hi
        print(f"        Exclusion estimate for any fixed allocation and decoder: λ < {floor(n_star):.3f}")
        print(f"    Small-λ approximation: λ_min ≈ 2 z_0.95 / sqrt(N F_max) = {zq / math.sqrt(F.max()):.2f} / sqrt(N)"
              f"   [F_max = {F.max():.3f}/shot, {set_f[0][0]} at t={set_f[0][1]:.3f}]")
        print("        N         λ_min(Monte Carlo)   Formula  Lower bound")
        scal = []
        for n_big in (1_000, 10_000, 100_000):
            lm = weakest_link(lambda lam, n_big=n_big: (set_f, [n_big]), p, rng)
            print(f"      {n_big:>7d}      {lm:.4f}            {zq / math.sqrt(n_big * F.max()):.4f}   {floor(n_big):.4f}")
            scal.append((n_big, lm, zq / math.sqrt(n_big * F.max()), floor(n_big)))
        # F_max for all 192 (graph, missing edge) combinations
        tc = ts[::4]
        fm = [(fisher_per_shot(p, tc, g, e).max(), g, e) for g in GRAPHS for e in PAIRS if e not in g]
        fmin, fmaxx = min(fm, key=lambda x: x[0]), max(fm, key=lambda x: x[0])
        print(f"    Over 192 (graph, missing edge) cases, Gaussian estimate λ_min (dedicated setting, N*): "
              f"{zq / math.sqrt(n_star * fmaxx[0]):.3f} (easiest: {gname(fmaxx[1])} plus {fmaxx[2]}) – "
              f"{zq / math.sqrt(n_star * fmin[0]):.3f} (hardest: {gname(fmin[1])} plus {fmin[2]})")
        res.update(weak_link=dict(design=lam_a, dedicated=lam_b, dedicated_setting=set_b, F_design=float(f_design),
                                  F_max=float(F.max()), undetectable_below=floor(n_star), scaling=scal,
                                  coef_over_sqrtN=zq / math.sqrt(F.max())))
        sys.stdout.flush()

    with open("finite_shot_results.json", "w") as fh:
        json.dump(out, fh, indent=1, default=lambda o: o if not isinstance(o, np.generic) else o.item())
    print("\nSaved finite_shot_results.json.")


if __name__ == "__main__":
    main()
