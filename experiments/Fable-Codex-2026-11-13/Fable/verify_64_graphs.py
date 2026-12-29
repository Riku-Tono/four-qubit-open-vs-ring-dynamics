#!/usr/bin/env python3
"""
Identifiability of all 64 labeled four-qubit graphs
================================================

How much of a labeled graph on four sites can we recover uniquely
from time series of local observables?

Three independent checks
  [A] Exact diagonalization in floating point. Compare time series and count classes.
  [B] Commutator expansion with integers and rational numbers. For
        <A>(t) = sum_n t^n/n! <psi0| D^n(A) |psi0>,  D(A) = i[H, A]
      compute Taylor coefficients as exact polynomials in Omega and J.
  [C] Symmetry. Enumerate permutations to certify equality of one-body observables.

[B] proves distinguishability and gives a lower bound on the number of classes.
[C] proves indistinguishability and gives an upper bound.

---------------------------------------------------------------------------
Model assumptions for this calculation
  1. H = Omega * sum_i X_i + J * sum_{(i,j) in G} Z_i Z_j
     This uses the X field and ZZ bonds of the extension, with coefficients
     twice those of the finite-shot model. Scale time accordingly.
  2. All bonds share J. There are N = 4 sites.
  3. Defaults are Omega = 1, J = 7/10 and 200 points in 0 <= t <= 3.688.
  4. Site labels are known. There is no noise or finite-sample error.
  5. [A] requires max difference < TOL (1e-9). [B] compares coefficients exactly.
---------------------------------------------------------------------------

Requires Python 3.9+ and NumPy. Run python3 verify_64_graphs.py
"""
import itertools
import math
from fractions import Fraction

import numpy as np

# Parameters
N = 4
OMEGA = Fraction(1)
J = Fraction(7, 10)
T_MAX, N_T = 3.688, 200
TOL = 1e-9
K_MAX = 12          # Maximum commutator order (safe up to 14 in int64)
SEED = 1            # Random product state

PAIRS = list(itertools.combinations(range(N), 2))            # Six possible bonds
GRAPHS = [tuple(p for k, p in enumerate(PAIRS) if m >> k & 1) for m in range(64)]
OPEN = ((0, 1), (1, 2), (2, 3))
RING = ((0, 1), (0, 3), (1, 2), (2, 3))


def gname(g):
    return "{" + ",".join(f"{a}{b}" for a, b in g) + "}" if g else "{}"


# =====================================================================
# [A] Exact diagonalization
# =====================================================================
I2 = np.eye(2, dtype=complex)
PAULI = {"X": np.array([[0, 1], [1, 0]], complex),
         "Y": np.array([[0, -1j], [1j, 0]]),
         "Z": np.diag([1, -1]).astype(complex)}


def embed(d):
    m = np.array([[1]], complex)
    for i in range(N):
        m = np.kron(m, d.get(i, I2))
    return m


ONE = {(a, i): embed({i: PAULI[a]}) for a in "XYZ" for i in range(N)}
TWO = {(a, p): embed({p[0]: PAULI[a], p[1]: PAULI[a]}) for a in "XYZ" for p in PAIRS}


def hamiltonian(graph, lam=None):
    """If lam is supplied, set just the (0,3) bond to lam*J (weak link)."""
    h = sum(float(OMEGA) * ONE[("X", i)] for i in range(N))
    for b in graph:
        c = float(J) * (lam if (lam is not None and b == (0, 3)) else 1.0)
        h = h + c * TWO[("Z", b)]
    return h


def evolve(h, ts, psi0):
    w, v = np.linalg.eigh(h)
    c = v.conj().T @ psi0
    return (v @ (np.exp(-1j * np.outer(w, ts)) * c[:, None])).T      # (n_t, 16)


def expval(o, ps):
    return np.einsum("ti,ij,tj->t", ps.conj(), o, ps).real


def features(graph, psi0, ts):
    ps = evolve(hamiltonian(graph), ts, psi0)
    e1 = {k: expval(o, ps) for k, o in ONE.items()}
    fz = np.stack([e1[("Z", i)] for i in range(N)])
    f1 = np.stack([e1[k] for k in ONE])
    f2 = np.stack([expval(TWO[(a, p)], ps) - e1[(a, p[0])] * e1[(a, p[1])] for (a, p) in TWO])
    return {"Z": fz, "1body": f1, "2body": f2}


def group(items, same):
    classes = []
    for i in items:
        for c in classes:
            if same(c[0], i):
                c.append(i)
                break
        else:
            classes.append([i])
    return classes


def basis_state(bits):
    psi = np.zeros(2 ** N, complex)
    psi[int(bits, 2)] = 1
    return psi


def random_product_state(seed):
    rng = np.random.default_rng(seed)
    psi = np.array([1], complex)
    for _ in range(N):
        psi = np.kron(psi, rng.normal(size=2) + 1j * rng.normal(size=2))
    return psi / np.linalg.norm(psi)


def part_A():
    print("=" * 76)
    print("[A] Exact diagonalization of all 64 graphs, numerical time-series classes")
    print("=" * 76)
    ts = np.linspace(0, T_MAX, N_T)
    states = [("|0000>", basis_state("0000")), ("|1000>", basis_state("1000")),
              ("|1100>", basis_state("1100")), (f"random product(seed={SEED})", random_product_state(SEED))]
    print(f"{'Initial state':<28}{'<Z_i> only':>12}{'1-body XYZ':>12}{'2-body conn.':>12}   (classes out of 64)")
    result = {}
    for name, psi in states:
        F = [features(g, psi, ts) for g in GRAPHS]
        row = []
        for key in ("Z", "1body", "2body"):
            cl = group(range(64), lambda i, j: np.abs(F[i][key] - F[j][key]).max() < TOL)
            dmin = min(np.abs(F[i][key] - F[j][key]).max()
                       for c1, c2 in itertools.combinations(cl, 2) for i in c1[:1] for j in c2[:1])
            row.append((len(cl), dmin))
            result[(name, key)] = cl
        print(f"{name:<28}" + "".join(f"{n:>12d}" for n, _ in row)
              + "   Minimum interclass distances: " + ", ".join(f"{d:.3f}" for _, d in row))
    cl = result[("|0000>", "1body")]
    print("\nGraph classes of size >= 2 with identical one-body XYZ traces for |0000>:")
    for c in cl:
        if len(c) > 1:
            print("   " + "  ==  ".join(gname(GRAPHS[i]) for i in c))
    F = [features(g, basis_state("0000"), ts) for g in (OPEN, RING)]
    print(f"\nOpen chain vs ring (|0000>): max|d<Z_i>| = {np.abs(F[0]['Z'] - F[1]['Z']).max():.4f}, "
          f"max|d connected correlation| = {np.abs(F[0]['2body'] - F[1]['2body']).max():.4f}")
    return {frozenset(c) for c in cl}


# =====================================================================
# [B] Exact commutator expansion
# Represent D_P(Q) = i[P, Q] by an integer matrix in the Pauli-string basis
# (4^N = 256 dimensions). Hermitian operators have real coefficients.
# =====================================================================
# Single-qubit product P*Q = i^k R   (0=I, 1=X, 2=Y, 3=Z)
_MUL = {(0, 0): (0, 0), (0, 1): (0, 1), (0, 2): (0, 2), (0, 3): (0, 3),
        (1, 0): (0, 1), (2, 0): (0, 2), (3, 0): (0, 3),
        (1, 1): (0, 0), (2, 2): (0, 0), (3, 3): (0, 0),
        (1, 2): (1, 3), (2, 3): (1, 1), (3, 1): (1, 2),
        (2, 1): (3, 3), (3, 2): (3, 1), (1, 3): (3, 2)}
DIM = 4 ** N


def digits(idx):
    return [(idx >> (2 * q)) & 3 for q in range(N)]


def index(ds):
    return sum(d << (2 * q) for q, d in enumerate(ds))


def pidx(d):
    code = {"X": 1, "Y": 2, "Z": 3}
    return index([code[d[q]] if q in d else 0 for q in range(N)])


def string_mul(p, q):
    k, r = 0, []
    for a, b in zip(digits(p), digits(q)):
        kk, rr = _MUL[(a, b)]
        k += kk
        r.append(rr)
    return k % 4, index(r)


def superop(p):
    """Integer matrix of D_P: Q -> i[P,Q]. For anticommuting P,Q, i[P,Q] = 2 i^(k+1) R."""
    m = np.zeros((DIM, DIM), dtype=np.int64)
    for q in range(DIM):
        k, r = string_mul(p, q)
        k2, _ = string_mul(q, p)
        if k != k2:                      # Anticommuting (odd k)
            m[r, q] = 2 if (k + 1) % 4 == 0 else -2
    return m


D_X = sum(superop(pidx({i: "X"})) for i in range(N))
D_ZZ = {p: superop(pidx({p[0]: "Z", p[1]: "Z"})) for p in PAIRS}


def e0_vector(bits="0000"):
    """Pauli-string expectations in |bits>. Only I,Z strings can be nonzero."""
    v = np.zeros(DIM, dtype=np.int64)
    for idx in range(DIM):
        ds = digits(idx)
        if all(d in (0, 3) for d in ds):
            v[idx] = (-1) ** sum(int(bits[q]) for q, d in enumerate(ds) if d == 3)
    return v


def taylor(ops, gens, e0, kmax):
    """
    ops: indices of Pauli strings
    gens: superoperators, one per variable in H = sum_v x_v * P_v
    Return coeff[n][op index] = {exponent tuple: Fraction} for t^n as a polynomial in x_v.
    """
    assert kmax <= 14, "Beyond the safe int64 range (|coefficient| <= 20^n)"
    nv = len(gens)
    V = {(0,) * nv: np.eye(DIM, dtype=np.int64)[:, ops]}             # (256, n_ops)
    out = []
    for n in range(kmax + 1):
        row = [dict() for _ in ops]
        for exp, mat in V.items():
            vals = e0 @ mat
            for j, val in enumerate(vals):
                if val:
                    row[j][exp] = Fraction(int(val), math.factorial(n))
        out.append(row)
        if n == kmax:
            break
        new = {}
        for exp, mat in V.items():
            for v, g in enumerate(gens):
                e2 = exp[:v] + (exp[v] + 1,) + exp[v + 1:]
                contrib = g @ mat
                new[e2] = new[e2] + contrib if e2 in new else contrib
        V = new
    return out


def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0:
            del r[k]
    return r


def pmul(a, b):
    r = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def peval(p, values):
    return sum(c * math.prod(x ** e for x, e in zip(values, exp)) for exp, c in p.items())


def pfmt(p, names):
    if not p:
        return "0"
    terms = []
    for exp, c in sorted(p.items(), reverse=True):
        mono = "·".join(f"{nm}^{e}" if e > 1 else nm for nm, e in zip(names, exp) if e)
        terms.append(f"({c})" + ("·" + mono if mono else ""))
    return " + ".join(terms)


def connected_series(c_xx, c_a, c_b, kmax):
    """Taylor coefficients of C(t) = <AB> - <A><B> by the Cauchy product."""
    out = []
    for n in range(kmax + 1):
        p = dict(c_xx[n])
        for k in range(n + 1):
            p = padd(p, pmul(c_a[k], c_b[n - k]), -1)
        out.append(p)
    return out


def graph_distance(graph, a, b):
    adj = {i: set() for i in range(N)}
    for x, y in graph:
        adj[x].add(y)
        adj[y].add(x)
    dist, frontier = {a: 0}, [a]
    while frontier:
        nxt = []
        for u in frontier:
            for w in adj[u]:
                if w not in dist:
                    dist[w] = dist[u] + 1
                    nxt.append(w)
        frontier = nxt
    return dist.get(b)                    # None means disconnected


ONE_KEYS = [(a, i) for a in "XYZ" for i in range(N)]
OPS_1 = [pidx({i: a}) for a, i in ONE_KEYS]
OPS_XX = [pidx({p[0]: "X", p[1]: "X"}) for p in PAIRS]


def part_B(classes_A):
    print("\n" + "=" * 76)
    print("[B] Exact commutator expansion through finite order K_MAX")
    print("=" * 76)
    e0 = e0_vector("0000")
    vals = (OMEGA, J)

    # Cross-check the series against diagonalization.
    t = 0.3
    ser = taylor(OPS_1 + OPS_XX, [D_X, sum(D_ZZ[b] for b in RING)], e0, K_MAX)
    ps = evolve(hamiltonian(RING), np.array([t]), basis_state("0000"))
    err = 0.0
    for j, key in enumerate(ONE_KEYS):
        s = sum(float(peval(ser[n][j], vals)) * t ** n for n in range(K_MAX + 1))
        err = max(err, abs(s - expval(ONE[key], ps)[0]))
    print(f"Ring check, t={t}, max |series (order <= {K_MAX}) - diagonalization| for 12 one-body observables = {err:.2e}")

    # B1. One-body classes
    print("\n[B1] Classify by Taylor coefficients of <X_i>,<Y_i>,<Z_i> for |0000>")
    series = []
    for g in GRAPHS:
        gens = [D_X, sum((D_ZZ[b] for b in g), np.zeros((DIM, DIM), dtype=np.int64))]
        series.append(taylor(OPS_1 + OPS_XX, gens, e0, K_MAX))

    def sig(gi, kmax, numeric, ops=range(12)):
        s = []
        for n in range(kmax + 1):
            for j in ops:
                p = series[gi][n][j]
                s.append(peval(p, vals) if numeric else tuple(sorted(p.items())))
        return tuple(s)

    print("  Order K   Classes (polynomials in Omega,J)   Classes (Omega=1, J=7/10)   <Z_i> only (evaluated)")
    for k in range(0, K_MAX + 1):
        n_sym = len({sig(i, k, False) for i in range(64)})
        n_num = len({sig(i, k, True) for i in range(64)})
        n_z = len({sig(i, k, True, range(8, 12)) for i in range(64)})
        print(f"  {k:>4d}   {n_sym:>14d}   {n_num:>30d}   {n_z:>22d}")
    sigs = {}
    for i in range(64):
        sigs.setdefault(sig(i, K_MAX, True), []).append(i)
    classes_B = {frozenset(c) for c in sigs.values()}
    print(f"  => Through order {K_MAX}, exactly distinguishable classes: {len(classes_B)} "
          f"(rigorous lower bound). Matches [A]: {classes_B == classes_A}")

    # B2. Short-time order of connected XX correlations
    print("\n[B2] Leading order of C_ij(t) = <X_i X_j> - <X_i><X_j> for |0000>")
    table = {}
    for gi, g in enumerate(GRAPHS):
        ser = series[gi]
        for pj, (a, b) in enumerate(PAIRS):
            c = connected_series([r[12 + pj] for r in ser], [r[a] for r in ser],
                                 [r[b] for r in ser], K_MAX)
            order = next((n for n in range(K_MAX + 1) if c[n]), None)
            order_num = next((n for n in range(K_MAX + 1) if peval(c[n], vals) != 0), None)
            table.setdefault(graph_distance(g, a, b), []).append((order, order_num, c, g, (a, b)))
    print("  Distance d  Count  Leading order (polynomial)   Leading order (evaluated)")
    for d in sorted(table, key=lambda x: (x is None, x)):
        rows = table[d]
        print(f"  {str(d) if d is not None else 'disjoint':>10}   {len(rows):>4d}   "
              f"{sorted({r[0] for r in rows}, key=str)!s:>18}   {sorted({r[1] for r in rows}, key=str)!s:>16}")
    print(f"  None means all coefficients through order {K_MAX} vanish exactly. Disconnected pairs have zero correlation by factorization.")
    print("  Examples of leading coefficients")
    for d in (1, 2, 3):
        seen = set()
        for order, _, c, g, pr in table[d]:
            s = pfmt(c[order], ("Ω", "J"))
            if s not in seen:
                seen.add(s)
                print(f"    d={d}: t^{order} × [{s}]   Example G={gname(g)}, pair {pr}")

    # B3. Open chain, ring and weak link (symbolic lambda)
    print("\n[B3] Pair (0,3): H(λ) = Ω ΣX + J(Z0Z1+Z1Z2+Z2Z3) + λJ Z0Z3   (λ=0 open, λ=1 ring)")
    gens = [D_X, sum(D_ZZ[b] for b in OPEN), D_ZZ[(0, 3)]]          # Variables Ω, J, μ=λJ
    x0, x3, xx = pidx({0: "X"}), pidx({3: "X"}), pidx({0: "X", 3: "X"})
    ser = taylor([x0, x3, xx], gens, e0, K_MAX)
    c = connected_series([r[2] for r in ser], [r[0] for r in ser], [r[1] for r in ser], K_MAX)
    for n in range(K_MAX + 1):
        if c[n]:
            lam0 = {k: v for k, v in c[n].items() if k[2] == 0}
            print(f"  t^{n:<2d}: coefficient at λ=0 = {pfmt(lam0, ('Ω', 'J', 'μ'))}"
                  f" | terms {len(c[n])}" + (f" | full polynomial = {pfmt(c[n], ('Ω', 'J', 'μ'))}" if len(c[n]) <= 3 else ""))
    print("  μ = λJ. The first nonzero entry in the λ=0 column gives the leading order on the open chain.")

    # Compare with a numerical fit.
    print("\n[B4] Numerical fit by diagonalization, local slope d ln|C_03| / d ln t")
    for name, g, lam in (("ring", RING, 1), ("open", OPEN, 0)):
        n0 = next(n for n in range(K_MAX + 1) if peval(c[n], (OMEGA, J, J * lam)) != 0)
        lead = float(peval(c[n0], (OMEGA, J, J * lam)))
        ts = np.array([0.05, 0.1, 0.2, 0.4])
        ps = evolve(hamiltonian(g), ts, basis_state("0000"))
        cn = expval(TWO[("X", (0, 3))], ps) - expval(ONE[("X", 0)], ps) * expval(ONE[("X", 3)], ps)
        slopes = np.diff(np.log(np.abs(cn))) / np.diff(np.log(ts))
        print(f"  {name}: exact leading order t^{n0}, coefficient {lead:+.6e}")
        print(f"        t = {ts.tolist()}")
        print(f"        C_03 (numerical)      = {np.array2string(cn, precision=4)}")
        print(f"        Slopes by interval    = {np.array2string(slopes, precision=3)}")
        print(f"        C_03 / (coeff·t^{n0}) = {np.array2string(cn / (lead * ts ** n0), precision=4)}")


# =====================================================================
# [C] Sufficient symmetry condition for identical one-body expectations
#   |0000> and ΣX are invariant under every permutation π, so
#       <A_{π(i)}>_{π(G)}(t) = <A_i>_G(t).
#   If π(i) and i are in the same orbit of Aut(G), <A_{π(i)}>_G = <A_i>_G.
#   Thus π(G)=G' and π(i) in Orb_G(i) for every i imply identical one-body traces.
# =====================================================================
def part_C(classes_A):
    print("\n" + "=" * 76)
    print("[C] Sufficient symmetry condition over all 24 permutations (exact for |0000>)")
    print("=" * 76)
    perms = list(itertools.permutations(range(N)))

    def act(pi, g):
        return tuple(sorted(tuple(sorted((pi[a], pi[b]))) for a, b in g))

    gid = {tuple(sorted(g)): i for i, g in enumerate(GRAPHS)}
    parent = list(range(64))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, g in enumerate(GRAPHS):
        g = tuple(sorted(g))
        auts = [pi for pi in perms if act(pi, g) == g]
        orbit = [{pi[s] for pi in auts} for s in range(N)]
        for pi in perms:
            if all(pi[s] in orbit[s] for s in range(N)):
                parent[find(gid[act(pi, g)])] = find(i)
    cl = {}
    for i in range(64):
        cl.setdefault(find(i), []).append(i)
    classes_C = {frozenset(c) for c in cl.values()}
    print(f"Classes under the sufficient condition: {len(classes_C)} (rigorous upper bound)")
    print(f"Matches [A]: {classes_C == classes_A}")
    return classes_C


if __name__ == "__main__":
    print(__doc__)
    cA = part_A()
    part_B(cA)
    part_C(cA)
