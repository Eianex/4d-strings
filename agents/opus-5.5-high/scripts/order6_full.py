# ruff: noqa: E501, E741
r"""Full massless chiral spectrum of the Z6-II models of order6_z6ii.py, with the half turn of the third plane (task order6).

embed(): SU(3) x SU(2) x SU(6) inside E8; a sextuple y with sum 0 becomes the vector sum y_i eps_i.
chiral(S): S = the four 16-component integer shifts P_n (V_n = P_n / 6).  Rows: weight p (times 6), k, n (or -1), plane 1 copies, q + dN of each plane, times 1 or 3 (points of the SU(3) plane).
The other E8 enters through its own cosets; phases as in order6_z6ii.  law() of origin8_twist is the independent check.
half_turn(rows, S, A, B): class c in Z4 of every state, W has c = 2; arXiv:1308.3435 eq. (31) and (35c), rederived as a turn about the fixed point.
"""

import itertools
from functools import lru_cache

import numpy as np
from order6_z6ii import NS, M, coset
from origin8_twist import E8, E8N

V6 = np.array([1, 2, -3])                                            # 6 v
LEVEL = {1: 50, 2: 56, 3: 54, 4: 56}
QSH = {1: (1, 2, 3), 2: (2, 4, 0), 3: (3, 0, 3), 4: (4, 2, 0)}       # 6 q of the left-chiral boson
MODES = {1: [(1, 0, -1), (5, 0, 1), (2, 1, -1), (4, 1, 1), (3, 2, -1), (3, 2, 1)], 2: [(2, 0, -1), (4, 0, 1), (4, 1, -1), (2, 1, 1)], 3: [(3, 0, -1), (3, 0, 1), (3, 2, -1), (3, 2, 1)], 4: [(4, 0, -1), (2, 0, 1), (2, 1, -1), (4, 1, 1)]}
# (energy in 1/6, plane, change of dN = N* - N)


def oscillators(k):
    top = LEVEL[k] // 12
    out = [(0, (0, 0, 0))]
    for e, i, s in MODES[k]:
        new = []
        for a, d in out:
            for j in range((top - a) // e + 1):
                x = list(d)
                x[i] += j * s
                new.append((a + j * e, tuple(x)))
        out = new
    return out


OSC = {k: oscillators(k) for k in LEVEL}


@lru_cache
def embed():
    R = E8[E8N == 2]
    a1 = R[0]
    a2 = R[np.rint(R @ a1) == -1][0]
    b = R[(np.rint(R @ a1) == 0) & (np.rint(R @ a2) == 0)][0]
    w3 = (2 * a1 + a2) / 3 + b / 2                                    # highest weight of (3, 2)
    hw = R[(np.rint(R @ a1) == 1) & (np.rint(R @ a2) == 0) & (np.rint(R @ b) == 1)]
    eps = hw - w3
    assert len(eps) == 6 and np.allclose(eps @ eps.T, np.eye(6) - 1 / 6)
    return a1, a2, b, eps


def model(c, h):
    """Four shifts, A and B (16 components) of a visible sextuple of columns and a hidden (P, A, B)."""
    from order6_z6ii import lift
    eps = embed()[3]
    P, A, B = (np.r_[lift(c[:, i], m) / f @ eps, x] for i, m, f, x in ((0, 6, 1, h[0]), (1, 2, 3, h[1]), (2, 2, 3, h[2])))
    return [P + 3 * (x * A + y * B) for x, y in NS], A, B


def pairs(p1, p2, top):
    a, na = coset(p1, top)
    b, nb = coset(p2, top)
    return a, na, b, nb


def chiral(S):
    N = [int(round(s @ s)) for s in S]
    assert all((x - 14) % 12 == 0 for x in N), "level matching"
    W, I = [], []
    R = np.r_[np.c_[E8[E8N == 2], np.zeros((240, 8))], np.c_[np.zeros((240, 8)), E8[E8N == 2]]]
    f = np.array([np.rint(R @ s).astype(int) % 6 for s in S])
    for i in range(3):
        r = R[(f == V6[i] % 6).all(0)]
        W.append(6 * r)
        I += [(0, -1, 1, *(6 * int(i == j) for j in range(3)), 1)] * len(r)
    for k in (1, 2, 3, 4):
        for n in range(4) if k % 2 else (-1,):
            s = S[max(n, 0)]
            a, na, b, nb = pairs(k * s[:8], k * s[8:], LEVEL[k])
            tot = na[:, None] + nb[None]
            for e, d in OSC[k]:
                i, j = np.nonzero(tot == LEVEL[k] - 12 * e)
                if not len(i):
                    continue
                p = np.c_[a[i], b[j]]
                q = np.array(QSH[k]) + 6 * np.array(d)
                base = -2 * int(q @ V6)
                ph = [(np.rint(2 * p @ S[m]).astype(int) + base - k * (N[m] - 14)) % 72 for m in (range(4) if n < 0 else (n,))]
                ok = np.all([x == ph[0] for x in ph], 0)
                c = np.where(ok, np.array(M[k])[ph[0]], 0) // (1 if k == 3 else 3)
                if k == 1:
                    assert (ph[0] == 0).all(), "T1 is invariant by itself"
                p, c = p[c > 0], c[c > 0]
                W.append(p)
                I += [(k, n, int(x), *map(int, q), 1 if k == 3 else 3) for x in c]
    return np.concatenate(W), np.array(I)


def simple(roots):
    """Simple roots of a root system given as rows."""
    h = np.random.default_rng(3).normal(size=roots.shape[1])
    pos = roots[roots @ h > 0]
    s = {tuple(np.rint(2 * x).astype(int)) for x in pos}
    sums = {tuple(np.rint(2 * (x + y)).astype(int)) for x, y in itertools.combinations(pos, 2)}
    return np.array([np.array(x) / 2 for x in s - sums])


def gauge_roots(S):
    R = np.r_[np.c_[E8[E8N == 2], np.zeros((240, 8))], np.c_[np.zeros((240, 8)), E8[E8N == 2]]]
    return R[np.all([np.rint(R @ s).astype(int) % 6 == 0 for s in S], 0)]


def components(s):
    left, out = list(range(len(s))), []
    while left:
        comp, left = [left[0]], left[1:]
        for i in comp:
            for j in list(left):
                if abs(s[i] @ s[j]) > 0.5:
                    comp.append(j)
                    left.remove(j)
        out.append(comp)
    return out


def group(S):
    r = gauge_roots(S)
    if not len(r):
        return "U(1)^16"
    s = simple(r)
    names = []
    for c in components(s):
        t = s[c]
        n = len(c)
        d = sum(1 for x in r if np.linalg.matrix_rank(np.r_[t, [x]]) == n)
        names.append({n * (n + 1): f"A{n}", 2 * n * (n - 1): f"D{n}"}.get(d) if n != 3 else "A3" if d == 12 else "?")
        if names[-1] is None:
            names[-1] = {72: "E6", 126: "E7", 240: "E8"}[d]
    return "+".join(sorted(names)) + f"+U1^{16 - len(s)}"


def table(w, info, Yv):
    """Net and total numbers of (colour, weak, 6 Y) highest weights."""
    a1, a2, b, _ = embed()
    z = np.zeros(8)
    d = np.rint(w @ np.array([np.r_[x, z] for x in (a1, a2, b)]).T / 6).astype(int)
    y = np.rint(w @ np.r_[Yv, z]).astype(int)                         # 6 Y
    out = {}
    for (i, j, l), q, m, t in zip(d.tolist(), y.tolist(), info[:, 2].tolist(), info[:, 6].tolist(), strict=True):
        if min(i, j, l) >= 0:
            out[i, j, l, q] = out.get((i, j, l, q), 0) + m * t
    return out


def netto(t):
    """Net numbers, one entry for every conjugate pair."""
    out = {}
    for (i, j, l, q), m in t.items():
        c = (j, i, l, -q)
        key, s = ((i, j, l, q), 1) if (i, j, l, q) >= c else (c, -1)
        if (i, j, l, q) != c:
            out[key] = out.get(key, 0) + s * m
    return {k: v for k, v in out.items() if v}


FAMILY = {(1, 0, 1, 1): 3, (1, 0, 0, 4): -3, (1, 0, 0, -2): -3, (0, 0, 1, 3): -3, (0, 0, 0, 6): 3}


def hyper(j):
    """SU(5) hypercharge that singles out column j."""
    w = np.full(6, 1 / 6)
    w[j] = -5 / 6
    return w @ embed()[3]


# ---- the half turn of the third plane ------------------------------------------------------------
def consistent(A, B):
    """Level conditions of the lines (hep-th/0702176, eq. 7 and footnote 6): W.W whole, W.W' half whole.  The four local level conditions do not contain it."""
    return round(A @ A) % 4 == 0 and round(B @ B) % 4 == 0 and round(A @ B) % 2 == 0


def strong(S0, A, B):
    """Lifts with V.W, W.W, W.W' whole (same model): P, A, B."""
    P, A, B = (np.array(x, float) for x in (S0, A, B))
    assert consistent(A, B)
    R = [np.r_[r, np.zeros(8)] for r in E8[E8N == 2]] + [np.r_[np.zeros(8), r] for r in E8[E8N == 2]]
    R = [np.zeros(16), *R, *(a + b for a, b in itertools.combinations(R[::7], 2))]
    A = next(A + 2 * r for r in R if round(P @ (A + 2 * r)) % 6 == 0)
    B = next(B + 2 * r for r in R if round(P @ (B + 2 * r)) % 6 == 0 and round(A @ (B + 2 * r)) % 4 == 0)
    P = next(P + 6 * r for r in R if round((P + 6 * r) @ A) % 12 == 0 and round((P + 6 * r) @ B) % 12 == 0)
    assert round(A @ A) % 4 == round(B @ B) % 4 == 0
    return P, A, B


def half_turn(w, info, P, A, B):
    """Class in Z4 (W has 2) of every row of chiral()."""
    c = 2 * info[:, 5] // 6 if (2 * info[:, 5] % 6 == 0).all() else None
    assert c is not None
    c = c.copy()
    for i in np.nonzero(info[:, 1] > 0)[0]:
        k, n = info[i, :2]
        x, y = NS[n]
        W = x * A + y * B                                             # 2 W_n
        # phase p.W_n - V_g.W_n / 2, V_g = k P/6 + W_n  (p = w/6); in quarters
        f = (w[i] @ W / 12 - (k * P / 6 + W / 2) @ W / 4) * 4
        assert abs(f - round(f)) < 1e-6 and round(f) % 2 == 0, f
        c[i] += round(f)
    return c % 4


def r_anomaly(w, info, c, S):
    """Instanton phase of the half turn (in Z4) for each simple gauge factor, level 1; equal numbers = one axion is enough."""
    s = simple(gauge_roots(S))
    m = info[:, 2] * info[:, 6]
    out = []
    for comp in components(s):
        r = [x for x in gauge_roots(S) if np.linalg.matrix_rank(np.r_[s[comp], [x]]) == len(comp)]
        a = r[0]
        d = np.rint(w @ a / 6).astype(int)
        idx = int((m * d**2 * (c - 1)).sum())                          # sum over weights of (p.a)^2 = 2 T (long root)
        h = len(r) // len(comp)
        assert idx % 2 == 0
        out.append((len(comp), (idx // 2 + 2 * h) % 4))                # sum of (2 T) (c - 1), gaugino: 2 h
    return out


def flat(w, info, S, Yv):
    """D = 0 on the charges with every Standard Model singlet: (support, anomalous direction met, unbroken roots, rank of unbroken charges).  Linear program with maximal support."""
    from scipy.optimize import linprog
    a1, a2, b, _ = embed()
    T = np.array([np.r_[x, np.zeros(8)][:16] for x in (a1, a2, b, Yv)])
    s = np.nonzero((np.abs(w @ T.T) < 1e-6).all(1))[0]
    p, idx = np.unique(np.rint(2 * w[s]).astype(int), axis=0, return_inverse=True)
    t = (w * (info[:, 2] * info[:, 6])[:, None]).sum(0)
    anom = np.abs(t).max() > 1e-6
    n = len(p)
    if not n:
        return s, not anom, gauge_roots(S), 16
    M_ = np.c_[p.T / 2, t] if anom else p.T / 2
    k = M_.shape[1]
    r = linprog(np.r_[np.zeros(k), -np.ones(k)], A_eq=np.c_[M_, 0 * M_], b_eq=np.zeros(16), A_ub=np.c_[-np.eye(k), np.eye(k)], b_ub=np.zeros(k), bounds=[(0, 1000)] * k + [(0, 1)] * k, method="highs")
    on = r.x[k:] > 0.5
    sup = on[:n]
    R = gauge_roots(S)
    P = p[sup] / 2
    un = R[(np.abs(R @ P.T) < 1e-6).all(1)] if sup.any() else R
    return s[sup[idx.ravel()]], (not anom) or bool(on[-1]), un, 16 - (np.linalg.matrix_rank(P) if sup.any() else 0)
