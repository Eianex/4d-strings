# ruff: noqa: B007, E501, E731, E741
r"""Two more order 6 geometries, complete lists with colour and weak SU(2) in one E8 (task order6).

Z6-I on G2 x G2 x SU(3), v = (1/6, 1/6, -1/3), one order 3 line A / 3 on the third plane: point n sees P + 2 n A; theta^3 leaves that plane quiet and must be invariant for the three n.
Z3 x Z6 on SU(3) x G2 x G2 without line, v1 = (1/3, 0, -1/3), v2 = (0, 1/6, -1/6), discrete torsion a in Z3.
Weights times 6, norms in 1/36, phases in 1/72.  Phases use 1/2 (V_g.V_h - v_g.v_h); for Z3 x Z6 with P1.P2 = 1 + 3 m (P1 = 3 V1, P2 = 6 V2) a better lift changes them by (m + 4 a)/12 (k1 l2 - k2 l1).
Fixed points common to g and h in a plane: 3, 4 or 1 for a generated rotation of order 3, 2 or 6.
Run: python FILE z6i | z3z6
"""

import itertools
import pickle
import sys
import time
from collections import Counter, defaultdict
from functools import cache, lru_cache
from math import gcd

import numpy as np
import wminus_flags as W
from order6_full import FAMILY, embed, hyper, netto, table
from order6_z6ii import coset
from origin8_twist import E8, E8N, SIMPLE, kac, law

R16 = np.r_[np.c_[E8[E8N == 2], np.zeros((240, 8))], np.c_[np.zeros((240, 8)), E8[E8N == 2]]]
GROUPS = {"z6i": (6, 1, np.array([[1, 1, -2], [0, 0, 0]])), "z3z6": (3, 6, np.array([[2, 0, -2], [0, 1, -1]]))}      # orders and 6 v


def sectors(geo):
    """[(k, 6 q)] of the sectors with a left-chiral boson (q in [0, 1), sum 1)."""
    n1, n2, v = GROUPS[geo]
    out = []
    for k in itertools.product(range(n1), range(n2)):
        x = np.array(k) @ v % 6
        if x.sum() == 6:
            out.append((k, tuple(int(y) for y in x)))
    return out


SECT = {g: sectors(g) for g in GROUPS}


def top(q):
    """36 p^2 of a massless state without oscillators."""
    return 72 - sum(x * (6 - x) for x in q)


@lru_cache
def osc(q):
    out = [(0, (0, 0, 0))]
    t = top(q) // 12
    for i, x in enumerate(q):
        if x:
            for e, d in ((x, -1), (6 - x, 1)):
                new = []
                for a, z in out:
                    for j in range((t - a) // e + 1):
                        y = list(z)
                        y[i] += j * d
                        new.append((a + j * e, tuple(y)))
                out = new
    return out


@cache
def copies(geo, k, f1, f2, plane):
    """Invariant combinations of fixed points for a state with phases f1, f2 (in 1/72) under the two generators, split by the half turn of the given plane: (even, odd)."""
    n1, n2, v = GROUPS[geo]
    if f1 % (72 // n1) or f2 % (72 // n2):
        return None
    x = np.array(k) @ v % 6
    tot = np.zeros(2, complex)
    for h in itertools.product(range(n1), range(n2)):
        y = np.array(h) @ v % 6
        for e in (0, 1):                                              # with and without the half turn
            c = 1
            for i in range(3):
                b = int(y[i]) + (3 * e if i == plane else 0)
                if x[i] and not (geo == "z6i" and i == 2):            # plane 3 of Z6-I is counted by n
                    o = 6 // gcd(gcd(int(x[i]), b), 6)
                    c *= {2: 4, 3: 3, 6: 1}[o]
            tot[e] += c * np.exp(2j * np.pi * (h[0] * f1 + h[1] * f2) / 72)
    tot /= n1 * n2
    r = [(tot[0] + tot[1]) / 2, (tot[0] - tot[1]) / 2]
    assert all(abs(z - round(z.real)) < 1e-9 and z.real > -1e-9 for z in r), r
    return round(r[0].real), round(r[1].real)


def chiral(geo, P, A=None, tors=0, pl=None):
    """P = (6 V1, 6 V2); A = 3 W (z6i).  Rows: weight times 6; info = (sector or 0, n, 1, 6 (q + dN), copies); c = class of the half turn of plane pl (first plane of order 6 by default), W = 2."""
    n1, n2, v = GROUPS[geo]
    P = [np.array(x, float) for x in P]
    pts = [P] if A is None else [[P[0] + 2 * n * A, P[1]] for n in range(3)]
    V, I, C = [], [], []
    f = np.array([np.rint(R16 @ x).astype(int) % 6 for y in pts for x in y])
    pl = int(geo != "z6i") if pl is None else pl
    for i in range(3):
        t = np.array([v[l, i] % 6 for _ in pts for l in range(2)])
        r = R16[(f == t[:, None]).all(0)]
        V.append(6 * r)
        I += [(0, -1, 1, *(6 * int(i == j) for j in range(3)), 1)] * len(r)
        C += [2 * int(i == pl)] * len(r)
    vv = v @ v.T                                                      # 36 v.v
    for si, (k, q0) in enumerate(SECT[geo]):
        quiet = geo == "z6i" and k[0] == 3
        for n in [None] if A is None or quiet else range(3):
            L = pts[n or 0]
            vg = k[0] * L[0] + k[1] * L[1]
            a, na = coset(vg[:8], top(q0))
            b, nb = coset(vg[8:], top(q0))
            tot = na[:, None] + nb[None]
            for e, d in osc(q0):
                i, j = np.nonzero(tot == top(q0) - 12 * e)
                if not len(i):
                    continue
                p = np.c_[a[i], b[j]]
                q = np.array(q0) + 6 * np.array(d)
                ph = []
                for M in pts if quiet else [L]:
                    g = k[0] * M[0] + k[1] * M[1]
                    ph.append([(2 * np.rint(p @ M[l]).astype(int) - 2 * int(q @ v[l]) - round(float(g @ M[l])) + int(np.array(k) @ vv[:, l]) + tors * (k[0] * l - k[1] * (1 - l))) % 72 for l in range(2)])
                ok = np.all([np.array(x) == np.array(ph[0]) for x in ph], (0, 1))
                for x in np.nonzero(ok)[0]:
                    r = copies(geo, k, int(ph[0][0][x]), int(ph[0][1][x]), pl)
                    assert r is not None, (k, ph[0][0][x], ph[0][1][x])
                    for s, m in enumerate(r):
                        if m:
                            V.append(p[x:x + 1])
                            I.append((si + 1, -1 if n is None else n, 1, *map(int, q), m))
                            C.append((int(q[pl]) + 2 * s) % 4)        # 6 (q + dN): the half turn repeated three times
    return np.concatenate(V), np.array(I), np.array(C)


def lift(v, n):
    v = np.array(v) % n * (6 // n)
    t = v.sum() // 6
    v[np.argsort(-v)[:t]] -= 6
    return v


def visible(n1, n2, maps):
    """Sextuples of columns (Z_n1, Z_n2) with zero sums up to order and the given maps."""
    cols = list(itertools.product(range(n1), range(n2)))
    C = np.array(cols)
    idx = {c: i for i, c in enumerate(cols)}
    G = [list(range(len(cols)))]
    seen = {tuple(G[0])}
    for g in G:
        for m in maps:
            x = tuple(idx[m(*cols[i])] for i in g)
            if x not in seen:
                seen.add(x)
                G.append(list(x))
    m = np.array(list(itertools.combinations_with_replacement(range(len(cols)), 6)))
    s = C[m].sum(1)
    m = m[(s[:, 0] % n1 == 0) & (s[:, 1] % n2 == 0)]
    w = len(cols) ** np.arange(6)
    keep = np.unique(np.min([np.sort(np.array(g)[m], 1) @ w for g in G], 0))
    return C[(keep[:, None] // w) % len(cols)]


def hidden():
    """Orbits of (order 6 class, order 3 vector) in one E8: [(P, A)]."""
    out = []
    Gm = W.G
    for P in kac(6):
        P = np.array(P, float)
        c = np.rint(np.linalg.solve(SIMPLE.T, P)).astype(int)
        gens = {W.refl(r).tobytes(): W.refl(r) for r in W.R if (r @ Gm @ c) % 6 == 0}
        lab = np.arange(6561)
        im = [W.lab(W.ALL @ g) for g in gens.values()]
        while True:
            new = lab
            for x in im:
                new = np.minimum(new, new[x])
            if (new == lab).all():
                break
            lab = new
        out += [(P, W.ALL[x] @ SIMPLE) for x in np.unique(lab)]
    return out


def run(geo):
    t0 = time.time()
    eps = embed()[3]
    hid = hidden()
    if geo == "z6i":
        vis = visible(6, 3, [lambda v, a: ((v + 2 * a) % 6, a), lambda v, a: (v, -a % 3)])
        vv = [(lift(c[:, 0], 6), lift(c[:, 1], 3) / 2) for c in vis]
    else:
        vis = visible(6, 3, [])
        vv = [(lift(c[:, 0], 6), lift(c[:, 1], 3) / 2) for c in vis]
    print(geo, "visible", len(vis), "hidden", len(hid), round(time.time() - t0), flush=True)
    key = lambda p, a: (round(p @ p) % 12, round(p @ a) % 3, round(a @ a) % 3)
    H = defaultdict(list)
    for i, (p, a) in enumerate(hid):
        H[key(p, a)].append(i)
    want = (6, 0, 0) if geo == "z6i" else (2, 1, 2)
    hy = [hyper(j) for j in range(6)]
    neg = {k: -x for k, x in FAMILY.items()}
    C, out, n, worst = Counter(), [], 0, 0.0
    a1, a2, b, _ = embed()
    T = np.array([np.r_[x, np.zeros(8)] for x in (a1, a2, b)])
    for i, (p, a) in enumerate(vv):
        c = vis[i]
        k = key(p, a)
        js = [j for j in range(6) if (c[j] != 0).any() and not any((c[j] == c[l]).all() for l in range(j))]
        for x in H.get(tuple((w - y) % m for w, y, m in zip(want, k, (12, 3, 3), strict=True)), []):
            P, A = np.r_[p @ eps, hid[x][0]], np.r_[a @ eps, hid[x][1]]
            m = (round(P @ A) - 1) // 3
            for t in (0,) if geo == "z6i" else range(3):
                w, I, cl = chiral(geo, (P, 0 * P), A) if geo == "z6i" else chiral(geo, (2 * A, P), None, 6 * m + 24 * t)
                n += 1
                if n % 97 == 0:
                    worst = max(worst, law(3, w / 6, I[:, 6]))
                d = np.rint(w @ T.T / 6).astype(int)
                q = int((I[:, 6] * ((d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1).astype(int))).sum())
                C[abs(q)] += 1
                if abs(q) != 3:
                    continue
                for j in js:
                    nt = netto(table(w, I, hy[j]))
                    if nt in (FAMILY, neg):
                        out.append((i, x, t, j))
        if i % 200 == 0:
            print(i, n, "exact", len(out), "law", worst, round(time.time() - t0), flush=True)
    print(geo, "models", n, "net Q", sorted(C.items()), "exact", len(out), "law", worst)
    pickle.dump((vis, hid, out), open(f"/tmp/order6/{geo}.pkl", "wb"))


if __name__ == "__main__":
    run(sys.argv[1])
