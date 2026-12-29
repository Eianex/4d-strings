# ruff: noqa: E501, E741
r"""CORE-45: colour and weak force as common parts of several factors of a string of the law  (report core-diag.md, R11580 to R11599)

n factors SU(2) and m factors SU(3), all at level one, broken by charged scalars to their common parts: k_2 = n, k_3 = m.
Whole charges for every state: u = Y + (sum of colour weights) + (sum of weak roots)/2 in the lattice, |u|^2 = 2 N, so k_Y = 4 N - 4 m / 3 - n.

  forces   the levels allowed by whole charges against the measured forces: only known matter, then with extra pairs
  scan     (writes /tmp/core-diag/keep.pkl) M50's stored daughters with three families (25 of one line, 112 of two): sets of factors, neutral scalars that join them, hypercharges, net families
  wide m50 | daughters   the same with every SU(3) and SU(2) made of unbroken roots (inside SU(6), SU(4)... too), m up to 4 and n up to 5 (writes /tmp/core-diag/wide_*.pkl)
  fit      (writes data/core_diag.json, the readings with (m, n) = (2, 2) and M50) which of those readings reach the measured forces with the pairs they really have  (needs scan and both wide)
  balance  for all of them: can the joining fields be on with D = 0?
  best     KIND IDX m n N READING: neutral fields, forces left, masses, Higgs doublets.  one 171 2 2 2 0 | M50 0 1 4 2 0
  tie      same arguments: least D^2 with the joining fields on
  flat     same arguments a number of seeds and the sectors used (02 or 0): solve D = 0 and dW = 0 with the joining fields on
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_diag.py forces | scan | wide m50 | wide daughters | fit | balance | best ... | tie ... | flat ...
"""
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter
from math import log, pi

import numpy as np

TOL = 1e-6
DATA = os.environ.get("DATA4D", "agents/opus-5.5-high/data")
MZ, GEV = 91.19, 5.27e17
A0 = np.array([127.95 * (1 - .2312), 127.95 * .2312, 1 / .118])                # inverse couplings (Y, 2, 3) at MZ, Y with Q = 1/6
B0 = np.array([41 / 6, -19 / 6, -7.])                                          # one Higgs doublet, three families
PAIR = {"Q": (2 / 9, 2., 4 / 3), "u": (16 / 9, 0, 2 / 3), "d": (4 / 9, 0, 2 / 3), "L": (2 / 3, 2 / 3, 0), "e": (4 / 3, 0, 0)}


def level(N, m, n):
    return 4 * N - 4 * m / 3 - n


def forces():
    from scipy.optimize import linprog
    print("known matter only: scale, inverse couplings (Y, 2, 3), k_Y/k_2 and k_3/k_2 that would fit")
    for M in (1e16, 1e17, 4e17, 1e18):
        a = A0 - B0 * log(M / MZ) / 2 / pi
        print(f"  {M:.0e}", np.round(a, 1), round(a[0] / a[1], 2), round(a[2] / a[1], 2))
    print("levels from whole charges: k_Y = 4N - 4m/3 - n;  least number of extra fermion pairs, all at 1 TeV, that fit the three forces (one loop); M_s = 5.27e17 g GeV")
    rows = []
    for m, n, N in itertools.product((1, 2, 3, 4), range(1, 9), (1, 2, 3, 4)):
        k = np.array([level(N, m, n), n, m])
        if k[0] < 1 - TOL or k[0] / n > 6:
            continue
        best = None
        for g in np.arange(.3, 3.5, .02):                                      # string coupling: 1/alpha_i = k_i 4 pi / g^2
            M = GEV * g
            a = A0 - B0 * log(M / MZ) / 2 / pi
            L = log(M / 1e3) / 2 / pi
            r = linprog(np.ones(5), A_eq=np.array(list(PAIR.values())).T * L, b_eq=a - k * 4 * pi / g**2, bounds=(0, None))
            if r.status == 0 and (best is None or r.fun < best[0]):
                best = (r.fun, g, M, dict(zip(PAIR, np.round(r.x, 1), strict=True)))
        rows.append((best[0] if best else 99, m, n, N, k, best))
    for b, m, n, N, k, x in sorted(rows, key=lambda r: r[0]):
        print(f"  k = ({k[0]:.3f}, {n}, {m})  N = {N}  k_Y/k_2 = {k[0] / n:.2f}  k_3/k_2 = {m / n:.2f} ", f"pairs {b:.1f}  g = {x[1]:.2f}  { {a: float(c) for a, c in x[3].items() if c} }" if x else "no fit")


# ------------------------------------------------------------------------------------------------ strings
WEYL = [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]
SM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}


def CJ(a):
    return a[1], a[0], a[2], -a[3] + 0


def reps(P, mult, col, weak, y):
    """copies by (colour, weak, 6Y) of the COMMON colour and weak force, from the weights alone"""
    q = np.c_[P @ sum(c[0] for c in col), P @ sum(c[1] for c in col), P @ sum(weak), 6 * (P @ y)]
    r = np.round(q).astype(int)
    assert np.abs(q - r).max() < 1e-4, "charges not whole"
    w = Counter()
    for a, k in zip(map(tuple, r.tolist()), mult, strict=True):
        w[a] += int(k)
    out = {}
    for a in list(w):
        if min(a[:3]) < 0:
            continue
        x = sum(e * f * w.get((a[0] + s[0], a[1] + s[1], a[2] + d, a[3]), 0) for s, e in WEYL for d, f in ((0, 1), (2, -1)))
        assert x >= 0
        if x:
            out[a] = x
    return out


def net(tab):
    return {a: tab[a] - tab.get(CJ(a), 0) for a in tab if tab[a] > tab.get(CJ(a), 0)}


def families(tab):
    n = net(tab)
    for s in (1, -1):
        if set(n) == {a if s == 1 else CJ(a) for a in SM} and len(set(n.values())) == 1:
            return next(iter(n.values())), s
    return 0, 0


def pool(N):
    """vectors of norm 2N of E8 x E8 with whole product with V"""
    import core_m50 as M
    n = np.round((M.L8.X**2).sum(1)).astype(int)
    by = {k: M.L8.X[n == k] for k in range(0, 2 * N + 1, 2)}
    frac = {k: [np.round(6 * (by[k] @ x)).astype(int) % 6 for x in M.V] for k in by}
    out = []
    for k in by:
        a, b = frac[k][0], frac[2 * N - k][1]
        for f in range(6):
            i, j = np.nonzero(a == f)[0], np.nonzero(b == (-f) % 6)[0]
            out.append(np.c_[np.repeat(by[k][i], len(j), 0), np.tile(by[2 * N - k][j], (len(i), 1))])
    return np.concatenate(out)


def strings():
    D = json.load(open(f"{DATA}/core_m50.json"))
    for f, name in (("one line", "one"), ("two lines", "two")):
        for i, r in enumerate(D[f]):
            if r["floor"] > -TOL:
                yield name, i, r, [np.array(a) / 3 for a in ([r["A"]] if name == "one" else r["A"])]


def links(P, col, weak):
    """neutral weights that join two factors: {(i, j): weights} among the weak ones and among the colours"""
    qw = np.round(P @ np.array(weak).T).astype(int)
    qc = np.round(np.stack([P @ np.array(c).T for c in col], 1)).astype(int)                 # state, factor, label
    W, C = {}, {}
    no_c = (qc == 0).all((1, 2))
    for i, j in itertools.combinations(range(len(weak)), 2):
        rest = [k for k in range(len(weak)) if k not in (i, j)]
        ok = no_c & (qw[:, i] * qw[:, j] == -1) & (qw[:, rest] == 0).all(1)
        W[i, j] = P[ok]
    if len(col) == 2:
        ok = (qw == 0).all(1) & (qc[:, 0] == -qc[:, 1]).all(1) & (qc[:, 0] != 0).any(1)
        C[0, 1] = P[ok]
    return W, C


def joined(n, edges):
    seen, new = {0}, [0]
    while new:
        i = new.pop()
        for a, b in edges:
            for x, y in ((a, b), (b, a)):
                if x == i and y not in seen:
                    seen.add(y)
                    new.append(y)
    return len(seen) == n


def places(vec, fer, sca, U, colours, sides, need_link=True):
    """all choices of factors and hypercharge: yields (m, n, |u|^2/2, families, sign, col, weak, y, table)"""
    PF, mF = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    PS = np.array([p for _, _, p, _ in sca])
    PS = np.unique(np.round(PS, 6), axis=0)
    us = np.round(U @ np.array(sides).T).astype(int)
    for col in colours:
        ok = np.ones(len(U), bool)
        for c in col:
            ok &= (np.round(U @ c[0]) == 1) & (np.round(U @ c[1]) == 0)
        for n in range(1, len(sides) + 1):
            for s in itertools.combinations(range(len(sides)), n):
                if n * len(col) == 1:
                    continue
                g = np.nonzero(ok & (np.abs(us[:, list(s)]) == 1).all(1))[0]
                if not len(g):
                    continue
                W0, C0 = links(PS, col, [sides[i] for i in s])
                if need_link and (not joined(n, [e for e in W0 if len(W0[e])]) or any(not len(x) for x in C0.values())):
                    yield len(col), n, None, "no field joins them", 0, col, s, None, None
                    continue
                seen = set()
                for i in g:
                    weak = [sides[k] * us[i, k] for k in s]
                    y = U[i] - sum((2 * c[0] + c[1]) / 3 for c in col) - sum(weak) / 2
                    key = tuple(np.round(6 * y).astype(int))
                    if key in seen:
                        continue
                    seen.add(key)
                    fine = joined(n, [e for e in W0 if len(W0[e]) and (np.abs(W0[e] @ y) < TOL).any()]) and all((np.abs(x @ y) < TOL).any() for x in C0.values())
                    N = round(U[i] @ U[i] / 2)
                    if need_link and not fine:
                        yield len(col), n, N, "the joining field has hypercharge", 0, col, s, y, None
                        continue
                    tab = reps(PF, mF, col, weak, y)
                    f, sg = families(tab)
                    yield len(col), n, N, f, sg, col, weak, y, tab


def scan():
    import core_m50 as M
    from origin22_half import factors
    P = {N: pool(N) for N in (2, 3)}
    print("vectors u whole with V:", {k: len(v) for k, v in P.items()}, flush=True)
    U0 = np.concatenate(list(P.values()))
    tot, per, keep, t0 = Counter(), Counter(), [], time.time()
    for name, idx, row, As in strings():
        vec, fer, sca = M.split(M.spectrum(As))
        assert M.anomaly(fer)[0] < 1e-6
        F = [(f, S[:, :16]) for f, S in factors(np.c_[vec, np.zeros((len(vec), 8))])]
        three, two = [S for f, S in F if f == "A2"], [S[0] for f, S in F if f == "A1"]
        cols = [[c] for c in three] + [[a, z] for a, b in itertools.combinations(three, 2) for z in (b, b[::-1])]
        ok = np.ones(len(U0), bool)
        for a in As:
            ok &= M.whole(U0 @ a.ravel())
        U = U0[ok]
        got = set()
        for m, n, N, f, sg, col, weak, y, tab in places(vec, fer, sca, U, cols, two):
            tot[name, m, n, N, f] += 1
            got.add((name, m, n, N, f))
            if f == 3:
                keep.append(dict(kind=name, idx=idx, forces=row["forces"], m=m, n=n, N=N, sign=sg, col=np.array(col), weak=np.array(weak), y=y, tab=tab))
        for g in got:
            per[g] += 1
        print(name, idx, row["forces"], "u", len(U), "three families:", dict(Counter((k["m"], k["n"], k["N"]) for k in keep if (k["kind"], k["idx"]) == (name, idx))), round(time.time() - t0), flush=True)
    print("(list, m, n, N, families or reason): readings, strings")
    for k in sorted(tot, key=str):
        print("  ", k, tot[k], per[k])
    os.makedirs("/tmp/core-diag", exist_ok=True)
    pickle.dump(keep, open("/tmp/core-diag/keep.pkl", "wb"))


# ------------------------------------------------------------------------------------------------ any SU(3) and SU(2) made of roots, larger factors included
def orbit_reps(items, perms):
    """one item (tuple of root indices; the weak ones as a set) per orbit of the permutations"""
    left, out = set(items), []
    while left:
        x = min(left)
        left.discard(x)
        out.append(x)
        new = [x]
        while new:
            z = new.pop()
            for p in perms:
                w = tuple(sorted(int(p[i]) for i in z)) if not isinstance(z[0], tuple) else tuple(sorted(tuple(int(p[i]) for i in c) for c in z))
                if w in left:
                    left.discard(w)
                    new.append(w)
    return out


def wide_places(vec, fer, sca, U, ms=(1, 2, 3, 4), nmax=5, stat=None):
    """as `places`, with every SU(3) and SU(2) made of unbroken roots; neutral field = weight orthogonal to u"""
    from origin22_half import components
    R = vec
    G = np.round(R @ R.T).astype(int)
    simple = np.concatenate([c[:, :16] for c in components(np.c_[R, np.zeros((len(R), 8))])])
    U = U[(U @ simple.T > -TOL).all(1)]
    index = {tuple(np.round(2 * r).astype(int)): i for i, r in enumerate(R)}
    refl = np.array([[index[tuple(np.round(2 * (x - G[i, j] * r)).astype(int))] for i, x in enumerate(R)] for j, r in enumerate(R)])
    PF, mF = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    PS = np.unique(np.round([p for _, _, p, _ in sca], 6), axis=0)
    QS = np.round(PS @ R.T).astype(int)
    for u in U:
        q = np.round(R @ u).astype(int)
        r1, r0 = np.nonzero(q == 1)[0], np.nonzero(q == 0)[0]
        if len(r1) < 2:
            continue
        S = QS[np.abs(PS @ u) < TOL]
        S = np.unique(S, axis=0)
        N = round(u @ u / 2)
        cs = [(int(i), int(j)) for i in r1 for j in r0 if G[i, j] == -1]
        if not cs:
            continue
        lk = {}

        def link(a, b, S=S, lk=lk):
            if (a, b) not in lk:
                x, z = S[:, list(a)], S[:, list(b)]
                lk[a, b] = lk[b, a] = (x == -z).all(1) & (x != 0).any(1)
            return lk[a, b]
        perms0 = refl[r0]
        level_ = orbit_reps([(c,) for c in cs], perms0)
        m = 1
        while level_ and m <= max(ms):
            if m in ms:
                for col in level_:
                    ci = [k for c in col for k in c]
                    p0 = refl[[k for k in r0 if (G[k, ci] == 0).all()]] if len(r0) else []
                    colour_free = (S[:, ci] == 0).all(1)
                    ts = [int(t) for t in r1 if (G[t, ci] == 0).all()]
                    if not ts:
                        continue
                    if m > 1:                                                              # colours joined by weak singlets are tested below, with the weak set
                        E = [(i, j) for i, j in itertools.combinations(range(m), 2) if link(col[i], col[j]).any()]
                        if not joined(m, E):
                            continue
                    sets, n = orbit_reps([(t,) for t in ts], p0), 1
                    while sets and n <= nmax:
                        for w in sets:
                            wl = list(w)
                            if m == 1 and n < 3:
                                continue
                            W = [(i, j) for i, j in itertools.combinations(range(n), 2) if (colour_free & (S[:, wl[i]] * S[:, wl[j]] == -1) & (S[:, [x for x in wl if x not in (wl[i], wl[j])]] == 0).all(1)).any()]
                            wf = (S[:, wl] == 0).all(1)
                            C = [(i, j) for i, j in itertools.combinations(range(m), 2) if (link(col[i], col[j]) & wf & (S[:, [k for a, c in enumerate(col) if a not in (i, j) for k in c]] == 0).all(1)).any()]
                            if not (joined(n, W) and joined(m, C)):
                                if stat is not None:
                                    stat["not joined", m, n, N] += 1
                                continue
                            c3 = [R[list(c)] for c in col]
                            weak = [R[t] for t in wl]
                            y = u - sum((2 * c[0] + c[1]) / 3 for c in c3) - sum(weak) / 2
                            tab = reps(PF, mF, c3, weak, y)
                            f, sg = families(tab)
                            yield m, n, N, f, sg, c3, weak, y, tab
                        nxt = {tuple(sorted((*w, t))) for w in sets for t in ts if t not in w and (G[t, list(w)] == 0).all()}
                        sets, n = orbit_reps(sorted(nxt), p0) if nxt else [], n + 1
            nxt = {tuple(sorted((*c, d))) for c in level_ for d in cs if (G[np.ix_([k for x in c for k in x], list(d))] == 0).all()}
            level_, m = orbit_reps(sorted(nxt), perms0) if nxt and m < max(ms) else [], m + 1


def wide(which="m50", Ns=(2, 3)):
    import core_m50 as M
    P = {N: pool(N) for N in Ns}
    U0 = np.concatenate(list(P.values()))
    if which == "m50":
        todo = [("M50", 0, dict(forces="A5+A5+A1+A1+A1+A1"), [])]
    else:
        todo = list(strings())
    tot, per, keep, stat, t0 = Counter(), Counter(), [], Counter(), time.time()
    for name, idx, row, As in todo:
        vec, fer, sca = M.split(M.spectrum(As))
        ok = np.ones(len(U0), bool)
        for a in As:
            ok &= M.whole(U0 @ a.ravel())
        got = Counter()
        for m, n, N, f, sg, col, weak, y, tab in wide_places(vec, fer, sca, U0[ok], stat=stat):
            got[m, n, N, f] += 1
            if f in (3, 6) and (f == 3 or name == "M50"):
                keep.append(dict(kind=name, idx=idx, forces=row["forces"], fam=f, m=m, n=n, N=N, sign=sg, col=np.array(col), weak=np.array(weak), y=y, tab=tab))
        for g, k in got.items():
            tot[g] += k
            per[g] += 1
        print(name, idx, row["forces"], "families not zero:", {k: v for k, v in sorted(got.items()) if k[3]}, round(time.time() - t0), flush=True)
        pickle.dump(keep, open(f"/tmp/core-diag/wide_{which}.pkl", "wb"))
    print("(m, n, N, families): readings, strings")
    for k in sorted(tot):
        print("  ", k, tot[k], per[k])
    print("without joining field:", dict(sorted(stat.items(), key=str)))


# ------------------------------------------------------------------------------------------------ one string in full
class Fields:
    """states of one string as modules (sector, right momentum, fixed point) with the signs of the lattice operators, so that every coefficient respects the whole gauge symmetry"""

    def __init__(s, As):
        import core_m50 as M
        s.M, s.As, w = M, As, len(As)
        s.S16 = np.r_[np.c_[M.B8, 0 * M.B8], np.c_[0 * M.B8, M.B8]]
        s.inv = np.linalg.inv(s.S16)
        s.tri = np.tril(np.round(s.S16 @ s.S16.T).astype(int), -1) + np.eye(16, dtype=int)
        st = [((k, tuple(np.round(6 * r).astype(int)), None), b, r, p) for k, b, r, p, m, o in M.untwisted(As)]
        for n in itertools.product(range(3), repeat=w):
            v = M.V + sum(c * a for c, a in zip(n, As, strict=True))
            for k in (1, 2, 4, 5):
                for _, b, r, p, _m, o in M.twisted(v, k, 1):
                    if not o:                                                          # left oscillators left out: cubic terms are then a lower bound
                        for f in itertools.product(range(3), repeat=3 - w):
                            st.append(((k, tuple(np.round(6 * r).astype(int)), n + f), b, r, p))
        s.roots = np.array([p for q, b, r, p in st if b and abs(r[0] - 1) < TOL])
        s.fer, s.sca = {}, {}
        for q, b, r, p in st:
            if (not b and r[0] > 0) or (b and abs(r[0]) < TOL):
                (s.sca if b else s.fer).setdefault(q, []).append(p)
        for D in (s.fer, s.sca):
            for q in D:
                P = np.array(D[q])
                D[q] = (P[0], P, np.round((P - P[0]) @ s.inv).astype(int))              # base, weights, lattice coordinates from the base

    def eps(s, a, b):
        return 1 - 2 * ((a @ s.tri @ b.T) % 2)

    def E(s, r, mod):
        """matrix of the generator of root r on a module"""
        _, P, c = mod
        i = np.nonzero(np.abs(P @ r + 1) < TOL)[0]
        out = np.zeros((len(P), len(P)))
        if len(i):
            d = ((P[i] + r)[:, None] - P[None])
            j = (np.abs(d).max(2) < TOL).argmax(1)
            assert np.abs(P[i] + r - P[j]).max() < TOL
            out[j, i] = s.eps(np.round(r @ s.inv).astype(int)[None], c[i])[0]
        return out

    def low(s, r, mod):
        rc = np.round(r @ s.inv).astype(int)[None]
        return s.eps(rc, -rc)[0, 0] * s.E(-r, mod)

    def diag(s, col, weak, y, mod):
        """generators of the common colour, the common weak force and Y"""
        g = [sum(s.E(c[i], mod) for c in col) for i in (0, 1)] + [sum(s.low(c[i], mod) for c in col) for i in (0, 1)]
        g += [sum(s.E(t, mod) for t in weak), sum(s.low(t, mod) for t in weak), np.diag(mod[1] @ y)]
        return g

    def space(s, g, mod, h=None):
        """vectors killed by the generators g; h = (cartan vectors, values): weights kept"""
        A = np.concatenate(g)
        _, d, V = np.linalg.svd(A)
        return V[(d > 1e-8).sum():]

    def mass(s, vev, seed=1):
        """fermion mass matrix M[a, b] from the scalars vev = {module: vector}, one invariant per allowed triple"""
        rng = np.random.default_rng(seed)
        keys = list(s.fer)
        off = np.cumsum([0] + [len(s.fer[q][1]) for q in keys])
        out, lam, used = np.zeros((off[-1], off[-1])), {}, Counter()
        eq, dif = rng.normal(size=3), rng.normal(size=3)
        by = {}
        for q in vev:
            by.setdefault((q[0], q[1][1:]), []).append(q)
        for i, a in enumerate(keys):
            for j, b in enumerate(keys[:i + 1]):
                for c in by.get(((-a[0] - b[0]) % 6, tuple(-x - z for x, z in zip(a[1][1:], b[1][1:], strict=True))), []):
                    f = [x[2] for x in (a, b, c) if x[2] is not None]
                    z = 1.
                    if len(f) == 2 and f[0] != f[1]:
                        continue
                    if len(f) == 3:
                        if any(sum(t) % 3 for t in zip(*f, strict=True)):
                            continue
                        z = np.prod([eq[t] if f[0][t] == f[1][t] else dif[t] for t in range(3)])
                    Ba, Pa, ca = s.fer[a]
                    Bb, Pb, cb = s.fer[b]
                    Pc = s.sca[c][1]
                    hit = np.abs(Pa[:, None, None] + Pb[None, :, None] + Pc[None, None]).max(3) < TOL
                    if not hit.any():
                        continue
                    k = (a[0], a[1], b[0], b[1], c[0], c[1])
                    lam.setdefault(k, rng.normal())
                    dl = cb @ s.S16
                    T = s.eps(ca, cb) * np.exp(1j * pi * (dl @ Ba))[None]
                    de = np.round((s.sca[c][0] + Ba + Bb) @ s.inv).astype(int)[None]       # base of c against minus the other two
                    T = T * s.eps((ca[:, None] + cb[None]).reshape(-1, 16), de).reshape(len(ca), len(cb))
                    out = out.astype(complex)
                    out[off[i]:off[i + 1], off[j]:off[j + 1]] += lam[k] * z * T * (hit @ vev[c])
                    used[a[0], b[0], c[0]] += 1
        return out + out.T, keys, off, used


def selftest(F, seed=3):
    """the cubic term is invariant under every root: M(E v) + E^T M + M E = 0"""
    rng = np.random.default_rng(seed)
    vev = {q: rng.normal(size=len(m[1])) for q, m in F.sca.items()}
    M0, keys, off, _ = F.mass(vev)
    bad = 0.
    for r in F.roots[rng.choice(len(F.roots), 4, replace=False)]:
        M1 = F.mass({q: F.E(r, F.sca[q]) @ v for q, v in vev.items()})[0]
        big = np.zeros(M0.shape)
        for i, q in enumerate(keys):
            big[off[i]:off[i + 1], off[i]:off[i + 1]] = F.E(r, F.fer[q])
        bad = max(bad, np.abs(M1 + big.T @ M0 + M0 @ big).max())
    return bad, np.abs(M0).max()


def rank(A):
    return int(np.linalg.matrix_rank(A, tol=1e-7 * max(1, np.abs(A).max()))) if A.size else 0


def best(kind="one", idx=171, m=2, n=2, N=2, only=None):
    """`best` of the report: joining fields, what stays unbroken, masses, first-order terms with Higgs doublets"""
    idx, m, n, N = map(int, (idx, m, n, N))
    K = [k for f in ("wide_daughters", "wide_m50") for k in pickle.load(open(f"/tmp/core-diag/{f}.pkl", "rb"))]
    K = [k for k in K if (k["kind"], k["idx"], k["m"], k["n"], k["N"], k["fam"]) == (kind, idx, m, n, N, 3)]
    As = [] if kind == "M50" else next(x[3] for x in strings() if (x[0], x[1]) == (kind, idx))
    F = Fields(As)
    print(kind, idx, K[0]["forces"], "readings", len(K), "; roots", len(F.roots), "; invariance of the cubic term (error, size)", selftest(F))
    for z, k in enumerate(K):
        if only is not None and z != int(only):
            continue
        col, weak, y, sg = k["col"], k["weak"], k["y"], k["sign"]
        print(f"reading {z}: k = ({level(N, m, n):.3f}, {n}, {m}); 6Y =", np.round(6 * y).astype(int).tolist(), "; colour roots", np.round(col, 1).tolist(), "; weak roots", np.round(weak, 1).tolist())
        rng = np.random.default_rng(5)
        neutral, where = {}, Counter()
        for q, mod in F.sca.items():
            V = F.space(F.diag(col, weak, y, mod), mod)
            if len(V):
                neutral[q] = rng.normal(size=len(V)) @ V
                where[q[0]] += len(V)
        print("   neutral scalars by sector (real count, field and conjugate):", dict(where))
        # which modules join
        for nm, fam in (("weak", list(weak)), ("colour", [c[0] for c in col])):
            c = Counter()
            for q, v in neutral.items():
                P = F.sca[q][1][np.abs(v) > 1e-9]
                if (np.abs(P @ np.array(fam).T) > .5).any():
                    c[q[0]] += 1
            print(f"   modules that join the {nm} factors, by sector:", dict(c))
        for lab, vev in (("only the sector without turn or sign", {q: v for q, v in neutral.items() if q[0] == 0}), ("all neutral fields", neutral)):
            cols = [np.concatenate([F.E(r, F.sca[q]) @ v for q, v in vev.items()]) for r in F.roots]
            cols += [np.concatenate([(F.sca[q][1] @ h) * v for q, v in vev.items()]) for h in np.eye(16)]
            A = np.array(cols).T
            _, d, V = np.linalg.svd(A)
            K0 = V[(d > 1e-8).sum():]
            ch = np.abs(K0[:, :len(F.roots)]).max(0) > 1e-8
            hr = F.roots[ch]
            sm = np.concatenate([np.concatenate([c, [c[0] + c[1]]]) for c in col] + [weak])
            inside = np.array([any(np.abs(r - e * x).max() < TOL for x in sm for e in (1, -1)) for r in hr])
            print(f"   switched on: {lab}: forces left {len(K0)} (SU(3) x SU(2) x U(1) = 12), charged directions outside our colour and weak force: {int((~inside).sum())}")
            Mx, keys, off, used = F.mass(vev)
            PF = np.concatenate([F.fer[q][1] for q in keys])
            lb = np.round(np.c_[PF @ sum(c[0] for c in col), PF @ sum(c[1] for c in col), PF @ sum(weak), 6 * sg * (PF @ y)]).astype(int)
            assert np.abs(Mx[(lb[:, None] + lb[None]).any(2)]).max(initial=0) < 1e-7, "mass between charged fields"
            sel = lambda a, lb=lb: np.nonzero((lb == a).all(1))[0]  # noqa: E731
            res = {}
            # one weight of each kind of quark and lepton: electric charge states
            W = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "neutral": (0, 0, 0, 0)}
            flip = (lambda a: a) if sg == 1 else (lambda a: (a[1], a[0], a[2], a[3]))
            for nm, a in W.items():
                a = flip(a)
                i, j = sel(a), sel(tuple(-x for x in a))
                B = Mx[np.ix_(i, j)]
                res[nm] = (len(i), len(j), rank(B))
            print("      (weights with this charge, with the opposite, rank of the first-order mass):", res, "; sectors used", dict(used))
            H = {}
            for sgn, nm in ((1, "up"), (-1, "down and electron")):
                H[nm] = {}
                for q, mod in F.sca.items():
                    lq = np.round(np.c_[mod[1] @ sum(c[0] for c in col), mod[1] @ sum(c[1] for c in col), mod[1] @ sum(weak), 6 * sg * (mod[1] @ y)]).astype(int)
                    i = np.nonzero((lq == (0, 0, sgn * -1, sgn * 3)).all(1))[0]
                    if len(i):
                        g = [sum(F.E(c[t], mod) for c in col) for t in (0, 1)] + [sum(F.low(c[t], mod) for c in col) for t in (0, 1)]
                        X = np.zeros((len(mod[1]) - len(i), len(mod[1])))
                        X[np.arange(len(X)), [x for x in range(len(mod[1])) if x not in i]] = 1
                        low = 0 * F.E(weak[0], mod)
                        for t in weak:
                            low = low + (F.low(t, mod) if sgn > 0 else F.E(t, mod))
                        V = F.space(g + [X, low], mod)                                # the neutral member of a doublet
                        if len(V):
                            H[nm][q] = V
            print("      Higgs doublets by sector:", {nm: dict(sum((Counter({q[0]: len(V)}) for q, V in h.items()), Counter())) for nm, h in H.items()})
            allH = {q: sum(rng.normal(size=len(h[q])) @ h[q] for h in H.values() if q in h) for q in {q for h in H.values() for q in h}}
            for text, small in (("all Higgs doublets on", [allH]), ("one doublet at a time", [{q: V[i]} for h in H.values() for q, V in h.items() for i in range(len(V))])):
                Q = {"up": (flip((1, 0, 0, -4)), "x"), "down": (flip((1, 0, 0, 2)), "x")}
                rec = {}
                for hv in small:
                    v2 = {q: v + 0. for q, v in vev.items()}
                    for q, v in hv.items():
                        v2[q] = v2.get(q, 0) + 1e-2 * v
                    M2 = F.mass(v2)[0]
                    el = lb[:, 3] + 3 * lb[:, 2]                                         # 6 x electric charge
                    for nm, (a, _) in Q.items():
                        colr = np.array(a[:2])
                        i = np.nonzero((lb[:, :2] == colr).all(1) & (el == a[3]))[0]
                        j = np.nonzero((lb[:, :2] == -colr).all(1) & (el == -a[3]))[0]
                        sv = np.linalg.svd(M2[np.ix_(i, j)], compute_uv=False)
                        rec.setdefault(nm, Counter())[len(i), len(j), int((sv > 1e-9).sum())] += 1
                    i, j = np.nonzero((lb[:, :2] == 0).all(1) & (el == 6))[0], np.nonzero((lb[:, :2] == 0).all(1) & (el == -6))[0]
                    rec.setdefault("electron", Counter())[len(i), len(j), int((np.linalg.svd(M2[np.ix_(i, j)], compute_uv=False) > 1e-9).sum())] += 1
                print(f"      {text}: (states, opposite, rank): cases", {a: dict(b) for a, b in rec.items()})


def labels(P, col, weak, y, sg):
    return np.round(np.c_[P @ sum(c[0] for c in col), P @ sum(c[1] for c in col), P @ sum(weak), 6 * sg * (P @ y)]).astype(int)


def flat(kind="one", idx=171, m=2, n=2, N=2, reading=0, seeds=3, use="02"):
    """directions without tree energy.  Every neutral scalar found is even under the sign, so at tree level it has the potential of the SUPERSYMMETRIC third-turn string (parent), D^2 + |F|^2.
    Solve D = 0 (all forces) and dW = 0 (cubic W, random coefficients that respect the gauge symmetry and the fixed-point rules) on the neutral fields; then forces left and masses there"""
    idx, m, n, N, reading, seeds = map(int, (idx, m, n, N, reading, seeds))
    K = [k for f in ("wide_daughters", "wide_m50") for k in pickle.load(open(f"/tmp/core-diag/{f}.pkl", "rb"))]
    k = [k for k in K if (k["kind"], k["idx"], k["m"], k["n"], k["N"], k["fam"]) == (kind, idx, m, n, N, 3)][reading]
    F = Fields([] if kind == "M50" else next(x[3] for x in strings() if (x[0], x[1]) == (kind, idx)))
    col, weak, y, sg = k["col"], k["weak"], k["y"], k["sign"]
    s6 = np.array([3, 3, 3, 3])
    chi = {}
    for q, mod in F.sca.items():
        r = np.array(q[1])
        if ((r + s6)**2).sum() == (r**2).sum() and str(q[0]) in str(use):
            V = F.space(F.diag(col, weak, y, mod), mod)
            if len(V):
                chi[q] = V
    assert all(q[0] % 2 == 0 for q in chi), "a neutral field is odd under the sign"
    keys = list(chi)
    off = np.cumsum([0] + [len(chi[q]) for q in keys])
    dim = off[-1]
    print(kind, idx, "reading", reading, ": neutral complex fields", dim, "in modules by sector", dict(Counter(q[0] for q in keys)))
    gens = []
    for r in F.roots:
        blocks = [chi[q] @ F.E(r, F.sca[q]) @ chi[q].T for q in keys]
        A = np.zeros((dim, dim))
        for i, b in enumerate(blocks):
            A[off[i]:off[i + 1], off[i]:off[i + 1]] = b
        if np.abs(A).max() > 1e-9:
            gens.append(A)
    for h in np.eye(16):
        A = np.zeros((dim, dim))
        for i, q in enumerate(keys):
            A[off[i]:off[i + 1], off[i]:off[i + 1]] = chi[q] @ np.diag(F.sca[q][1] @ h) @ chi[q].T
        gens.append(A)
    gens = np.array(gens)
    full = [(q, F.sca[q]) for q in keys]
    fin = []
    for seed in range(seeds):
        rng = np.random.default_rng(100 + seed)
        eq, dif, lam = rng.normal(size=3), rng.normal(size=3), {}
        W, terms = np.zeros((dim,) * 3, complex), 0
        for i, j, l in itertools.combinations_with_replacement(range(len(keys)), 3):
            a, b, c = keys[i], keys[j], keys[l]
            if (a[0] + b[0] + c[0]) % 6 or any(x + z + w != -6 for x, z, w in zip(a[1][1:], b[1][1:], c[1][1:], strict=True)):
                continue
            f = [x[2] for x in (a, b, c) if x[2] is not None]
            if (len(f) == 2 and f[0] != f[1]) or (len(f) == 3 and any(sum(t) % 3 for t in zip(*f, strict=True))):
                continue
            z = np.prod([eq[t] if f[0][t] == f[1][t] else dif[t] for t in range(3)]) if len(f) == 3 else 1.
            (Ba, Pa, ca), (Bb, Pb, cb), (Bc, Pc, _) = full[i][1], full[j][1], full[l][1]
            hit = np.abs(Pa[:, None, None] + Pb[None, :, None] + Pc[None, None]).max(3) < TOL
            if not hit.any():
                continue
            de = np.round((Bc + Ba + Bb) @ F.inv).astype(int)[None]
            T = F.eps(ca, cb) * np.exp(1j * pi * ((cb @ F.S16) @ Ba))[None] * F.eps((ca[:, None] + cb[None]).reshape(-1, 16), de).reshape(len(ca), len(cb))
            t = np.einsum("ab,abc,ia,jb,lc->ijl", T, hit.astype(float), chi[a], chi[b], chi[c])
            if np.abs(t).max() < 1e-9:
                continue
            t = t * lam.setdefault((a[:2], b[:2], c[:2]), rng.normal()) * z
            terms += 1
            for p in set(itertools.permutations(range(3))):
                ix = [(i, j, l)[x] for x in p]
                W[off[ix[0]]:off[ix[0] + 1], off[ix[1]]:off[ix[1] + 1], off[ix[2]]:off[ix[2] + 1]] += np.transpose(t, p) / 6

        # weight of the fields that join the factors, asked to be 1 each (chosen)
        tie = []
        for a, b in list(itertools.pairwise(weak)) + list(itertools.pairwise([c[0] for c in col])):
            Z = np.zeros((dim, dim))
            for i, q in enumerate(keys):
                on = ((np.abs(F.sca[q][1] @ a) > .5) & (np.abs(F.sca[q][1] @ b) > .5)).astype(float)
                Z[off[i]:off[i + 1], off[i]:off[i + 1]] = chi[q] @ np.diag(on) @ chi[q].T
            tie.append(Z)

        tie = [Z for Z in tie if np.abs(Z).max() > 1e-9]

        def fun(x, W=W, tie=tie):
            v = x[:dim] + 1j * x[dim:]
            D = np.einsum("aij,j->ai", gens, v) @ v.conj()
            f = 3 * (W @ v) @ v
            return np.r_[D.real, D.imag, f.real, f.imag, [(v.conj() @ Z @ v).real - 1 for Z in tie]]

        def jac(x, W=W, tie=tie):
            v = x[:dim] + 1j * x[dim:]
            g, h = np.einsum("aij,j->ai", gens, v), np.einsum("aij,i->aj", gens, v.conj())
            dD = np.c_[g + h, 1j * (h - g)]
            df = 6 * (W @ v)
            df = np.c_[df, 1j * df]
            z = np.array([2 * np.r_[(Z @ v).real, (Z @ v).imag] for Z in tie])
            return np.r_[dD.real, dD.imag, df.real, df.imag, z]
        # start on every field; sparse solutions are allowed
        good = None
        for _t in range(12):
            x, mu, f = rng.normal(size=2 * dim) * .5, 1., None                       # damped Newton steps
            for _ in range(300):
                f = fun(x) if f is None else f
                J = jac(x)
                H = J.T @ J
                step = np.linalg.solve(H + mu * np.eye(len(H)), -J.T @ f)
                f2 = fun(x + step)
                if f2 @ f2 < f @ f:
                    x, f, mu = x + step, f2, max(mu / 5, 1e-13)
                else:
                    mu = mu * 4
                if f @ f < 1e-29 or mu > 1e8:
                    break
            print("      start", _t, "steps", _, "energy", f"{f @ f:.1e}", "damping", f"{mu:.0e}", flush=True)
            if f @ f < 1e-20:                                                        # the zero can be a double one: slow convergence
                good = x
                break
        if good is None:
            print(f"   seed {seed}: cubic terms {terms}; no solution found in 12 starts, last energy {f @ f:.1e}")
            continue
        v = good[:dim] + 1j * good[dim:]
        vev = {}
        for i, q in enumerate(keys):
            mod = F.sca[q]
            x = v[off[i]:off[i + 1]] @ chi[q]
            vev[q] = x
            q2 = (-q[0] % 6, tuple(-z for z in q[1]), None if q[2] is None else q[2])
            if q2 not in F.sca:
                q2 = next(z for z in F.sca if z[0] == -q[0] % 6 and z[1] == tuple(-c for c in q[1]) and (z[2] is None or np.abs(F.sca[z][1][:, None] + mod[1][None]).max(2).min() < TOL and z[2] == tuple(-c % 3 for c in q[2])))
            Bb, Pb, cb = F.sca[q2]
            hit = np.abs(mod[1][:, None] + Pb[None]).max(2) < TOL
            assert hit.sum() == len(Pb)
            de = np.round((mod[0] + Bb) @ F.inv).astype(int)[None]
            T = F.eps(mod[2], cb) * np.exp(1j * pi * ((cb @ F.S16) @ mod[0]))[None] * F.eps((mod[2][:, None] + cb[None]).reshape(-1, 16), de).reshape(len(mod[1]), len(cb))
            vev[q2] = ((x.conj() / 1.)[:, None] * hit / T).sum(0)
        A = np.array([np.concatenate([F.E(r, F.sca[q]) @ x for q, x in vev.items()]) for r in F.roots] + [np.concatenate([(F.sca[q][1] @ h) * x for q, x in vev.items()]) for h in np.eye(16)]).T
        sv = np.linalg.svd(A, compute_uv=False)
        left = int((sv < 1e-3).sum())
        print('       smallest masses of the force bosons (arbitrary units):', np.array2string(np.sort(sv)[:34], precision=2))
        join = {nm: round(min(max(float(np.abs(x[np.abs(F.sca[q][1] @ t) > .5]).max(initial=0)) for q, x in vev.items()) for t in fam), 3) for nm, fam in (("weak", weak), ("colour", [c[0] for c in col]))}
        J = jac(good)
        zero = 2 * dim - int((np.linalg.svd(J, compute_uv=False) > 1e-6).sum())
        M, ks, _, _ = F.mass(vev, seed)
        PF = np.concatenate([F.fer[q][1] for q in ks])
        lb = labels(PF, col, weak, y, sg)
        res = {}
        for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "neutral": (0, 0, 0, 0)}.items():
            a = a if sg == 1 else (a[1], a[0], a[2], a[3])
            i, j = np.nonzero((lb == a).all(1))[0], np.nonzero((lb == tuple(-x for x in a)).all(1))[0]
            res[nm] = len(i), len(j), rank(M[np.ix_(i, j)])
        print(f"   seed {seed}: cubic terms {terms}; energy {f @ f:.1e}; largest value that joins {join}; fields on (> 1e-3): {int((np.abs(v) > 1e-3).sum())} of {dim}; forces left {left}; real flat directions, gauge ones included: {zero}")
        print("       (copies, opposite, first-order masses)", res)
        fin.append((seed, vev, M))
    return F, k, fin


def fit(gmax=1.5):
    """can the vector-like pairs each reading really has (masses free between 1 TeV and the string scale) bring its levels to the measured forces?  Then the energy of the joining fields"""
    from scipy.optimize import linprog
    K = [k for f in ("keep", "wide_daughters", "wide_m50") for k in pickle.load(open(f"/tmp/core-diag/{f}.pkl", "rb")) if k.get("fam", 3) == 3]
    out, memo = {}, {}
    for k in K:
        t, sg = k["tab"], k["sign"]
        num = [t.get(CJ(a) if sg == 1 else a, 0) for a in ((0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6))]
        oct_, tri = t.get((1, 1, 0, 0), 0), t.get((0, 0, 2, 0), 0)
        key = (k["m"], k["n"], k["N"], *num, oct_, tri)
        if key not in memo:
            lev, res = np.array([level(k["N"], k["m"], k["n"]), k["n"], k["m"]]), None
            cols = np.c_[np.array(list(PAIR.values())).T, [0, 0, 2.], [0, 4 / 3, 0]]     # octets and weak triplets of one hand need no mirror
            for g in np.arange(.4, float(gmax) + .001, .02):
                M = GEV * g
                a, L = A0 - B0 * log(M / MZ) / 2 / pi, log(M / 1e3) / 2 / pi
                r = linprog(np.ones(7), A_eq=cols * L, b_eq=a - lev * 4 * pi / g**2, bounds=[(0, c) for c in key[3:]])
                if r.status == 0 and (res is None or r.fun < res[0]):
                    res = (round(r.fun, 1), round(float(g), 2), np.round(r.x, 1).tolist())
            memo[key] = res
        out.setdefault((k["m"], k["n"], k["N"]), Counter())[memo[key] is not None, (k["kind"], k["idx"])] += 1
    print("(m, n, N), levels, k_Y/k_2, k_3/k_2: strings that can fit with their own pairs / strings with three families")
    for c, v in sorted(out.items()):
        yes, no = {s for ok, s in v if ok}, {s for _, s in v}
        print("  ", c, f"({level(c[2], c[0], c[1]):.2f}, {c[1]}, {c[0]})", round(level(c[2], c[0], c[1]) / c[1], 2), round(c[0] / c[1], 2), f": {len(yes)} / {len(no)}", sorted(yes)[:6])
    json.dump([{"string": [k["kind"], k["idx"]], "forces": k["forces"], "m": k["m"], "n": k["n"], "N": k["N"], "sign": k["sign"], "colour": np.round(k["col"], 3).tolist(), "weak": np.round(k["weak"], 3).tolist(), "6Y": np.round(6 * k["y"], 3).tolist(), "fermions": {str(a): c for a, c in sorted(k["tab"].items())}} for k in K if k["N"] == 2 and ((k["m"], k["n"]) == (2, 2) or k["kind"] == "M50")], open("agents/opus-5.5-high/data/core_diag.json", "w"), separators=(",", ":"))
    print("cases that fit: (m, n, N, pairs Q u d L e, octets, triplets) -> pairs at 1 TeV that would do the same, g, by kind")
    for a, b in sorted(memo.items()):
        if b and (a[0] > 1 or a[1] > 2 or b[0] < 9):
            print("  ", a, b)


def tie(kind="one", idx=171, m=2, n=2, N=2, reading=0):
    """least D^2 when every joining field is on: V = (g^2/4) |sum c p|^2, c = |field|^2; also with the anomalous direction free"""
    from scipy.optimize import lsq_linear
    idx, m, n, N, reading = map(int, (idx, m, n, N, reading))
    k = [k for f in ("wide_daughters", "wide_m50") for k in pickle.load(open(f"/tmp/core-diag/{f}.pkl", "rb")) if (k["kind"], k["idx"], k["m"], k["n"], k["N"], k["fam"]) == (kind, idx, m, n, N, 3)][reading]
    F = Fields([] if kind == "M50" else next(x[3] for x in strings() if (x[0], x[1]) == (kind, idx)))
    col, weak, y = k["col"], k["weak"], k["y"]
    fam = [("weak", t) for t in weak] + [("colour", c[0]) for c in col]
    rows, tag = [], []
    for q, mod in F.sca.items():
        r = np.array(q[1])
        if ((r + 3)**2).sum() != (r**2).sum():
            continue
        V = F.space(F.diag(col, weak, y, mod), mod)
        G = V.T @ V
        left = set(np.nonzero(np.diag(G) > 1e-9)[0].tolist())
        while left:
            grp = [left.pop()]
            for i in grp:
                for j in list(left):
                    if abs(G[i, j]) > 1e-9:
                        left.discard(j)
                        grp.append(j)
            rows.append(mod[1][grp].mean(0))
            tag.append((q[0], tuple(nm for nm, t in fam if (np.abs(mod[1][grp] @ t) > .5).any())))
    A, w = np.array(rows), 1e4
    print(kind, idx, "neutral fields (combinations) by sector and factors joined:", dict(Counter(tag)))
    for nm in sorted({t[1] for t in tag if t[1]}):
        on = np.array([t[1] == nm for t in tag], float)
        r = lsq_linear(np.r_[A.T, w * on[None]], np.r_[np.zeros(16), w], bounds=(0, np.inf))
        print("   least |sum c p|^2 for one unit of", nm, ":", round(float(((A.T @ r.x)**2).sum()), 4))
    on = np.array([[t[1] == nm for t in tag] for nm in sorted({t[1] for t in tag if t[1]})], float)
    r = lsq_linear(np.r_[A.T, w * on], np.r_[np.zeros(16), w * np.ones(len(on))], bounds=(0, np.inf))
    D = A.T @ r.x
    print("   for one unit of each:", round(float(D @ D), 4), "; direction left", np.round(D, 3).tolist(), "; smallest product with a neutral field", round(float((A @ D).min()), 6), "(not negative: proof that no choice does better)", "; product with Y", round(float(D @ y), 6))


def balance():
    """every string with a reading of three families, |u|^2 = 4: can the joining fields be on with all D = 0, exactly or up to the anomalous U(1) (either sign)?"""
    import core_m50 as M
    from scipy.optimize import linprog
    K = [k for f in ("wide_daughters", "wide_m50", "keep") for k in pickle.load(open(f"/tmp/core-diag/{f}.pkl", "rb"))]
    As = {(x[0], x[1]): x[3] for x in strings()}
    As["M50", 0] = []
    FF, seen, out = {}, set(), {}
    for k in K:
        key = k["kind"], k["idx"]
        sig = (*key, k["m"], k["n"], str(sorted(k["tab"].items())))
        if k.get("fam", 3) != 3 or k["N"] != 2 or sig in seen:
            continue
        seen.add(sig)
        if key not in FF:
            f = M.split(M.spectrum(As[key]))[1]
            FF[key] = Fields(As[key]), np.array([m for *_, m in f], float) @ np.array([p for _, _, p, _ in f])
        F, T = FF[key]
        col, weak = k["col"], k["weak"]
        fam = list(weak) + [c[0] for c in col]
        rows, tag = [], []
        for q, mod in F.sca.items():
            r = np.array(q[1])
            if ((r + 3)**2).sum() != (r**2).sum():
                continue
            V = F.space(F.diag(col, weak, k["y"], mod), mod)
            G = V.T @ V
            left = set(np.nonzero(np.diag(G) > 1e-9)[0].tolist())
            while left:
                grp = [left.pop()]
                for i in grp:
                    for j in list(left):
                        if abs(G[i, j]) > 1e-9:
                            left.discard(j)
                            grp.append(j)
                rows.append(mod[1][grp].mean(0))
                tag.append(tuple(i for i, t in enumerate(fam) if (np.abs(mod[1][grp] @ t) > .5).any()))
        A = np.array(rows)
        ob = np.array([[t == c for t in tag] for c in sorted({t for t in tag if t})], float)
        ok = tuple(linprog(np.zeros(len(A) + 1), A_eq=np.c_[A.T, -s * T], b_eq=np.zeros(16), A_ub=np.c_[-ob, np.zeros(len(ob))], b_ub=-np.ones(len(ob)), bounds=(0, None)).status == 0 for s in (0, 1, -1))
        out.setdefault((k["m"], k["n"], ok[0], ok[1] or ok[2]), set()).add(key)
    print("(m, n, D = 0 possible, possible with the anomalous U(1)): strings")
    for a, b in sorted(out.items()):
        print("  ", a, len(b), sorted(b)[:15])


if __name__ == "__main__":
    {"forces": forces, "scan": scan, "wide": wide, "best": best, "flat": flat, "fit": fit, "tie": tie, "balance": balance}[sys.argv[1]](*sys.argv[2:])
