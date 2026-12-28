# ruff: noqa: E501, E731, E741
r"""Colour in one E8 and the weak force in the other: is it possible for the family points of Z3 x Z3 with one line? (task order6-hyper, point 3)

points()   At a point of a plane where the twist acts as Z3 and leaves another plane quiet (T4 / Z3), a quark doublet needs a weight with a colour triplet in one E8 and a doublet in the other:
           all pairs of order 3 classes with level matching, all weights with p^2 = 14/9 (no oscillators) or less.
run()      complete list for Z3 x Z3 with one line: every pair of triples (P1, P2, A) of the two E8, every simple factor for colour and for weak, nine torsions; net quark doublets from products of two tables.
           The three families must come from the three points of a plane without line, as in order6.
Run: python FILE OUT.pkl
"""

import itertools
import pickle
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import order6_full as f
import order6_z3z3 as z
import wminus_flags as W
from origin8_twist import E8, E8N, SIMPLE

ROOTS = E8[E8N == 2]
NAME = {240: "E8", 126: "E7 U1", 84: "SO14 U1", 78: "E6 SU3", 72: "SU9"}


def subsystem(w, weights):
    """Is there a colour triplet (A2) / a doublet (A1) of unbroken roots under which the weight is charged?  Returns the simple factors that see it."""
    r = ROOTS[np.rint(ROOTS @ w).astype(int) % 3 == 0]
    s = f.simple(r)
    return [(len(c), sorted({tuple(np.rint(np.abs(weights @ s[c].T)).astype(int).max(1).tolist())})) for c in f.components(s)]


def classes():
    """The five order 3 classes: P (shift P / 3) with the smallest norm."""
    out = {}
    for t in W.orbits()["triples"]:
        P = z.reduce3(W.ALL[t[0]] @ SIMPLE)
        n = int((np.rint(ROOTS @ P).astype(int) % 3 == 0).sum())
        out.setdefault(NAME[n], P)
    return out


def points(top=14):
    """[(class, class, kind of weights)] for level matching P1^2 + P2^2 = 2 mod 6 and 9 p^2 <= top, both parts charged under a non-abelian factor with colour (rank >= 2) and weak."""
    C, out = classes(), []
    for (a, P), (b, Q) in itertools.product(C.items(), repeat=2):
        if (round(P @ P) + round(Q @ Q) - 2) % 6:
            continue
        x, nx = z.coset(P, top)
        y, ny = z.coset(Q, top)
        got = []
        for e in range(3):
            for m in sorted(set(nx.tolist())):
                X, Y = x[nx == m], y[ny == top - 6 * e - m]
                if not len(Y):
                    continue
                g = []
                for V, w, least in ((P, X, 2), (Q, Y, 1)):
                    r = ROOTS[np.rint(ROOTS @ V).astype(int) % 3 == 0]
                    s = f.simple(r)
                    # dimension of the multiplet, factor by factor: number of different projections
                    fac = [(len(c), int(((s[c] @ s[c].T).round() == -1).sum()) // 2, len(np.unique(np.rint(w / 3 @ s[c].T).astype(int), axis=0))) for c in f.components(s)]
                    g.append((len(w), [(rk, d) for rk, _, d in fac if d > 1 and rk >= least]))
                if g[0][1] and g[1][1]:
                    got.append((m, top - 6 * e - m, e, g))
        out.append((a, b, got))
    return out


def points6():
    """The same question for the three points of the first twisted sector of Z6-II, twist (1, 2, -3) / 6: pairs of order 6 classes with level matching and a state (triplet; doublet) with 36 p^2 = 50 - 12 e (e: oscillator energy in sixths)."""
    from order6_z6ii import coset
    from origin8_twist import kac

    info = []
    for P in kac(6):
        x, n = coset(np.array(P, float), 50)
        r = ROOTS[np.rint(ROOTS @ P).astype(int) % 6 == 0]
        s = f.simple(r)
        info.append((P, x, np.rint(n).astype(int), [s[c] for c in f.components(s)]))
    out, n = Counter(), 0
    for (P, x, nx, fx), (Q, y, ny, fy) in itertools.product(info, repeat=2):
        if (round(P @ P) + round(Q @ Q) - 14) % 12:
            continue
        n += 1
        for e in range(5):
            for m in sorted(set(nx.tolist())):
                X, Y = x[nx == m], y[ny == 50 - 12 * e - m]
                if len(Y) and any(len(c) > 1 and np.abs(X @ c.T).max() > 1e-6 for c in fx) and any(np.abs(Y @ c.T).max() > 1e-6 for c in fy):
                    out[tuple(sorted(map(len, fx), reverse=True)), tuple(sorted(map(len, fy), reverse=True)), e] += 1
    return n, out


def side(t, colour):
    """Tables of one E8: {choice of factor: Counter{(sector, point, 9 p^2, phases): net triplets or doublets}} for a triple of labels."""
    P1, P2, A = (W.ALL[x] @ SIMPLE for x in t)
    L = [z.local(P1, P2, A, n) for n in range(3)]
    r = ROOTS[np.all([np.rint(ROOTS @ v).astype(int) % 3 == 0 for v in (P1, P2, A)], 0)]
    if not len(r):
        return []
    s = f.simple(r)
    ch = []
    for c in f.components(s):
        if not colour:
            ch.append(s[c[:1]])
        elif len(c) > 1:
            a = s[c[0]]
            ch.append(np.array([a, next(s[k] for k in c if abs(s[k] @ a + 1) < 1e-9)]))
    out = [Counter() for _ in ch]
    for sec in z.SEC:
        l = z.tests(sec)
        for n in [None] if sec in ((1, 2), (2, 1)) else range(3):
            q, m = z.coset(z.phase_parts(sec, L[n or 0], l)[0], z.TOP[sec])
            ph = np.array([(np.rint(q @ L[k][l]).astype(int) - 2 * round(float(z.phase_parts(sec, L[k], l)[0] @ L[k][l]))) % 9 for k in (range(3) if n is None else [n])]).T
            for o, c in zip(out, ch, strict=True):
                d = np.rint(q @ c.T / 3).astype(int)
                sg = (d == [1, 0]).all(1).astype(int) - (d == [0, 1]).all(1) if colour else (d == 1).all(1).astype(int)
                for i in np.nonzero(sg)[0]:
                    o[sec, n, int(m[i]), tuple(ph[i].tolist())] += int(sg[i])
    return list(zip(ch, out, strict=True))


def net(A, B, a, b):
    """{sector: net quark doublets per point of the free planes}."""
    out = Counter()
    for (s, n, x, p), c in A.items():
        l = z.tests(s)
        k0 = z.const(s, l)
        for e, d in z.OSC[s]:
            y = z.TOP[s] - 6 * e - x
            for g, c2 in B.get((s, n, y), ()):
                o = 3 * d[l] if False else int(3 * (np.array(d) @ z.VV[l]))
                if all((i + j + k0 - o + z.tors(s, l, a + b * (k if n is None else n))) % 9 == 0 for k, (i, j) in enumerate(zip(p, g, strict=True))):
                    out[s] += c * c2
    return {k: v for k, v in out.items() if v}


def matrices(S):
    """For each sector: feature matrices of the two sides and the nine matching matrices (torsion a, b)."""
    keys = {c: list(S[c]) for c in S}
    out = {}
    for s in z.SEC:
        l = z.tests(s)
        F = {}
        for c, K in keys.items():
            idx, rows = {}, []
            for i, k in enumerate(K):
                for (t, n, x, p), v in k[2]:
                    if t == s:
                        rows.append((i, idx.setdefault((n, x, p), len(idx)), v))
            M = np.zeros((len(K), len(idx)), np.float32)
            for i, j, v in rows:
                M[i, j] += v
            F[c] = list(idx), M
        fa, fb = F["colour"][0], F["weak"][0]
        at = defaultdict(list)
        for j, (n, x, p) in enumerate(fb):
            at[n, x].append((j, p))
        k0 = z.const(s, l)
        R = {}
        for a, b in itertools.product(range(3), repeat=2):
            Q = np.zeros((len(fa), len(fb)), np.float32)
            for i, (n, x, p) in enumerate(fa):
                for e, d in z.OSC[s]:
                    o = int(3 * (np.array(d) @ z.VV[l]))
                    for j, g in at.get((n, z.TOP[s] - 6 * e - x), ()):
                        if all((u + v + k0 - o + z.tors(s, l, a + b * (k if n is None else n))) % 9 == 0 for k, (u, v) in enumerate(zip(p, g, strict=True))):
                            Q[i, j] += 1
            R[a, b] = Q
        out[s] = F["colour"][1], F["weak"][1], R
        print(s, "features", len(fa), len(fb), flush=True)
    return keys, out


def pairs(tr, S, t0):
    """Every pair with a point where the local groups are SU(9) and E6 x SU(3) and with exactly three net doublets, all from the points of one plane."""
    keys, M = matrices(S)
    ka, kb = keys["colour"], keys["weak"]
    ga, gb = np.array([k[0] for k in ka]), np.array([(np.array((2, 2, 1, 0, 0, 0)) - k[0]) % 3 for k in kb])
    code = 3 ** np.arange(6)
    ga, gb = ga @ code, gb @ code
    name = {"SU9": 1, "E6 SU3": 2, "-": 0}
    pa, pb = (np.array([[[name[q] for q in p] for p in k[1]] for k in K]) for K in (ka, kb))
    na, nb = np.array([len(S["colour"][k]) for k in ka]), np.array([len(S["weak"][k]) for k in kb])
    groups = {"x": ((1, 0), (2, 0)), "y": ((0, 1), (0, 2)), "r": ((1, 2), (2, 1), (1, 1))}
    C, out = Counter(), []
    for g in np.unique(ga):
        I, J = np.flatnonzero(ga == g), np.flatnonzero(gb == g)
        if not len(J):
            continue
        near = pa[I, 0, 0][:, None] * pb[J, 0, 0][None] == 2           # the point n = 0 of the first plane: every other case is this one after a shift of n (P1 + A, P2 + A) or the exchange of planes 1 and 2
        w = na[I][:, None] * nb[J][None]
        C["pairs"] += int((w * near).sum())
        for ab in itertools.product(range(3), repeat=2):
            N = {q: sum(z.MUL[s] * (M[s][0][I] @ M[s][2][ab] @ M[s][1][J].T) for s in ss) for q, ss in groups.items()}
            tot = N["x"] + N["y"] + N["r"]
            for v, c in zip(*np.unique(np.abs(tot[near]).astype(int), return_counts=True), strict=True):
                C["net", int(v)] += int(c)
            ok = near & (np.abs(N["x"]) == 3) & (N["y"] == 0) & (N["r"] == 0)
            for i, j in np.argwhere(ok):
                out.append((S["colour"][ka[I[i]]], S["weak"][kb[J[j]]], *ab))
                C["families at the points"] += int(w[i, j])
        print(g, len(I), len(J), dict(C), round(time.time() - t0), flush=True)
    return C, out


def gram(t):
    P = [W.ALL[x] @ SIMPLE for x in t]
    return tuple(int(round(x @ y)) for x, y in ((P[0], P[0]), (P[1], P[1]), (P[0], P[1]), (P[2], P[2]), (P[2], P[0]), (P[2], P[1])))


if __name__ == "__main__":
    t0 = time.time()
    if len(sys.argv) > 2:                                             # tables stored before
        tr, S = pickle.load(open(sys.argv[1] + ".tables", "rb"))
        C, out = pairs(tr, S, t0)
        print(dict(C), len(out), round(time.time() - t0))
        pickle.dump(out, open(sys.argv[1], "wb"))
        sys.exit()
    for r in points():
        print(*r)
    print("Z6-II, first sector: level matched pairs and ranks of the simple factors of those with a quark doublet", *points6())
    tr = [t[:3] for t in W.orbits()["triples"]]
    small = {}
    for i, t in enumerate(tr):
        P1, P2, A = (W.ALL[x] @ SIMPLE for x in t)
        small[i] = [[NAME[int((np.rint(ROOTS @ (P + n * A)).astype(int) % 3 == 0).sum())] for n in range(3)] for P in (P1, P2)]
    print("triples", len(tr), round(time.time() - t0), flush=True)
    # colour side and weak side, one table for each different signature
    S = {}
    for col, name in ((True, "colour"), (False, "weak")):
        D = defaultdict(list)
        for i, t in enumerate(tr):
            if not any(q in ("SU9", "E6 SU3") for p in small[i] for q in p):
                continue
            g = tuple(x % 3 for x in gram(t))
            pt = tuple(tuple(q if q in ("SU9", "E6 SU3") else "-" for q in p) for p in small[i])
            for c, o in side(t, col):
                D[g, pt, tuple(sorted(o.items(), key=str))].append((i, c.tolist()))
        S[name] = D
        print(name, "choices", sum(map(len, D.values())), "different", len(D), round(time.time() - t0), flush=True)
    pickle.dump((tr, S), open(sys.argv[1] + ".tables", "wb"))
    C, out = pairs(tr, S, t0)
    print(dict(C), len(out), round(time.time() - t0))
    pickle.dump(out, open(sys.argv[1], "wb"))
