# ruff: noqa: E501, E731, E741, N803, N806
"""build-sixsplit: our forces inside SU(6) x SU(2) of one E6 block, hypercharge Y' = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + T3 (report build-sixsplit.md)
Strings of build_freeweak.py with the exact masses of build_exact24.py (env FW = folder with exact_0_1.pkl and exact24_NUM.txt).

read NUM I,J,..   : Y' in each block SU(6) x SU(2): net families, charges, what carries half charges, what the group I,J,.. leaves
fields NUM W      : scalars under SU(6) x SU(2) of block W: hand, box, exact mass^2; the entries that break it to our forces
cancel NUM W      : which neutral entries of the block can be on with D = 0 of SU(6)
list2 NUM N       : closed list of second shifts of order N that commute with t and leave the first group alone
scan, clean       : spectrum of each one; the clean ones and every pair colour + weak force with net three
position NUM N    : what the same fields leave in each clean string
content, hyper    : multiplets of one string; every hypercharge with three families
pieces NUM W      : mass^2 by pieces of the rule
cubes             : SU(n) anomalies of the lists
"""
import collections
import itertools
import sys

import build_exact24 as X
import build_nolock as B
import numpy as np
from build_nolock import whole
from scipy.optimize import linprog
from scipy.sparse.csgraph import connected_components

T, C = X.T, collections.Counter


def frame(s, w):
    """(e, r, R6, R2): e[i] - e[j] the roots of the SU(6) of block w, e traceless; r the root of its SU(2)"""
    R6 = next(r for n, r, b in s.raw if b == w and n == "A5")
    R2 = next(r for n, r, b in s.raw if b == w and n == "A1")
    S = list(R6)                                                          # the program gives simple roots
    assert len(S) == 5
    ch = [next(p for p in S if sum(abs(p @ q) > 1e-6 for q in S) == 2)]
    while len(ch) < 5:
        ch.append(next(p for p in S if abs(p @ ch[-1] + 1) < 1e-6 and not any(p is q for q in ch)))
    e = -np.cumsum([np.zeros(33), *ch], 0)
    return e - e.mean(0), R2[0], R6, R2


def ours(s, w):
    """a, b, c, Y' with colour on 1, 2, 3 and the weak force on 4, 5; the last index is joined to T3 = + 1/2"""
    e, r, R6, R2 = frame(s, w)
    f = s.out["f"][0]
    n = C(np.round(f @ e[0] * 6).astype(int).tolist())
    k = np.round(f @ np.array([e[0] - e[1], e[1] - e[2], e[3] - e[4]]).T).astype(int)
    q = int((k == (1, 0, 1)).all(1).sum() - (k == (0, 1, 1)).all(1).sum())
    y = np.array([1, 1, 1, 0, 0, -3]) / 6 @ e + r / 2
    return e, r, e[0] - e[1], e[1] - e[2], e[3] - e[4], y, q, R6, R2, n


def net(f, a, b, c, y, sg=1):
    k = np.round(f @ np.array([a, b, c]).T).astype(int)
    top, n = (k >= 0).all(1), C()
    for (i, j, l), h in zip(k[top].tolist(), f[top] @ y * sg, strict=True):
        h = round(float(h), 3) + 0.
        if sg < 0:
            i, j = j, i
        if i < j or (i == j and h < 0):
            n[j, i, l, -h + 0.] -= 1
        else:
            n[i, j, l, h] += 1
    return {k_: v for k_, v in sorted(n.items()) if v and not (k_[0] == k_[1] and k_[3] == 0)}


def read(num, group=""):
    s, Q, m, e_, _, _ = X.load(num)
    on = Q.p[[int(x) for x in group.split(",")]] if group else np.zeros((0, 33))
    f, sc = s.out["f"], s.out["s"]
    for w in (1, 2, 3):
        if not any(n == "A5" and b == w for n, _, b in s.raw):
            continue
        e, r, a, b, c, y, q, R6, R2, _ = ours(s, w)
        sg = 1 if q > 0 else -1
        print(f"STRING {num} block {w} net (3,2) {q} | k_Y {2 * y @ y:.4f} | Y'.trace {float(y @ f[0].sum(0)):.4f} | group on, charges under Y', largest {np.abs(on @ y).max() if len(on) else 0:.4f}, under SU(6) x SU(2) {np.abs(on @ np.vstack([R6, R2]).T).max() if len(on) else 0:.4f}")
        print("  net content (colour, 2 T3, Y'):", net(f[0], a, b, c, y, sg))
        H = np.vstack([x for _, x, _ in s.raw])
        for nm, (p, lab, sec) in (("fermions", f), ("scalars", sc)):
            el, tri = p @ y + p @ c / 2, p @ (a + 2 * b) / 3
            ok = max((np.abs(x - np.round(x)) < 1e-4 for x in (el + tri, el - tri)), key=lambda x: x.sum())
            L = C()
            for u, x in X.multiplets(p, np.c_[np.round(12 * lab).astype(int), sec[:, :1]], H):
                if not ok[u].all():
                    L[tuple(f"{n}@{b_}:{len({tuple(np.round(72 * p[i] @ np.linalg.pinv(r_) @ r_).astype(int)) for i in u})}" for n, r_, b_ in s.raw if np.abs(p[u] @ r_.T).max() > 1e-6)] += x
            print(f"  {nm} {len(p)} with the usual charges {int(ok.sum())} | largest charge off the grid is a multiple of 1/2: {np.abs(2 * (el + tri) - np.round(2 * (el + tri))).max() < 1e-4 or np.abs(2 * (el - tri) - np.round(2 * (el - tri))).max() < 1e-4} | multiplets off the grid (force@block:dimension): number", dict(L), flush=True)


def fields(num, w="2"):
    s, Q, m, e_, _, _ = X.load(num)
    e, r, a, b, c, y, q, R6, R2, _ = ours(s, int(w))
    _, comp = connected_components(Q.root)
    U = np.vstack([R6, R2])
    P6, P2 = (np.linalg.pinv(x) @ x for x in (R6, R2))
    rows = collections.defaultdict(list)
    for k in range(comp.max() + 1):
        v = np.flatnonzero(comp == k)
        d6, d2 = (len({tuple(x) for x in np.round(72 * Q.p[v] @ P).astype(int)}) for P in (P6, P2))
        if d6 == 1 and d2 == 1:
            continue
        x6 = Q.p[v] @ e.T
        t = "" if d6 == 1 else "" if d6 == 20 else "bar" if x6.max() < (.5 if d6 == 6 else .6) else ""
        other = [f"{n}@{b_}" for n, r_, b_ in s.raw if np.abs(r_ @ U.T).max() < 1e-6 and not any(np.abs(r_[0] - z).max() < 1e-6 for z in U) and np.abs(Q.p[v] @ r_.T).max() > 1e-6]
        sm = v[(np.abs(Q.p[v] @ np.array([a, b, c, y]).T).max(1) < 1e-6) & (np.abs(Q.p[v] @ U.T).max(1) > 1e-6)]
        rows[f"({d6}{t},{d2})", "odd" if Q.hand[v[0]] == 0 else "field" if Q.hand[v[0]] > 0 else "conjugate"].append((round(float(e_[v[0]]), 4), int(Q.sec[v[0]][0]), other, sm.tolist()))
    print("STRING", num, "block", w, "net", q)
    for k, x in sorted(rows.items()):
        print("  ", *k, len(x), "| (exact mass^2, box, other forces, neutral entries):", sorted(x, key=str))


def cancel(num, w="2"):
    """D = 0 of the block by linear programming over every neutral entry, for the two places of the weak force (inside SU(6), or the SU(2) outside)"""
    s, Q, m, e_, _, _ = X.load(num)
    e, r, R6, R2 = frame(s, int(w))
    U, f = np.vstack([R6, R2]), np.flatnonzero(Q.hand >= 0)
    p6 = np.linalg.pinv(R6) @ R6
    for name, W in (("weak inside SU(6)", e[3] - e[4]), ("weak outside", r)):
        g = np.array([e[0] - e[1], e[1] - e[2], W])
        v = f[(np.abs(Q.p[f] @ g.T).max(1) < 1e-6) & (np.abs(Q.p[f] @ U.T).max(1) > 1e-6)]
        show = lambda i: (tuple(np.round(Q.p[i] @ e.T * 6).astype(int).tolist()), round(float(Q.p[i] @ r)))
        print("STRING", num, "block", w, "|", name, "| singlet entries (hand, (6 x weight under SU(6), 2 T3)): number", dict(C(("odd" if Q.hand[i] == 0 else "field", show(i)) for i in v)))
        A = np.array([R6 @ p6 @ Q.p[i] for i in v]).T if len(v) else np.zeros((5, 0))
        live = []
        for j, i in enumerate(v):
            if np.abs(A[:, j]).max() > 1e-6 and linprog(np.zeros(len(v)), A_eq=np.vstack([A, np.eye(len(v))[j]]), b_eq=np.r_[np.zeros(len(A)), 1.], bounds=(0, None), method="highs").status == 0:
                live.append(int(i))
        print("   can be on with D = 0 of SU(6) (field, exact mass^2, weight):", [(i, round(float(e_[i]), 4), *show(i)) for i in live], "| rank taken off SU(6):", int(np.linalg.matrix_rank(np.array([p6 @ Q.p[i] for i in live]), 1e-6)) if live else 0)


def lattice():
    """basis of the left lattice L (class 0): simple roots of the blocks and the glue words"""
    from origin20_room import pari
    off = T.OFF
    S = np.vstack([np.pad(T.E.comp(ty)[1], ((0, 0), (off[i], off[-1] - off[i + 1]))) for i, ty in enumerate(T.TYPES)])
    W = [np.concatenate([B.short(ty, g, np.zeros(off[i + 1] - off[i]))[0] for i, (ty, g) in enumerate(zip(T.TYPES, w, strict=True))]) for w, j in T.L.star if j == 0]
    M = np.round(3 * np.vstack([S, *W]) @ np.linalg.pinv(S)).astype(int)
    H = pari.matrix(len(M), 22, [int(x) for x in M.ravel()]).mattranspose().mathnf()
    K = np.array([[int(x) for x in c] for c in H]) @ S / 3
    assert K.shape[0] == 22 and round(np.linalg.det(K @ K.T)) == 3
    return K


def shifts(num, n, on):
    """every shift W = L/n of order n that commutes with t and leaves the fields ON alone: (vectors Lambda, u), one of each set joined by the reflections that survive the fields and by W -> -W
    phases: p.W - a u/n for a state p of box a; u = V.Lambda + k, k = 0..n-1 (the free sign of the joint sum)"""
    s, Q, _, e_, _, _ = X.load(num)
    K, V, c = lattice(), s.v, C()
    a = np.array([s.sec(int(Q.sec[i][0])) for i in on])
    q = (Q.p[on] - a[:, None] * V) @ K.T
    assert np.abs(q - np.round(q)).max() < 1e-4
    w = 12 * K @ V
    assert np.abs(w - np.round(w)).max() < 1e-4
    A = np.vstack([np.c_[np.round(q).astype(int), -a], np.r_[np.round(w).astype(int), 0]]) % n      # unknowns z, k
    piv, r, A = [], 0, A.copy()
    for j in range(23):
        i = next((i for i in range(r, len(A)) if A[i, j]), None)
        if i is None:
            continue
        A[[r, i]] = A[[i, r]]
        A[r] = A[r] * pow(int(A[r, j]), -1, n) % n
        for h in range(len(A)):
            if h != r:
                A[h] = (A[h] - A[h, j] * A[r]) % n
        piv.append(j)
        r += 1
    free = [j for j in range(23) if j not in piv]
    N = np.zeros((len(free), 23), int)
    for h, j in enumerate(free):
        N[h, j] = 1
        N[h, piv] = -A[:r, j] % n
    d, m = len(free), n**len(free)
    c["all shifts of order n and sign"], c["commute with t and leave the fields alone"] = n**23, m
    G = np.round(K @ K.T).astype(int)
    keep = []
    for lo in range(0, m, 200000):
        x = np.arange(lo, min(lo + 200000, m))
        D = (x[:, None] // n**np.arange(d)) % n
        z = (D @ N % n)[:, :22]
        keep.append(x[np.einsum("ij,jk,ik->i", z, G, z) % (2 * n) == 0])
    keep = np.concatenate(keep)
    c["level"] = len(keep)
    D = (keep[:, None] // n**np.arange(d)) % n
    Z = D @ N % n
    R = s.roots[np.abs(s.roots @ Q.p[on].T).max(1) < 1e-6]
    S = [x for _, r_ in T.algebra(R) for x in np.asarray(r_)]
    Ki = np.linalg.pinv(K)
    pos = np.full(m, -1)
    pos[keep] = np.arange(len(keep))
    code = lambda Y: Y[:, free] @ n**np.arange(d)
    lab = np.arange(len(keep))
    maps = [pos[code(-Z % n)]]
    for x in S:
        g, h = np.round(K @ x).astype(int), np.round(x @ Ki).astype(int)
        y = Z[:, :22] @ g
        maps.append(pos[code(np.c_[Z[:, :22] - y[:, None] * h, Z[:, 22] + y * round(float(V @ x))] % n)])
    assert min(x.min() for x in maps) >= 0
    while True:
        old = lab.copy()
        for x in maps:
            lab = np.minimum(lab, lab[x])
            np.minimum.at(lab, x, lab.copy())
        lab = lab[lab]
        if (lab == old).all():
            break
    u, cnt = np.unique(lab, return_counts=True)
    c["different"] = len(u)
    return s, Q, e_, K, Z[u, :22] @ K, Z[u, 22], cnt, c


FIRST = {"8": [19, 55, 85, 113, 118, 186, 232, 233, 248, 249], "5": [19, 83, 84, 85, 86, 123, 192, 264, 295], "6": [23, 70, 120, 139, 191, 192, 199, 239, 249, 327, 328]}   # the first group to fall, exact masses (build-exact24)


def list2(num="8", *orders):
    for n in map(int, orders or ("2", "3")):
        s, Q, e_, K, L, k, cnt, c = shifts(num, n, FIRST[num])
        print("order", n, dict(c), flush=True)
        R = [next(r for m, r, b in s.raw if b == w and m == "A5") for w in (2, 3)]
        by = C()
        for x in L:
            by[tuple("+".join(sorted(g[0] for g in T.algebra(z[whole(z @ x / n)]))) or "none" for z in (s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(r) @ r).max(1) < 1e-6] for r in R))] += 1
        for a, b in by.most_common():
            print("   the two SU(6) end in", a, b)


_short = {}


class Two:
    """the string num with a second generator W = L/n, free sign k; box (a, b) = p in I* + aV + bW
    phases: t: p.V + g - a V^2/2 + b k/n ; W: p.W - a (V.W + k/n) - b W^2/2"""
    def __init__(self, s, L, k, n):
        self.s, self.W, self.k, self.n = s, L / n, int(k), n
        self.u, self.W2 = s.v @ self.W + k / n, self.W @ self.W
        assert whole(n * self.W2 / 2) and whole(12 * self.u)
        self.memo = {}

    def left(self, a, b, top):
        """{class: vectors of norm top in I* + aV + bW}, both phases of W included; a already between -5 and 6"""
        if (a, b, top) in self.memo:
            return self.memo[a, b, top]
        x, out, off = a * self.s.v + b * self.W, {}, T.OFF
        for w, j in T.L.star:
            bl = []
            for i, (ty, g) in enumerate(zip(T.TYPES, w, strict=True)):
                y = x[off[i]:off[i + 1]]
                key = ty, g, tuple(np.round(432 * y).astype(int).tolist())
                if key not in _short:
                    z = B.short(ty, g, y)
                    _short[key] = z, (z * z).sum(1)
                bl.append(_short[key])
            if any(not len(m) for _, m in bl):
                continue
            rest = np.cumsum([0] + [m.min() for _, m in bl[::-1]])[::-1][1:]
            if rest[0] + bl[0][1].min() > top + 1e-5:
                continue
            A, n = np.zeros((1, 0)), np.zeros(1)
            for (z, m), q in zip(bl, rest, strict=True):
                I, J = np.nonzero(n[:, None] + m[None] < top - q + 1e-5)
                A, n = np.c_[A[I], z[J]], n[I] + m[J]
            A = A[np.abs(n - top) < 1e-5]
            A = A[whole(A @ self.W - a * self.u - b * self.W2 / 2)]
            if len(A):
                out.setdefault(j, []).append(A)
        out = self.memo[a, b, top] = {j: np.vstack(z) for j, z in out.items()}
        return out

    def ok(self, a, b, X, g):
        return whole(X @ self.s.v + g - a * self.s.V2 / 2 + b * self.k / self.n)

    def tachyon(self):
        for a in range(12):
            aa = self.s.sec(a)
            for b in range(self.n):
                for cl, g, top in {(c, round(g % 1, 5) % 1, t) for c, g, t in self.s.H[a]}:
                    X = self.left(aa, b, top).get(cl)
                    if X is not None and self.ok(aa, b, X, g).any():
                        return a, b
        return None

    def gravitini(self):
        m = 0
        for a in range(12):
            aa = self.s.sec(a)
            for b in range(self.n):
                X = self.left(aa, b, 0.).get(0)
                if X is not None:
                    m += sum(int(self.ok(aa, b, X, g).sum()) for k, c, g, _ in self.s.M[a] if k == "f" and c == 0)
        return m

    def states(self, kinds="fsv"):
        """{kind: (p, hand labels, (a, b))}"""
        out = {k: [] for k in kinds}
        for a in range(12):
            aa = self.s.sec(a)
            for b in range(self.n):
                X = self.left(aa, b, 2.)
                for kind, c, g, lab in self.s.M[a]:
                    if kind in kinds and c in X:
                        out[kind] += [(x, lab, (a, b)) for x in X[c][self.ok(aa, b, X[c], g)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, 33), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 2)) for k, v in out.items()}
        return self.out


def cubic(f, G):
    """anomaly of every SU(n) factor: the largest |sum (p.x)^3| for a generic direction x of its span (simple roots with different weights)"""
    g = np.cos(np.arange(1, 25) ** 2)
    return max((abs(float(((f @ (g[:len(simple(r))] @ simple(r)))**3).sum())) for n, r in G if n != "A1"), default=0.)


def places(R, E6):
    """our forces inside one E6 block: colour a, b and weak c among the kept roots R of the block, and the six candidates to hypercharge of the 27"""
    out = []
    ip = np.round(R @ R.T).astype(int)
    seen = set()
    for i in range(len(R)):
        for j in np.flatnonzero(ip[i] == -1):
            P = np.array([R[i], R[j], R[i] + R[j]])
            col = frozenset(tuple(np.round(6 * x).astype(int).tolist()) for x in np.vstack([P, -P]))
            if col in seen:
                continue
            seen.add(col)
            a, b = R[i], R[j]
            O = E6[np.abs(E6 @ np.array([a, b]).T).max(1) < 1e-6]              # SU(3) x SU(3)
            for c in R[np.abs(R @ np.array([a, b]).T).max(1) < 1e-6]:
                if c[np.abs(c) > 1e-6][0] < 0:
                    continue
                near = O[np.abs(O @ c + 1) < 1e-6]                            # the two roots c' with c.c' = -1, of the same SU(3)
                right = O[np.abs(O @ np.vstack([c, near]).T).max(1) < 1e-6]
                assert len(near) == 2 and len(right) == 6
                c1 = near[0]
                yl = (2 * c1 + c) / 6
                for g in right:                                               # g1 - g3 and g2 - g3 : six sums of two roots at 60 degrees = 3 directions, 2 signs
                    h = right[np.abs(right @ g - 1) < 1e-6]
                    for x in h:
                        if tuple(x) > tuple(g):
                            out.append((a, b, c, yl + (g + x) / 3))
    return out


def threes(f, pl):
    """places with three net families"""
    good = []
    for a, b, c, y in pl:
        k = np.round(f @ np.array([a, b, c]).T).astype(int)
        h = f @ y
        q = (k == (1, 0, 1)).all(1) & (np.abs(h - 1 / 6) < 1e-4)
        v = (k == (0, 1, 1)).all(1) & (np.abs(h + 1 / 6) < 1e-4)
        m = int(q.sum() - v.sum())
        if abs(m) != 3:
            q = (k == (0, 1, 1)).all(1) & (np.abs(h - 1 / 6) < 1e-4)
            v = (k == (1, 0, 1)).all(1) & (np.abs(h + 1 / 6) < 1e-4)
            m = int(q.sum() - v.sum())
            if abs(m) != 3:
                continue
            a, b = b, a
        N = net(f, a, b, c, y, 1 if m > 0 else -1)
        if N == FAM:
            good.append((a, b, c, y))
    return good


FAM = {(1, 0, 1, .167): 3, (1, 0, 0, .667): -3, (1, 0, 0, -.333): -3, (0, 0, 1, .5): -3, (0, 0, 0, 1.): 3}                # as net() writes them


def one(num="8", n="3", i="0"):
    """timing and checks of one string with the second generator"""
    import time
    n, t0 = int(n), time.time()
    s, Q, e_, K, L, k, cnt, c = shifts(num, n, FIRST[num])
    print("list", round(time.time() - t0, 1))
    for q in map(int, i.split(",")):
        t0 = time.time()
        z = Two(s, L[q], k[q], n)
        o = z.states()
        G = T.algebra(o["v"][0])
        print(q, "sign", k[q], "force", "+".join(sorted(x[0] for x in G)), "vectors", len(o["v"][0]), "fermions", len(o["f"][0]), "scalars", len(o["s"][0]), "| trace of V, W, cubes", (o["f"][0] @ s.v).sum().round(3), (o["f"][0] @ z.W).sum().round(3), cubic(o["f"][0], G), "tachyon", z.tachyon(), "gravitini", z.gravitini(), round(time.time() - t0, 1), "s", flush=True)
        for w in (2, 3):
            E6 = T.ROOT[w - 1]
            R = E6[whole(E6 @ s.v) & whole(E6 @ z.W)]
            pl = places(R, E6)
            g = threes(o["f"][0], pl)
            print("   block", w, "kept", "+".join(sorted(x[0] for x in T.algebra(R))), "places", len(pl), "three families", len(g), round(time.time() - t0, 1), "s", flush=True)


def scan(num="8", n="2", first="0", seconds="80"):
    """every string of the closed list with the second generator: spectrum, its name, tachyon, gravitini, three families in the blocks of the two SU(6)"""
    import os
    import pickle
    import time
    t0, n = time.time(), int(n)
    s, Q, e_, K, L, k, cnt, c = shifts(num, n, FIRST[num])
    path = os.environ["FW"] + f"/sixsplit_{num}_{n}.pkl"
    D = pickle.load(open(path, "rb")) if os.path.exists(path) else {}
    for q in range(len(L)):
        if q in D:
            continue
        if time.time() - t0 > float(seconds):
            break
        if not np.abs(L[q]).max() and not k[q]:
            D[q] = None                                                   # nothing added
            continue
        z = Two(s, L[q], k[q], n)
        o = z.states()
        G = T.algebra(o["v"][0])
        d = dict(L=L[q], k=int(k[q]), cnt=int(cnt[q]), force="+".join(sorted(x[0] for x in G)), f=len(o["f"][0]), s=len(o["s"][0]), cubic=cubic(o["f"][0], G), tachyon=z.tachyon(), gravitini=z.gravitini(), on=[], kept=[], three=[])
        d["inside"] = sum(len(x) for a in (0,) for b in (0,) for x in [o["f"][0][(o["f"][2] == (a, b)).all(1)]])
        for w in (2, 3):
            E6 = T.ROOT[w - 1]
            R = E6[whole(E6 @ s.v) & whole(E6 @ z.W)]
            d["kept"].append("+".join(sorted(x[0] for x in T.algebra(R))))
            d["three"].append(threes(o["f"][0], places(R, E6)))
        # the kind of string: norms of the left vectors under every force
        r = [np.linalg.pinv(np.array(x[1])) @ np.array(x[1]) for x in G]
        d["seen"] = tuple(tuple(sorted(C(tuple(sorted(zip([x[0] for x in G], v, strict=True))) + (int(h),) for v, h in zip(np.round(np.array([((p @ P)**2).sum(1) for P in r]).T, 2).tolist(), lab[:, 6:].sum(1), strict=True)).items())) for p, lab, _ in (o["f"], o["s"]))
        D[q] = d
    pickle.dump(D, open(path, "wb"))
    print("order", n, "done", len(D), "of", len(L), round(time.time() - t0), "s")
    by = collections.defaultdict(list)
    for q, d in D.items():
        if d:
            by[d["force"], d["f"], d["s"], d["tachyon"] is not None, d["gravitini"], d["seen"]].append(q)
    for a, v in sorted(by.items(), key=lambda y: -len(y[1])):
        print(*a[:3], "tachyon" if a[3] else "no tachyon", "gravitini", a[4], "| strings", len(v), v[:6], "| kept, number of readings with three families (block 2; 3)", dict(C((*D[q]["kept"], *[len(x) for x in D[q]["three"]]) for q in v).most_common(5)), "| cubes", max(D[q]["cubic"] for q in v) < 1e-6)


def clean(num="8", *orders):
    """kinds of string without tachyon or gravitino: is it string NUM again; net (3, 2), 3bar and (1, 2) for EVERY pair colour + weak force among the forces left, whatever the hypercharge"""
    import os
    import pickle
    first, seen = None, {}
    for n in map(int, orders or ("2", "3")):
        D = pickle.load(open(os.environ["FW"] + f"/sixsplit_{num}_{n}.pkl", "rb"))
        for q, d in D.items():
            if d is None:
                s = X.get(num)
                z = Two(s, np.zeros(33), 0, 1)
                first = (len(z.states()["f"][0]), len(z.out["s"][0]), "+".join(sorted(x[0] for x in T.algebra(z.out["v"][0]))))
                print("string", num, "itself", first)
                continue
            if d["tachyon"] is None and not d["gravitini"]:
                seen.setdefault((d["force"], d["f"], d["s"], d["seen"]), []).append((n, q))
    for (g, f, c, _), v in sorted(seen.items(), key=lambda y: -len(y[1])):
        n, q = v[0]
        D = pickle.load(open(os.environ["FW"] + f"/sixsplit_{num}_{n}.pkl", "rb"))[q]
        z = Two(s, D["L"], D["k"], n)
        o = z.states()
        p, G, hit = o["f"][0], T.algebra(o["v"][0]), C()
        R = np.vstack([x[1] for x in G])
        R = o["v"][0]
        ip = np.round(R @ R.T).astype(int)
        name = {tuple(np.round(6 * r).astype(int).tolist()): i for i, (_, x) in enumerate(G) for r in R[np.abs(R - R @ np.linalg.pinv(np.array(x)) @ np.array(x)).max(1) < 1e-6]}
        who = [name[tuple(np.round(6 * r).astype(int).tolist())] for r in R]
        P = np.round(p @ R.T).astype(np.int8)
        for i in range(len(R)):
            if R[i][np.abs(R[i]) > 1e-6][0] < 0:
                continue
            for j in np.flatnonzero(ip[i] == -1):
                for k in np.flatnonzero((ip[i] == 0) & (ip[j] == 0)):
                    a, b, w = P[:, i], P[:, j], P[:, k]
                    q2 = int(((a == 1) & (b == 0) & (w == 1)).sum()) - int(((a == 0) & (b == 1) & (w == 1)).sum())
                    t3 = int(((a == 0) & (b == 1) & (w == 0)).sum()) - int(((a == 1) & (b == 0) & (w == 0)).sum())
                    sg = 1 if q2 >= 0 else -1
                    hit[f"{G[who[i]][0]} + {G[who[k]][0]}" + (" same" if who[i] == who[k] else ""), sg * q2, sg * t3] += 1
        print(g, "fermions", f, "scalars", c, "| strings", len(v), v[:3], "| THE SAME STRING" if (f, c, g) == first else "", "| colour in + weak in, net (3,2), net (3bar,1): places", dict(x for x in hit.items() if x[0][1] == 3), "others", sorted({x[1:] for x in hit if x[1] != 3}), flush=True)


def second(num, n, q):
    import os
    import pickle
    s = X.get(num)
    d = pickle.load(open(os.environ["FW"] + f"/sixsplit_{num}_{n}.pkl", "rb"))[int(q)]
    z = Two(s, d["L"], d["k"], int(n))
    z.states()
    return s, z, T.algebra(z.out["v"][0])


def simple(r):
    """simple roots of a list of all roots, or the list itself if it is simple already"""
    r = np.asarray(r)
    w = np.random.default_rng(1).normal(size=r.shape[1])
    r = r[r @ w > 0] if any(np.abs(r + x).max(1).min() < 1e-6 for x in r[:1]) else r
    r = [x for x in r if not any(np.abs(x - a - b).max() < 1e-6 for a in r for b in r)]
    end = [x for x in r if sum(abs(x @ y) > 1e-6 for y in r) <= 2]
    out = end[:1]                                                         # along the diagram, for SU(n)
    while len(out) < len(r):
        out.append(next((x for x in r if abs(x @ out[-1]) > 1e-6 and not any(x is y for y in out)), None) if len(out) else r[0])
        if out[-1] is None:
            return np.array(r)
    return np.array(out)


def content(num="8", n="3", q="187", names="A2,A4"):
    """multiplets of one string with the second generator under its forces of the given names: fermions and scalars, by box; charges of the fields that are on"""
    s, z, G = second(num, n, q)
    Q = X.load(num)[1]
    on = Q.p[FIRST[num]]
    print("forces", [(a, T.where(np.array(r))) for a, r in G])
    print("fields that are on: charge under each force", [round(float(np.abs(on @ np.array(r).T).max()), 2) for _, r in G], "still there", [bool((np.abs(z.out["s"][0] - x).max(1) < 1e-6).any()) for x in on])
    F = [(a, simple(r), T.where(np.array(r))) for a, r in G if a in names.split(",")]
    H = np.vstack([simple(r) for _, r in G])
    for k in "fs":
        p, lab, sec = z.out[k]
        c = C()
        top = (np.round(p @ H.T) >= 0).all(1)
        for x, h, b in zip(p[top], lab[top, 6:].sum(1), sec[top], strict=True):
            d = tuple(tuple(np.round(x @ r.T).astype(int).tolist()) for _, r, _ in F)
            rest = tuple(f"{a}" for a, r in G if a not in names.split(",") and np.abs(x @ np.array(r).T).max() > 1e-6)
            if any(any(y) for y in d):
                c[d, rest, int(h), tuple(b.tolist())] += 1
        print("fermions" if k == "f" else "scalars", [(a, w) for a, _, w in F])
        for a, b in sorted(c.items(), key=str):
            print("   ", a, b)


def left(num, n, q, name, block):
    """what the fields that are on leave of one force of a string with the second generator"""
    s, z, G = second(num, n, q)
    on = X.load(num)[1].p[FIRST[num]]
    for a, r in G:
        if a == name and T.where(np.array(r)) == int(block):
            r = z.out["v"][0]
            P = np.linalg.pinv(simple(next(x for b, x in G if b == name and T.where(np.array(x)) == int(block))))
            R = r[np.abs(r - r @ P @ np.linalg.pinv(P)).max(1) < 1e-6]
            k = R[np.abs(R @ on.T).max(1) < 1e-6]
            print(name, "block", block, "roots", len(R), "left by the fields", len(k))


def cubes():
    """the anomaly check over the two lists"""
    import os
    import pickle
    for n in (2, 3):
        D = pickle.load(open(os.environ["FW"] + f"/sixsplit_8_{n}.pkl", "rb"))
        s, m = X.get("8"), 0.
        for d in list(D.values())[::1 if n == 2 else 6]:
            if d:
                z = Two(s, d["L"], d["k"], n)
                z.states("fv")
                m = max(m, cubic(z.out["f"][0], T.algebra(z.out["v"][0])))
        print("order", n, "largest anomaly of an SU(n) force", m, flush=True)


def after(num="8", n="3", q="187", show="1"):
    """forces left by the fields that are on, and the net (3, 2), 3bar, (1, 2) and singlets by their charges under the U(1) that are left"""
    s, z, G = second(num, n, q)
    on = X.load(num)[1].p[FIRST[num]]
    v, f = z.out["v"][0], z.out["f"][0]
    k = v[np.abs(v @ on.T).max(1) < 1e-6]
    H = T.algebra(k)
    span = np.vstack([on, k])
    L = np.vstack([T.ROOT[i] for i in range(len(T.TYPES))])
    P = np.linalg.pinv(L) @ L                                             # the 22 directions
    N = P - np.linalg.pinv(span) @ span
    w, U = np.linalg.eigh((N + N.T) / 2)
    U = U[:, w > .5].T
    print("string", n, q, "forces left", [(a, T.where(np.array(r)), len(r)) for a, r in H], "| U(1) left", len(U), "| trace of the U(1) left", np.round(U @ f.sum(0), 3).tolist())
    return s, z, H, on, U, f, k


def hyper(num="8", n="3", q="187", more=""):
    """every hypercharge among the U(1) left, and inside the hidden forces MORE (as A1:1,A4:2), that gives three families: pairings of the (3, 2), then linear equations"""
    s, z, H, on, U, f, k = after(num, n, q)
    for x in filter(None, more.split(",")):
        r = simple(next(r for a, r in H if a == x.split(":")[0] and T.where(np.array(r)) == int(x.split(":")[1])))
        U = np.vstack([U, np.linalg.svd(r, full_matrices=False)[2]])
    roots = lambda r: k[np.abs(k - k @ np.linalg.pinv(np.array(r)) @ np.array(r)).max(1) < 1e-6]
    for (n1, r1), (n2, r2) in itertools.permutations(H, 2):
        if n1 != "A2" or n2 != "A1":
            continue
        a, b = simple(roots(r1))
        c = simple(roots(r2))[0]
        d = np.round(f @ np.array([a, b, c]).T).astype(int)
        side = {}
        for nm, kk in (("32", (1, 0, 1)), ("3b2", (0, 1, 1)), ("3", (1, 0, 0)), ("3b", (0, 1, 0)), ("2", (0, 0, 1)), ("1", (0, 0, 0))):
            on_ = (d == kk).all(1)
            side[nm] = C(tuple(x) for x in np.round(f[on_] @ U.T, 4).tolist())
        m = {x: sum(y.values()) for x, y in side.items()}
        print("colour", T.where(np.array(r1)), "weak", T.where(np.array(r2)), "numbers", m)
        if abs(m["32"] - m["3b2"]) != 3:
            continue
        A, Bb = (side["32"], side["3b2"]) if m["32"] > m["3b2"] else (side["3b2"], side["32"])
        A, Bb = [np.array(x) for x, v in A.items() for _ in range(v)], [np.array(x) for x, v in Bb.items() for _ in range(v)]
        sols = {}
        for i in itertools.combinations(range(len(A)), 3):
            rest = [x for x in range(len(A)) if x not in i]
            for o in itertools.permutations(rest):
                M = np.array([A[x] for x in i] + [A[x] + y for x, y in zip(o, Bb, strict=True)])
                r = np.r_[np.full(3, 1 / 6), np.zeros(len(Bb))]
                y = np.linalg.lstsq(M, r, rcond=None)[0]
                if np.abs(M @ y - r).max() < 1e-5:
                    sols[tuple(np.round(y, 4).tolist())] = (M, r)
        print("   pairings with a solution", len(sols), "| equations of rank", {int(np.linalg.matrix_rank(M, 1e-6)) for M, _ in sols.values()}, "of", len(U))
        for M, r in sols.values():
            Y = np.linalg.lstsq(M, r, rcond=None)[0] @ U
            print("   least charge with that Q: k", round(float(2 * Y @ Y), 4), "net content", net(f, a, b, c, Y, 1 if m["32"] > m["3b2"] else -1))
        yield_ = []
        for M, r in sols.values():
            yield_ += antis(side, M, r, m["32"] > m["3b2"])
        uniq = {tuple(np.round(y, 4).tolist()): y for y in yield_}
        print("   hypercharges with three families:", len(uniq))
        for y in uniq.values():
            Y = y @ U
            print("   k_Y", round(float(2 * Y @ Y), 4), "trace", round(float(Y @ f.sum(0)), 4), "net", net(f, a, b, c, Y, 1 if m["32"] > m["3b2"] else -1))
        return


def antis(side, M, r, straight):
    """from the equations of the (3, 2): choose net 3bar with charge -2/3 and 1/3, one value at a time, until the hypercharge is fixed"""
    X3, Y3 = (side["3b"], side["3"]) if straight else (side["3"], side["3b"])
    vals = [(np.array(x), v, (-2 / 3, 1 / 3)) for x, v in X3.items()] + [(np.array(x), v, (2 / 3, -1 / 3)) for x, v in Y3.items()]
    d = M.shape[1]
    out = []

    def go(M, r, i):
        if np.linalg.matrix_rank(M, 1e-6) == d:
            out.append(np.linalg.lstsq(M, r, rcond=None)[0])
            return
        for j in range(i, len(vals)):
            x = vals[j][0]
            if np.linalg.matrix_rank(np.vstack([M, x]), 1e-6) > np.linalg.matrix_rank(M, 1e-6):
                for h in vals[j][2]:
                    go(np.vstack([M, x]), np.r_[r, h], j + 1)
    go(M, r, 0)
    good = []
    for y in {tuple(np.round(y, 6).tolist()) for y in out}:
        y = np.array(y)
        n = C()
        for x, v in X3.items():
            n[round(float(np.array(x) @ y), 2)] += v
        for x, v in Y3.items():
            n[round(-float(np.array(x) @ y), 2)] -= v
        if {h: v for h, v in n.items() if v} == {-.67: 3, .33: 3}:
            good.append(y)
    return good


def pieces(num="8", w="2"):
    """mass^2 at the origin of the scalars of one block SU(6) x SU(2), by pieces of the rule: forces, products, trace, odd boxes (unit g^2 M_s^2 / 48 pi^2), and exact"""
    import build_coloursafe as K
    s, Q, m, e_, _, _ = X.load(num)
    e, r, R6, R2 = frame(s, int(w))
    U, P, unit = np.vstack([R6, R2]), K.Pairs(s.out["f"]), 1 / (48 * np.pi**2)
    _, comp = connected_components(Q.root)
    for k in range(comp.max() + 1):
        v = np.flatnonzero(comp == k)
        if Q.hand[v[0]] < 0 or np.abs(Q.p[v] @ U.T).max() < 1e-6:
            continue
        d = len({tuple(x) for x in np.round(Q.p[v] @ e.T * 6).astype(int)}), len(set(np.round(Q.p[v] @ r).tolist()))
        x = K.four(Q, None, int(v[0]), P)
        print(d, "odd" if Q.hand[v[0]] == 0 else "field", int(v[0]), "box", int(Q.sec[v[0]][0]), "| forces, products, trace, odd", [round(y, 1) for y in x], "sum", round(sum(x), 1), "without trace", round(sum(x) - x[2], 1), "| rule", round(m[v[0]] / unit, 1), "exact", round(float(e_[v[0]]) / unit, 1), "| trace charge of the block", np.round(s.out["f"][0].sum(0) @ U.T, 3).any())


def position(num="8", n="3", seconds="80"):
    """every clean string with the second shift: the forces that the SAME fields leave in it, and the net (3, 2) of each pair colour + weak force among them"""
    import os
    import pickle
    import time
    D = pickle.load(open(os.environ["FW"] + f"/sixsplit_{num}_{n}.pkl", "rb"))
    s, on, t0, by = X.get(num), X.load(num)[1].p[FIRST[num]], time.time(), collections.defaultdict(list)
    for q, d in D.items():
        if not d or d["tachyon"] is not None or d["gravitini"]:
            continue
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            break
        z = Two(s, d["L"], d["k"], int(n))
        z.states("fsv")
        v, f = z.out["v"][0], z.out["f"][0]
        k = v[np.abs(v @ on.T).max(1) < 1e-6]
        H = T.algebra(k)
        ip, P, hit = np.round(k @ k.T).astype(int), np.round(f @ k.T).astype(np.int8), C()
        who = [next(i for i, (_, r) in enumerate(H) if np.abs(x - x @ np.linalg.pinv(np.array(r)) @ np.array(r)).max() < 1e-6) for x in k]
        for i in range(len(k)):
            for j in np.flatnonzero(ip[i] == -1):
                for h in np.flatnonzero((ip[i] == 0) & (ip[j] == 0)):
                    a, b, w = P[:, i], P[:, j], P[:, h]
                    m = int(((a == 1) & (b == 0) & (w == 1)).sum()) - int(((a == 0) & (b == 1) & (w == 1)).sum())
                    if abs(m) == 3:
                        hit[H[who[i]][0], H[who[h]][0], who[i] == who[h]] += 1
        there = all((np.abs(z.out["s"][0] - x).max(1) < 1e-6).any() for x in on)
        by[d["force"], d["f"], "+".join(sorted(a for a, _ in H)), there, tuple(sorted(hit))].append(q)
    print("STRING", num, "order", n, round(time.time() - t0), "s")
    for a, b in sorted(by.items(), key=lambda y: -len(y[1])):
        print("  ", a[0], a[1], "| the fields leave", a[2], "all still there", a[3], "| net three (3,2) in (colour in, weak in, same force)", a[4], "| strings", len(b), b[:8])


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
