# ruff: noqa: E501, E741
r"""CORE-54: does the quark doublet demand the two primes 2 and 3?  (report core-quark.md, R11760 to R11779)

An operation that multiplies every left charge p by exp(2 pi i p.V) keeps the roots with p.V whole. 'Whole force' = simple factor of what is kept that is exactly SU(3) or SU(2).

one     : for each simple group the orders (on its own roots) that leave SU(3), SU(2), both as whole forces; the same without any new U(1)
ten     : the two left lattices of ten dimensions, E8 x E8 and Spin(32)/Z2: ALL elements of order up to 8 (E8 x E8 also 12) with the levels condition M V^2 in 2Z, M = right order; who leaves both forces whole
eight   : E8 x E8, orders 6, 7, 8, 12: new U(1)s, unit of the loose electric charges at k_Y = 5/3, whether whole charges at k_Y = 17/3 exist
strings : M30, M43, M51, M54, the order-four string of core-four: which prime cuts which force  (needs CORE_DATA = folder with the stored data)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=... python core_quark.py [one|ten|eight|strings]
"""
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm

import numpy as np

EDGE = {6: [1, 2, 2, 3, 2, 1], 7: [2, 2, 3, 4, 3, 2, 1], 8: [2, 3, 4, 6, 5, 4, 3, 2]}


@lru_cache(None)
def simple(t):
    """simple roots (rows) and marks; node order: any"""
    k, n = t[0], int(t[1:])
    e = np.eye(n + 1)
    if k == "A":
        return np.array([e[i] - e[i + 1] for i in range(n)]), [1] * n
    e = np.eye(n)
    if k == "D":
        return np.array([e[i] - e[i + 1] for i in range(n - 1)] + [e[n - 2] + e[n - 1]]), [1] + [2] * (n - 3) + [1, 1]
    c = 2 * np.eye(n)
    for i, j in [(0, 2), (2, 3), (3, 4), (1, 3)] + [(i, i + 1) for i in range(4, n - 1)]:
        c[i, j] = c[j, i] = -1
    return np.linalg.cholesky(c), EDGE[n]


@lru_cache(None)
def extended(t):
    """extended diagram: neighbours of each node, marks (node 0 = minus the highest root)"""
    S, m = simple(t)
    X = np.vstack([-np.array(m) @ S, S])
    G = np.round(X @ X.T).astype(int)
    return [frozenset(j for j in range(len(X)) if j != i and G[i, j] < 0) for i in range(len(X))], [1, *m]


def kind(c, nb):
    """name of the connected diagram on the nodes c"""
    n = len(c)
    d = {i: len(nb[i] & c) for i in c}
    three = [i for i in c if d[i] == 3]
    if not three:
        return f"A{n}"
    arms = []
    for s in nb[three[0]] & c:
        k, old, now = 1, three[0], s
        while (x := (nb[now] & c) - {old}):
            old, now, k = now, next(iter(x)), k + 1
        arms.append(k)
    return f"D{n}" if sorted(arms)[:2] == [1, 1] else f"E{n}"


@lru_cache(None)
def left_over(t, off):
    """simple factors when the nodes 'off' of the extended diagram are cut"""
    nb, m = extended(t)
    rest, out = set(range(len(m))) - off, []
    while rest:
        c, st = set(), [next(iter(rest))]
        while st:
            x = st.pop()
            if x not in c:
                c.add(x)
                st += (nb[x] & rest) - c
        rest -= c
        out.append(kind(frozenset(c), nb))
    return tuple(sorted(out))


def labels(m, n):
    """labels s >= 0 with sum s.m = n and no common factor"""
    def go(i, r):
        if i == len(m) - 1:
            if r % m[i] == 0:
                yield (r // m[i],)
            return
        for s in range(r // m[i] + 1):
            for x in go(i + 1, r - s * m[i]):
                yield (s, *x)
    for s in go(0, n):
        if gcd(*s) == 1:
            yield s


def one():
    print("orders up to 14 on the roots of one simple group that leave, as whole forces: SU(3) | SU(2) | both; then the same with no new U(1)")
    for t in [f"A{n}" for n in (2, 3, 4, 5, 6, 7, 8, 11)] + [f"D{n}" for n in (4, 5, 6, 7, 8, 9, 10, 12)] + ["E6", "E7", "E8"]:
        m = extended(t)[1]
        A, B = [set(), set(), set()], [set(), set(), set()]
        ex = {}
        for k in range(1, min(len(m), 7) + 1):                                      # cutting nodes: the smallest order is the sum of marks, larger ones by larger labels
            for off in itertools.combinations(range(len(m)), k):
                if sum(m[i] for i in off) > 14:
                    continue
                f = left_over(t, frozenset(off))
                hit = "A2" in f, "A1" in f, "A2" in f and "A1" in f
                if not any(hit):
                    continue
                o = sum(m[i] for i in off)
                tops = {o}
                for _ in range(14 if k > 1 else 0):                         # larger labels on the same nodes: 1 + 1 + ... (order 1 more of any mark)
                    tops |= {n + m[i] for n in tops for i in off if n + m[i] < 15}
                for j in range(3):
                    if hit[j]:
                        A[j] |= tops
                        if k == 1:
                            B[j] |= tops
                if hit[2]:
                    ex.setdefault(o, set()).add(" ".join(f) + f" U1^{k - 1}")
        lo = min(ex, default=None)
        print(f"   {t:4s}", " | ".join(str(sorted(x)[:6]) for x in A), " || no U(1):", " | ".join(str(sorted(x)) for x in B), "|| smallest with both:", lo, sorted(ex.get(lo, []))[:3])


@lru_cache(None)
def elements(t, n):
    """elements of order exactly n on the roots of t: (labels, V, factors, number of U(1))"""
    S, m = simple(t)
    W = np.linalg.pinv(S).T
    out = []
    for s in labels([1, *m], n):
        off = frozenset(i for i, x in enumerate(s) if x)
        out.append((s, np.array(s[1:]) @ W / n, left_over(t, off), len(off) - 1))
    return out


def ten():
    print("right order M; the left element g has g^M = 1; levels: M V^2 / 2 whole (every supersymmetric turn has right levels in Z/M in its first class)")
    for M in (2, 3, 4, 5, 6, 7, 8, 12):
        E = [(n, *x) for n in range(1, M + 1) if M % n == 0 for x in elements("E8", n)]
        c, ex = Counter(), []
        for a, b in itertools.combinations_with_replacement(E, 2):
            if lcm(a[0], b[0]) != M:
                continue
            f = a[3] + b[3]
            both, same = "A2" in f and "A1" in f, any("A2" in x[3] and "A1" in x[3] for x in (a, b))
            z = M * (a[2] @ a[2] + b[2] @ b[2]) / 2
            lev = bool(abs(z - round(z)) < 1e-6)
            c["elements"] += 1
            c["levels"] += int(lev)
            c["both forces whole"] += both
            c["both forces whole, levels"] += both and lev
            c["   in the same E8"] += both and lev and same
            free = both and all(x[4] == 0 for x in (a, b) if "A2" in x[3] or "A1" in x[3])
            c["   no new U(1) in the blocks of colour and weak force"] += free and lev
            if both and lev and (free or M < 6):
                ex.append((a[1], b[1], f, a[4] + b[4]))
        only = {k: any(k in x[3] for x in E) for k in ("A2", "A1")}
        print(f" E8 x E8, M = {M}:", dict(c), "| SU(3) whole in some E8:", only["A2"], "SU(2):", only["A1"])
        for x in ex:
            print("      ", *x)
    S, m = simple("D16")
    for M in (2, 3, 4, 5, 6, 7, 8):
        c, ex = Counter(), []
        for n in range(1, M + 1):
            for s, V, f, u in elements("D16", n):
                w = M * V                                                    # g^M = 1 on Spin(32)/Z2: M V in D16 or D16 + spinor; the other spinor class is the mirror image
                k = np.round(2 * w).astype(int)
                if np.abs(2 * w - k).max() > 1e-6 or len(set(k % 2)) > 1:
                    continue
                even = round(float(w.sum())) % 2 == 0 and abs(w.sum() - round(float(w.sum()))) < 1e-6
                if not even:
                    continue
                if any(all(abs(x * q @ V - round(float(x * q @ V))) < 1e-6 for q in (*S, np.full(16, .5))) for x in range(1, M)):
                    continue
                z = M * V @ V / 2
                lev = bool(abs(z - round(z)) < 1e-6)
                both = "A2" in f and "A1" in f
                c["elements"] += 1
                c["levels"] += int(lev)
                c["SU(3) whole"] += "A2" in f
                c["SU(2) whole"] += "A1" in f
                c["SU(2) whole, levels"] += "A1" in f and lev
                c["both"] += both
                c["both, levels"] += both and lev
                if both:
                    ex.append((s, f, u, lev))
        print(f" Spin(32)/Z2, M = {M}:", dict(c), ex[:4])


def roots(t):
    S, _ = simple(t)
    R = {tuple(np.round(r, 6)): r for r in S}
    new = list(R.values())
    while new:
        nxt = []
        for r in new:
            for s in S:
                y = r - round(float(r @ s)) * s
                k = tuple(np.round(y, 6) + 0.)
                if k not in R:
                    R[k] = y
                    nxt.append(y)
        new = nxt
    X = np.array(list(R.values()))
    return X[np.unique(np.round(X, 5) + 0., axis=0, return_index=True)[1]]


def parts(R):
    """simple factors of a set of roots: list of arrays"""
    G, left, out = np.abs(R @ R.T) > 1e-6, set(range(len(R))), []
    while left:
        c, st = set(), [next(iter(left))]
        while st:
            x = st.pop()
            if x not in c:
                c.add(x)
                st += [int(y) for y in np.flatnonzero(G[x]) if y not in c]
        left -= c
        out.append(R[sorted(c)])
    return out


def title(c):
    r, n = np.linalg.matrix_rank(c, tol=1e-6), len(c)
    a = {(r * (r + 1)): f"SU({r + 1})", 72 if r == 6 else 0: "E6", 126 if r == 7 else 0: "E7", 240 if r == 8 else 0: "E8"}
    return a.get(n, f"SO({2 * r})")


def show(R):
    return " x ".join(sorted(title(c) for c in parts(R))) if len(R) else "-"


def part2(c, x):
    """squared length of the projection of the rows of x on the span of the roots c"""
    q = np.linalg.svd(c)[2][:np.linalg.matrix_rank(c, tol=1e-6)]
    return ((x @ q.T)**2).sum(1)


def unit(z):
    return Q(float(z) % 1).limit_denominator(48).denominator


def eight():
    R = roots("E8")
    print("E8 x E8, both forces whole and from the same E8, levels right.  A colourless state of the class g^k has charge k x (W.V) + whole number;"
          "\n  W = a root (3,2): k_Y = 5/3; W = that root plus a root of the other E8: k_Y = 17/3.  'unit n' = charges in 1/n")
    for M in (6, 7, 8, 12):
        E = [(n, *x) for n in range(1, M + 1) if M % n == 0 for x in elements("E8", n)]
        c, best = Counter(), defaultdict(Counter)
        memo = {}
        for a in E:
            if not ("A2" in a[3] and "A1" in a[3]):
                continue
            K = R[np.abs(R @ a[2] - np.round(R @ a[2])) < 1e-6]
            P = parts(K)
            memo[a[1]] = [R[(np.abs(part2(x, R) - 2 / 3) < 1e-6) & (np.abs(part2(y, R) - 1 / 2) < 1e-6)] @ a[2] for x in P if len(x) == 6 for y in P if len(y) == 2]
        for a in E:
            if a[1] not in memo:
                continue
            for b in E:
                z = M * (a[2] @ a[2] + b[2] @ b[2]) / 2
                if lcm(a[0], b[0]) != M or abs(z - round(z)) > 1e-6:
                    continue
                f2 = {round(float(x) % 1, 5) % 1 for x in R @ b[2]}
                low = min(unit(x) for h in memo[a[1]] for x in h)
                full = any(round(float(-x) % 1, 5) % 1 in f2 for h in memo[a[1]] for x in h)
                c["pairs"] += 1
                best["smallest unit at k_Y = 5/3"][low] += 1
                best["whole charges at k_Y = 17/3"][full] += 1
                best["U(1) in all"][a[4] + b[4]] += 1
                best["U(1) in the block of the forces"][a[4]] += 1
                if a[4] + b[4] <= (0 if M == 6 else 1):
                    print("     fewest U(1):", a[1], b[1], show(R[np.abs(R @ a[2] - np.round(R @ a[2])) < 1e-6]), "|", show(R[np.abs(R @ b[2] - np.round(R @ b[2])) < 1e-6]), "U(1):", a[4] + b[4], "unit", low, "whole at 17/3:", full)
        print(f"  M = {M}:", dict(c), {k: dict(sorted(v.items())) for k, v in best.items()})


def strings():
    import json
    import os

    import sixth_lattices_engine as S
    d = os.environ["CORE_DATA"]
    LAT = {"e6": "E6E6E6A2A2", "d4": "D4^5"}
    rows = json.load(open(d + "/core_top_strings.json"))
    rows = [next(r for r in rows if r["name"] == n) for n in ("M30", "M43")] + [{"name": "M54", "lattice": "e6", "V": [22, 22, 126, 15, 15], "c": "", "w": "", "kY": 7 / 3}]
    out = json.load(open(d + "/core_depths.json"))["best"]["row"]
    print("M54 stored:", {k: v for k, v in out.items() if k in ("c", "w", "kY")})
    for r in rows:
        L = S.E.Left(LAT[r["lattice"]])
        print(r["name"], L.types, r["V"], "k_Y", r["kY"], "colour", r["c"], "weak", r["w"])
        ab = 0
        for j, (t, i) in enumerate(zip(L.types, r["V"], strict=True)):
            R, _, _, _, lab = S.E.comp(t)
            V = lab[i][1]

            def k(m, R=R, V=V):
                return R[np.abs(m * R @ V - np.round(m * R @ V)) < 1e-6]

            rk = np.linalg.matrix_rank(R, tol=1e-6)
            u = rk - (np.linalg.matrix_rank(k(1), tol=1e-6) if len(k(1)) else 0)
            ab += u
            o = next(n for n in range(1, 13) if len(k(n)) == len(R))
            print(f"   block {j} {title(R)}: order on its roots {o}; order-3 part alone (g^2): {show(k(2))}; order-2 part alone (g^3): {show(k(3))}; all: {show(k(1))} + U(1)^{u}")
        print("   U(1) in all:", ab)
    print("parents of the order-four string of core-four (E7, SO(8)) and of M20 (SU(6), SO(8)); what one block keeps when SU(3) or SU(2) is whole")
    for t, n in (("E7", 4), ("D4", 4), ("A5", 3), ("D4", 3)):
        print(f"   {t}, order {n}:", sorted({" ".join(f) + f" U1^{u}" for _, _, f, u in elements(t, n) if "A1" in f or "A2" in f}))


if __name__ == "__main__":
    for w in sys.argv[1:] or ("one", "ten", "eight", "strings"):
        print("==", w)
        globals()[w]()
