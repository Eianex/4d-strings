# ruff: noqa: E501, E741
"""CORE-78: is three the least number of families that a third of a turn allows?  (report core-number.md, R12300 to R12319)

hand   : copies of the points on the right lattices E6 and A2 + A2 + A2, by listing right momenta in exact fractions; what a line that also moves the right does to E6
break  : one line that acts on both sides over E8 x E8 x E6: net numbers that are not multiples of three (exact integers, bounded search, stops early)
halves : copies of two half turns on D6 for two ways of placing them
stored : the 14 stored order-3 strings of core-second2: net quark doublets of every reading, and the copies of the points read off the anomaly of each SU(N)
"""
import collections
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


# ---------------------------------------------------------------- right side
def a2(cls, top):
    """Vectors of A2* of a class with norm <= top, as integers (a, b) in the basis of fundamental weights; norm (2/3)(a^2 + a b + b^2)."""
    return [(a, b) for a in range(-6, 7) for b in range(-6, 7) if (a - b - cls) % 3 == 0 and F(2, 3) * (a * a + a * b + b * b) <= top]


def hand():
    n2 = lambda x: F(2, 3) * (x[0]**2 + x[0] * x[1] + x[1]**2)                # noqa: E731
    print("E6 = A2 + A2 + A2 with the glue (1,1,1); its dual has the classes (a,b,c) with a + b + c = 0 mod 3")
    roots = [x for g in range(3) for x in itertools.product(a2(g, 2), repeat=3) if sum(map(n2, x)) == 2]
    ph = collections.Counter(x[0][0] % 3 * 1 - x[0][1] % 3 for x in roots)
    fixed = sum(1 for x in roots if (x[0][0] - x[0][1]) % 3 == 0)
    print("  roots", len(roots), "; the shift u = (1,0,0), norm 2/3, leaves", fixed, "; a third of a turn leaves (78 - 6)/3 - 6 =", (78 - 6) // 3 - 6, "->  u is the turn written as a shift")
    assert len(roots) == 72 and fixed == 18 and sum(ph.values()) == 72
    low = collections.Counter()
    for c in itertools.product(range(3), repeat=3):
        if sum(c) % 3 == 1:
            cls = (c[0] - c[1]) % 3, (c[1] - c[2]) % 3
            for x in itertools.product(*(a2(k, F(2, 3)) for k in c)):
                if sum(map(n2, x)) == F(2, 3):
                    low[cls] += 1
                assert sum(map(n2, x)) >= F(2, 3)
    print("  right momenta of norm 2/3 (massless) in dual + u, by class:", dict(low), " -> copies", set(low.values()))
    assert list(low.values()) == [3, 3, 3]
    # A2 + A2 + A2: the turn in each A2 is the shift rho/3 = (1/3, 1/3)
    m = lambda a, b: F(2, 3) * (a * a + a * b + b * b)                          # noqa: E731
    for g in range(3):
        t = sorted(m(a + F(1, 3), b + F(1, 3)) for a in range(-4, 5) for b in range(-4, 5) if (a - b - g) % 3 == 0)
        assert t[0] == F(2, 9) < t[1]
    print("A2 + A2 + A2: in each of the 27 classes one momentum of norm 3 x 2/9 = 2/3 -> copies 1")
    # a line that moves the right side of E6: delta with (1 - turn) delta in E6
    t2 = lambda x: (-x[0] - x[1], x[0])                                         # noqa: E731  third of a turn on (a, b): w1 -> -w1 + w2 -> -w2
    assert all(t2(t2(t2(x))) == x and n2(t2(x)) == n2(x) for x in a2(1, 6))
    dot = lambda x, y: F(1, 3) * (2 * x[0] * y[0] + x[0] * y[1] + x[1] * y[0] + 2 * x[1] * y[1])  # noqa: E731
    seen = collections.Counter()
    for r in roots:
        # (1 - t)^-1 = (1 - t^2) / 3 because 1 + t + t^2 = 0
        d = [tuple(F(p - q, 3) for p, q in zip(x, t2(t2(x)), strict=True)) for x in r]
        inside = all(sum(dot(p, q) for p, q in zip(d, s, strict=True)).denominator == 1 for s in roots)
        kept = [s for s in roots if sum(dot(p, q) for p, q in zip(d, s, strict=True)).denominator == 1]
        seen[inside, len(kept), str(sum(map(n2, d)))] += 1
    print("lines that move the right side, delta = (1 - turn)^-1 root: (delta in the dual?, roots of E6 left, norm of delta):", dict(seen))
    print("  left-only line: R' contains E6; even overlattices of E6 have index m with m^2 dividing 3 -> m = 1: E6 stays")


# ---------------------------------------------------------------- left side: E8 x E8 x E6, integers in units of 1/6
U = 6


def e8(scale, off, top):
    """Vectors of E8 + off (units 1/scale) with norm <= top."""
    out = []
    for h in (0, 1):
        o = (np.array(off) + h * scale // 2)
        parts = [(np.zeros((1, 0), int), np.zeros(1, int))]
        for i in range(8):
            v = np.arange(-3, 4) * scale + o[i] % scale
            X, n = parts[-1]
            a, b = np.nonzero(n[:, None] + v[None]**2 <= top * scale**2)
            parts.append((np.c_[X[a], v[b]], n[a] + v[b]**2))
        X = parts[-1][0]
        out.append(X[((X - np.array(off) - h * scale // 2).sum(1) // scale) % 2 == 0])
    return np.vstack(out)


def simple(R):
    """Simple components of a set of integer roots: list of (name, simple roots)."""
    if not len(R):
        return []
    g = np.random.default_rng(3).normal(size=R.shape[1])
    P = R[R @ g > 0]
    S = {tuple(x) for x in P}
    sums = {tuple(a + b) for a, b in itertools.combinations(P, 2)}
    s = np.array(sorted(S - sums))
    out, left = [], set(range(len(s)))
    while left:
        c, new = set(), {min(left)}
        while new:
            c |= new
            new = {j for i in new for j in left - c if s[i] @ s[j]}
        left -= c
        q = s[sorted(c)]
        n = int((np.abs(R @ np.linalg.pinv(q.astype(float)) @ q - R).max(1) < 1e-6).sum())
        r = len(q)
        nm = f"SU({r + 1})" if n == r * (r + 1) else f"SO({2 * r})" if n == 2 * r * (r - 1) else f"E{r}"
        out.append((nm, q))
    return out


def brk():
    r8 = e8(U, [0] * 8, 2)
    r8 = r8[(r8 != 0).any(1)]
    assert len(r8) == 240
    e6 = r8[(r8[:, 0] == r8[:, 1]) & (r8[:, 1] == r8[:, 2])]                    # E6: first three coordinates equal
    assert len(e6) == 72
    # order-3 elements of one E8 (units 1/6): vector / 3
    el = [np.array(v) * 2 for v in ([0] * 8, [1, 1, 0, 0, 0, 0, 0, 0], [2, 0, 0, 0, 0, 0, 0, 0], [1, 1, 2, 0, 0, 0, 0, 0], [1, 1, 1, 1, 2, 0, 0, 0])]
    pr = np.eye(8)
    pr[:3, :3] = 1 / 3

    def dual6(off, top):
        """E6* + off, norm <= top: projections of E8 vectors; the first three coordinates are in units 1/18."""
        x = np.vstack([e8(U, off + np.array(g) * U, 4) for g in ([0] * 8,)])
        y = np.c_[x[:, :3].sum(1)[:, None].repeat(3, 1), 3 * x[:, 3:]]              # units 1/18
        y = np.unique(y, axis=0)
        return y[(y**2).sum(1) <= top * 18**2]

    rng = np.random.default_rng(12300)
    w8 = [np.array(e) for e in el]
    big = lambda x: 3 * x                                                       # noqa: E731

    def move(e):
        x = e[rng.permutation(8)] * rng.choice([1, -1], 8)
        for _ in range(3):
            r = r8[rng.integers(240)]
            x = x - (x @ r) * r // 36
        return x

    def elt6():
        """An order-3 shift of the left E6: a third of an E6 vector (units 1/6)."""
        k = rng.integers(3)
        return sum((e6[rng.integers(72)] for _ in range(k)), np.zeros(8, int)) // 3
    res, best = collections.Counter(), {}
    R0 = np.vstack([np.c_[r8 if i == 0 else 0 * r8, r8 if i == 1 else 0 * r8, 0 * r8] for i in (0, 1)] + [np.c_[0 * e6, 0 * e6, e6]])
    done = 0
    while done < 400:
        V = np.r_[move(w8[rng.integers(5)]), move(w8[rng.integers(5)]), elt6()]
        W = np.r_[move(w8[rng.integers(5)]), move(w8[rng.integers(5)]), elt6()]
        # level matching: 3 V^2 and 3 W^2 even; 3 V.W whole so that 3V lies in L'
        if (3 * V @ V) % (2 * 36) or (3 * W @ W) % (2 * 36) or (3 * V @ W) % 36 or not W.any() or not V.any():
            continue
        done += 1
        pw, pv = R0 @ W, R0 @ V
        R = R0[(pw % 36 == 0)]
        q = pv[pw % 36 == 0]
        assert (q % 12 == 0).all()
        G, plane = R[q % 36 == 0], R[q % 36 == 12]
        pts = []
        for k in range(3):
            X = V + k * W
            A, B, C = e8(U, X[:8], 2), e8(U, X[8:16], 2), dual6(X[16:], 2)
            A, B = big(A), big(B)
            na, nb, nc = [(z**2).sum(1) for z in (A, B, C)]
            T = 2 * 18**2
            ab = [(i, j) for i in range(len(A)) for j in np.flatnonzero(nb <= T - na[i] - nc.min())] if len(C) else []
            byc = collections.defaultdict(list)
            for i, z in enumerate(nc):
                byc[int(z)].append(i)
            pts.append(np.array([np.r_[A[i], B[j], C[c]] for i, j in ab for c in byc.get(int(T - na[i] - nb[j]), [])], int).reshape(-1, 24))
        al = simple(G)
        # cubic anomaly along a random direction of the charges, one-family check of the count of planes (3) and points (1 + 1 + 1)
        g = np.random.default_rng(1).normal(size=24)
        allp = np.vstack([big(plane)] * 3 + pts) / 18
        if not len(allp):
            continue
        g = g @ np.linalg.pinv(allp, 1e-9) @ allp
        c3, t = ((allp @ g)**3).sum(), allp.sum(0) @ g
        assert abs(c3 - g @ g * t / 4) < 1e-6 * (1 + np.abs(allp @ g).max()**3 * len(allp)), ("anomaly", c3, g @ g * t / 4)
        for nm, s in al:
            f = [collections.Counter(tuple(z) for z in np.round(np.asarray(P) @ s.T / (6 * d)).astype(int) if min(z) >= 0 and max(z) > 0) for P, d in ((plane, 6), *((p, 18) for p in pts))]
            for z in set().union(*f):
                gram = np.round(s @ s.T / 36).astype(int)
                # conjugate label: lowest weight with the sign changed, by reflections
                x = -np.array(z)
                while (x < 0).any():
                    i = int(np.argmin(x))
                    x = x - x[i] * gram[i]
                n = [c[z] - c[tuple(x)] for c in f]
                net = 3 * n[0] + sum(n[1:])
                if net > 0:
                    res[net % 3 == 0] += 1
                    if (sum(n[1:]) != 3 * n[1]) and ((nm[:2] in ("E6",) or nm in ("SO(10)", "SU(5)")) or net % 3):
                        key = (nm, net)
                        if key not in best:
                            best[key] = (n, [int(i) for i in V], [int(i) for i in W], [a for a, _ in al], z)
    print("one line on both sides over E8 x E8 x E6, right side A2 + A2 + A2, bounded search:", done, "level-matched strings, anomaly fine in all; a line can also leave the three places equal")
    print("  positive net numbers of a type of one simple force: multiple of three", res[True], ", not", res[False])
    for k in sorted(best, key=lambda k: (k[0] not in ("E6", "SO(10)", "SU(5)"), k[1] % 3 == 0, k[1], k[0]))[:14]:
        n, V, W, al, z = best[k]
        print("  ", k[0], "net", k[1], "= 3 x", n[0], "+", " + ".join(map(str, n[1:])), "| Dynkin label", tuple(int(i) for i in z), "| V/6 =", V, "| W/6 =", W, "|", " x ".join(al))


# ---------------------------------------------------------------- half turns
def det(M):
    return round(np.linalg.det(np.array(M, float)))


def halves():
    """Copies in the class of a half turn h: sqrt(16 / det N), N the vectors of D6 that h reverses."""
    e = np.eye(6, dtype=int)
    box = [np.array(x) for x in itertools.product((-1, 0, 1), repeat=6) if sum(x) % 2 == 0]
    diag = lambda *s: np.diag(s)                                                # noqa: E731
    sw = np.zeros((6, 6), int)
    for i, j, s in ((0, 1, 1), (1, 0, 1), (2, 3, 1), (3, 2, 1), (4, 4, -1), (5, 5, -1)):
        sw[i, j] = s
    s2 = np.zeros((6, 6), int)                                                  # -(1 2), signs on 3 and 4, (5 6)
    for i, j, s in ((0, 1, -1), (1, 0, -1), (2, 2, -1), (3, 3, -1), (4, 5, 1), (5, 4, 1)):
        s2[i, j] = s
    for nm, a, b in (("coordinate signs", diag(-1, -1, -1, -1, 1, 1), diag(1, 1, -1, -1, -1, -1)), ("exchange of two pairs", sw, diag(-1, -1, -1, -1, 1, 1)), ("exchanges in all three", sw, s2)):
        assert (a @ b == b @ a).all()
        proj = (np.eye(6) + a) @ (np.eye(6) + b) / 4
        assert np.linalg.matrix_rank(proj) == 0                                   # nothing still under both
        out = []
        for h in (a, b, a @ b):
            # trivial on the classes of D6: x - h x in D6 for the spinor and the vector weights
            for w in (np.ones(6) / 2, np.r_[np.ones(5), -1] / 2, e[0]):
                d = w - h @ w
                assert np.allclose(d, np.round(d)) and round(d.sum()) % 2 == 0
            v = [x for x in box if (h @ x == -x).all() and x.any()]
            v.sort(key=lambda x: x @ x)
            B = []
            for x in v:                                                         # least-norm basis: minimal determinant over the short vectors
                if np.linalg.matrix_rank(np.array([*B, x])) > len(B):
                    B.append(x)
            best = min(det([[p @ q for p in c] for q in c]) for c in itertools.combinations([x for x in v if x @ x <= 2], 4) if np.linalg.matrix_rank(np.array(c)) == 4)
            out.append((len(B), best, round((16 / best)**.5)))
        print("half turns on D6,", nm, ": (directions reversed, determinant, copies) of the three classes", out)


# ---------------------------------------------------------------- the 14 stored strings
def stored():
    import core_direct as D
    import core_second2 as S
    from nosusy_z3_class import algebra
    d = json.loads((DATA / "core_second2.json").read_text())
    tot, rows = collections.Counter(), []
    for tag in ("E6^4-E6", "A7^2 D5^2-A7", "A7^2 D5^2-D5", "A11 D7 E6-E6"):
        c = d[tag]["count"]
        for k, n in c.items():
            if k.startswith("net Q"):
                s = json.loads(k[6:])
                for z in s:
                    tot[z] += n
                rows.append((n, s))
    ns = sum(n for n, _ in rows)
    print("stored lists: strings with an SU(3) and an SU(2):", ns, "; strings in which some reading has this net number of Q:", dict(sorted(tot.items())))
    print("  only zero:", sum(n for n, s in rows if s == [0]), "; least non-zero is 3:", sum(n for n, s in rows if min([x for x in s if x] or [99]) == 3), "; 6:", sum(n for n, s in rows if min([x for x in s if x] or [99]) == 6), "; 9 or more:", sum(n for n, s in rows if 9 <= min([x for x in s if x] or [99]) < 99))
    print("  the factor 3 is written by hand in core_second2.py: this table tests the whole numbers 0, 1, 2, ..., not the 3. The next one tests the 3.")
    seen = set()
    for tag in ("A7^2 D5^2-A7", "A7^2 D5^2-D5", "A11 D7 E6-E6"):
        L = D.Lattice(tag)
        la = {t: S.labels(t) for t in set(L.T)}
        N = S.Near(L, la)
        for r in d[tag]["list"]:
            v = r["v"]
            seen.add((tag, tuple(v)))
            x = np.concatenate([D.flat(t, D.comp(t).lift(la[t][k][0]))[0] for t, k in zip(L.T, v, strict=True)])
            R, k = [], 0
            for t in L.T:
                q = D.frame(t)[0]
                R.append(np.pad(q, ((0, 0), (k, len(x) - k - q.shape[1]))))
                k += q.shape[1]
            R = np.vstack(R)
            ph = np.round(3 * R @ x).astype(int) % 3
            plane, pts = R[ph == 1], N.points(v)[0]
            al = algebra(R[ph == 0])
            cop, nets = set(), []
            for nm, s in al:
                rk = len(s)
                if nm[0] not in "AD" or rk < 2 or (nm[0] == "D" and rk != 3):
                    continue
                # cubic anomaly along a fixed direction inside the factor: 3 A(planes) + copies x A(points) = 0
                g = np.arange(1, rk + 1)**2 @ np.asarray(s)
                a, b = ((plane @ g)**3).sum(), ((pts @ g)**3).sum()
                if abs(b) > 1e-6:
                    cop.add(round(float(-3 * a / b), 6))
                else:
                    assert abs(a) < 1e-6
            for (n1, c), (n2, w) in itertools.product(al, repeat=2):
                if n1 == "A2" and n2 == "A1":
                    q = [D.net(P, c, w[:1]) if len(P) else (0, 0) for P in (plane, pts)]
                    nets.append((q[0][0] - q[0][1], q[1][0] - q[1][1]))
            nets = sorted({max(n, (-n[0], -n[1])) for n in nets})
            print("  ", tag, v, "| copies of the points from the anomalies:", sorted(cop), "| net Q / 3 of every reading (planes, points):", [tuple(int(i) for i in n) for n in nets], flush=True)
    print("  strings:", len(seen))


if __name__ == "__main__":
    {"hand": hand, "break": brk, "halves": halves, "stored": stored}[sys.argv[1]]()
