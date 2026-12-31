# ruff: noqa: E501, E741
r"""build-one31: ONE operation of order three on the planes and on matter, h = exp(2 pi i (B - L)) (report build-one31.md)

Left lattice E8 x E8 x E6 (three E8 minus the A2 of space), right lattice E6 with the turn (0,1,1,1)/3 and one left shift V, 3V in the lattice.
Massless one-handed fields, three copies each: roots with V.p = 1/3 mod 1 (unturned) and vectors of norm 2 in I* + V (turned).  Sign fixed by the anomalies.
Coordinates: E8 in its usual frame; SU(5) = e_i - e_j, i, j <= 5; colour 1-3, weak 4-5; W = Y + colour + weak weights is a root.  All numbers exact integers (V in units 1/3, vectors in units 1/6).

element : norm of h, forces left, phases of Q, u, d, L, e and which class every field lives in
strings : h in one, two, three blocks, turn on the right only
tie     : every shift of order three that separates colour from weak inside a block is h times a phase blind to SU(5)
build   : level 1, 2, 3 readings with h times a blind phase in the blocks of our forces: net content
marks   : which of the four SU(3) of each E8 the operation turns, and what is left unturned
level2  : the six readings with nine whole families of the string of h in three blocks
second N OUT : a second operation of order three, blind to our SU(5); reading N = 0, 1, 3; OUTN.json = the three-family ones
survey FILE  : can the two copies of our forces join, with D = 0 ?
best, parent, content, orders : the one that passes (18 = 7 + 7 + 4)
second_engine : the same string from the lattice A17 E7 with core_direct.py
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def e8(norm2=2, x=None):
    """vectors p = root lattice + x with |p|^2 <= norm2; x in units 1/6 -> integer array in units 1/6"""
    x = np.zeros(8, int) if x is None else np.asarray(x)
    cap, out = 36 * norm2, []
    for half in (0, 3):
        P, n, s = np.zeros((1, 0), int), np.zeros(1, int), np.zeros(1, int)
        for i in range(8):
            v = [(k, 6 * k + half + x[i]) for k in range(-6, 7) if (6 * k + half + x[i]) ** 2 <= cap]
            if not v:
                P = P[:0]
                break
            k, y = np.array(v).T
            a, b = np.nonzero(n[:, None] + (y**2)[None] <= cap)
            P, s, n = np.c_[P[a], y[b]], s[a] + k[b], n[a] + y[b] ** 2
        if len(P):
            out.append(P[(s + (4 if half else 0)) % 2 == 0])
    return np.vstack(out)


ROOTS = np.array([p for p in e8() if p @ p == 72])                       # units 1/6
assert len(ROOTS) == 240
E = np.eye(8, dtype=int)
COL, WEAK = np.array([E[0] - E[1], E[1] - E[2]]), E[3] - E[4]
Y6 = np.array([-2, -2, -2, 3, 3, 0, 0, 0])                              # 6Y on e_i: the 5 is (3, 1)_-1/3 + (1, 2)_1/2
SM = np.vstack([COL, WEAK, Y6])
W = E[3] - E[2]                                                          # Y + colour + weak weights: a root
A2 = np.array([[0, 0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 0, 1, -1]])      # the A2 removed from the third E8 (commutes with SU(5))
KIND = {"Q": (3, 2, 1), "u": (-3, 1, -4), "d": (-3, 1, 2), "L": (1, 2, -3), "e": (1, 1, 6)}


def weights(P):
    return P @ SM.T // 6 if np.all(P @ SM.T % 6 == 0) else P @ SM.T / 6


def field(col, wk, y):
    c = {3: [(1, 0), (-1, 1), (0, -1)], -3: [(0, 1), (1, -1), (-1, 0)], 1: [(0, 0)]}[col]
    return [(*a, b, y) for a in c for b in ((1, -1) if wk == 2 else (0,))]


def odd(c):
    """net content: c(w) - c(-w)"""
    out = {w: c[w] - c.get(tuple(-x for x in w), 0) for w in c}
    out.update({tuple(-x for x in w): -n for w, n in list(out.items())})
    return {w: n for w, n in out.items() if n}


FAM = odd(C(w for k in KIND.values() for w in field(*k)))
DIM = {}


def irreps(net):
    """net content in multiplets (p, q, 2T, 6Y): highest weights by peeling, positive number = left-handed"""
    net, out = C(net), C()
    def chi(p, q, t):
        c = C()
        for a in range(p + 1):
            for b in range(p - a + 1):
                for x in range(q + 1):
                    for y in range(q - x + 1):
                        z = p - a - b, q - x - y
                        c[a - b - x + y, b - z[0] - y + z[1]] += 1
        if p and q:
            for k, n in chi3(p - 1, q - 1).items():
                c[k] -= n
        return C({(*k, m): n for k, n in c.items() if n for m in range(-t, t + 1, 2)})
    def chi3(p, q):
        c = C()
        for (a, b, _), n in chi(p, q, 0).items():
            c[a, b] += n
        return c
    while any(net.values()):
        w = max((w for w, n in net.items() if n and min(w[:3]) >= 0), key=lambda w: (w[0] + w[1], w[2], w))
        n = net[w]
        out[w] += n
        for k, m in chi(*w[:3]).items():
            net[*k, w[3]] -= n * m
    return out


def net_fields(net):
    """each multiplet once, with its conjugate removed"""
    out = {}
    for (p, q, t, y), n in irreps(net).items():
        if n > 0:
            out[p, q, t, y] = n
    return out


# ---------------------------------------------------------------- shifts
def basis():
    B = np.array([[2, 0, 0, 0, 0, 0, 0, 0], *[E[i] - E[i - 1] for i in range(1, 7)], [.5] * 8])
    return np.round(6 * B).astype(int)                                   # units 1/6


def shifts(six=False):
    """V in (1/3) lattice / lattice that commute with colour and weak; six: lattice E6 = E8 minus A2.  Units 1/6 of V: 2 x (1/6 lattice vector)/6"""
    B = basis()
    if six:
        import sympy
        r = [p for p in ROOTS if not (A2 @ p).any()]
        M, B = sympy.Matrix(0, 8, []), []
        for p in r:                                                      # simple roots of E6
            if tuple(p) > (0,) * 8:
                B.append(p)
        pos = {tuple(p) for p in B}
        B = np.array([p for p in B if not any(tuple(p - q) in pos for q in B)])
        assert len(B) == 6, M
    out = []
    for k in itertools.product(range(3), repeat=len(B)):
        v3 = np.array(k) @ B                                             # 3V in units 1/6
        if (np.vstack([COL, WEAK]) @ v3 % 18 == 0).all():
            out.append(v3)
    return np.array(out)


def coset(v3, six, sign=1):
    """Counter {(norm x 9, weights): number} of I* + sign V up to norm 2; v3 = 3V in units 1/6 -> everything in units 1/18"""
    out = C()
    if not six:
        P = near(sign * v3)
    else:                                                                # projection of the E8 vectors orthogonal to the A2: |p|^2 <= 2 + 2/3
        P = near(sign * v3, 8 / 3 + .01)
        G = np.linalg.inv(A2 @ A2.T)
        a = P @ A2.T
        P3 = np.round(3 * (P - a @ G @ A2)).astype(int)
        P = np.unique(P3, axis=0)
        n = (P * P).sum(1)
        ok = n <= 2 * 54**2
        P, n = P[ok], n[ok]
        w = P @ SM.T
        assert (w % 54 == 0).all() and (9 * n % 54**2 == 0).all()
        for a, b in zip(9 * n // 54**2, w // 54, strict=True):
            out[int(a), tuple(map(int, b))] += 1
        return out
    n, w = (P * P).sum(1), P @ SM.T
    for a, b in zip(n, w, strict=True):
        assert 9 * a % 324 == 0
        out[int(9 * a // 324), tuple(int(z) if z == int(z) else float(z) for z in b / 18)] += 1
    return out


def near(v, norm=2.):
    """E8 + v/18 up to the norm, units 1/18"""
    cap, out = 324 * norm + 1e-6, []
    for half in (0, 9):
        P, n, s = np.zeros((1, 0), int), np.zeros(1, int), np.zeros(1, int)
        for i in range(8):
            k = np.arange(-9, 10)
            y = 18 * k + half + v[i]
            k, y = k[y * y <= cap], y[y * y <= cap]
            a, b = np.nonzero(n[:, None] + (y * y)[None] <= cap)
            P, s, n = np.c_[P[a], y[b]], s[a] + k[b], n[a] + y[b] ** 2
        out.append(P[s % 2 == 0])
    return np.vstack(out)


def unturned(v3, six):
    R = ROOTS if not six else np.array([p for p in ROOTS if not (A2 @ p).any()])
    ph = R @ v3 // 36                                                    # 3 V.p  (units 1/6 x 1/6)
    assert (R @ v3 % 36 == 0).all()
    return C(tuple(map(int, w)) for w in (R[ph % 3 == 1] @ SM.T // 6)), int((ph % 3 == 0).sum())


BL3 = np.array([-2, -2, -2, 0, 0, 0, 0, 0]) * 6                          # 3 (B - L) as a vector: B - L = -(2/3)(e1 + e2 + e3): quark in the spinor +1/3


def forces(R):
    """simple factors of a root system by the sizes of its connected pieces"""
    left, out = {tuple(r) for r in R}, []
    while left:
        todo, comp = [left.pop()], []
        while todo:
            a = todo.pop()
            comp.append(a)
            t = [b for b in left if np.dot(a, b)]
            left.difference_update(t)
            todo += t
        out.append((len(comp), int(np.linalg.matrix_rank(np.array(comp)))))
    names = {(240, 8): "E8", (126, 7): "E7", (72, 6): "E6", (6, 2): "SU(3)", (2, 1): "SU(2)", (20, 4): "SU(5)", (12, 3): "SU(4)", (30, 5): "SU(6)", (42, 6): "SU(7)", (56, 7): "SU(8)", (72, 8): "SU(9)", (24, 4): "SO(8)", (40, 5): "SO(10)", (60, 6): "SO(12)", (84, 7): "SO(14)"}
    return " x ".join(sorted(names[o] for o in out))


def element():
    v3 = BL3
    print("|B - L|^2 =", v3 @ v3 / 324, "; 3 V^2 =", 3 * (v3 @ v3) / 324)
    ph = ROOTS @ v3 // 36
    print("forces left in E8:", forces(ROOTS[ph % 3 == 0]), "; in E6:", forces([r for r, k in zip(ROOTS, ph, strict=True) if k % 3 == 0 and not (A2 @ r).any()]))
    m = min((p @ p for p in near(v3)), default=0) / 324
    print("least norm of E8 + V:", m, "(the standard embedding (1,1,-2)/3 has 2/3)")
    w = weights(ROOTS)
    for n, k in {**KIND, "Higgs": (1, 2, 3)}.items():
        i = [j for j, x in enumerate(w) if tuple(x) == field(*k)[0]]
        print(n, "thirds of a turn under exp(2 pi i (B - L)), and number of hidden copies:", dict(C(int(ph[j]) % 3 for j in i)))


def total(blocks):
    """blocks = [(v3, six, ours)]: net content under the diagonal of our blocks, U and T apart; None if it does not close"""
    n9 = sum(int(v @ v) for v, _, _ in blocks)
    if n9 % (324 // 9 * 6):                                              # 3 V^2 even: |3V|^2 multiple of 6
        return None
    U, T = C(), C({(0, (0, 0, 0, 0)): 1})
    for v, six, ours in blocks:
        for w, n in unturned(v, six)[0].items():
            if ours:
                U[w] += 3 * n
        c = coset(v, six)
        low = min(a for a, _ in c)
        new = C()
        for (a, w), n in T.items():
            for (b, x), m in c.items():
                if a + b <= 18:
                    new[a + b, tuple(p + q for p, q in zip(w, x, strict=True)) if ours else w] += n * m
        T = new
        assert low >= 0
    return U, C({w: 3 * n for (a, w), n in T.items() if a == 18})


def show(tag, r):
    if r is None:
        print(tag, "does not close")
        return
    U, T = r
    both = U + T
    print(f"== {tag}: unturned {sum(U.values())}, turned {sum(T.values())}")
    print("   net unturned", net_fields(odd(U)) if odd(U) else "none")
    frac = {round(w[3] / 6 + (w[0] + 2 * w[1]) / 3 + w[2] / 2, 6) % 1 for w in T}
    print("   loose charge of the turned ones (mod 1):", sorted(round(float(f), 4) for f in frac))
    if all(isinstance(z, int) for w in T for z in w):
        print("   net turned", net_fields(odd(T)) if odd(T) else "none")
        a = sum(n * w[0] ** 2 * (w[0] + 2 * w[1]) for w, n in both.items())
        print("   total net", net_fields(odd(both)), "cubic colour check", a)


def strings():
    z = np.zeros(8, int)
    show("h in one E8", total([(BL3, 0, 1), (z, 0, 0), (z, 1, 0)]))
    show("h in both E8", total([(BL3, 0, 1), (BL3, 0, 1), (z, 1, 0)]))
    show("h in the three blocks", total([(BL3, 0, 1), (BL3, 0, 1), (BL3, 1, 1)]))


def reduced(six):
    """one shift for each table (unturned content, coset): the tables decide everything"""
    out = {}
    for v in shifts(six):
        s = int(W @ v * 6 // 36) % 3                                     # W.V in thirds
        u, f = unturned(v, six)
        t = coset(v, six)
        out.setdefault((s, int(v @ v) // 36 % 6, frozenset(u.items()), frozenset(t.items())), (v, s, u, t, f))
    return list(out.values())


def tie():
    for six in (0, 1):
        n = C()
        for v in shifts(six):
            s = int(W @ v * 6 // 36) % 3
            sg = {1: 1, 2: -1, 0: 0}[s]
            sb = int(W @ BL3 * 6 // 36) % 3
            sg = 0 if s == 0 else 1 if s == sb else -1
            blind = v - sg * BL3
            su5 = np.array([E[i] - E[i + 1] for i in range(4)])
            ok = (su5 @ blind % 18 == 0).all()
            u, _ = unturned(v, six)
            net = odd(u)
            q = [net.get(field(*KIND[k])[0], 0) for k in ("Q", "u", "d", "L", "e")]
            n["SU(5) whole" if s == 0 else "separates", bool(ok), "Q + u + e = 0" if q[0] + q[1] + q[4] == 0 else "Q + u + e = other"] += 1
        print("E6" if six else "E8", dict(n))


def build():
    R8, R6 = reduced(0), reduced(1)
    print("tables of shifts, E8 and E6:", len(R8), len(R6), "by W.V in thirds", C(r[1] for r in R8), C(r[1] for r in R6))
    hid = {}
    for six, R in ((0, R8), (1, R6)):
        d = {}
        for v, _, _, t, f in R:                                          # hidden block: only norms count
            c = C()
            for (a, _), n in t.items():
                c[a] += n
            d.setdefault((int(v @ v) // 36 % 6, frozenset(c.items())), (v, c, f))
        hid[six] = list(d.values())
    print("hidden tables", len(hid[0]), len(hid[1]))
    fam = C()
    found = []
    jobs = [("level 1, E8", [(a,) for a in R8], (0,), (0, 1)), ("level 1, E6", [(a,) for a in R6], (1,), (0, 0)),
            ("level 2, E8 E8", itertools.combinations_with_replacement(R8, 2), (0, 0), (1,)), ("level 2, E8 E6", itertools.product(R8, R6), (0, 1), (0,)),
            ("level 3", ((a, b, c) for a, b in itertools.combinations_with_replacement(R8, 2) for c in R6), (0, 0, 1), ())]
    for tag, it, _, rest in jobs:
        stat = C()
        for bl in it:
            if sum(b[1] for b in bl) % 3 or not any(b[1] for b in bl):    # whole charges in the turned class; colour and weak separated
                stat["loose thirds or SU(5) whole"] += 1
                continue
            U = C()
            for b in bl:
                for w, n in b[2].items():
                    U[w] += 3 * n
            T = C({(0, (0, 0, 0, 0)): 1})
            for b in bl:
                new = C()
                for (a, w), n in T.items():
                    for (c, x), m in b[3].items():
                        if a + c <= 18:
                            new[a + c, tuple(p + q for p, q in zip(w, x, strict=True))] += n * m
                T = new
            for h in itertools.product(*[hid[s] for s in rest]):
                if (sum(int(b[0] @ b[0]) for b in bl) + sum(int(x[0] @ x[0]) for x in h)) // 36 % 6:
                    continue
                H = C({0: 1})
                for x in h:
                    new = C()
                    for a, n in H.items():
                        for c, m in x[1].items():
                            if a + c <= 18:
                                new[a + c] += n * m
                    H = new
                t = C()
                for (a, w), n in T.items():
                    if H.get(18 - a):
                        t[w] += 3 * n * H[18 - a]
                net = odd(U + t)
                q = net.get(field(*KIND["Q"])[0], 0)
                stat["closed"] += 1
                good = net == {w: q * n for w, n in FAM.items()} if q else False
                if not net:
                    stat["nothing net"] += 1
                elif good:
                    stat["whole families only", abs(q)] += 1
                    fam[tag, abs(q)] += 1
                    found.append((tag, abs(q), tuple(b[1] for b in bl), [b[0].tolist() for b in bl] + [x[0].tolist() for x in h], net_fields(odd(U)) if odd(U) else {}, net_fields(odd(t)) if odd(t) else {}))
                else:
                    ex = [k for k in irreps(net) if k[0] + k[1] > 1 or k[2] > 1]
                    stat["exotic colour sextet or larger, or weak triplet" if ex else "other net content"] += 1
        print(tag, dict(stat), flush=True)
    for f in sorted(found, key=lambda f: (f[1], f[0]))[:40]:
        print(f)


# ---------------------------------------------------------------- the six strings of level 2 and the second operation
SIX = [((0, 0, 0, -6, -6, 12, 0, 0), (3, 3, 3, -9, 9, -3, 15, 3), (3, 3, 3, -9, 9, -3, -3, -3)),
       ((0, 0, 0, -6, -6, 12, 0, 0), (-6, -6, 12, 0, 0, 0, 0, 0), (3, 3, 3, -9, 9, -3, -3, -3)),
       ((3, 3, 3, -3, -3, 9, 9, 3), (0, 0, 0, -12, 6, 6, 0, 0), (3, 3, 3, -9, 9, -3, -3, -3)),
       ((3, 3, 3, -3, -3, 9, 9, 3), (-6, -6, 12, 0, 0, 0, 0, 0), (3, 3, 3, -9, 9, -3, -3, -3)),
       ((0, 0, 0, -12, 6, 6, 0, 0), (-12, 6, 6, 0, 0, 0, 0, 0), (3, 3, 3, -9, 9, -3, -3, -3)),
       ((3, 3, 3, -9, 9, -3, 15, 3), (-12, 6, 6, 0, 0, 0, 0, 0), (3, 3, 3, -9, 9, -3, -3, -3))]
OURS = {w: k for k, f in KIND.items() for w in field(*f)[:1]} | {tuple(-x for x in field(*f)[-1]): "~" + k for k, f in KIND.items()}


def two(vs):
    """fields of a level-2 string: vectors in units 1/18 (24 coordinates), class 0 unturned, 1 turned; and the unbroken roots"""
    U, F = [], []
    for i, v in enumerate(vs):
        R = ROOTS if i < 2 else np.array([p for p in ROOTS if not (A2 @ p).any()])
        ph = R @ np.array(v) // 36 % 3
        X = np.zeros((len(R), 24), int)
        X[:, 8 * i:8 * i + 8] = 3 * R
        U.append(X[ph == 1])
        F.append(X[ph == 0])
    P = [near(np.array(v)) for v in vs[:2]]
    G = np.linalg.inv(A2 @ A2.T)
    x = near(np.array(vs[2]), 8 / 3 + .01)
    P.append(np.unique(np.round(3 * (x - x @ A2.T @ G @ A2)).astype(int), axis=0) / 3)
    T = np.zeros((1, 0))
    n = np.zeros(1)
    for p in P:
        m = (p * p).sum(1)
        a, b = np.nonzero(n[:, None] + m[None] < 648.01)
        T, n = np.c_[T[a], p[b]], n[a] + m[b]
    return np.vstack(U), T[np.abs(n - 648) < .01], np.vstack(F)


def diag(P):
    S = np.concatenate([SM, SM, 0 * SM], 1)
    return np.round(P @ S.T / 18).astype(int)


def level2():
    for n, vs in enumerate(SIX):
        U, T, F = two(vs)
        print(f"== string {n + 1}: 3V = {[(np.array(v) / 6).round(2).tolist() for v in vs]}")
        for i in range(3):
            f = F[np.any(F[:, 8 * i:8 * i + 8], 1)][:, 8 * i:8 * i + 8]
            print("   forces of block", i + 1, forces(f // 3), "rank", 8 if i < 2 else 6)
        c = {}
        for t, P in (("unturned", U), ("turned", T)):
            c[t] = C(OURS.get(tuple(w), "") for w in diag(P).tolist())
            del c[t][""]
        sg = 1 if c["unturned"]["Q"] + c["turned"]["Q"] > c["unturned"]["~Q"] + c["turned"]["~Q"] else -1
        name = (lambda k: k) if sg > 0 else (lambda k: k[1:] if k[0] == "~" else "~" + k)
        for t in c:
            print("  ", t, {name(k): 3 * v for k, v in sorted(c[t].items())})


def mark(v, i=0):
    """which of the four SU(3) of an E8 the shift v = 3V turns: colour C, L (holds the weak force), R (holds charge only), F (neutral); from the SU(3) left alone beside E6"""
    r = ROOTS[ROOTS @ np.array(v) // 36 % 3 == 0]
    for a in r:
        if (r @ a != 0).sum() == 6 and i < 2:                            # a root of a factor with six roots
            w = [tuple(x) for x in (r[r @ a != 0] @ SM.T // 6)]
            return "C" if (2, -1, 0, 0) in w else "L" if (0, 0, 2, 0) in w else "F" if set(w) == {(0, 0, 0, 0)} else "R"
    return "?"


def marks():
    n = C()
    for v in shifts():
        m = mark(v)
        u, f = unturned(v, 0)
        if f == 78:
            net = odd(u)
            n[m, int(W @ v * 6 // 36) % 3, tuple(net.get(field(*KIND[k])[0], 0) for k in ("Q", "u", "d", "L", "e"))] += 1
    print("shifts of E8 of the class of h: (turned SU(3), W.V in thirds, net unturned (Q, u, d, L, e) in each plane): number")
    for k, m in sorted(n.items()):
        print("  ", k, m)
    for i, vs in enumerate(SIX):
        print("string", i + 1, "marks", [mark(v) for v in vs[:2]])


def tables(v, six, ours):
    """for each second shift: {b: Counter(norm, weight, phase of h2)} turned, and the same with the phase of g unturned; norms x 9, phases x 18"""
    v = np.array(v)
    out = {}
    us = shifts(six) if ours else e6_all()
    X = near6 if six else near
    for u in us:
        if ours and int(W @ u * 6 // 36) % 3:
            continue
        T, U = [], []
        for b in range(3):
            y = X(b * u + v)
            q = 2 * (y @ u) - 2 * (v @ u) - b * (u @ u)                    # units 1/648
            T.append(pack(y, q, None, ours))
            p = X(b * u)
            q, g = 2 * (p @ u) - b * (u @ u), p @ v                      # 1/648, 1/324
            U.append(pack(p, q, g, ours))
        key = (int(u @ u) // 36 % 6, int(v @ u) // 36 % 3, *(frozenset(c.items()) for c in T + U))
        out.setdefault(key, (u, T, U))
    return [(k[0], k[1], *x) for k, x in out.items()]


def near6(v):
    """(E6 weights) + v/18 up to norm 2, units 1/18 (exact multiples of 1/54 kept as floats)"""
    G = np.linalg.inv(A2 @ A2.T)
    x = near(np.asarray(v), 8 / 3 + .01)
    x = np.unique(np.round(3 * (x - x @ A2.T @ G @ A2)).astype(int), axis=0) / 3
    return x[(x * x).sum(1) < 648.1]


def e6_all():
    r = [p for p in ROOTS if not (A2 @ p).any()]
    B = [p for p in r if tuple(p) > (0,) * 8]
    pos = {tuple(p) for p in B}
    B = np.array([p for p in B if not any(tuple(p - q) in pos for q in B)])
    return [np.array(k) @ B for k in itertools.product(range(3), repeat=6)]


def pack(y, q, g, ours):
    n = np.round((y * y).sum(1) / 36).astype(int)
    w = np.round(y @ SM.T / 18).astype(int) if ours else np.zeros((len(y), 4), int)
    q = np.round(q / 36).astype(int)                                     # units 1/18
    a = [n, *w.T, q % 18]
    if g is not None:
        a.append(np.round(g / 36).astype(int) % 9)                       # units 1/9
    k, m = np.unique(np.array(a).T, axis=0, return_counts=True)
    return C({tuple(map(int, x)): int(z) for x, z in zip(k, m, strict=True)})


def join(a, b, cap=18):
    out = C()
    for x, n in a.items():
        for y, m in b.items():
            if x[0] + y[0] <= cap:
                z = tuple(p + q for p, q in zip(x, y, strict=True))
                out[z[:5] + (z[5] % 18,) + tuple(t % 9 for t in z[6:])] += n * m
    return out


BASE = np.array([31 * 31 * 101, 31 * 101, 101, 1])                       # one integer for a weight; additive


def arr(c):
    k = np.array(list(c))
    return k[:, 0], k[:, 1:5] @ BASE, k[:, 5], (k[:, 6] if k.shape[1] > 6 else 0 * k[:, 0]), np.array(list(c.values()))


def fast(a, b):
    """convolution grouped as {(norm, phase, phase of g): (codes, numbers)}"""
    i, j = np.nonzero(a[0][:, None] + b[0][None] <= 18)
    n, w, q, g, m = a[0][i] + b[0][j], a[1][i] + b[1][j], (a[2][i] + b[2][j]) % 18, (a[3][i] + b[3][j]) % 9, a[4][i] * b[4][j]
    h = (n * 18 + q) * 9 + g
    o = np.argsort(h, kind="stable")
    h, w, m = h[o], w[o], m[o]
    cut = np.r_[0, np.flatnonzero(np.diff(h)) + 1, len(h)]
    return {(int(h[x]) // 162, int(h[x]) // 9 % 18, int(h[x]) % 9): (w[x:y], m[x:y]) for x, y in itertools.pairwise(cut)}


def second(which="0", out=""):
    """the string of h in three blocks with a second operation of order three, blind to SU(5) in each of our two blocks (reading `which`)"""
    vs = SIX[int(which)]
    t1, t2, t3 = tables(vs[0], 0, 1), tables(vs[1], 0, 1), tables(vs[2], 1, 0)
    print("reading", int(which) + 1, [mark(v) for v in vs[:2]], "tables", len(t1), len(t2), len(t3), flush=True)
    code = lambda w: int(np.array(w) @ BASE)                              # noqa: E731
    fam = {code(w): n for w, n in FAM.items()}
    q0 = code(field(*KIND["Q"])[0])
    a1, a2, a3 = ([[arr(c) for c in x[3] + x[4]] for x in t] for t in (t1, t2, t3))
    stat, keep = C(), []
    for i, j in itertools.product(range(len(t1)), range(len(t2))):
        x, y = t1[i], t2[j]
        pre = None
        for k, z in enumerate(t3):
            if (x[0] + y[0] + z[0]) % 6 or (x[1] + y[1] + z[1]) % 3:
                continue
            if pre is None:
                pre = [fast(a, b) for a, b in zip(a1[i], a2[j], strict=True)]
                al = np.unique(np.concatenate([c for d in pre for c, _ in d.values()]))
                al = np.unique(np.r_[al, -al])
                f = np.array([fam.get(int(c), 0) for c in al])
                iq = np.searchsorted(al, q0)
                inall = len([c for c in al if int(c) in fam]) == len(fam)
                pre = [{h: np.bincount(np.searchsorted(al, c), m, len(al)) for h, (c, m) in d.items()} for d in pre]
                pre = [{h: v - v[::-1] for h, v in d.items()} for d in pre]
            for tau in range(3):
                part = [np.zeros(len(al)), np.zeros(len(al))]
                for s in range(6):
                    turned, b = s < 3, s % 3
                    for n, _, q, g, m in zip(*a3[k][s], strict=True):
                        for gg in (0,) if turned else (int(3 - 3 * tau * b - g) % 9,):
                            v = pre[s].get((18 - int(n), int(6 * tau * turned - q) % 18, gg))
                            if v is not None:
                                part[turned] += 3 * int(m) * v
                net = part[0] + part[1]
                if not net.any():
                    stat["nothing net"] += 1
                elif inall and (net == net[iq] * f).all():
                    stat["whole families", int(abs(net[iq]))] += 1
                    keep.append((int(abs(net[iq])), i, j, k, tau, int(part[0][iq]), int(part[1][iq])))
                else:
                    stat["other"] += 1
    print("  ", dict(stat), flush=True)
    keep.sort()
    if out:
        import json
        json.dump([[vs, [[int(c) for c in t[l][2]] for t, l in ((t1, i), (t2, j), (t3, k))], tau] for q, i, j, k, tau, _, _ in keep if q == 3], open(f"{out}{which}.json", "w"))
    for q, i, j, k, tau, a, b in keep[:3]:
        print("  ", q, "families; net Q unturned, turned:", a, b, "; tau", tau, "3U =", [(np.array(t[l][2]) / 6).round(2).tolist() for t, l in ((t1, i), (t2, j), (t3, k))])


class Two:
    """string of h (vs) with a second shift us and torsion tau: all massless one-handed fields; vectors in units 1/18, 24 coordinates"""

    def __init__(self, vs, us, tau):
        vs, us = [np.array(v) for v in vs], [np.array(u) for u in us]
        self.V, self.Us, self.tau = np.concatenate(vs), np.concatenate(us), tau
        S = []
        for turned in (0, 1):
            for b in range(3):
                T, n = np.zeros((1, 0)), np.zeros(1)
                for i in range(3):
                    y = (near6 if i == 2 else near)(b * us[i] + turned * vs[i])
                    m = (y * y).sum(1)
                    a, c = np.nonzero(n[:, None] + m[None] < 648.01)
                    T, n = np.c_[T[a], y[c]], n[a] + m[c]
                T = T[np.abs(n - 648) < .01]
                q = T @ self.Us - turned * (self.V @ self.Us) - b * (self.Us @ self.Us) / 2
                q = np.round(q / 108 - turned * tau).astype(int)            # thirds (324 = one turn)
                T = T[q % 3 == 0]
                if turned:
                    S.append((T, np.ones(len(T), int), np.full(len(T), b)))
                else:                                                    # unturned vectors must be in the lattice proper: E6 roots, not weights (norm test: weights glue to the right side)
                    k = np.round(3 * (T - b * self.Us) @ self.glue() / 324).astype(int) % 3
                    T = T[k == 0]
                    g = np.round((T @ self.V) / 108 + tau * b).astype(int) % 3
                    S.append((T[g == 1], np.zeros((g == 1).sum(), int), np.full((g == 1).sum(), b)))
                    S.append((T[g == 0], np.full((g == 0).sum(), -1), np.full((g == 0).sum(), b)))
        P, k, b = (np.concatenate([s[i] for s in S]) for i in range(3))
        self.R = P[k < 0]
        self.P, self.k, self.b = P[k >= 0], k[k >= 0], b[k >= 0]
        self.j = np.where(self.k > 0, self.points(), 0)
        self.D = diag(self.P)

    @staticmethod
    def glue():
        """a weight of E6 that is not a root: tells the three classes apart"""
        G = np.linalg.inv(A2 @ A2.T)
        p = next(p for p in 3 * ROOTS if (A2 @ p).any())
        return np.r_[np.zeros(16), p - p @ A2.T @ G @ A2]

    def points(self):
        """class (0, 1, 2) of the three points at which a turned field lives: pairing of y - V' with a vector of I'* that is not in I'"""
        one = [np.r_[np.zeros(8 * i), 3 * r, np.zeros(16 - 8 * i)] for i in (0, 1) for r in ROOTS]
        z = np.zeros(24)
        m = lambda x: abs(x / 324 - round(x / 324)) < 1e-6                # noqa: E731
        u = next(self.Us + a + b for a in (z, *one[:240]) for b in (z, *one[240:]) if m((self.Us + a + b) @ (self.Us + a + b) / 2))
        v = next(self.V + a + b for a in (z, *one[:240]) for b in (z, *one[240:]) if m((a + b) @ u - 108 * self.tau) and m(3 * (self.V + a + b) @ u))
        g = next(self.glue() + a + b for a in (z, *one[:240]) for b in (z, *one[240:]) if m((self.glue() + a + b) @ u))
        q = 3 * (self.P - v) @ g / 324
        assert np.abs(q - np.round(q))[self.k > 0].max() < 1e-6
        return np.round(q).astype(int) % 3

    def flat(self):
        """neutral fields that can be on together with D = 0 for every commuting charge (weak coupling sign of the anomalous one included)"""
        from scipy.optimize import linprog
        N = np.flatnonzero(~self.D.any(1))
        a = self.P.sum(0) / 18
        an = np.abs(a).max() > 1e-6
        n = len(N)
        if not n:
            return N, an
        c = np.r_[np.zeros(n), -np.ones(n), 0]
        A = np.c_[self.P[N].T / 18, np.zeros((24, n)), a if an else np.zeros(24)]
        r = linprog(c, A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)], b_ub=np.zeros(n), A_eq=A, b_eq=np.zeros(24), bounds=[(0, None)] * n + [(0, 1)] * n + [(1 if an else 0, None)], method="highs")
        return (N[r.x[:n] > 1e-7] if r.status == 0 else None), an

    def direct(self, on=()):
        """allowed first-order products: triples of indices i in A, j in B, k in H with charges adding to zero and the class rule"""
        key = {}
        for i, p in enumerate(self.P):
            key.setdefault((int(self.k[i]), int(self.j[i]), *np.round(p * 3).astype(int)), []).append(i)
        return key

    def third(self, key, i, j):
        """partners that close i x j at first order"""
        if self.k[i] != self.k[j]:
            return []
        c = -(self.j[i] + self.j[j]) % 3
        return key.get((int(self.k[i]), int(c) if self.k[i] else 0, *np.round(-3 * (self.P[i] + self.P[j])).astype(int)), [])


def names(M):
    lab = [OURS.get(tuple(w), "") for w in M.D.tolist()]
    c = C(lab)
    return lab if c["Q"] > c["~Q"] else [(x[1:] if x[0] == "~" else "~" + x) if x else "" for x in lab]


def survey(path):
    """the three-family strings of `second`: forces joined or not, D = 0, extra pairs, first-order masses"""
    import json
    seen, stat = {}, C()
    for vs, us, tau in json.load(open(path)):
        M = Two(vs, us, tau)
        lab = names(M)
        cnt = {t: C(x for x, k in zip(lab, M.k, strict=True) if x and k == t) for t in (0, 1)}
        ad = C(tuple(w) for w in M.D.tolist())
        sig = (len(M.R), tuple(sorted(cnt[0].items())), tuple(sorted(cnt[1].items())), ad[0, 0, 0, 0])
        if sig in seen:
            continue
        a, x = M.P.sum(0), np.random.default_rng(1).normal(size=(3, 24))
        x[:, 21:] = x[:, 21:].mean(1)[:, None]                             # orthogonal to the removed A2
        cub = ((M.P @ x.T) ** 3).sum(0), (x @ a) * (x * x).sum(1) * 324
        assert np.abs(cub[0] - cub[1] * (cub[0][0] / cub[1][0] if np.abs(a).max() > .01 else 0)).max() < 1e-6 * np.abs(M.P).max() ** 3 * len(M.P), cub
        on, an = M.flat()
        s1 = [np.concatenate([np.vstack([COL, WEAK]), np.zeros((3, 16))], 1) for _ in "a"][0]
        ok = on is not None and len(on)
        jc = bool(ok and (M.P[on] @ s1[:2].T).any())
        jw = bool(ok and (M.P[on] @ s1[2:].T).any())
        rank = int(np.linalg.matrix_rank(M.P[on])) if ok else 0
        seen[sig] = (jc, jw, rank, an, us, tau)
        stat["colour joined" if jc else "", "weak joined" if jw else "", "D = 0" if ok else ""] += 1
        if jc and jw:
            print("forces", len(M.R) + 22, "broken rank", rank, "anomalous" if an else "", {t: {k: 3 * v for k, v in sorted(c.items())} for t, c in cnt.items()}, "neutral", ad[0, 0, 0, 0], "3U", us, tau, flush=True)
    print(path, "different", len(seen), dict(stat))


BEST = (SIX[0], [[6, 6, -12, 6, 6, 0, 0, 0], [24, 6, 6, 6, 6, 12, 6, 6], [0, 6, -6, 0, 0, 0, 0, 0]], 0)


def simple_factors(M):
    """[(name, simple roots, index in units 1/18)] of the unbroken forces"""
    R = np.round(M.R).astype(int)
    t = np.random.default_rng(3).normal(size=24)
    pos = R[R @ t > 0]
    S = {tuple(p) for p in pos}
    simple = [p for p in pos if not any(tuple(p - q) in S for q in pos)]
    left, out = list(range(len(simple))), []
    while left:
        comp, todo = [], [left.pop(0)]
        while todo:
            a = todo.pop()
            comp.append(a)
            nb = [b for b in left if simple[a] @ simple[b]]
            left = [b for b in left if b not in nb]
            todo += nb
        s = np.array([simple[i] for i in comp])
        n = int((np.abs(R @ np.linalg.pinv(s) @ s - R).max(1) < 1e-6).sum())
        out.append(({2: "SU(2)", 6: "SU(3)", 12: "SU(4)", 20: "SU(5)", 30: "SU(6)", 42: "SU(7)", 72: "E6", 24: "SO(8)", 40: "SO(10)"}.get(n, str(n)), s))
    return sorted(out, key=lambda x: -len(x[1]))


def best():
    """the string with h and a blind second operation in which both copies of our forces can join: content by representations"""
    M = Two(*BEST)
    F, lab = simple_factors(M), names(M)
    print("forces:", " x ".join(f for f, _ in F), "x U(1)^", 22 - sum(len(s) for _, s in F), "; fields", len(M.P), "unturned, turned:", int((M.k == 0).sum()), int((M.k == 1).sum()), "(times three)")
    for f, s in F:
        d = s @ np.concatenate([SM, SM, 0 * SM], 1).T // 18
        print("  ", f, "in blocks", [i + 1 for i in range(3) if s[:, 8 * i:8 * i + 8].any()], "our weights of its simple roots", d.tolist())
    a = M.P.sum(0) / 18
    print("trace of the charges (times three):", np.round(3 * a, 3).tolist(), "anomalous" if np.abs(a).max() > 1e-6 else "no anomalous charge")
    dyn = [np.round(M.P @ s.T / 324).astype(int) for _, s in F]
    groups = {}
    for i in range(len(M.P)):
        if all((d[i] >= 0).all() for d in dyn):
            groups.setdefault((int(M.k[i]), int(M.j[i]), tuple(tuple(map(int, d[i])) for d in dyn)), []).append(i)
    allr = {}
    for i in range(len(M.P)):                                            # content of ours by orbits: walk down with the simple roots
        allr[tuple(np.round(3 * M.P[i]).astype(int)), int(M.k[i]), int(M.j[i])] = i
    for g, idx in sorted(groups.items()):
        for h in idx:
            mem, todo = {h}, [h]
            while todo:
                x = todo.pop()
                for r in M.R:
                    y = allr.get((tuple(np.round(3 * (M.P[x] - r)).astype(int)), int(M.k[x]), int(M.j[x])))
                    if y is not None and y not in mem:
                        mem.add(y)
                        todo.append(y)
            c = C(lab[m] for m in mem if lab[m])
            z = sum(not M.D[m].any() for m in mem)
            print("  ", "turned" if g[0] else "unturned", "points", g[1], "dim", len(mem), " ".join(f"{f}{list(x)}" for (f, _), x in zip(F, g[2], strict=True) if any(x)), "|", dict(sorted(c.items())), "neutral", z)
    on, an = M.flat()
    rk = int(np.linalg.matrix_rank(M.P[on]))
    print("D = 0 with", len(on), "neutral fields on; rank broken", rk, "of 22")
    K = np.linalg.svd(np.vstack([M.P[on], np.concatenate([np.zeros((2, 21)), [[1, -1, 0], [0, 1, -1]]], 1)]))[2][rk + 2:]
    left = [r for r in M.R if not (M.P[on] @ r).any() or np.abs(K.T @ K @ r - r).max() < 1e-6]
    print("root vectors that commute with every value:", len(left))
    key = M.direct()
    n = C()
    for t, (x, y, z) in {"up Q u ~L": ("Q", "u", "~L"), "down Q d L": ("Q", "d", "L"), "lepton L e L": ("L", "e", "L")}.items():
        n[t] = sum(1 for i, j, k in triples(M, key, x, y, z))
    print("first-order products (weights):", dict(n))


def comps(M, k):
    """indices of all components of the Standard-Model multiplet k (names in the family orientation)"""
    lab = [OURS.get(tuple(w), "") for w in M.D.tolist()]
    c = C(lab)
    s = 1 if c["Q"] > c["~Q"] else -1
    if k[0] == "~":
        s, k = -s, k[1:]
    w = {tuple(s * x for x in f) for f in field(*KIND[k])}
    return [i for i, d in enumerate(M.D.tolist()) if tuple(d) in w]


def triples(M, key, x, y, z):
    Z = set(comps(M, z))
    for i, j in itertools.product(comps(M, x), comps(M, y)):
        for k in M.third(key, i, j):
            if k in Z:
                yield i, j, k


def parent():
    """the string without the turn and with the same lattice: SU(18) x SU(6); what the operation does on it"""
    M = Two(*BEST)
    R = np.round(np.vstack([M.R, M.P[M.k == 0], -M.P[M.k == 0]])).astype(int)
    M2 = type("X", (), {"R": R})
    F = simple_factors(M2)
    print("roots before the operation:", len(R), [(len(s), s.shape[0]) for _, s in F])
    G = simple_factors(M)
    for _, s in F:
        q = [g for g, t in G if np.abs(t @ np.linalg.pinv(s) @ s - t).max() < 1e-6]
        print("  factor of rank", len(s), "roots", int((np.abs(R @ np.linalg.pinv(s) @ s - R).max(1) < 1e-6).sum()), "->", q)
    # our four charges and the shift: the sum over the two copies does not see the operation
    S = np.concatenate([SM, SM, 0 * SM], 1)
    Wd = np.concatenate([W, W, 0 * W])
    print("W.V (thirds) in copy 1, copy 2, both:", [int(round(float(x @ M.V) / 6)) % 3 for x in (np.r_[W, 0 * W, 0 * W], np.r_[0 * W, W, 0 * W], Wd)], "levels", [int(S[0] @ S[0]) // 2, int(S[2] @ S[2]) // 2, float(2 * (S[3] / 6) @ (S[3] / 6))])


def content():
    """every multiplet of our forces, all copies: unturned and turned"""
    M = Two(*BEST)
    for t in (0, 1):
        c = C(tuple(w) for w in M.D[M.k == t].tolist())
        print("turned" if t else "unturned", {k: 3 * n for k, n in sorted(irreps(c).items())})


def orders(top="5", limit="50"):
    """least number of neutral values in the up, down and lepton masses, with the integer programme of asym_planes2_orders.py"""
    import time

    from asym_planes2_orders import Orders
    M = Two(*BEST)
    on, _ = M.flat()
    f = lambda i, a: (M.P[i] / 18, int(M.j[i]) if M.k[i] else -1, a)       # noqa: E731
    o = Orders([f(i, a) for i in on for a in range(3)], int(top))
    t0 = time.time()
    for tag, (x, y, z) in {"up": ("Q", "u", "~L"), "down": ("Q", "d", "L"), "lepton": ("L", "e", "L")}.items():
        res = C()
        A, B, H = (comps(M, k) for k in (x, y, z))
        i = A[0] if tag != "lepton" else None
        for i in (A[:1] if tag != "lepton" else B[:1]):
            for j in (B if tag != "lepton" else A):
                for k in H:
                    if (M.D[i] + M.D[j] + M.D[k]).any() or (tag == "lepton" and k <= j):
                        continue
                    best = None
                    for c in itertools.product(range(3), repeat=2):
                        if time.time() - t0 > float(limit):
                            break
                        n = o([f(i, 0), f(j, c[0]), f(k, c[1])])
                        if n is not None and n >= 0 and (best is None or n < best):
                            best = n
                    res[" ".join(f"T{M.j[q]}" if M.k[q] else "U" for q in (j, k)) + f": {best}"] += 1
        print(tag, dict(res), round(time.time() - t0), "s", flush=True)


def second_engine():
    """the same string built from the lattice of SU(18) x E7 minus the A2 of space, with the older programmes core_direct.py and core_second2.py"""
    import core_direct as D
    import core_second2 as S2
    from nosusy_z3_class import algebra
    tag = next(t for t in D.ALL if t.startswith("A17") and t.endswith("-E7"))
    L = D.Lattice(tag)
    la = {t: S2.labels(t) for t in set(L.T)}
    _, raw = S2.shifts(L, la, False)
    fr = [D.frame(t)[0] for t in L.T]
    size = {t: [len(D.frame(t)[0]) - int((np.abs(3 * D.frame(t)[0] @ (y := D.flat(t, D.comp(t).lift(k[0]))[0]) - 3 * np.round(D.frame(t)[0] @ y)) > .01).sum()) for k in la[t]] for t in la}
    want = {"A17": 42 + 42 + 12, "A5": 12}
    raw = [v for v in raw if all(size[t][k] == want[t] for t, k in zip(L.T, v, strict=True))]
    N, seen = S2.Near(L, la), C()
    for v in raw:
        x = np.concatenate([D.flat(t, D.comp(t).lift(la[t][k][0]))[0] for t, k in zip(L.T, v, strict=True)])
        R, k = [], 0
        for r in fr:
            R.append(np.pad(r, ((0, 0), (k, len(x) - k - r.shape[1]))))
            k += r.shape[1]
        R = np.vstack(R)
        ph = np.round(3 * R @ x).astype(int) % 3
        T, _ = N.points(v)
        P = np.vstack([R[ph == 1], T])
        al = algebra(R[ph == 0])
        com = C()
        for _, s in al:
            d = np.round(P @ s.T).astype(int)
            com[tuple(sorted(C(tuple(sorted(map(abs, z))) for z in d.tolist()).items()))] += 1
        seen["+".join(sorted(n for n, _ in al)), int((ph == 0).sum()), int((ph == 1).sum()), len(T), str(sorted(com))] += 1
    print(tag, "shifts with this breaking", len(raw))
    M = Two(*BEST)
    com = C()
    for _, s in simple_factors(M):
        d = np.round(M.P @ s.T / 324).astype(int)
        com[tuple(sorted(C(tuple(sorted(map(abs, z))) for z in d.tolist()).items()))] += 1
    mine = str(sorted(com))
    for k, n in seen.items():
        print("  ", k[:4], "times", n, "; same table of weights as ours:", k[4] == mine)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
