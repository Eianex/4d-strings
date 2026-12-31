# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-half6: an operation of order two on the six-family sister of M65, and a third one of order three on M65 and on the sister (report build-half6.md)

Order two
turns      : the symmetries of the right-moving E6 of order two against the two turns of order three
half_turn  : can a half turn of two planes keep the lock of the top and the hypercharge?
halves     : where the families of M65 and of the SO(8) x SU(3) sister live, class by class and copy by copy
shifts     : every left shift of order two on the sister that keeps our forces and both hidden ones whole (complete list)
Order three: shift V3 on the hidden E8 and on the block of copy 2, together with the translation (1,0,0)/3 of the three planes
base       : the program without the third operation gives back M65 and the sister
third_m65, third_sister : the complete list: net families, joins, hidden forces, anomalies
two_forces I "SU(3)xSU(4)" : hidden matter of the strings with three families, both joins and those hidden forces (I = 53 M65, 70 sister)
fields I J E12 E13 E23 : one string: 22 charges, D = 0, order-two symmetries
photon I J E12 E13 E23 : its parities with all hidden matter paired: the extra U(1) and the top
room       : can the three forces meet with the pairs of these strings?
Run: OLD=<folder with the old scripts, for room> PYTHONPATH=<repo>/src:. python build_half6.py <command>
"""
import collections
import functools
import itertools
import sys
import time

import build_onetop as T
import numpy as np
from build_planefam import (
    CT,
    KIND,
    R6,
    ROOTS,
    SM,
    V1A,
    E,
    F,
    fix,
    forces,
    keep,
    locks,
    pairs,
    sep,
)

C = collections.Counter
NEG = lambda z: tuple(-x for x in z)


def turns():
    """W(E6) on the root lattice; planes = three orthogonal A2"""
    R = R6 / 2.0; B = [r for r in R if tuple(r) > (0,) * 8]; pos = {tuple(r) for r in B}; simple = np.array([r for r in B if not any(tuple(r - q) in pos for q in B)])
    Gi = np.linalg.inv(simple @ simple.T)
    gen = [np.round((simple - np.outer(simple @ a, a)) @ simple.T @ Gi).astype(np.int8) for a in simple]
    seen, new = {np.eye(6, dtype=np.int8).tobytes()}, [np.eye(6, dtype=np.int8)]; W = list(new)
    while new:
        nx = []
        for w in new:
            for g in gen:
                m = (w @ g).astype(np.int8)
                if (k := m.tobytes()) not in seen: seen.add(k); nx.append(m)
        W += nx; new = nx
    W = np.array(W, dtype=int); I = np.eye(6, dtype=int); tr = np.trace(W, axis1=1, axis2=2); W3 = np.array([x for x, c in zip(W, tr, strict=True) if c == -3 and (x @ x @ x == I).all()])
    t = W3[0]; cen = W[((W @ t) == (t @ W)).all((1, 2))]
    w = next(x for x in cen if (x @ x @ x == I).all() and np.trace(x) == 0 and np.trace(x @ t) == 0 and np.trace(x @ t @ t) == 0 and np.linalg.matrix_rank(x - I) == 4)
    inv = [x for x in cen if (x @ x == I).all() and (x != I).any()]; wi = w @ w; grp = {tuple((wi @ np.linalg.matrix_power(t, k)).ravel()) for k in range(3)}
    print("W(E6)", len(W), "; commute with the turn (1,1,1)/3:", len(cen), "; of order two among them", len(inv), "with trace", dict(C(int(np.trace(x)) for x in inv)))
    print("   of those, commute with (0,1,2)/3 too:", sum((x @ w == w @ x).all() for x in inv), "; send it to its inverse up to the first turn:", sum(tuple((x @ w @ x).ravel()) in grp for x in inv))
    print("   det(1 - t) =", round(np.linalg.det(I - t)), "is odd: no translation of order two of the right side is fixed by t")


def half_turn():
    """the nine half turns send (0,1,2)/3 to its inverse: is there a symmetry of the first E8 that fixes our forces and hypercharge, keeps V1 and inverts V2 up to V1?"""
    ours = 2 * SM[:3]; six = np.array([r for r in ROOTS if not (ours @ r).any()]); refl = [np.eye(8) - np.outer(r, r) / 4 for r in six if tuple(r) > (0,) * 8]
    seen, new = {}, [np.eye(8)]
    while new:
        nx = []
        for g in new:
            if (k := np.round(4 * g).astype(int).tobytes()) not in seen: seen[k] = g; nx += [g @ r for r in refl]
        new = nx
    W = list(seen.values()); B = basis8() / 2.0; inL = lambda x: np.allclose(B @ x, np.round(B @ x))
    a = [g for g in W if inL((g @ V1A - V1A) / 18)]; y = [g for g in W if np.allclose(g @ SM[3], SM[3])]; ay = [g for g in a if any(g is z for z in y)]
    print("forces", forces(six), "commute with colour and weak; its symmetries", len(W), "; keep V1", len(a), "; keep the hypercharge", len(y), "; both", len(ay))
    for k, v in enumerate(locks()):
        inv = [sum(any(inL((g @ v + v + m * V1A) / 18) for m in range(3)) for g in G) for G in (a, ay)]
        print("   lock", k, "separation of colour and weak", sep(v), "; invert V2 up to V1:", inv[0], "; and keep the hypercharge:", inv[1])


# ---- shifts in units 1/36, vectors in units 1/108
@functools.cache
def near(v):
    out = []
    for half in (0, 18):
        P, n, s = np.zeros((1, 0), int), np.zeros(1, int), np.zeros(1, int)
        for i in range(8):
            k = np.arange(-40, 41); y = 36 * k + half + v[i]; cap = 1296 * NORM + 1e-6; k, y = k[y * y <= cap], y[y * y <= cap]
            a, b = np.nonzero(n[:, None] + (y * y)[None] <= cap); P, s, n = np.c_[P[a], y[b]], s[a] + k[b], n[a] + y[b] ** 2
        out.append(P[s % 2 == 0])
    return np.vstack(out)


NORM = 2 + 2 / 3 + 0.01
G2 = np.array([[2, 1], [1, 2]])


@functools.cache
def vecs(v, six):
    P = near(v)
    if not six: P = P[(P**2).sum(1) <= 2592]; return 3 * P, 0 * P[:, 0]
    a = P @ F.T // 36; P = 3 * P - 36 * (a @ G2 @ F); P, i = np.unique(P, axis=0, return_index=True); c = (a[i] @ [1, 2]) % 3; ok = (P**2).sum(1) <= 2 * 108**2
    return P[ok], c[ok]


@functools.cache
def table(b, g, v3, k, h, ch):
    """block b of the class g + k v3: distinct (norm, weights, 3 (p - g).h mod 3, class, 2 (p - g).v3 mod 2) with their number"""
    s = tuple(x + k * y for x, y in zip(g, v3, strict=True)); P, c = vecs(s, b == 2); d = P - 3 * np.array(g)
    q, z = d @ np.array(h), d @ np.array(v3)                              # units 1/(108 x 36)
    assert (q % 1296 == 0).all() and (z % 1944 == 0).all()
    w = P @ np.array(ch).T if ch else np.zeros((len(P), 0), int)
    X = np.c_[(P**2).sum(1), w, q // 1296 % 3, c, z // 1944 % 2]
    U, n = np.unique(X, axis=0, return_counts=True); return U, n


def sector(g, V3, h, k, n3):
    """states of norm 2 of the class g + k V3 kept by V3: {(weights of copy 1, weights of copy 2): Counter[(q, class)]}"""
    ch = [tuple(map(tuple, CH[b])) for b in range(3)]; tb = [table(b, tuple(g[b]), tuple(V3[b]), k, tuple(h[b]), ch[b]) for b in range(3)]
    want, out = (k * n3) % 2, collections.defaultdict(C); two = 2 * 108**2
    mid = collections.defaultdict(list)
    for x, m in zip(tb[1][0].tolist(), tb[1][1].tolist(), strict=True): mid[x[0]].append((x[1:-3], *x[-3:], m))
    A = [(x[0], tuple(x[1:-3]), *x[-3:], m) for x, m in zip(tb[0][0].tolist(), tb[0][1].tolist(), strict=True)]; Z = collections.defaultdict(list)
    for x, m in zip(tb[2][0].tolist(), tb[2][1].tolist(), strict=True): Z[x[0]].append((tuple(x[1:-3]), *x[-3:], m))
    for n0, w0, q0, _c0, z0, m0 in A:
        for n1, L1 in mid.items():
            if n0 + n1 > two or two - n0 - n1 not in Z: continue
            for _, q1, _c1, z1, m1 in L1:
                for w2, q2, c2, z2, m2 in Z[two - n0 - n1]:
                    if (z0 + z1 + z2) % 2 == want: out[w0, w2][(q0 + q1 + q2) % 3, c2] += m0 * m1 * m2
    return out


CH = [SM, np.zeros((0, 8), int), SM]


def dot3(a, b): s = sum(int(np.dot(x, y)) for x, y in zip(a, b, strict=True)); assert s % 432 == 0; return s // 432


def count(V1, V2, V3, parts=False):
    """net content per class for the three phases: list of {(copy 1, copy 2): number}, left minus right.  V in units 1/36, 3 V1, 3 V2 in the new lattice"""
    n3 = sum(int(np.dot(x, x)) for x in V3); assert n3 % 1296 == 0; n3 //= 1296
    ks = (0, 1) if any(np.any(x) for x in V3) else (0,); O = [np.zeros(8, int)] * 3; res = []
    x12 = dot3(V1, V2) // 2
    U = C()
    for k in ks:
        for w, c in sector(O, V3, V1, k, n3).items():
            U[w] += c[1, 0]
    secs = [sector(V1, V3, V2, k, n3) for k in ks]; tw = []
    for a in range(3):
        g = [V2[b] + a * V1[b] for b in range(3)]; half = dot3(g, V1); assert dot3(g, g) % 2 == 0 and half % 2 == 0; tw.append((half, [sector(g, V3, V1, k, n3) for k in ks]))
    for tor in range(3):
        p = {"U": U, "t": C()}
        for s in secs:
            for w, c in s.items():
                for (q, cl), m in c.items(): p["t"][w] += m * (1 if cl else 3 * ((q + x12 + tor) % 3 == 0))
        for a, (half, ss) in enumerate(tw):
            r = C()
            for s in ss:
                for w, c in s.items():
                    for (q, _), m in c.items(): r[w] += m * (0, 1, -1)[(q + half // 2 - tor) % 3]
            p["w" + "t" * a] = r
        res.append(p)
    return res


def nets(p):
    """net families of the sum of the two copies, and of each copy alone, per class"""
    out = {}
    for nm, c in p.items():
        d = {"sum": C(), "1": C(), "2": C(), "1+2": C()}
        for (a, b), m in c.items():
            s = tuple((x + y) // 108 for x, y in zip(a, b, strict=True))
            if any((x + y) % 108 for x, y in zip(a, b, strict=True)): continue
            d["sum"][s] -= m; d["1" if not any(b) else "2" if not any(a) else "1+2"][s] -= m
        out[nm] = {k: tuple(x[z] - x[NEG(z)] for z in KIND.values()) for k, x in d.items()}
    return out


def sister(i=70, t=0):
    P8 = pairs(False); S2 = T.second(True, 2)[0]; LL = [v for v in locks() if sep(v) == 1]; h, c2 = P8[i], S2[28]
    for k in (0, 1):
        V1, V2 = [V1A, h[0], c2[0]], [LL[k], h[1], c2[1]]
        if all(sum(int(x @ y) for x, y in zip(p, q, strict=True)) % 216 == 0 for p, q in ((V1, V1), (V2, V2), (V1, V2))): return V1, fix(V1, V2)
    raise ValueError


def halves():
    for i, nm in ((53, "M65 and content 24"), (70, "SO(8) x SU(3) sister")):
        V1, V2 = sister(i); print(nm, forces(keep(V1[1], V2[1], ROOTS)))
        for t, p in enumerate(count([2 * x for x in V1], [2 * x for x in V2], [np.zeros(8, int)] * 3)):
            n = nets(p); print("  phase", t, "net (Q,u,d,L,e)", tuple(sum(x["sum"][z] for x in n.values()) for z in range(5)), {c: {k: v for k, v in x.items() if any(v) and k != "sum"} for c, x in n.items() if any(any(v) for v in x.values())})


def basis8():
    return np.array([[4, 0, 0, 0, 0, 0, 0, 0], *[2 * (E[j] - E[j - 1]) for j in range(1, 7)], [1] * 8])   # E8, units 1/2


def shifts():
    t0 = time.time(); V1, V2 = sister(); B8 = basis8(); r6 = [p for p in R6 if tuple(p) > (0,) * 8]; pos = {tuple(p) for p in r6}; B6 = np.array([p for p in r6 if not any(tuple(p - q) in pos for q in r6)])
    L = [np.vstack([np.eye(8, dtype=int) @ B8 if b == 0 else np.zeros((8, 8), int), B8 if b == 1 else np.zeros((8, 8), int), B6 if b == 2 else np.zeros((6, 8), int)]) for b in range(3)]
    H = [np.array([x for x in ROOTS if any((x == s * 2 * y).all() for y in SM[:3] for s in (1,))]), keep(V1[1], V2[1], ROOTS), np.array([2 * y for y in SM[:3]])]
    hid = H[1]; M = np.vstack([np.vstack([(L[b] @ r) // 4 % 2 for r in H[b]]) for b in range(3)])          # rows: conditions on the 22 coefficients mod 2
    assert all(((L[b] @ r) % 4 == 0).all() for b in range(3) for r in H[b])
    piv, A = [], M.copy() % 2; row = 0
    for c in range(22):
        p = next((r for r in range(row, len(A)) if A[r, c]), None)
        if p is None: continue
        A[[row, p]] = A[[p, row]]
        for r in range(len(A)):
            if r != row and A[r, c]: A[r] ^= A[row]
        piv.append(c); row += 1
    free = [c for c in range(22) if c not in piv]; ker = []
    for f in free:
        x = np.zeros(22, int); x[f] = 1
        for r, c in enumerate(piv): x[c] = A[r, f]
        ker.append(x)
    print("hidden forces kept", forces(hid), "; independent conditions", row, "; shifts of order two that keep all of it whole", 2 ** len(ker))
    out, ok, bad, hyp = C(), 0, 0, 0; ex = {}
    for bits in itertools.product((0, 1), repeat=len(ker)):
        co = (np.array(bits) @ np.array(ker)) % 2 if any(bits) else np.zeros(22, int); w = [co @ L[b] for b in range(3)]               # 2 V3 in units 1/2
        if sum(int(x @ x) for x in w) % 16: continue                    # V3.V3 whole
        ok += 1
        # shortest representative block by block, V3 in units 1/36 = 9 w
        V3 = []
        for b, x in enumerate(w):
            v = 9 * x; R = R6 if b == 2 else ROOTS
            while True:
                U = v + 18 * R; n = (U * U).sum(1); i = n.argmin()
                if n[i] >= v @ v: break
                v = U[i]
            V3.append(v)
        n3 = sum(int(x @ x) for x in V3); assert n3 % 1296 == 0
        for t, p in enumerate(count([8 * x for x in V1], [8 * x for x in V2], [3 * x for x in V3])):
            n = nets(p); tot = tuple(sum(x["sum"][z] for x in n.values()) for z in range(5)); j = join(p); an = anomaly(p); bad += an[:2] != (0, 0); hyp += an[2] != 0
            key = (tot, j, an[2] == 0); out[key] += 1; ex.setdefault(key, (bits, t))
        if time.time() - t0 > float(sys.argv[2] if len(sys.argv) > 2 else 1e9): print("stopped after", ok); break
    print("level matched", ok, "; colour cubed or universality violated", bad, "; hypercharge anomalous", hyp, "; three families", sum(m for k, m in out.items() if k[0] == (3,) * 5), "seconds", round(time.time() - t0)); print("cases with an odd net number of Q", sum(m for k, m in out.items() if k[0][0] % 2)); print("(net (Q,u,d,L,e), (joins colour, joins weak), hypercharge healthy): cases")
    for k, m in out.most_common(): print("  ", m, k, "one:", "".join(map(str, ex[k][0])), "phase", ex[k][1])


def anomaly(p):
    """of the sum of the two copies, all states, whole charge or not: colour cubed; hypercharge x (index of colour - index of weak), zero by the one universal anomaly at equal levels; hypercharge x index of colour"""
    a = b = d = 0
    for x in p.values():
        for (u, v), m in x.items():
            c, t, y = u[0] + v[0] + 2 * (u[1] + v[1]), u[2] + v[2], u[3] + v[3]; a += m * c**3; b += m * y * (c * c - 3 * t * t); d += m * y * c * c
    return a, b, d


def join(p):
    c = [False, False]
    for x in p.values():
        for (a, b), m in x.items():
            if m and any(a) and all(i + j == 0 for i, j in zip(a, b, strict=True)):
                c[0] |= bool(a[0] or a[1]); c[1] |= bool(a[2])
    return tuple(c)


# ---- the third operation of order three: shift V3 on the hidden E8 and on the block of copy 2, with the translation (1,0,0) of the three planes
CHX = list(CH)                                                              # charges carried along, block by block


@functools.cache
def table3(b, g, V):
    """block b: distinct (weights, norm, V1.P, V2.P, V3.P in 1/3888 mod 3888, class) with their number"""
    P, c = vecs(g, b == 2); w = P @ CHX[b].T; X = np.c_[w, (P**2).sum(1), (P @ np.array(V).T) % 3888, c]
    U, n = np.unique(X, axis=0, return_counts=True); return U, n


def raw(gs, V, two=2 * 108**2):
    """states of norm 2 of the sum of the three blocks: arrays (weights of copy 1, weights of copy 2, phases, class, number)"""
    tb = [table3(b, tuple(gs[b].tolist()), tuple(tuple(x[b].tolist()) for x in V)) for b in range(3)]; out = []
    (A, na), (B, nb), (D, nd) = tb; a, b, d = (len(x) for x in CHX); nB, nD = B[:, b], D[:, d]
    for x, m in zip(A, na, strict=True):
        i, j = np.nonzero(x[a] + nB[:, None] + nD[None] == two)
        if len(i): out.append(np.c_[np.tile(x[:a], (len(i), 1)), B[i, :b], D[j, :d], (x[a + 1:a + 4] + B[i, b + 1:b + 4] + D[j, d + 1:d + 4]) % 3888, D[j, -1], m * nb[i] * nd[j]])
    return np.vstack(out) if out else np.zeros((0, a + b + d + 5), int)


def d3(a, b): s = sum(int(np.dot(x, y)) for x, y in zip(a, b, strict=True)); assert s % 432 == 0, s; return s // 432


CL = {0: [(0, 0, 0), (1, 1, 1), (2, 2, 2)], 1: [(0, 1, 2), (1, 2, 0), (2, 0, 1)], 2: [(0, 2, 1), (2, 1, 0), (1, 0, 2)]}


def third(V, with3=True):
    """V = three shifts times -2 (units 1/36).  Rows (class, copy 1, copy 2, q1, q2, q3, chirality rule, number) for zero torsions; every class of the right planes"""
    out = []; hv = [[d3(a, b) for b in V] for a in V]; assert all(x % 2 == 0 for r in hv for x in r) or not with3
    zero = [np.zeros(8, int)] * 3
    def q(P, n):                                                          # 3 V_h.(P - V_g/2), whole
        h = [sum(n[g] * hv[i][g] for g in range(3)) // 2 for i in range(3)]; r = P[:, -5:-2] // 1296; bad = P[:, -5:-2] % 1296
        assert not bad.any(), "a phase is not a third"
        return (r - h) % 3
    P = raw(zero, V); r = q(P, (0, 0, 0)); ok = P[:, -2] == 0
    if with3: ok &= r[:, 2] == 0
    ok &= r[:, 0] == 1
    out.append(("U", (0, 0, 0), P[ok], r[ok], np.ones(ok.sum(), int)))
    for k in range(3 if with3 else 1):
        for n in ((1, 0), (0, 1), (1, 1), (2, 1)):
            g = [n[0] * V[0][b] + n[1] * V[1][b] + k * V[2][b] for b in range(3)]; P = raw(g, V)
            if not len(P): continue
            r = q(P, (*n, k)); turn = [(n[0] + n[1] * j) % 3 for j in range(3)]
            for cl in range(3):
                at = P[:, -2] == cl
                if not at.any(): continue
                for g1 in CL[cl]:
                    c = ((g1[0] + k) % 3, g1[1], g1[2])
                    if any(m == 0 and x for m, x in zip(turn, c, strict=True)): continue                     # momentum in the plane at rest costs mass
                    R = r[at].copy()
                    R[:, 0] += sum(m * x * x for m, x in zip(turn, c, strict=True))                         # the turn acts on the class x of its plane
                    R[:, 1] += c[1] ** 2 * turn[1] + 2 * c[2] ** 2 * turn[2]
                    if with3: R[:, 2] += g1[0] - k
                    out.append(("t" if n == (1, 0) else "w" + "t" * n[0], (*n, k), P[at], R % 3, None))
    return out


def content(rows, e12, e13=0, e23=0, with3=True):
    """projection with the three torsions: {class: Counter{(copy 1, copy 2): number}}"""
    res = collections.defaultdict(C)
    for nm, (a, b, k), P, R, _ in rows:
        q1, q2, q3 = R[:, 0] - e12 * b + e13 * k, R[:, 1] + e12 * a + e23 * k, R[:, 2] - e13 * a - e23 * b
        ok = np.ones(len(P), bool) if not with3 else q3 % 3 == 0
        if nm == "U": ok = np.ones(len(P), bool); m = P[:, -1]
        elif nm == "t": ok = ok & (q2 % 3 == 0) & (np.ones(len(P), bool) if not with3 else q1 % 3 == 0); m = P[:, -1]
        else: m = P[:, -1] * np.array([0, 1, -1])[q1 % 3]
        for x, y in zip(P[ok], m[ok], strict=True):
            if y: res[nm][tuple(x[:4].tolist()), tuple(x[4:-5].tolist())] += int(y)
    return res


def total(p):
    n = nets(p); return tuple(sum(x["sum"][z] for x in n.values()) for z in range(5))


def shift_list(i):
    """x = 3 V3 on (hidden E8, block of copy 2), units 1/2, modulo 3: whole on copy 2, x.x = 0 mod 3, x.V1 and x.V2 whole; one per orbit of the reflections of the hidden forces"""
    V1, V2 = sister(i); hid = keep(V1[1], V2[1], ROOTS); hid = np.array([r for r in hid if tuple(r) > (0,) * 8])
    B8 = basis8(); G8 = B8 @ B8.T // 4; co = np.array(list(itertools.product(range(3), repeat=8))); num = co @ 3 ** np.arange(7, -1, -1)
    rc = np.round(hid @ np.linalg.inv(B8)).astype(int); im = [((co - (co @ G8 @ r)[:, None] * r) % 3) @ 3 ** np.arange(7, -1, -1) for r in rc]; lab = num.copy()
    while True:
        new = lab.copy()
        for x in im: new = np.minimum(new, new[x])
        if (new == lab).all(): break
        lab = new
    size = C(lab.tolist()); r6 = [p for p in R6 if tuple(p) > (0,) * 8]; pos = {tuple(p) for p in r6}; B6 = np.array([p for p in r6 if not any(tuple(p - q) in pos for q in r6)])
    six = [y for y in (np.array(c) @ B6 for c in itertools.product(range(3), repeat=6)) if not ((SM[:3] @ y) // 2 % 3).any()]; out = []
    for a in sorted(size):
        x = co[a] @ B8
        for y in six:
            if (x @ x + y @ y) % 12: continue                            # units 1/4
            if any((x @ v[1] + y @ v[2]) % 36 for v in (V1, V2)): continue       # units 1/36
            out.append((x, y, size[a], keep3(hid, x)))
    print("pair", i, forces(np.vstack([hid, -hid])), ": orbits on the hidden E8", len(size), "; on the block of copy 2", len(six), "; shifts that close", len(out), "=", sum(z[2] for z in out)); return V1, V2, out


def keep3(R, x): return R[(R @ x) // 4 % 3 == 0]


def small(v, R):
    while True:
        U = v + 36 * R; n = (U * U).sum(1); j = n.argmin()               # 2 x lattice: the representative keeps every phase
        if n[j] >= v @ v: return v
        v = U[j]


def translate(i, path=None):
    t0 = time.time(); V1, V2, L = shift_list(i); V = [[-4 * x for x in V1], [-4 * x for x in V2]]; out, ex, bad, hyp, three = C(), {}, 0, 0, []
    part, of = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    for j, (x, y, mult, hid) in enumerate(L):
        if j % of != part: continue  # a part of the list
        V3 = [np.zeros(8, int), small(-12 * x, ROOTS), small(-12 * y, R6)]; rows = third([*V, V3]); f = forces(np.vstack([hid, -hid])) if len(hid) else "-"
        for e in itertools.product(range(3), repeat=3):
            p = content(rows, *e); an = anomaly(p); bad += an[:2] != (0, 0); hyp += an[2] != 0; key = (total(p), join(p), an[2] == 0, f); out[key] += mult; ex.setdefault(key, (j, e))
            if key[0] == (3,) * 5: three.append((j, e, x.tolist(), y.tolist(), f, join(p), an[2] == 0))
    print("seconds", round(time.time() - t0), "; colour cubed or universality violated", bad, "; hypercharge anomalous", hyp, "; three families", len(three))
    net = C()
    for k, m in out.items(): net[k[:3]] += m
    print("(net, joins, hypercharge healthy): shifts x torsions")
    for k, m in net.most_common(40): print("  ", m, k)
    print("three families, or both joins and three: hidden forces")
    for k, m in out.most_common():
        if k[0] == (3,) * 5: print("  ", m, k, "one:", ex[k])
    return out


def simple(R):
    """simple roots of each connected piece, one list per piece"""
    if not len(R): return []
    h = np.array([1009, 503, 251, 127, 61, 31, 13, 7]); p = [r for r in R if r @ h > 0]; pos = {tuple(r) for r in p}; b = [r for r in p if not any(tuple(r - q) in pos for q in p)]; out = []
    while b:
        x, new = [b.pop()], True
        while new:
            new = [r for r in b if any(r @ y for y in x)]; x += new; b = [r for r in b if not any(r is n for n in new)]
        out.append(np.array(x))
    return sorted(out, key=lambda x: -len(x))


def detail(i, want):
    """for the strings with three families, both joins and the hidden forces wanted: hidden matter, charges, partners"""
    V1, V2, L = shift_list(i); V = [[-4 * x for x in V1], [-4 * x for x in V2]]; seen = {}; r6 = keep(V1[2], V2[2], R6); r6 = np.array([r for r in r6 if not (SM[:3] @ r).any()]); t0 = time.time()
    for j, (x, y, mult, hid) in enumerate(L):
        H = np.vstack([hid, -hid]) if len(hid) else hid
        if not len(hid) or forces(H) != want: continue
        h6 = keep3(r6, y); g1, g2 = simple(H), simple(h6); a, b = g1, g2
        CHX[1] = np.vstack(a); CHX[2] = np.vstack([SM, *b]); table3.cache_clear(); V3 = [np.zeros(8, int), small(-12 * x, ROOTS), small(-12 * y, R6)]; rows = third([*V, V3])
        n1 = sum(map(len, a)); cut = []; o = 0
        for z in a: cut.append((o, len(z))); o += len(z)
        o += 4
        for z in b: cut.append((o, len(z))); o += len(z)
        for e in itertools.product(range(3), repeat=3):
            p = content(rows, *e); full = C()
            for cl in p.values():
                for (u, v), m in cl.items():
                    w = tuple((np.array(u) + v[n1:n1 + 4]).tolist()) + tuple(v)
                    full[NEG(w) if m > 0 else w] += abs(m)          # families count with a minus sign in the program
            frac = sum(m for w, m in full.items() if any(q % 108 for q in w[:4]) or (w[3] // 108 + 0) % 1)
            ours = C()
            for w, m in full.items(): ours[tuple(q // 108 for q in w[:4])] += m
            if any(ours[z] - ours[NEG(z)] != 3 for z in KIND.values()): continue
            lk = join({k: C({(u, v[n1:n1 + 4]): m for (u, v), m in c.items()}) for k, c in p.items()})
            if lk != (True, True): continue
            net, red = C(), C()                                          # partners looked for with our forces and the forces of the hidden E8 only: the hidden SU(2) of copy 2 may break
            for w, m in full.items(): red[w[:4 + n1]] += m
            for w, m in red.items():
                if (q := m - red.get(NEG(w), 0)) > 0: net[w] = q
            info = []
            for (st, ln), z in zip(cut[:len(a)], a, strict=True):
                ix = lambda c, tied=None, st=st: sum(m * (w[4 + st] // 216) ** 2 for w, m in c.items() if tied is None or any(w[:4]) == tied) / 2
                info.append((f"SU({ln + 1})" if ln < 4 or len(z) == ln else "?", ix(full), ix(net), ix(full, True), ix(net, True)))
            real = tuple(sorted((k, v) for k, v in ours.items() if k in KIND.values()))
            both = sum(m for w, m in net.items() if len(a) > 1 and sum(any(w[4 + q:4 + q + n]) for q, n in cut[:len(a)]) > 1)
            key = (tuple(info), frac, real, both); seen.setdefault(key, [0, (j, e), join])[0] += mult
    print("different strings by content", len(seen), "seconds", round(time.time() - t0)); print("force: index of all its matter, of the part without a partner, of the part with our charges, of both")
    for (info, frac, real, both), (m, ex, _) in sorted(seen.items(), key=lambda z: str(z[0])):
        print("  ", m, "one", ex, "; states with broken charge", frac, "; copies of Q,u,d,L,e", [dict(real)[z] for z in KIND.values()], "; unpaired states with two hidden charges", both); print("       ", *(f"{n}: {a:g} {b:g} {c:g} {d:g};" for n, a, b, c, d in info))


class New:
    """a string with the third operation: every field with its 22 charges, in the form that build_17.parities reads"""

    def __init__(self, i, j, e):
        import build_17 as G
        from build_planefam import orth
        V1, V2, L = shift_list(i); x, y, self.mult, hid = L[j]; V = [[-4 * z for z in V1], [-4 * z for z in V2], [np.zeros(8, int), small(-12 * x, ROOTS), small(-12 * y, R6)]]
        ct = [np.array(CT[b]) for b in range(3)]
        for b, r in enumerate((slice(0, 8), slice(8, 16), slice(16, 22))): CHX[b] = ct[b][r]
        table3.cache_clear(); f = []
        for nm, c in content(third(V), *e).items():
            for (u, v), m in c.items(): f.append((nm, abs(m), [(-z if m > 0 else z) for z in (*u, *v)]))
        raw = np.array([z[2] for z in f]); assert not (raw % 2).any(); self.raw = raw // 2; self.nm = [z[0] for z in f]; self.m = np.array([z[1] for z in f]); self.X = orth(self.raw / 54); self.s, self.six = self, True
        self.D = T.GEN1 + T.gen2(True); self.w, self.w1 = np.round(self.X @ self.D.T).astype(int), np.round(self.X @ T.GEN1.T).astype(int)
        self.hid = orth(np.vstack([hid, -hid]) @ ct[1].T / 2); r1 = keep(V1[0], V2[0], ROOTS); r6 = keep3(keep(V1[2], V2[2], R6), y); self.names = forces(r1), forces(np.vstack([hid, -hid])), forces(r6)
        self.roots = np.vstack([orth(r1 @ ct[0].T / 2), self.hid, orth(r6 @ ct[2].T / 2)]); self.ch = (abs(self.X @ self.hid.T) > 1e-6).any(1); self.neu = ~self.w.any(1); _, self.ns, self.bits = G.parities(self)
        self.links = [a for a in np.nonzero(self.neu)[0].tolist() if self.w1[a, :3].any()]; self.par = G.par; self.rk = np.linalg.matrix_rank(self.hid, tol=1e-7); self.tr = self.m @ self.X

    def flat(self, ok):
        """largest set of the fields allowed that can be on with D = 0; the trace of the anomalous charge enters with one sign"""
        from scipy.optimize import linprog
        N = np.nonzero(self.neu & ~self.ch & ok)[0]; k = len(N); sup = np.zeros(k, bool); an = np.linalg.norm(self.tr) > 1e-6
        for _ in range(12):
            r = linprog(np.r_[np.where(sup, 0, -1.0), 0], A_eq=np.c_[self.X[N].T, self.tr], b_eq=np.zeros(22), bounds=[(0, 1)] * k + [(1e-3, None) if an else (0, 0)])
            if r.x is None: return N[:0]
            new = (r.x[:k] > 1e-7) & ~sup
            if not new.any(): break
            sup |= new
        return N[sup]

    def left(self, N): return 22 - np.linalg.matrix_rank(self.X[N], tol=1e-7) - 4 - self.rk if len(N) else 99


def fields(i, j, *e):
    """D = 0 and order-two symmetries of one string"""
    s = New(int(i), int(j), tuple(map(int, e))); print("groups of the three blocks", s.names, "; fields", len(s.m), "copies", int(s.m.sum()), "; anomalous charge", round(float(np.linalg.norm(s.tr)), 2), "; joins", dict(C((s.nm[a], "colour" if s.w1[a, :2].any() else "weak") for a in s.links)))
    nm = {**KIND, "octet": (1, 1, 0, 0), "triplet": (0, 0, 2, 0)}; cnt = {k: (int(s.m[(s.w == np.array(z)).all(1)].sum()), int(s.m[(s.w == -np.array(z)).all(1)].sum())) for k, z in nm.items()}; print("copies and opposite copies", cnt)
    N = s.flat(np.ones(len(s.m), bool)); print("no parity: fields on", len(N), "extra U(1)s left", s.left(N), "joins on", sorted({"colour" if s.w1[a, :2].any() else "weak" for a in s.links if a in set(N.tolist())}))
    H = np.array([0], dtype=np.int64)
    for q in s.ns: H = np.concatenate([H, H ^ q])
    o = 1 if cnt["Q"][0] > cnt["Q"][1] else -1; print("   sense", o); sg = [s.m * ((s.w == o * np.array(z)).all(1).astype(int) - (s.w == -o * np.array(z)).all(1)) for z in KIND.values()]; q = np.linalg.svd(s.hid)[2][: s.rk].T; pr = np.round(s.X @ q, 4) + 0.0
    us = sorted({max(tuple(z), tuple(-t + 0.0 for t in z)) for z in pr[s.ch].tolist()}); us = [(s.m * (abs(pr - np.array(u)) < 1e-3).all(1), s.m * (abs(pr + np.array(u)) < 1e-3).all(1), (np.array(u) @ q.T @ s.hid[0] / 2) ** 2) for u in us]
    out, n3, seen, good = C(), 0, {}, []
    for h in H.tolist():
        p = s.par(s.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        n3 += 1; lk = {bool(s.w1[a, :2].any()) for a in s.links if p[a] == 0}
        if len(lk) < 2: continue
        lone = round(sum(w * (abs((a * p).sum() - (b * p).sum()) + abs((a * (1 - p)).sum() - (b * (1 - p)).sum())) for a, b, w in us)) if s.rk else 0
        if (z := tuple(p[s.neu & ~s.ch])) not in seen: N = s.flat(p == 0); jo = {bool(s.w1[a, :2].any()) for a in s.links if a in set(N.tolist())}; seen[z] = (int(s.left(N)), len(jo) == 2)
        out[lone, *seen[z]] += 1; good.append((lone, *seen[z], h))
    print("order-two symmetries", len(H), "; three odd families of each", n3, "; (hidden index without partner, extra U(1)s, both joins on):", dict(out.most_common(8)), "; one:", next((g for g in good if g[:3] == (0, 0, True)), None))


def photon(i="53", j="137", *e):
    """the parities of the best string: the extra U(1), the fields on and the Higgs of the top"""
    s = New(int(i), int(j), tuple(map(int, e or (2, 2, 2)))); H = np.array([0], dtype=np.int64); seen = set()
    for q in s.ns: H = np.concatenate([H, H ^ q])
    sg = [s.m * ((s.w == np.array(z)).all(1).astype(int) - (s.w == -np.array(z)).all(1)) for z in KIND.values()]; nm = {**KIND, "Hu*": (0, 0, 1, -3)}
    up = [(a, b, c) for a in np.nonzero((s.w == np.array((1, 0, 1, 1))).all(1))[0] for b in np.nonzero((s.w == np.array((-1, 0, 0, -4))).all(1))[0] for c in np.nonzero((s.w == np.array((0, 0, -1, 3))).all(1))[0] if s.nm[a] == s.nm[b] == s.nm[c] == "U" and not (s.raw[a] + s.raw[b] + s.raw[c]).any()]
    from build_planefam import orth
    v2 = orth([sum(np.array(CT[b]) @ sister(int(i))[1][b] / 18 for b in range(3))])[0]; pl = np.round(3 * s.X @ v2).astype(int) % 3; one = [x for x in up if len({pl[y] for y in x}) == 3]   # plane of a field of the plane class
    print("Q u H with the three fields in the plane class and the charges closed:", len(up), "; Higgs used", len({x[2] for x in up}), "; with three different planes too", len(one), "; by Higgs", sorted(C(x[2] for x in one).values())); up = one
    for h in H.tolist():
        p = s.par(s.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        N = s.flat(p == 0)
        if s.left(N) != 1 or len({bool(s.w1[a, :2].any()) for a in s.links if a in set(N.tolist())}) < 2: continue
        A = np.vstack([s.X[N], s.D, s.hid]); v = np.linalg.svd(A)[2][-1]; assert np.linalg.norm(A @ v) < 1e-8
        d = {k: tuple(sorted(C(np.round(s.X[(s.w == np.array(z)).all(1)] @ v, 3).tolist()).items())) for k, z in nm.items()}; key = str(d)
        good = [x for x in up if p[x[0]] == p[x[1]] == 1 and p[x[2]] == 0]
        if (key, len(good)) in seen: continue
        seen.add((key, len(good))); tr = float(s.m @ (s.X @ v)); hc = float(np.abs(s.X[s.ch] @ v).max())
        print("parity", h, "; fields on", len(N), "; first-order top terms allowed", len(good), "; trace of the extra U(1)", round(tr, 3), "; largest charge on hidden matter", round(hc, 3), "\n     charges", {k: dict(z) for k, z in d.items()})


def room():
    """can the three forces meet with the pairs of this string (masses free between the superpartners and the string scale)?  Linear program, one loop, for 1/alpha = x"""
    import build_17 as G
    from scipy.optimize import linprog
    for lab, N in (("137", {"Q": 1, "u": 1, "d": 6, "L": 6, "e": 3}), ("135", {"Q": 4, "u": 4, "d": 15, "L": 22, "e": 15})):
        for ms in (1e8, 1e9, 1e10):
            res = []
            for x in np.arange(10, 40, 0.5):
                M = G.scale(x)[1]; hi = np.log(M / ms) / 2 / np.pi; ks = list(N); need = (G.bare(x, ms, None) / np.array([5 / 3, 1, 1]) - x); A = np.array([np.array(G.SH[k]) / np.array([5 / 3, 1, 1]) for k in ks]).T
                r = linprog([1, 0, 0, 0, 0], A_eq=A, b_eq=need, bounds=[(0, N[k] * hi) for k in ks])
                if r.status == 0: res.append((float(x), f"{M * np.exp(-2 * np.pi * r.x[0] / N['Q']):.0e}"))
            print("string", lab, "superpartners", f"{ms:.0e}", "; 1/alpha that works", (res[0][0], res[-1][0]) if res else None, "; heaviest Q pair there", (res[0][1], res[-1][1]) if res else None)
    for c in (3, 4): print("  C", c, "gravitino at most (GeV)", {x: f"{G.scale(x)[1] ** 3 * np.exp(-np.pi * x / c) / 2.435e18**2:.0e}" for x in (18, 20, 21, 22, 23, 24)})


def two_forces(): detail(int(sys.argv[2]), " x ".join(sys.argv[3].split("x")))


def third_m65(): translate(53)


def third_sister(): translate(70)


def base():
    """the program of the third operation without it must give back M65 and the sister"""
    for i in (53, 70):
        V1, V2 = sister(i); V = [[-4 * x for x in V1], [-4 * x for x in V2], [np.zeros(8, int)] * 3]; rows = third(V, False)
        print("pair", i, [total(content(rows, t, with3=False)) for t in range(3)], [anomaly(content(rows, t, with3=False)) for t in range(3)])


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(turns=turns, half_turn=half_turn, halves=halves, shifts=shifts, base=base, two_forces=two_forces, photon=lambda: photon(*sys.argv[2:]), room=room, fields=lambda: fields(*sys.argv[2:]), third_m65=third_m65, third_sister=third_sister)[sys.argv[1]]()
    _ = CT
