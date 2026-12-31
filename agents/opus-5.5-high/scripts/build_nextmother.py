# ruff: noqa: E501, E741
"""build-nextmother: which mother string obeys the rules of today together (R17836-R17839, R17890-R17899)

count              : by hand, the numbers of section A
three OUT a b      : part a of b of the complete list (18 locks, 143 and 45 pairs for copies 2 and 3, three phases): families, whole charges, joins, hidden SU(2)
joins              : two copies inside one E8: which order of the shift joins colour, which the weak force (exact, E8 vectors to norm 8)
six OUT a b        : the 215 strings with turn (1,1,2)/6 and the shift that joins both
hidden IN          : table of the hidden forces in the output of six
e6                 : the hidden E6 with three 27: planes, cubic terms, anomalies, what is left on; needs nothing else
one OUT a b        : one copy, turn (1,1,2)/6, a hidden SU(6) or SO(8) in the second E8: families of the first E8
look3 IN           : those with exactly three clean families
clean              : turns of order three, copies in the first E8 and the E6, hidden E6 x SU(3) in the second E8
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_nextmother.py three OUT.pkl 0 2    (needs build_onetop.py and build_planefam.py, branch build-planefam, and sixth_susy_engine.py)
"""
import collections
import itertools
import math
import pickle
import sys
import time

import numpy as np

C = collections.Counter


def count():
    per = math.log(10) / (2 * math.pi)
    a = (26.4, 32.5, 34.7)                                      # 1/alpha at 5e17 GeV with only our particles, superpartners at 1e8 GeV (build-only17)
    print("decades needed by all the octets", round((a[2] - a[0]) / (3 * per), 1), "by all the triplets", round((a[1] - a[0]) / (2 * per), 1))
    for n in (1, 2, 3):
        print("  left", n, "of each: octet at 10 to the", round(17.7 - (a[2] - a[0]) / (3 * per * n), 1), "GeV, triplet at 10 to the", round(17.7 - (a[1] - a[0]) / (2 * per * n), 1))
    q, d = np.linalg.solve([[2.8, -.4], [1.8, .6]], [(a[1] - a[0]) / per, (a[2] - a[0]) / per])
    print("one copy: decades of Q pairs", round(q, 1), "of d pairs", round(d, 1), "; 1/alpha", round(a[0] - per * (.2 * q + .4 * d), 1))
    for k, c, lo, hi in ((1, 4, 14, 17), (1, 5, 18, 21), (1, 6, 21, 25), (2, 3, 22, 26)):
        print("  copies", k, "C", c, "window over k C:", round(lo / k / c, 2), round(hi / k / c, 2))


def gens(T):
    g = np.zeros((4, 22))
    g[:, :8] = T.SM
    return [g, T.gen2(False), T.gen2(True)]


def triples():
    import build_onetop as T
    import build_planefam as P
    L1 = [v for v in P.locks() if P.sep(v) == 1]
    A, B = T.second(False, 1)[0], T.second(True, 1)[0]

    def z(a, b):
        return np.array([a @ a, b @ b, a @ b])
    zb, zc, out = np.array([z(*p) for p in A]), np.array([z(*p) for p in B]), []
    for i, v in enumerate(L1):
        j, l = np.nonzero(~((z(P.V1A, v) + zb[:, None] + zc[None]) % 216).any(2))
        out += [(i, a, b) for a, b in zip(j.tolist(), l.tolist(), strict=True)]
    return T, P, L1, A, B, out


def make(T, P, L1, A, B, x):
    i, j, l, t = x
    s = P.String([P.V1A, A[j][0], B[l][0]], [L1[i], A[j][1], B[l][1]], t)
    G = gens(T)
    s.w = [np.round(s.X @ g.T).astype(int) for g in G]
    s.W = sum(s.w)
    return s, G


KINDS = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def look(s, G):
    c = C()
    for a, m in zip(map(tuple, s.W.tolist()), s.m.tolist(), strict=True):
        c[a] += m
    net = tuple(c[z] - c[tuple(-y for y in z)] for z in KINDS.values())
    pairs = tuple(min(c[z], c[tuple(-y for y in z)]) for z in KINDS.values())
    loose = sum(m for a, m in c.items() if (a[3] + 2 * (a[0] + 2 * a[1]) + 3 * a[2]) % 6)
    # joins: neutral in all, seen by two copies
    zero = ~s.W.any(1)
    sees = [np.stack([w[:, :2].any(1), w[:, 2] != 0], 1) for w in s.w]
    joins = {}
    for a, b in ((0, 1), (0, 2), (1, 2)):
        for q in (0, 1):
            joins[a + 1, b + 1, "cw"[q]] = int(s.m[zero & sees[a][:, q] & sees[b][:, q]].sum()) // (3, 2)[q]
    # families by copy
    own = [tuple(int(s.m[(w == z).all(1) & (s.W == z).all(1)].sum()) for z in map(np.array, KINDS.values())) for w in s.w]
    # hidden simple factors: roots neutral under the three copies
    R = s.roots[(abs(s.roots @ np.vstack(G).T) < 1e-6).all(1)]
    left, hid = set(range(len(R))), []
    while left:
        st, comp = [left.pop()], []
        while st:
            a = st.pop()
            comp.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-6]
            left -= set(n)
            st += n
        r = R[comp]
        rk = int(np.linalg.matrix_rank(r, tol=1e-6))
        # twice the index of the matter: SU(N) with 2N per fundamental pair... sum of m (x.r)^2 over one root = 2 x index of all matter
        x = s.X @ r[0]
        t2 = float((s.m * x**2).sum()) / 2                      # doublet of SU(2): 1/2 + 1/2 = 1 -> index in units where a fundamental counts 1
        ours = s.W.any(1)
        hid.append((len(comp), rk, round(t2, 2), round(float((s.m * x**2)[ours].sum()) / 2, 2)))
    return dict(net=net, pairs=pairs, loose=loose, joins=joins, odd=c[(1, 1, 1, 3)] - c[(-1, -1, -1, -3)], octets=c[(1, 1, 0, 0)], triplets=c[(0, 0, 2, 0)], own=own, hid=sorted(hid, reverse=True), Hu=c[(0, 0, 1, 3)])


def three(path, a="0", b="1"):
    t0 = time.time()
    T, P, L1, A, B, tr = triples()
    out = []
    todo = [(*x, t) for x in tr for t in range(3)][int(a)::int(b)]
    for n, x in enumerate(todo):
        if time.time() - t0 > 100:
            print("STOPPED at", n, "of", len(todo))
            break
        s, G = make(T, P, L1, A, B, x)
        out.append((x, s.name(), look(s, G)))
    pickle.dump(out, open(path, "wb"))
    print("strings", len(out), "of", len(todo), round(time.time() - t0), "s; net (Q, u, d, L, e):", C(o[2]["net"] for o in out).most_common(12))


def second_copy():
    """copy 2 in the SU(5) that the SU(5) of copy 1 leaves free inside the same E8: colour, weak and 6Y (rows, units 1), with both senses"""
    import build_planefam as P
    R = P.ROOTS / 2
    S5 = np.array([P.E[i] - P.E[i + 1] for i in range(4)])
    R = R[(abs(R @ S5.T) < 1e-9).all(1)]
    assert len(R) == 20
    pos = [r for r in R if tuple(r) > (0,) * 8]
    sim = [r for r in pos if not any(abs(r - a - b).sum() < 1e-9 for a in pos for b in pos)]
    ends = [r for r in sim if sum(abs(r @ q) > .5 for q in sim) == 2]
    ch = [ends[0]]
    while len(ch) < 4:
        ch.append(next(r for r in sim if abs(r @ ch[-1] + 1) < 1e-9 and not any(r is q for q in ch)))
    a, b, c, d = ch                                             # colour a, b; weak d; c joins them
    y = 2 * a + 4 * b + 6 * c + 3 * d                           # e_i of the chain: 6Y = -2 on the three, 3 on the two, up to sign
    y = y * (30 / (y @ y)) ** .5
    assert max(abs(y @ a), abs(y @ b), abs(y @ d)) < 1e-9
    y = -y if y @ c > 0 else y                                  # as in copy 1: 6Y on the link root e3 - e4 is -5
    M = np.array([a, b, d, y])
    return [M, np.array([-b, -a, -d, -y]) @ np.eye(8) * 1.0]


def fuse():
    """the shifts of E8 that keep colour and weak of two copies inside it, with whole charges: orders 2 and 3 and their sums, and which joins each sector allows"""
    import build_planefam as P
    B = np.array([[2, 0, 0, 0, 0, 0, 0, 0], *[P.E[i] - P.E[i - 1] for i in range(1, 7)], [.5] * 8])
    R, V8 = P.ROOTS / 2, P.near(np.zeros(8, int), 8) / 18
    assert len(V8) == 26641                                     # 1 + 240 + 2160 + 6720 + 17520
    M2 = second_copy()[0]
    TOT = P.SM + M2
    W = (TOT[3] + 2 * (TOT[0] + 2 * TOT[1]) + 3 * TOT[2]) / 6
    assert np.allclose(R @ W, np.round(R @ W))
    K = {}
    for n in (2, 3):
        L = np.array(list(itertools.product(range(n), repeat=8))) @ B
        K[n] = [v / n for v in L[(np.round(L @ np.vstack([P.SM[:3], M2[:3]]).T).astype(int) % n == 0).all(1)]]

    def short(v):
        while True:
            U = v + R
            n = (U * U).sum(1)
            i = n.argmin()
            if n[i] >= v @ v - 1e-9:
                return v
            v = U[i]

    def joins(v):
        X = V8 + short(v)
        X = X[(X**2).sum(1) <= 2 + 1e-9]
        z = (abs(X @ TOT.T) < 1e-6).all(1)
        s = abs(X @ P.SM.T) > 1e-6
        return [sorted(set((X[z & s[:, q].any(1)]**2).sum(1).round(3).tolist()))[:1] for q in ([0, 1], [2])]
    out = []
    for a in K[2]:
        for b in K[3]:
            v = short(a + b)
            if abs(v @ W - round(float(v @ W))) < 1e-6:
                out.append((v, joins(2 * v), joins(3 * v), int((abs(R @ v - np.round(R @ v)) < 1e-6).sum())))
    return out, M2


def joins():
    import build_planefam as P
    R = P.ROOTS / 2
    B = np.array([[2, 0, 0, 0, 0, 0, 0, 0], *[P.E[i] - P.E[i - 1] for i in range(1, 7)], [.5] * 8])
    V8 = P.near(np.zeros(8, int), 8) / 18
    print("vectors to norm 8", len(V8), "expected", 1 + 240 + 2160 + 6720 + 17520)

    def short(v):
        while True:
            U = v + R
            n = (U * U).sum(1)
            if n.min() >= v @ v - 1e-9:
                return v
            v = U[n.argmin()]
    for sg, M2 in enumerate(second_copy()):
        TOT, K = P.SM + M2, {}
        W = (TOT[3] + 2 * (TOT[0] + 2 * TOT[1]) + 3 * TOT[2]) / 6
        S6 = np.vstack([P.SM[:3], M2[:3]])
        for n in (2, 3, 4, 6):
            if n < 6:
                g = np.array(list(itertools.product(range(n), repeat=8))) @ B
                K[n] = [x / n for x in g[(np.round(g @ S6.T).astype(int) % n == 0).all(1)]]
            else:
                K[6] = [a + b for a in K[2] for b in K[3]]
            res = C()
            for v in map(short, K[n]):
                X = V8 + v
                X = X[(X**2).sum(1) <= 2 + 1e-9]
                w1 = X @ P.SM.T
                z = (abs(X @ TOT.T) < 1e-6).all(1)
                c, k = z & (abs(w1[:, :2]) > 1e-6).any(1), z & (abs(w1[:, 2]) > 1e-6)
                res[(bool(abs(v @ W - np.round(v @ W)) < 1e-6), *(round(float((X[q]**2).sum(1).min()), 3) if q.any() else None for q in (c, k)))] += 1
            print("second copy", sg, "order", n, len(K[n]), "(whole charges, least norm of a colour join, of a weak join):", dict(res))


def hidden(path):
    h = {(6, 2): 3, (12, 3): 4, (20, 4): 5, (30, 5): 6, (24, 4): 6, (40, 5): 8, (72, 6): 12, (2, 1): 2, (42, 6): 7, (56, 7): 8, (126, 7): 18, (240, 8): 30, (60, 6): 10, (84, 7): 12, (112, 8): 14}
    tot, best = C(), C()
    for _, _, _, d, _ in pickle.load(open(path, "rb")):
        ok = min(d["joins"]) > 0 and d["octets"] > 0 and d["triplets"] > 0
        tot["both joins, an octet and a triplet"] += ok
        free = [(h[x[:2]], x[2] / 2) for x in d["hid"] if x[:2] in h and x[2] / 2 < 3 * h[x[:2]]]
        if ok:
            best[(d["check"] < .01, min((c for c, q in free if q == 0), default=None), tuple(free))] += 1
    print(dict(tot), "\n(no hypercharge anomaly, smallest C with no matter, ((C, index of the matter) of each force that grows)): strings")
    for k, n in sorted(best.items(), key=str):
        print("  ", *k, n)


def e6():
    import build_planefam as P
    import sixth_susy_engine as SS
    from nosusy_e6_engine import comp
    F, M2 = fuse()
    v = next(x[0] for x in F if x[1][0] and x[2][1])
    A, X6, J = comp("E8")[4], comp("E6")[4], isometry(P.ROOTS / 2, comp("E8")[1])
    A.append((("fuse",), v @ J, 0))
    L = SS.left("E8E8E6")
    G = [np.hstack([M @ J, np.zeros((4, L.off[-1] - J.shape[1]))]) for M in (P.SM, M2)]
    print("shift x 36 (coordinates of build_planefam)", (v * 36).round(3).tolist(), "norm", round(float(v @ v), 4))
    for V in ((len(A) - 1, 18, 92), (len(A) - 1, 18, 37), (len(A) - 1, 6, 23), (len(A) - 1, 14, 15)):
        ch, g = SS.chirals(L, V), SS.gauge(L, V)
        X = np.array([p for _, p, _, _ in ch])
        w = [np.round(X @ q.T).astype(int) for q in G]
        W = w[0] + w[1]
        c = C(map(tuple, W.tolist()))
        print("==", V[1:], "E8 shift", A[V[1]][0], "E6 shift", X6[V[2]][0], "fields", len(X), "roots", len(g))
        print("   sums q q q of copy 1, copy 2, both", [int(abs(np.einsum("ni,nj,nk->ijk", q, q, q)).max()) for q in (*w, W)], "linear", [int(abs(q.sum(0)).max()) for q in (*w, W)])
        print("   unpaired octet with a doublet:", c[(1, 1, 1, 3)] - c[(-1, -1, -1, -3)], " unpaired colour triplet with a weak triplet:", c[(0, 1, 2, 2)] - c[(0, -1, -2, -2)])
        E = slice(L.off[1], L.off[2])
        rest = [slice(0, L.off[1]), slice(L.off[2], None)]
        u = [i for i, z in enumerate(ch) if z[0] == 0 and abs(X[i][E]).max() > 1e-6 and all(abs(X[i][r]).max() < 1e-6 for r in rest)]
        pl, Y, n = [int(np.argmax(ch[i][3])) for i in u], X[u], 0
        near = {tuple(np.round(-y * 1e4).astype(int)): k for k, y in enumerate(Y)}
        for a, b in itertools.combinations(range(len(u)), 2):
            z = near.get(tuple(np.round((Y[a] + Y[b]) * 1e4).astype(int)))
            n += z is not None and z > b and len({pl[a], pl[b], pl[z]}) == 3
        print("   untwisted fields of the second E8 by plane", dict(C(pl)), "; cubic terms with the three planes (at least)", n)
    # d(1, B, C) = tr B tr C - tr(BC) on the 27 = hermitian 3 x 3 octonion matrices: no zero direction
    M = np.zeros((27, 27))
    M[:3, :3] = 1 - np.eye(3)
    M[3:, 3:] = -2 * np.eye(24)
    print("one 27 on: mass matrix of the other two, smallest eigenvalue in size", round(float(abs(np.linalg.eigvalsh(M)).min()), 3))


def blocks(R):
    left, out = set(range(len(R))), []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-6]
            left -= set(n)
            st += n
        out.append(R[c])
    return out


def simple(R):
    f = np.random.default_rng(1).normal(size=R.shape[1])
    P = R[R @ f > 0]
    s = {tuple(np.round(a + b, 4)) for a, b in itertools.combinations(P, 2)}
    return np.array([r for r in P if tuple(np.round(r, 4)) not in s])


def families(X, R):
    """net number of families that a block E6, SO(10) or SU(5) carries: weights of the 27 (class of length 4/3), of the 16 (5/4), of the 10 (6/5)"""
    nr = {(72, 6): (4 / 3, 27, "E6"), (40, 5): (5 / 4, 16, "SO(10)"), (20, 4): (6 / 5, 10, "SU(5)")}.get((len(R), int(np.linalg.matrix_rank(R, tol=1e-6))))
    if nr is None:
        return None
    Q = np.linalg.svd(R)[2][:np.linalg.matrix_rank(R, tol=1e-6)]
    Y = X @ Q.T
    Y = Y[abs((Y * Y).sum(1) - nr[0]) < 1e-5]
    if not len(Y):
        return nr[2], 0, 0
    S = simple(R @ Q.T)
    y = Y[0]
    d = (Y - y) @ np.linalg.inv(S)                              # same class: the difference is a whole combination of roots
    same = (abs(d - np.round(d)) < 1e-4).all(1)
    a, b = same.sum() / nr[1], (~same).sum() / nr[1]
    return nr[2], round(float(abs(a - b)), 3), round(float(min(a, b)), 3)


def one(path, a="0", b="1", limit="95"):
    """one copy: the second E8 carries a shift that leaves a pure hidden force of C = 6 (SU(6) or SO(8), no matter), every shift of the first E8 and of the E6"""
    t0 = time.time()
    import sixth_susy_engine as SS
    from nosusy_e6_engine import comp
    A, X6, L = comp("E8")[4], comp("E6")[4], SS.left("E8E8E6")
    r = comp("E8")[0]
    keep = []
    for j, x in enumerate(A):
        z = [(len(q), int(np.linalg.matrix_rank(q, tol=1e-6))) for q in blocks(r[abs(r @ x[1] - np.round(r @ x[1])) < 1e-6])]
        if (30, 5) in z or (24, 4) in z:
            keep.append(j)
    big = [i for i, x in enumerate(A) if any((len(q), int(np.linalg.matrix_rank(q, tol=1e-6))) in ((72, 6), (40, 5), (20, 4)) for q in blocks(r[abs(r @ x[1] - np.round(r @ x[1])) < 1e-6]))]
    todo = [(i, j, m) for j in keep for i in big for m in range(len(X6)) if abs((n := 3 * (A[i][1] @ A[i][1] + A[j][1] @ A[j][1] + X6[m][1] @ X6[m][1])) - round(float(n))) < 1e-5]
    print("shifts of the second E8 with SU(6) or SO(8):", [A[j][0] for j in keep], "; of the first with E6, SO(10) or SU(5):", len(big), "; close", len(todo), flush=True)
    out, mine = [], todo[int(a)::int(b)]
    for n, V in enumerate(mine):
        if time.time() - t0 > float(limit):
            print("STOPPED at", n, "of", len(mine))
            break
        X, g = np.array([p for _, p, _, _ in SS.chirals(L, V)]), SS.gauge(L, V)
        in1, in2 = (abs(g[:, L.off[1]:]) < 1e-6).all(1), (abs(g[:, :L.off[1]]) < 1e-6).all(1) & (abs(g[:, L.off[2]:]) < 1e-6).all(1)
        hid = [(len(q), round(float(((X @ q[0])**2).sum()) / 2, 1)) for q in blocks(g[in2]) if (len(q), int(np.linalg.matrix_rank(q, tol=1e-6))) in ((30, 5), (24, 4))]
        out.append((V, [f for q in blocks(g[in1]) if (f := families(X, q))], hid))
    pickle.dump(out, open(path, "wb"))
    print("strings", len(out), round(time.time() - t0), "s")
    for k, n in C((tuple(sorted((f[0], f[1]) for f in o[1])), tuple(o[2])) for o in out if any(h[1] < 6 for h in o[2])).most_common(40):
        print("  ", n, "visible (group, net families)", k[0], "hidden (roots, index)", k[1])


def look3(path):
    """the strings of one with exactly three clean families: where the families sit, and what the hidden SU(6) or SO(8) carries"""
    import sixth_susy_engine as SS
    from nosusy_e6_engine import comp
    A, L = comp("E8")[4], SS.left("E8E8E6")
    kinds = {}
    for V, f, h in pickle.load(open(path, "rb")):
        if not any(z[1] == 3 and z[2] == 0 for z in f):
            continue
        ch, g = SS.chirals(L, V), SS.gauge(L, V)
        X = np.array([p for _, p, _, _ in ch])
        in1, in2 = (abs(g[:, L.off[1]:]) < 1e-6).all(1), (abs(g[:, :L.off[1]]) < 1e-6).all(1) & (abs(g[:, L.off[2]:]) < 1e-6).all(1)
        R = max(blocks(g[in1]), key=len)
        H = next(q for q in blocks(g[in2]) if len(q) in (30, 24))
        qv, qh = (abs(X @ R.T) > 1e-6).any(1), (abs(X @ H.T) > 1e-6).any(1)
        T = np.linalg.svd(H)[2][:np.linalg.matrix_rank(H, tol=1e-6)]
        Y = X[qh] @ T.T
        S = simple(H @ T.T)
        lab = np.round(Y @ S.T).astype(int)
        dom = C(tuple(x) for x in lab.tolist() if min(x) >= 0)
        order = np.round(S @ S.T).astype(int)
        ends = [i for i in range(len(S)) if (order[i] == -1).sum() == 1]
        path_, prev = [ends[0]], None
        while len(path_) < len(S) and len(S) == 5:
            n = next(i for i in range(5) if order[path_[-1]][i] == -1 and i != prev)
            prev = path_[-1]
            path_.append(n)
        reps = C({tuple(k[i] for i in path_) if len(S) == 5 else k: n for k, n in dom.items()})
        where = C((ch[i][0], int(np.argmax(ch[i][3])) if ch[i][0] == 0 else "-") for i in np.nonzero(qv)[0])
        key = (A[V[0]][0], A[V[1]][0], f[0][0], h[0], tuple(sorted(where.items(), key=str)), int((qv & qh).sum()), tuple(sorted(reps.items())))
        kinds.setdefault(key, []).append((V, [len(q) for q in blocks(g)], len(X)))
    for k, z in kinds.items():
        print("==", len(z), "strings", z[0], "\n   shift of the first E8", k[0], "of the second", k[1], "families of", k[2], "hidden (roots, index)", k[3], "\n   sector, plane of the family fields:", k[4], "| fields that feel both", k[5], "\n   hidden fields by Dynkin labels", k[6])


def clean(limit="95"):
    """turns (1,1,1)/3 and (0,1,2)/3 (the class with three families), copies in the first E8 and in the E6; the second E8 carries only the shift that leaves E6 x SU(3), on the first turn or on the first and the second"""
    t0 = time.time()
    import build_onetop as T
    import build_planefam as P
    LL, P8 = [v for v in P.locks() if P.sep(v)], P.pairs(False)
    H = [i for i, (g, h) in enumerate(P8) if P.forces(P.keep(g, h, P.ROOTS)) == "E6 x SU(3)"]
    print("shifts of the second E8 that leave E6 x SU(3):", [(P8[i][0].tolist(), P8[i][1].tolist()) for i in H])
    G, seen, tot = gens(T), {}, C()
    for sense in (1, 2):
        L1, S2 = [v for v in LL if P.sep(v) == sense], T.second(True, 3 - sense)[0]
        for i in H:
            for v in L1:
                for q in S2:
                    V1, V2 = [P.V1A, P8[i][0], q[0]], [v, P8[i][1], q[1]]
                    if sum(a @ a for a in V1) % 216 or sum(a @ a for a in V2) % 216 or sum(a @ b for a, b in zip(V1, V2, strict=True)) % 216:
                        continue
                    for tor in range(3):
                        if time.time() - t0 > float(limit):
                            print("STOPPED")
                            return
                        s = P.String(V1, V2, tor)
                        s.w = [np.round(s.X @ G[0].T).astype(int), 0 * np.round(s.X @ G[1].T).astype(int), np.round(s.X @ G[2].T).astype(int)]
                        s.W = s.w[0] + s.w[2]
                        o = look(s, [G[0], G[2]])
                        R = s.roots[(abs(s.roots @ np.vstack([G[0], G[2]]).T) < 1e-6).all(1)]
                        R = R[(abs(R[:, :8]) < 1e-6).all(1) & (abs(R[:, 16:]) < 1e-6).all(1)]
                        # what feels the E6: index and whether it feels us
                        big = max((R[[k for k in range(len(R)) if abs(R[k] @ R[z]) > 1e-6]] for z in range(len(R))), key=len)
                        e = (abs(s.X @ big[:1].T) > 1e-6).any(1)
                        qx = (s.X @ big[0]) ** 2
                        key = (i, o["net"], o["joins"][1, 3, "c"], o["joins"][1, 3, "w"], round(float((s.m * qx).sum()) / 2, 1), int(s.m[e & s.W.any(1)].sum()), tuple(sorted(C(np.array(s.nm)[e].tolist()))))
                        tot["all"] += 1
                        seen.setdefault(key, [0, (V1, V2, tor), s.name(), o["pairs"], o["hid"]])[0] += 1
    print("strings", tot["all"], round(time.time() - t0), "s; kinds", len(seen))
    for k, z in sorted(seen.items(), key=lambda x: (len(set(x[0][1])) > 1, -x[1][0]))[:16]:
        print("  ", z[0], "shift", k[0], "net", k[1], "colour joins", k[2], "weak", k[3], "| index of the E6", k[4], "fields that feel E6 and us", k[5], "classes", k[6], "|", z[2], "pairs", z[3])


def isometry(R, S):
    """matrix that takes the simple roots of R to the rows of S (same diagram)"""
    f = np.array([1, .9, .83, .71, .59, .43, .29, .17]) ** 3
    pos = [r for r in R if r @ f > 0]
    keys = {tuple(np.round(2 * r).astype(int)) for r in pos}
    T = np.array([r for r in pos if not any(tuple(np.round(2 * (r - q)).astype(int)) in keys for q in pos)])
    assert len(T) == 8
    g, want = np.round(T @ T.T), np.round(S @ S.T)

    def grow(p):
        if len(p) == 8:
            return p
        for i in range(8):
            if i not in p and all(g[i, q] == want[len(p), k] for k, q in enumerate(p)):
                z = grow([*p, i])
                if z:
                    return z
        return None
    return np.linalg.solve(T[grow([])], S)


def six(path, a="0", b="1", limit="100"):
    """E8 x E8 x E6 with the turn (1, 1, 2)/6 on the right, two copies in the first E8 with the shift that fuses both, every shift of the other two blocks"""
    t0 = time.time()
    import build_planefam as P
    import sixth_susy_engine as SS
    from nosusy_e6_engine import comp
    F, M2 = fuse()
    v = next(x[0] for x in F if x[1][0] and x[2][1])
    A, X6 = comp("E8")[4], comp("E6")[4]
    r = comp("E8")[0]
    J = isometry(P.ROOTS / 2, comp("E8")[1])                    # from the coordinates used here to those of the engine
    assert np.allclose(np.sort(np.round((P.ROOTS / 2 @ J) @ r.T, 6), None), np.sort(np.round(r @ r.T, 6), None))
    A.append((("fuse",), v @ J, 0))
    me, L = len(A) - 1, SS.left("E8E8E6")
    G = [np.hstack([M @ J, np.zeros((4, L.off[-1] - J.shape[1]))]) for M in (P.SM, M2)]
    todo = [(me, j, m) for j in range(len(A) - 1) for m in range(len(X6)) if abs(3 * (v @ v + A[j][1] @ A[j][1] + X6[m][1] @ X6[m][1]) - round(float(3 * (v @ v + A[j][1] @ A[j][1] + X6[m][1] @ X6[m][1])))) < 1e-5]
    print("other shifts", len(A) - 1, "x", len(X6), "; combinations that close", len(todo), round(time.time() - t0, 1), "s", flush=True)
    out = []
    mine = todo[int(a)::int(b)]
    for n, V in enumerate(mine):
        if time.time() - t0 > float(limit):
            print("STOPPED at", n, "of", len(mine))
            break
        ch, g = SS.chirals(L, V), SS.gauge(L, V)
        s = type("S", (), {})()
        s.X, s.m = np.array([p for _, p, _, _ in ch]), np.ones(len(ch), int)
        s.roots = g
        s.w = [np.round(s.X @ q.T).astype(int) for q in G]
        s.W = sum(s.w)
        out.append((V, A[V[1]][0], X6[V[2]][0], look2(s, G), C((c[0], bool((~w.any()) and x.any())) for c, w, x in zip(ch, s.W, s.w[0], strict=True))))
    pickle.dump(out, open(path, "wb"))
    print("strings", len(out), round(time.time() - t0), "s; net Q", C(o[3]["net"][0] for o in out), "; unpaired octets with a doublet", C(o[3]["odd"] for o in out), "; net:", C(o[3]["net"] for o in out).most_common(8))


def look2(s, G):
    c = C(map(tuple, s.W.tolist()))
    zero = ~s.W.any(1)
    x = s.X @ np.vstack(G).T
    R = s.roots[(abs(s.roots @ np.vstack(G).T) < 1e-6).all(1)]
    left, hid = set(range(len(R))), []
    while left:
        st, comp = [left.pop()], []
        while st:
            a = st.pop()
            comp.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-6]
            left -= set(n)
            st += n
        q = (s.X @ R[comp][0]) ** 2
        hid.append((len(comp), int(np.linalg.matrix_rank(R[comp], tol=1e-6)), round(float(q.sum()) / 2, 2), round(float(q[s.W.any(1)].sum()) / 2, 2)))
    other = sum(n for a, n in c.items() if (a[3] + 2 * (a[0] + 2 * a[1]) + 3 * a[2]) % 6)
    cub = float(abs(np.array([(x[:, 3] + x[:, 7])**3, (x[:, 3] + x[:, 7]) * x[:, 2]**2, (x[:, 3] + x[:, 7])]).sum(1)).max())
    return dict(net=tuple(c[z] - c[tuple(-y for y in z)] for z in KINDS.values()), pairs=tuple(min(c[z], c[tuple(-y for y in z)]) for z in KINDS.values()), odd=c[(1, 1, 1, 3)] - c[(-1, -1, -1, -3)], octets=c[(1, 1, 0, 0)], triplets=c[(0, 0, 2, 0)],
                joins=(int((zero & s.w[0][:, :2].any(1)).sum()), int((zero & (s.w[0][:, 2] != 0)).sum())), loose=other, hid=sorted(hid, reverse=True), Hu=c[(0, 0, 1, 3)], check=round(cub, 4), n=len(s.X), groups=len(s.roots))


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    {"count": count, "three": three, "six": six, "clean": clean, "joins": joins, "hidden": hidden, "e6": e6, "one": one, "look3": look3}[sys.argv[1]](*sys.argv[2:])
