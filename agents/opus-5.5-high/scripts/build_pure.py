# ruff: noqa: E501, E741
"""build-pure: strings whose hidden force has no matter at all  (report build-pure.md)

Class of build_planefam: left E8 x E8 x E6, right turns (1,1,1)/3 and (0,1,2)/3, our forces in the first E8.  The hidden force sits in the E6 with no shift of the first turn there (section 2 of the report).
turns         : for each turn with one supersymmetry, which phases of a root are neither force nor matter
one SCAN OUT  : one copy of our forces, every closing string (SCAN = output of build_planefam.py scan): matter of every hidden force, families
line SECONDS SEED OUT : an order-three line that splits E6 x SU(3) inside the second E8, the first turn only in the SU(3), the second turn cuts the E6: matter of the hidden force and families, strings drawn at random
six LIST OUT  : turn (1,1,2)/6, left lattice N(E6^4) minus an A2 (LIST = output of nosusy_e6_list.py scan): an E6 block whose roots only have the phases 0 and 1/2, pure forces and families
scale         : the superpartner scale fixed by k_Y and k x C, one loop
final A B ... : for the strings of `six` with three families: top at first order, what the flat directions leave, pairs without a partner, triplets and octets
Counts of charges only.
"""
import collections
import itertools
import math
import pickle
import sys
import time

import build_planefam as P
import numpy as np

C = collections.Counter
COX = {(2, 1): 2, (6, 2): 3, (12, 3): 4, (20, 4): 5, (30, 5): 6, (42, 6): 7, (56, 7): 8, (72, 8): 9, (24, 4): 6, (40, 5): 8, (60, 6): 10, (84, 7): 12, (112, 8): 14, (72, 6): 12, (126, 7): 18, (240, 8): 30}
NAME = {(24, 4): "SO(8)", (40, 5): "SO(10)", (60, 6): "SO(12)", (84, 7): "SO(14)", (112, 8): "SO(16)", (72, 6): "E6", (126, 7): "E7", (240, 8): "E8"}


def turns():
    F = {"Z3 (1,1,1)/3": [(3, (1, 1, 1))], "Z4 (1,1,2)/4": [(4, (1, 1, 2))], "Z6 (1,1,2)/6": [(6, (1, 1, 4))], "Z6 (1,2,3)/6": [(6, (1, 2, 3))], "Z7 (1,2,4)/7": [(7, (1, 2, 4))],
         "Z8 (1,2,5)/8": [(8, (1, 2, 5))], "Z8 (1,3,4)/8": [(8, (1, 3, 4))], "Z12 (1,4,7)/12": [(12, (1, 4, 7))], "Z12 (1,5,6)/12": [(12, (1, 5, 6))],
         "Z2 x Z2": [(2, (1, 1, 0)), (2, (0, 1, 1))], "Z2 x Z4": [(2, (1, 1, 0)), (4, (0, 1, 3))], "Z2 x Z6": [(2, (1, 1, 0)), (6, (0, 1, 5))], "Z2 x Z6'": [(2, (1, 1, 0)), (6, (1, 1, 4))],
         "Z3 x Z3": [(3, (1, 1, 1)), (3, (0, 1, 2))], "Z3 x Z6": [(3, (1, 2, 0)), (6, (0, 1, 5))], "Z4 x Z4": [(4, (1, 3, 0)), (4, (0, 1, 3))], "Z6 x Z6": [(6, (1, 5, 0)), (6, (0, 1, 5))]}
    for k, g in F.items():
        assert all(sum(v) % n == 0 for n, v in g)
        N = [n for n, _ in g]
        G = set(itertools.product(*map(range, N)))
        pl = [tuple(v[i] % n for n, v in g) for i in range(3)]
        no = {tuple((s * a) % n for a, n in zip(c, N, strict=True)) for c in pl for s in (1, -1)}
        free = G - no - {(0,) * len(N)}
        order = C(math.lcm(*(n // math.gcd(a, n) for a, n in zip(c, N, strict=True))) for c in free)
        print(f"{k:16s} phases {len(G):3d}  matter {len(no)}  neither: {len(free)}  by order {dict(sorted(order.items()))}")


def parts(R):
    """simple pieces of a root system"""
    left, out = list(range(len(R))), []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-4]
            left = [b for b in left if b not in n]
            st += n
        out.append(R[c])
    return sorted(out, key=len, reverse=True)


def kind(r):
    k = len(r), int(np.linalg.matrix_rank(r, tol=1e-4))
    return NAME.get(k, f"SU({k[1] + 1})"), COX[k]


def tab(g, h, six, r=None):
    """states by norm n/9, phase q, class c; with r: each one weighted by (weight along r)^2, twice the index"""
    X, c = P.vecs(g, six)
    n, d = 9 * (X**2).sum(1) // 54**2, (X - 3 * g) @ h
    assert not (d % 324).any()
    T = np.zeros((19, 3, 3))
    np.add.at(T, (n, d // 324 % 3, c if six else 0 * n), 1 if r is None else (X @ r / 108.)**2)
    return T


def sectors(v1, v2, six, r=None):
    return [tab(v1, v2, six, r)] + [tab(v2 + a * v1, v1, six, r) for a in range(3)]


def index(A, z, t):
    """sum over the turned fields of weight^2 / 2, that is the index with a fundamental = 1/2 each; A = tables of the three blocks, z = scalar products, t = phase"""
    d11, x12, tot = z[0] // 108, z[2] // 216, 0.
    for s in range(4):
        a, b, c = (x[s] for x in A)
        m = np.zeros((3, 3))
        ab = np.zeros((19, 3))
        for n, q in zip(*np.nonzero(a[:, :, 0]), strict=True):
            for q2 in range(3):
                ab[n:, (q + q2) % 3] += a[n, q, 0] * b[:19 - n, q2, 0]
        for q, q2 in itertools.product(range(3), repeat=2):
            m[(q + q2) % 3] += np.einsum("n,nc->c", ab[::-1][:, q], c[:, q2])
        if s == 0:
            tot += m[:, 1:].sum() + 3 * m[(-x12 - t) % 3, 0]
        else:
            e = s - 1
            half = (2 * x12 + e * d11) // 2                                       # (3 g.V1) / 2 in the notation of build_planefam.scan
            tot += sum(m[q].sum() for q in range(3) if (q + half - t) % 3)
    return tot / 2


def unturned(v1, R, r):
    """fields without turn: first shift 1/3; the second shift only says which plane, and phase (0, not 0) is thrown away"""
    x = R[(R @ v1) // 12 % 3 == 1]
    return ((x @ r / 4.)**2).sum() / 2


def one(path, out):
    """every closing string with three whole families (net) or not, colour and weak apart, whose first shift is zero on the E6"""
    t0 = time.time()
    LL, P8, P6, res = pickle.load(open(path, "rb"))
    z6 = [k for k, p in enumerate(P6) if not p[0].any()]
    H = {k: [(q, *kind(q)) for q in parts(P.keep(*P6[k], P.R6))] for k in z6}
    print("E6 with the first shift zero:", [(k, [x[1] for x in H[k]]) for k in z6])
    A = [sectors(P.V1A, v, False) for v in LL]
    B = {}
    T6 = {k: [sectors(*P6[k], True, x[0][0]) for x in H[k]] for k in z6}
    seen, rows = {}, []
    for net, i, j, k, t, _ in res:
        if j not in T6 or P.sep(LL[k]) != 1:
            continue
        if i not in B:
            B[i] = sectors(*P8[i], False), [(q, *kind(q)) for q in parts(P.keep(*P8[i], P.ROOTS))]
        z = [sum(int(x @ y) for x, y in zip(p, q, strict=True)) for p, q in (((P.V1A, P8[i][0], P6[j][0]),) * 2, ((P.V1A, P8[i][0], P6[j][0]), (LL[k], P8[i][1], P6[j][1])))]
        z = z[0], 0, z[1]
        key = (i, j, k, t)
        ix = tuple((x[1], x[2], round(index((A[k], B[i][0], T), z, t), 2)) for x, T in zip(H[j], T6[j], strict=True))
        rows.append((net, key, ix, tuple(x[1] for x in B[i][1])))
        seen[key] = ix
    print("strings", len(rows), "seconds", round(time.time() - t0))
    for fam in (True, False):
        r = [x for x in rows if (x[0] == (3,) * 5) == fam]
        print("three whole families" if fam else "others", len(r))
        c = C((tuple((n, m) for n, _, m in x[2])) for x in r)
        for a, n in sorted(c.items(), key=lambda y: str(y[0])):
            print("    ", n, "strings; (hidden force in E6, index of its matter)", a)
    pickle.dump(rows, open(out, "wb"))


# ---------------------------------------------------------------- with a line: three order-three operations t, w (turns) and l (no turn)
SEC = [(0, 0, k) for k in range(3)] + [(1, 0, k) for k in range(3)] + [(a, 1, k) for a in range(3) for k in range(3)]


def d3(a, b):
    """3 a.b of two shifts of the 22 directions, whole or None"""
    s = sum(int(x @ y) for x, y in zip(a, b, strict=True))
    return None if s % 108 else s // 108


def block(V, b, cols):
    """tables of one block for the 15 sectors: [norm n/9, phase with t (or with w in the sector t), phase with l, class, column]"""
    out = []
    for a, c, k in SEC:
        g = a * V[0] + c * V[1] + k * V[2]
        g = P.shorten(g, b == 2)
        X, cl = P.vecs(g, b == 2)
        n, h = 9 * (X**2).sum(1) // 54**2, V[1] if (a, c) == (1, 0) else V[0]
        g0 = a * V[0] + c * V[1] + k * V[2]
        # the phase is taken from p itself and the unreduced shift, so that the constant below is the same for every block
        d, e = (X - 3 * g0) @ h, (X - 3 * g0) @ V[2]
        assert not (d % 324).any() and not (e % 324).any()
        W = cols(X)
        T = np.zeros((19, 3, 3, 3, W.shape[1]))
        np.add.at(T, (n, d // 324 % 3, e // 324 % 3, cl if b == 2 else 0 * n), W)
        out.append(T)
    return out


def ours(X):
    w = X @ P.SM.T
    return np.array([(w == 54 * np.array(k)).all(1) * 1. - (w == -54 * np.array(k)).all(1) for k in P.KIND.values()] + [np.ones(len(X))]).T


def conv(A, B):
    """product of two blocks: norms and phases add; A has no class"""
    out = np.zeros((19, 3, 3, 3, A.shape[-1], B.shape[-1]))
    for n, q, e in zip(*np.nonzero(A[:, :, :, 0].any(-1)), strict=True):
        for q2, e2 in itertools.product(range(3), repeat=2):
            out[n:, (q + q2) % 3, (e + e2) % 3] += A[n, q, e, 0][None, None, :, None] * B[:19 - n, q2, e2][:, :, None, :]
    return out


F3 = (3.,) * 5, (-3.,) * 5                                       # the hand is a choice of name
W3 = np.exp(2j * np.pi / 3 * np.outer(range(3), range(3)))


def meet(A, B):
    """states of norm 2 of every sector: [phase, phase with l, class, column, column]"""
    out = []
    for a, b in zip(A, B, strict=True):
        x, y = np.einsum("qu,ev,nqei->nuvi", W3, W3, a, optimize=True), np.einsum("qu,ev,nqecj->nuvcj", W3, W3, b[::-1], optimize=True)
        out.append(np.einsum("uq,ve,nuvi,nuvcj->qecij", W3.conj(), W3.conj(), x, y, optimize=True).real / 9)
    return out


def glue(M, V, eps):
    """fields: left minus right, left plus right, and the bosons of force; matrices (columns of the first two blocks x column of the third)"""
    net, allf, force = 0, 0, 0
    D = [[d3(V[i], V[j]) for j in range(3)] for i in range(3)]
    for s, (a, b, k) in enumerate(SEC):
        x = [a * D[0][j] + b * D[1][j] + k * D[2][j] for j in range(3)]
        E = [b * eps[0] + k * eps[1], -a * eps[0] + k * eps[2], -a * eps[1] - b * eps[2]]      # antisymmetric
        c = [(2 * x[j] + E[j]) % 3 for j in range(3)]
        m = M[s][:, -c[2] % 3]
        if (a, b) == (0, 0):
            z = m[(1 - c[0]) % 3, 0]
            net, allf, force = net + z, allf + z, force + m[-c[0] % 3, 0]
        elif (a, b) == (1, 0):
            z = m[:, 1:].sum((0, 1)) + 3 * m[-c[1] % 3, 0]
            net, allf = net + z, allf + z
        else:
            z, y = m[(1 - c[0]) % 3].sum(0), m[(2 - c[0]) % 3].sum(0)
            net, allf = net + z - y, allf + z + y
    return net, allf, force


def join2(A, B):
    return [conv(x, y)[:, :, :, 0].reshape(19, 3, 3, -1) for x, y in zip(A, B, strict=True)]


def line(secs, seed, out):
    t0, rng = time.time(), np.random.default_rng(int(seed))
    LL = [v for v in P.locks() if P.sep(v) == 1]
    E8, E6 = np.array(list(P.lattice())), np.array(list(P.lattice(True)))
    a_ = E8[(E8 @ P.SM[:3].T % 18 == 0).all(1)]
    P8, P6 = [], P.pairs(True)
    for v1, v2 in P.pairs(False):
        big = [q for q in parts(P.keep(v1, 0 * v1, P.ROOTS)) if kind(q)[0] == "E6"]
        if big:
            H = [q for q in parts(P.keep(v1, v2, P.ROOTS)) if not (abs(q @ big[0].T).sum(1) == 0).any() and np.linalg.matrix_rank(np.vstack([q, big[0]])) == 6]
            H = [q for q in H if kind(q)[1] == 6]
            if H:
                P8.append((v1, v2, H[0]))
    print("line: shifts of the visible E8", len(a_), "of the E6", len(E6), "; second E8 (first shift, second shift) that leave", [kind(h)[0] for *_, h in P8], "; pairs of E6", len(P6), flush=True)
    KEEP, rows, tried = {}, [], 0

    def get(k, V, b, cols):
        if k not in KEEP:
            KEEP[k] = block(V, b, cols)
        return KEEP[k]
    while time.time() - t0 < float(secs):
        i, j, k = int(rng.integers(len(LL))), int(rng.integers(len(P8))), int(rng.integers(len(P6)))
        v1, v2, h = P8[j]
        V1, V2 = [P.V1A, v1, P6[k][0]], [LL[i], v2, P6[k][1]]
        if sum(int(x @ x) for x in V1) % 216 or sum(int(x @ x) for x in V2) % 216 or d3(V1, V2) is None:
            continue
        # every line: a in the visible E8, + v1 in the second, c in the E6
        A = np.stack([(a_ * a_).sum(1), a_ @ V1[0], a_ @ V2[0]], 1)
        B = np.stack([(E6 * E6).sum(1), E6 @ V1[2], E6 @ V2[2]], 1)
        z = np.array([v1 @ v1, v1 @ V1[1], v1 @ V2[1]])
        S = A[:, None] + B[None] + z
        x, y = np.nonzero((S[..., 0] % 216 == 0) & (S[..., 1] % 108 == 0) & (S[..., 2] % 108 == 0))
        if not len(x):
            tried += 1
            continue
        q = int(rng.integers(len(x)))
        a, c = a_[x[q]], E6[y[q]]
        V = [V1, V2, [a, v1, c]]
        X = get((0, i, x[q]), [u[0] for u in V], 0, ours)
        Y = get((1, j), [u[1] for u in V], 1, lambda W, h=h: np.array([np.ones(len(W)), ((W @ h[0]) / 108.)**2]).T)
        W = get((2, k, y[q]), [u[2] for u in V], 2, lambda W: np.ones((len(W), 1)))
        AB = meet(join2(X, Y), W)                                                          # columns: (5 kinds, 1) x (1, H)
        tried += 1
        for e in itertools.product(range(3), repeat=3):
            n, m, _ = glue(AB, V, e)
            net = tuple((-n.reshape(6, 2)[:5, 0]).round(3).tolist())
            rows.append((net, round(float(m.reshape(6, 2)[5, 1]) / 2, 3), round(float(m.reshape(6, 2)[5, 0])), (i, j, k, int(x[q]), int(y[q]), e)))
        if len(KEEP) > 3000:
            KEEP.clear()
    P.sys.stdout.flush()
    print("choices of shifts", tried, "strings", len(rows), "seconds", round(time.time() - t0))
    pure = [r for r in rows if r[1] < 1e-6]
    print("hidden force without matter", len(pure), C(r[0] for r in pure).most_common(12))
    print("three whole families", sum(r[0] in F3 for r in rows), "both", sum(r[0] in F3 for r in pure))
    print("matter index with three families", sorted(C(r[1] for r in rows if r[0] in F3).items())[:12])
    pickle.dump((rows, LL, P8, P6, a_, E6), open(out, "wb"))


def six(lst, out, secs="100", a="0", b="1"):
    import json

    from nosusy_e6_engine import comp
    from sixth_susy_engine import chirals, gauge, left
    from sixth_susy_scan import study
    t0, L = time.time(), left("E6E6E6A2A2")
    r, lab = comp("E6")[0], comp("E6")[4]
    ph = [set(np.round(6 * (r @ x[1])).astype(int) % 6) for x in lab]
    half = {i for i, x in enumerate(ph) if x == {0, 3}}
    whole = {i for i, x in enumerate(ph) if x == {0}}
    S = json.load(open(lst))["sm"]
    T = [V for V in S if half & set(V[:3])]
    print("labels of E6 with phases 0 and 1/2:", sorted(half), "; strings with colour and weak force", len(S), "; with such a block", len(T), "; with an E6 untouched", sum(bool(whole & set(V[:3])) for V in S), flush=True)
    rows, c = [], C()
    for n, V in enumerate(T[int(a)::int(b)]):
        if time.time() - t0 > float(secs):
            print("STOPPED at", n, "of", len(T[int(a)::int(b)]))
            break
        X, g = np.array([x[1] for x in chirals(L, V)]), gauge(L, V)
        F = []
        for q in parts(np.round(g * 1e6) / 1e6 * (abs(g) > 1e-7)):
            nm, h = kind(q)
            m = round(float(((X @ q[0])**2).sum()) / 2, 2)
            F.append((nm, h, m))
        pure = tuple(sorted((x[0] for x in F if x[2] == 0), reverse=True))
        top = max((x[1] for x in F if x[2] == 0), default=0)
        fam = None
        if top:
            o = study(L, V)
            fam = max((len([z for z in r_.get("sol", []) if not z["free"]]) for r_ in o["sm"]), default=0) if o else None
            q3 = max(r_["nQ"] for r_ in o["sm"]) if o else None
            rows.append((V, F, fam, q3, o))
        c[pure, "families" if fam else "no three families" if top else ""] += 1
    for k, n in c.most_common(30):
        print("  ", n, k)
    pickle.dump(rows, open(out, "wb"))


def scale():
    """extra matter can only lower 1/alpha_Y at the string, and a lower 1/alpha makes the brake stronger: with no extra matter the scale m is the least one"""
    L = math.log
    MZ, MS = 91.19, 5e17
    ay = 127.95 * (1 - .23122)                                                     # measured, at M_Z

    def y(m, k):
        return (ay - 41 / 6 / (2 * math.pi) * L(m / MZ) - 11 / (2 * math.pi) * L(MS / m)) / k

    def brake(x, c):
        return 1.1e18 * math.sqrt(x) * math.exp(-2 * math.pi * x / c)
    print("1/alpha_Y / (5/3) at the string with m = 1e8:", round(y(1e8, 5 / 3), 1))
    for k in (5 / 3, 49 / 24, 13 / 6, 19 / 6, 11 / 3):
        for c in (5, 6, 8, 12):
            lo, hi = 1., 1e18
            for _ in range(200):
                m = math.sqrt(lo * hi)
                lo, hi = (m, hi) if brake(y(m, k), c) > m else (lo, m)
            print(f"  k_Y {k:.3f}  k C {c:2d}  least scale {m:.1e} GeV  1/alpha {y(m, k):.1f}", " with the factor of 5 of the brake:", *(f"{z:.0e}" for z in ends(y, brake, k, c)))


def ends(y, brake, k, c):
    out = []
    for f in (.2, 5.):
        lo, hi = 1., 1e19
        for _ in range(200):
            m = math.sqrt(lo * hi)
            lo, hi = (m, hi) if f * brake(y(m, k), c) > m else (lo, m)
        out.append(m)
    return out


def final(*paths):
    from nosusy_e6_scan import fractional
    from scipy.optimize import linprog
    from sixth_susy_yukawa import KIND, Model, masses, pick
    c = C()
    for f in paths:
        for V, _, fam, _, o in pickle.load(open(f, "rb")):
            for r in o["sm"] if fam else []:
                for z in r.get("sol", []):
                    if z["free"] or z["kY"] > 3.7:
                        continue
                    M = Model("e6", V, r["c"], r["w"], z["Y"])
                    X, Y, g = M.P, np.array(z["Y"]), M.g
                    seen = np.vstack([M.c, M.w, Y])
                    N = np.array([x for x in X if (abs(seen @ x) < 1e-6).all()])
                    n = len(N)
                    q = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([N.T, np.zeros((N.shape[1], n))]), b_eq=np.zeros(N.shape[1]), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
                    on = N[q.x[n:] > .5] if q.status == 0 else N[:0]
                    rank = 22 - int(np.linalg.matrix_rank(on, tol=1e-5)) if len(on) else 22
                    left = g[(abs(g @ on.T) < 1e-5).all(1)] if len(on) else g
                    al = tuple(kind(a)[0] for a in parts(left))
                    fr = fractional(X, M.c, M.w, Y)
                    w = C(map(tuple, (np.round(np.c_[X @ M.c.T, X @ M.w.T, 6 * (X @ Y)], 2)[fr] + 0.).tolist()))
                    alone = sum(max(0, b - w[tuple(-t + 0. for t in a)]) for a, b in w.items())
                    k = len(pick(X, M.c, M.w, Y, KIND["Hu-"])), masses(M)["up"][:2]
                    row = tuple(V), z["kY"], "mirror Q", z["mirror Q"], "extra d", z["extra d"], "extra u", z["extra u"], "loose", z["fractional"], "loose without a partner", alone, "neutral", n, "on", len(on), "rank left", rank, "forces left", al, "trace", round(float(abs(X.sum(0)).max()), 6), "Hu, up quarks with a first-order mass (any Higgs, one Higgs)", k
                    c[z["kY"], z["fractional"] > 0, rank, al, k[1]] += 1
                    if z["kY"] < 2.5 or k[1] == (1, 1):
                        print(*row, flush=True)
    for k, n in sorted(c.items(), key=str):
        print("  ", n, "(k_Y, loose charges, rank left, forces left, up quarks)", k)


if __name__ == "__main__":
    print("==", sys.argv[1], flush=True)
    dict(turns=turns, one=one, line=line, six=six, scale=scale, final=final)[sys.argv[1]](*sys.argv[2:])
