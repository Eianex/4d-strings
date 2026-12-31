# ruff: noqa: E501, E741
r"""build-planefam: the three planes tied to the three families by a second operation that also turns the planes (report build-planefam.md)

Left lattice L = E8 x E8 x E6, right lattice E6, right-moving turns  t = (1,1,1)/3  and  w = (0,1,2)/3,  left shifts V1, V2 with 3V in L.
V1 = centre of the family SU(3) F of the first E8.  V2 = (0,1,2)/3 on F (the lock: plane i = label i + offset) times an element that may separate colour and weak.
Net one-handed fields from the modular orbit of the pairs of operations (section 3 of the report).  Shifts in units 1/18, vectors in units 1/54.

lock           : offsets of every member of a family, forces left in the first E8, first-order masses
control        : cubic sums of all 22 charges, and the same string written with t w instead of w
scan OUT.pkl   : all locks x all pairs of hidden shifts x three phases: net content (half a minute)
simple OUT.pkl : the three-family ones with colour and weak apart: contents, loose charges, D = 0 with the usual Y, and with whole charges
zeros OUT.pkl  : two checks quoted in the report
vacuum OUT.pkl RES.json N ... : strings N of the list of simple: D = 0 for the whole group and no cubic F, masses at first order
"""
import collections
import itertools
import pickle
import sys
import time

import numpy as np

C = collections.Counter
E = np.eye(8, dtype=int)
SM = np.array([E[0] - E[1], E[1] - E[2], E[3] - E[4], [-2, -2, -2, 3, 3, 0, 0, 0]])   # colour, colour, 2 T3, 6Y
F = np.array([E[5] - E[6], E[6] - E[7]])                                 # family SU(3); in the third block the same A2 is the one of space
WW = E[3] - E[2]                                                         # Y + colour + weak weights
KIND = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def near(v, norm):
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


ROOTS = near(np.zeros(8, int), 2)
ROOTS = ROOTS[(ROOTS**2).sum(1) == 648] // 9                             # units 1/2
G2 = np.array([[2, 1], [1, 2]])                                          # 3 x inverse Gram of A2


def vecs(v, six, norm=2):
    """block lattice* + v/18 up to the norm: vectors in units 1/54 and the class in E6*/E6 (0 for E8)"""
    if not six:
        return 3 * near(v, norm), None
    P = near(v, norm + 2 / 3 + .01)
    a = P @ F.T // 18                                                    # v has no A2 part
    P = 3 * P - 18 * (a @ G2 @ F)
    P, i = np.unique(P, axis=0, return_index=True)
    c = ((a[i] @ [1, 2]) % 3)
    ok = (P**2).sum(1) <= norm * 54**2
    return P[ok], c[ok]


class Sector:
    """left vectors of L* + Vg with norm 2: weights under a set of charges, q = 3 (p - Vg).Vh mod 3, class"""

    def __init__(self, g, h, charges):
        """g, h: lists of three shifts (units 1/18); charges: list of three arrays (rows, units 1)"""
        tab = {(0, (0,) * len(charges[0]), 0, 0): 1}
        for b in range(3):
            P, c = vecs(g[b], b == 2)
            n = (P**2).sum(1)
            d = (P - 3 * g[b]) @ h[b]                                    # units 1/(54 x 18)
            assert (d % 324 == 0).all() and (9 * n % 54**2 == 0).all()
            w = P @ charges[b].T
            t = C(zip((9 * n // 54**2).tolist(), map(tuple, w.tolist()), (d // 324 % 3).tolist(), (c if c is not None else 0 * n).tolist(), strict=True))      # weights in units 1/54
            new = C()
            for (a, x, q, k), m in tab.items():
                for (a2, x2, q2, k2), m2 in t.items():
                    if a + a2 <= 18:
                        new[a + a2, tuple(i + j for i, j in zip(x, x2, strict=True)), (q + q2) % 3, k + k2] += m * m2
            tab = new
        self.t = [(x, q, k, m) for (a, x, q, k), m in tab.items() if a == 18]


def dot3(a, b):
    """3 a.b, whole"""
    s = sum(int(x @ y) for x, y in zip(a, b, strict=True))
    assert s % 108 == 0
    return s // 108


def closes(V1, V2):
    a, b, c = (sum(int(x @ y) for x, y in zip(p, q, strict=True)) for p, q in ((V1, V1), (V2, V2), (V1, V2)))
    return a % 216 == 0 and b % 216 == 0 and c % 108 == 0


def fix(V1, V2):
    """add a root to V2 so that 3 V1.V2 is even"""
    if dot3(V1, V2) % 2 == 0:
        return V2
    for b in range(3):
        for r in ROOTS:
            if b == 2 and (F @ r).any():
                continue
            U = list(V2)
            U[b] = V2[b] + 9 * r
            if dot3(V1, U) % 2 == 0:
                return U
    raise ValueError


def net(V1, V2, charges, tor=0, parts=False):
    """net content {weights: left minus right}; tor = 0, 1, 2: the one choice left by the modular orbit"""
    V2 = fix(V1, V2)
    out = {}
    U = C()
    for b in range(3):
        R = ROOTS if b < 2 else ROOTS[~(ROOTS @ F.T).any(1)]
        ph = R @ V1[b]
        assert (ph % 12 == 0).all()
        for w in (R[ph // 12 % 3 == 1] @ charges[b].T):
            U[tuple((w * 27).tolist())] += 1
    out["U"] = U
    T = C()
    x12 = dot3(V1, V2) // 2                                              # 3 (1/2) V1.V2
    for x, q, k, m in Sector(V1, V2, charges).t:
        T[x] += m * (1 if k else 3 * ((q + x12 + tor) % 3 == 0))
    out["t"] = T
    for a in range(3):
        g = [V2[b] + a * V1[b] for b in range(3)]
        T = C()
        half = dot3(g, V1)
        assert dot3(g, g) % 2 == 0
        assert half % 2 == 0
        for x, q, _, m in Sector(g, V1, charges).t:
            T[x] += m * (0, 1, -1)[(q + half // 2 - tor) % 3]
        out["w" + "t" * a] = T
    if parts:
        return out
    tot = C()
    for c in out.values():
        for w, n in c.items():
            tot[w] += n
    return tot


def odd(c):
    o = {}
    for w in c:
        m = tuple(-i for i in w)
        n = c[w] - c.get(m, 0)
        if n:
            o[w], o[m] = n, -n
    return o


def cartan():
    """orthogonal frame of all 22 charges"""
    B6 = [E[i] - E[i + 1] for i in range(4)] + [np.array([1, 1, 1, 1, 1, 0, 0, 0]), np.array([0, 0, 0, 0, 0, 1, 1, 1])]
    out = []
    for b in range(3):
        M = np.zeros((22, 8), int)
        M[8 * b: 8 * b + (8 if b < 2 else 6)] = E if b < 2 else np.array(B6)
        out.append(M)
    return out


def anomalies(V1, V2, tor):
    """cubic sums over all 22 orthonormal charges: Q_ijk = c (tr_i d_jk + tr_j d_ik + tr_k d_ij), one anomalous U(1) at most; (worst violation, c, trace)"""
    n = net(V1, V2, cartan(), tor)
    X, m = np.array(list(n), float) / 54, np.array(list(n.values()), float)
    X[:, 20] /= 5**.5
    X[:, 21] /= 3**.5
    G = 2 * np.eye(4) - np.eye(4, k=1) - np.eye(4, k=-1)
    X[:, 16:20] = X[:, 16:20] @ np.linalg.inv(np.linalg.cholesky(G)).T
    Q3, tr, d = np.einsum("a,ai,aj,ak->ijk", m, X, X, X, optimize=True), m @ X, np.eye(22)
    S = np.einsum("i,jk->ijk", tr, d) + np.einsum("j,ik->ijk", tr, d) + np.einsum("k,ij->ijk", tr, d)
    c = (Q3 * S).sum() / (S * S).sum() if abs(S).max() > 1e-9 else 0
    return float(abs(Q3 - c * S).max()), float(c), float(np.linalg.norm(tr))


V1A = np.array([0, 0, 0, 0, 0, 6, 6, -12])
Z = np.zeros(8, int)
R6 = ROOTS[~(ROOTS @ F.T).any(1)]
P27 = vecs(Z, True, 4 / 3)
W27 = P27[0][P27[1] == 1]                                                # the 27 of E6, units 1/54


def lattice(six=False):
    B = np.array([[2, 0, 0, 0, 0, 0, 0, 0], *[E[i] - E[i - 1] for i in range(1, 7)], [.5] * 8])
    if six:
        r = [p for p in R6 if tuple(p) > (0,) * 8]
        pos = {tuple(p) for p in r}
        B = np.array([p for p in r if not any(tuple(p - q) in pos for q in r)]) / 2
    for k in itertools.product(range(3), repeat=len(B)):
        yield np.round(6 * (np.array(k) @ B)).astype(int)                 # V in units 1/18


def shorten(v, six=False):
    """shortest vector of v + block lattice"""
    R = R6 if six else ROOTS
    while True:
        U = v + 9 * R
        n = (U * U).sum(1)
        i = n.argmin()
        if n[i] >= v @ v:
            return v
        v = U[i]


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
    names = {(126, 7): "E7", (72, 6): "E6", (84, 7): "SO(14)", (60, 6): "SO(12)", (40, 5): "SO(10)", (24, 4): "SO(8)"}
    return " x ".join(sorted(names.get(o, f"SU({o[1] + 1})") for o in out)) or "-"


def keep(v1, v2, R):
    return R[((R @ v1) // 12 % 3 == 0) & ((R @ v2) // 12 % 3 == 0)]


def sep(v):
    """W.V2 in thirds: 0 if colour and weak stay inside one SU(5)"""
    return int(WW @ v) % 18 // 6


# ---------------------------------------------------------------- the list
def locks():
    """V2 on the first E8: colour and weak kept, (0,1,2)/3 on F; each with both parities of 3 V1.V2"""
    out = []
    for v in lattice():
        if (SM[:3] @ v % 18 == 0).all() and (F[0] @ v % 18) // 6 == (F[1] @ v % 18) // 6 == 1:
            v = shorten(v)
            r = next(r for r in ROOTS if (r @ V1A) // 12 % 2)
            out += [v, v + 9 * r]
    return out


def orbits(V, code, R, six):
    """orbits of the shifts V (mod the lattice) under the reflections in R: one representative each"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n, row, col = len(V), [], []
    for r in R[[tuple(x) > (0,) * 8 for x in R]]:
        W_ = V - np.outer((V @ r) // 2, r) // 2                         # v - (v.r) r with r in units 1/2
        assert ((V @ r) % 2 == 0).all()
        row.append(np.arange(n))
        col.append(code(W_))
    if not row:
        return list(range(n))
    row, col = np.concatenate(row), np.concatenate(col)
    lab = connected_components(coo_matrix((np.ones(len(row)), (row, col)), shape=(n, n)), directed=False)[1]
    return np.unique(lab, return_index=True)[1].tolist()


def pairs(six):
    """pairs of hidden shifts, one for each orbit of the Weyl group: first shift up to all reflections, second up to those that fix the first modulo the lattice.  E6: 208, also by Burnside"""
    V, R = np.array(list(lattice(six))), R6 if six else ROOTS
    simple_ = [r for r in R if tuple(r) > (0,) * 8]
    pos = {tuple(r) for r in simple_}
    S = np.array([r for r in simple_ if not any(tuple(r - q) in pos for q in simple_)])
    key = {tuple(k): i for i, k in enumerate(((V @ S.T) // 12 % 3 if not six else np.c_[(V @ S.T) // 12 % 3, (V @ W27.T) // 324 % 3]).tolist())}
    assert len(key) == len(V)

    def code(X):
        return np.array([key[tuple(k)] for k in ((X @ S.T) // 12 % 3 if not six else np.c_[(X @ S.T) // 12 % 3, (X @ W27.T) // 324 % 3]).tolist()])
    return [(shorten(V[i], six), shorten(V[x], six)) for i in orbits(V, code, S, six) for x in orbits(V, code, R[(R @ V[i]) // 12 % 3 == 0], six)]


def table(g, h, six, ours):
    """number of vectors of norm n/9, phase q, class c; columns = signed kinds, or 1"""
    P, c = vecs(g, six)
    n, d = 9 * (P**2).sum(1) // 54**2, (P - 3 * g) @ h
    assert (d % 324 == 0).all()
    q, c = d // 324 % 3, c if six else 0 * n
    X = np.zeros((19, 3, 3 if six else 1, 5 if ours else 1), int)
    if ours:
        w = P @ SM.T
        for j, k in enumerate(KIND.values()):
            for s in (1, -1):
                i = (w == 54 * s * np.array(k)).all(1)
                np.add.at(X, (n[i], q[i], c[i], j), s)
    else:
        np.add.at(X, (n, q, c, 0), 1)
    return X


def four(v1, v2, six, ours):
    return [table(v1, v2, six, ours)] + [table(v2 + a * v1, v1, six, ours) for a in range(3)]


def scan(path):
    t0, LL, P8, P6 = time.time(), locks(), pairs(False), pairs(True)
    print("locks", len(LL) // 2, "; pairs of hidden shifts, E8 and E6:", len(P8), len(P6))
    A, B8, B6 = [four(V1A, v, 0, 1) for v in LL], [four(*p, 0, 0) for p in P8], [four(*p, 1, 0) for p in P6]
    def sg(a, b):
        return np.array([a @ a, b @ b, a @ b])
    sA, s8, s6, res = [sg(V1A, v) for v in LL], [sg(*p) for p in P8], [sg(*p) for p in P6], []
    for (i, x), (j, y) in itertools.product(enumerate(s8), enumerate(s6)):
        use = [k for k, z in enumerate(sA) if not ((x + y + z) % 216).any()]
        if not use:
            continue
        H = []
        for s in range(4):
            h, a, b = np.zeros((19, 3, 3), int), B8[i][s][:, :, 0, 0], B6[j][s][..., 0]
            for n1, q1 in zip(*np.nonzero(a), strict=True):
                for q2 in range(3):
                    h[n1:, (q1 + q2) % 3] += a[n1, q1] * b[:19 - n1, q2]
            H.append(h[::-1])
        for k in use:
            z = x + y + sA[k]
            d11, x12, M = z[0] // 108, z[2] // 216, []
            for s in range(4):
                m = np.zeros((3, 3, 5), int)
                for q1, q2 in itertools.product(range(3), repeat=2):
                    m[(q1 + q2) % 3] += np.einsum("nc,nw->cw", H[s][:, q2], A[k][s][:, q1, 0])
                M.append(m)
            for t in range(3):
                T = [M[0][:, 1].sum(0) + M[0][:, 2].sum(0) + 3 * M[0][(-x12 - t) % 3, 0]]
                for a in range(3):
                    m, half = M[1 + a].sum(1), (2 * x12 + a * d11) // 2
                    T.append(m[(1 + t - half) % 3] - m[(2 + t - half) % 3])
                res.append((tuple((3 - sum(T)).tolist()), i, j, k, t, tuple(tuple((-w).tolist()) for w in T)))
    print("strings (locks x hidden pairs x phases that close, with repetitions):", len(res), "; seconds", round(time.time() - t0))
    for s, name in ((0, "colour and weak inside one SU(5)"), (1, "apart"), (2, "apart, other sense")):
        c = C(r[0] for r in res if sep(LL[r[3]]) == s)
        print(name, sum(c.values()), "; net (Q, u, d, L, e):", c.most_common(6))
        g = [r for r in res if sep(LL[r[3]]) == s and r[0] == (3,) * 5]
        print("   three whole families and nothing turned (net) in the classes t, w, tw, ttw:", sum(not np.any(r[5]) for r in g), "of", len(g))
    pickle.dump((LL, P8, P6, res), open(path, "wb"))


# ---------------------------------------------------------------- one string
def orth(X):
    """charges of cartan() -> 22 orthonormal ones"""
    X = np.array(X, float)
    G = 2 * np.eye(4) - np.eye(4, k=1) - np.eye(4, k=-1)
    X[:, 16:20] = X[:, 16:20] @ np.linalg.inv(np.linalg.cholesky(G)).T
    X[:, 20] /= 5**.5
    X[:, 21] /= 3**.5
    return X


CT = cartan()
BASE = np.hstack([SM[:3], np.zeros((3, 14))])                            # colour, colour, 2 T3
Y0 = np.r_[SM[3] / 6, np.zeros(14)]                                      # the usual Y
SEC = {"U": (0, 0), "t": (1, 0), "w": (0, 1), "wt": (1, 1), "wtt": (2, 1)}
FAM = {(1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
NAME = {**{k: tuple(v) for k, v in KIND.items()}, "Q*": (0, 1, 1, -1), "u*": (1, 0, 0, 4), "d*": (1, 0, 0, -2), "H": (0, 0, 1, 3), "e*": (0, 0, 0, -6), "n": (0, 0, 0, 0)}


class String:
    def __init__(self, V1, V2, tor):
        self.V1, self.V2, f = V1, fix(V1, V2), []
        for nm, c in net(V1, self.V2, CT, tor, parts=True).items():
            for w, m in c.items():
                if m:                                                    # the hand is chosen so that the families are left-handed
                    f.append((nm, abs(m), -np.array(w) if m > 0 else np.array(w), tuple(-x % 3 if m > 0 else x for x in SEC[nm])))
        self.nm, self.raw = [x[0] for x in f], np.array([x[2] for x in f])
        self.m, self.X, self.sec = np.array([x[1] for x in f]), orth(self.raw / 54), np.array([x[3] for x in f])
        self.roots = np.vstack([orth(keep(V1[b], V2[b], ROOTS if b < 2 else R6) @ CT[b].T / 2) for b in range(3)])
        v = [orth([sum(CT[b] @ V[b] / 18 for b in range(3))])[0] for V in (V1, self.V2)]
        self.ph = np.round(3 * self.X @ np.array(v).T).astype(int) % 3

    def name(self):
        return " | ".join(forces(keep(self.V1[b], self.V2[b], ROOTS if b < 2 else R6)) for b in range(3))

    def content(self, Y):
        c = C()
        for a, b in zip(np.round(np.c_[self.X @ BASE.T, 6 * (self.X @ Y)], 3).tolist(), self.m.tolist(), strict=True):
            c[tuple(a)] += b
        return c

    def net(self, Y):
        c = self.content(Y)
        n = {w: a - c[w[1], w[0], w[2], -w[3]] for w, a in c.items() if min(w[:3]) >= 0}
        return {w: a for w, a in n.items() if a > 0}

    def loose(self, Y):
        return sum(n for w, n in self.content(Y).items() if abs((w[3] / 6 + (w[0] + 2 * w[1]) / 3 + w[2] / 2 + 1e-3) % 1) > 3e-3)

    def flat(self, Y):
        """largest set of fields neutral under our forces with D = 0 for the 22 charges: (rank left, roots left) or None"""
        from scipy.optimize import linprog
        tr = self.m @ self.X
        P = self.X[(abs(self.X @ np.vstack([BASE, Y]).T) < 1e-7).all(1)]
        k, an = len(P), np.linalg.norm(tr) > 1e-6
        r = linprog(np.r_[np.zeros(k + 1), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.zeros((k, 1)), np.eye(k)]), b_ub=np.zeros(k),
                    A_eq=np.hstack([P.T, tr[:, None], np.zeros((22, k))]), b_eq=np.zeros(22), bounds=[(0, None)] * k + [(1, None) if an else (0, 0)] + [(0, 1)] * k, method="highs")
        if r.status:
            return None
        Q = P[r.x[k + 1:] > .5]
        return 22 - int(np.linalg.matrix_rank(Q, tol=1e-6)), int((abs(self.roots @ Q.T) < 1e-7).all(1).sum())

    def whole(self):
        """hypercharges Y0 + hidden root with every charge whole"""
        a = sep(self.V2[0])
        for b in (1, 2):
            for r in ROOTS if b == 1 else R6:
                if (r @ self.V1[b]) // 12 % 3 == 0 and ((r @ self.V2[b]) // 12 + a) % 3 == 0:
                    yield orth([r @ CT[b].T / 2])[0]


def short(c):
    inv = {v: k for k, v in NAME.items()}
    return {inv.get(tuple(w), tuple(w)): n for w, n in sorted(c.items()) if min(w[:3]) >= 0}


def lock():
    """offset x of every member: plane i = label a + x.  A coupling Q_a u_b H_c needs a, b, c all different and the planes a + x_Q, b + x_u, c + x_H all different"""
    p1, w = (ROOTS @ V1A) // 12 % 3, ROOTS @ SM.T // 2
    lab = {(1, 0): 0, (-1, 1): 1, (0, -1): 2, (0, 1): 0, (1, -1): 1, (-1, 0): 2}
    kinds = {**KIND, "Hu": (0, 0, 1, 3)}
    seen = {}
    for v in locks()[::2]:
        q, x = (ROOTS @ v) // 12 % 3, collections.defaultdict(set)
        for r, a, b, c in zip(ROOTS, w, p1, q, strict=True):
            f = tuple((F @ r // 2).tolist())
            if b == 2 and f in lab:
                la = lab[f]
                for k, z in kinds.items():
                    if tuple(a) == tuple(z):
                        x[k, int(r[5:].sum())].add((int(c), la))
        for k, z in x.items():                                           # phase = slope x label + offset; one slope for all: it is the lock
            z = {j: c for c, j in z}
            assert len(z) == 3 and {(z[1] - z[0]) % 3, (z[2] - z[1]) % 3} == {2}
            x[k] = z[0]
        o = x["e", 1]
        d = {k[0] + ("'" if k[1] == -2 and k[0] in "dL" else ""): (z - o) % 3 for k, z in sorted(x.items())}
        seen.setdefault((sep(v), forces(keep(V1A, v, ROOTS)), tuple(d.items())), []).append(v)
    for (s, g, d), v in sorted(seen.items(), key=lambda z: (z[0][0], z[0][1])):
        d = dict(d)

        def one(a, b, c, d=d):
            return "one" if len({d[a], d[b], d[c]}) == 3 else "two equal"
        print("W.V2 =", s, "/3;", g, "; offsets", d, "; one Higgs gives: up", one("Q", "u", "Hu"), ", down", one("Q", "d'", "L"), "or", one("Q", "d", "L'"), ", lepton", one("L", "e", "L'"), "; locks", len(v))
    for x in ((0, 0, 0), (0, 1, 2)):
        T = np.zeros((3, 3, 3))
        for a in itertools.permutations(range(3)):
            if len({(i + j) % 3 for i, j in zip(a, x, strict=True)}) == 3:
                T[a] = 1
        rng = np.random.default_rng(1)
        h = rng.normal(size=3) + 1j * rng.normal(size=3)
        print("offsets", x, ": one Higgs", np.round(np.linalg.svd(T[:, :, 2])[1], 3), "; mixed Higgs |h| =", np.round(np.sort(abs(h)), 3), "masses", np.round(np.linalg.svd(T @ h)[1], 3))


def chosen(path):
    """three whole families, colour and weak apart, first E8 left as SU(3)^3; one per class of forces and content"""
    LL, P8, P6, res = pickle.load(open(path, "rb"))
    ok = [k for k in range(len(LL)) if sep(LL[k]) == 1 and forces(keep(V1A, LL[k], ROOTS)) == "SU(3) x SU(3) x SU(3)"][:2]
    return [(r[1:5], [V1A, P8[r[1]][0], P6[r[2]][0]], [LL[r[3]], P8[r[1]][1], P6[r[2]][1]], r[4]) for r in res if r[3] in ok and r[0] == (3,) * 5]


def simple(path):
    S, t0, old, new, seen = chosen(path), time.time(), C(), C(), {}
    print("strings", len(S))
    for lab, V1, V2, t in S:
        s = String(V1, V2, t)
        c = s.content(Y0)
        k = (s.name(), tuple(sorted(c.items())))
        if k not in seen:
            seen[k] = 1
            old["net three families", {tuple(map(int, w)): n for w, n in s.net(Y0).items() if w[3] % 1 == 0} == FAM, "(rank, roots) left", s.flat(Y0), "loose charges", s.loose(Y0) > 0] += 1
            hs = {}
            for h in s.whole():
                hs.setdefault((tuple(sorted(C(zip(s.nm, np.round(s.X @ h, 3).tolist(), strict=True)).items()))), h)
            for h in hs.values():
                n = s.net(Y0 + h)
                fine = n == FAM
                q = tuple(sorted(short(s.content(Y0 + h)).items(), key=str))
                new["three clean families", fine, "k_Y", round(2 * float((Y0 + h) @ (Y0 + h)), 3), "(rank, roots) left", s.flat(Y0 + h) if fine else None, "loose", s.loose(Y0 + h)] += 1
                if fine:
                    seen.setdefault(("whole", q), (lab, V1, V2, t, h, s.name(), dict(q)))
    print("different contents", sum(k[0] != "whole" for k in seen))
    for d in (old, new):
        for k, n in d.items():
            print("  ", n, *k)
    out = sorted((v for k, v in seen.items() if k[0] == "whole"), key=lambda v: (sum(v[-1].values()), str(v[0])))
    for i, v in enumerate(out):
        print(i, v[0], v[5], v[6])
    pickle.dump(out, open(path + ".list", "wb"))
    print("seconds", round(time.time() - t0))


def control(path):
    S = chosen(path)[::17]
    worst = max(anomalies(V1, V2, t)[0] for _, V1, V2, t in S)
    print("cubic sums of the 22 charges:", len(S), "strings, worst violation", f"{worst:.1e}", "; constant and trace of the last", anomalies(*S[-1][1:]))
    same = 0
    for _, V1, V2, t in S[::3]:
        a = sorted(map(tuple, String(V1, V2, t).raw.tolist()))
        same += any(a == sorted(map(tuple, String(V1, [x + y for x, y in zip(V1, V2, strict=True)], u).raw.tolist())) for u in range(3))
    print("written with t w in place of w: same fields in", same, "of", len(S[::3]))
    free = String([V1A, Z, Z], [locks()[0], *S[0][2][1:]], 0) if closes([V1A, Z, Z], [locks()[0], *S[0][2][1:]]) else None
    if free:
        print("V1 only in the first E8: net", free.net(Y0))


def zeros(path):
    """where the first operation acts and the net; contents without a clean hypercharge"""
    LL, P8, P6, res = pickle.load(open(path, "rb"))
    z8, z6, w6 = [not p[0].any() for p in P8], [not p[0].any() for p in P6], [not p[1].any() for p in P6]
    for name, f in (("t only in first E8", lambda r: z8[r[1]] and z6[r[2]]), ("t not in E6 block", lambda r: z6[r[2]]), ("neither t nor w in E6 block", lambda r: z6[r[2]] and w6[r[2]]), ("t not in second E8", lambda r: z8[r[1]] and not z6[r[2]])):
        print(name, C(r[0] for r in res if f(r)).most_common(3))
    seen = {}
    for _, V1, V2, t in chosen(path):
        s = String(V1, V2, t)
        k = (s.name(), tuple(sorted(s.content(Y0).items())))
        if k not in seen:
            seen[k] = sum(s.net(Y0 + h) == FAM for h in s.whole())
    print(len(seen), "contents; with no clean hypercharge:", sum(v == 0 for v in seen.values()))


def vacuum(path, which, cubic=1, limit=12):
    """D = 0 for the whole group: at most one field of a multiplet (two that differ by a root sit in different copies); F: no allowed term with two or three of the fields switched on"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix
    lab, V1, V2, t, h, name, cont = pickle.load(open(path + ".list", "rb"))[which]
    s = String(V1, V2, t)
    X, m, U, Y, t0 = s.X, s.m, np.array([x == "U" for x in s.nm]), Y0 + h, time.time()
    key = {}
    for a, r in enumerate(s.raw.tolist()):
        key.setdefault(tuple(r), []).append(a)

    def third(a, b):
        out = []
        for c in key.get(tuple((-s.raw[a] - s.raw[b]).tolist()), []):
            u = [x for x in (a, b, c) if U[x]]
            if ((s.sec[a] + s.sec[b] + s.sec[c]) % 3).any() or len(u) == 3 and len({s.ph[x, 1] for x in u}) < 3:
                continue
            if not u and s.nm[a] != "t" and len({s.nm[x] for x in (a, b, c)}) == 1:
                continue                                                 # 31 Dec 2026: three fields of one class leave its still plane without right-moving momentum
            if len(u) == 1 and s.sec[next(x for x in (a, b, c) if not U[x])] @ s.ph[u[0]] % 3:
                continue                                                 # a field of a plane joins a class only if the class leaves that plane still
            out.append(c)
        return out
    N = np.nonzero((abs(X @ np.vstack([BASE, Y]).T) < 1e-7).all(1))[0]
    P, K, rk = X[N], len(N), {tuple(r) for r in np.round(s.roots, 4).tolist()}
    E2 = [(x, y) for x in range(K) for y in range(x + 1, K) if (cubic and third(N[x], N[y])) or (s.nm[N[x]] == s.nm[N[y]] and min(m[N[x]], m[N[y]]) < 2 and tuple(np.round(P[x] - P[y], 4).tolist()) in rk)]
    ours = [r for r in s.roots if abs(r[8:]).max() < 1e-9 and (np.allclose(abs(r @ BASE[2]), 2) and np.allclose(r[:3], 0) and abs(r @ Y) < 1e-9 and np.allclose(r[5:8], 0) or np.allclose(r[3:], 0))]
    assert len(ours) == 8
    cov = [(abs(P @ r) > 1e-7).astype(float) for r in s.roots if not any(np.allclose(r, o) for o in ours)]
    tr, rng = m @ X, np.random.default_rng(7)
    A = lil_matrix((len(E2), 2 * K + 1))
    for q, (x, y) in enumerate(E2):
        A[q, K + x] = A[q, K + y] = 1
    I, O, an = np.eye(K), np.zeros((K, 1)), np.linalg.norm(tr) > 1e-6
    on = None
    while time.time() - t0 < limit:
        r = milp(np.r_[np.zeros(K), rng.random(K) - .35, 0], integrality=np.r_[np.zeros(K), np.ones(K), 0], options={"time_limit": 8, "mip_rel_gap": .9},
                 bounds=Bounds(np.r_[np.zeros(2 * K), 1e-3 * an], np.r_[np.ones(2 * K), 1. * an]),
                 constraints=[LinearConstraint(A.tocsr(), -np.inf, 1), LinearConstraint(np.hstack([P.T, np.zeros((22, K)), tr[:, None]]), 0, 0), LinearConstraint(np.hstack([I, -I, O]), -np.inf, 0),
                              LinearConstraint(np.hstack([I, -.03 * I, O]), 0, np.inf), LinearConstraint(np.hstack([np.zeros((len(cov), K)), np.array(cov), np.zeros((len(cov), 1))]), 1, np.inf)])
        if r.x is None:
            break
        on = np.nonzero(r.x[K:2 * K] > .5)[0]
        null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7):]
        if len(null) == 4:
            break
        q = np.linalg.qr(np.vstack([BASE, Y]).T)[0]                      # a further force is left: ask for a field that feels it
        cov.append((abs(P @ np.linalg.svd(null - null @ q @ q.T)[2][0]) > 1e-7).astype(float))
        on = None
    print("== string", which, lab, name, "| k_Y", round(2 * float(Y @ Y), 3), "| cubic F asked:", bool(cubic), "| neutral", K, "| forbidden pairs", len(E2))
    if on is None:
        print("   no point:", r.message[:60])
        return
    v, on = r.x[on], N[on]
    Q = X[on]
    print("   fields on", len(on), dict(C(s.nm[a] for a in on)), "; D for 22 charges", f"{abs(v @ Q + r.x[-1] * tr).max():.0e}", "; anomalous U(1):", bool(an), "; rank left", 22 - np.linalg.matrix_rank(Q), "; roots left", int((abs(s.roots @ Q.T) < 1e-7).all(1).sum()))
    ons, W = set(on.tolist()), np.round(np.c_[X @ BASE.T, 6 * (X @ Y)]).astype(int)
    print("   terms with two or three of the fields on:", sum(len(third(a, b)) for a in on for b in on if a < b))

    def sel(w):
        return [a for a in range(len(W)) if tuple(W[a]) == w]
    for k in "Qude" + "L":
        w = NAME[k]
        A1, B1 = [(a, i) for a in sel(w) for i in range(m[a])], [(a, i) for a in sel(tuple(-x for x in w)) for i in range(m[a])]
        M = np.array([[rng.normal() if ons & set(third(a, b)) else 0. for b, _ in B1] for a, _ in A1]).reshape(len(A1), len(B1))
        print("  ", k, len(A1), "mirrors", len(B1), "; pairs heavy at first order, at most", np.linalg.matrix_rank(M) if M.size else 0)
    for tag, x, y, g in (("Q u Hu", (1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)), ("Q d Hd", (1, 0, -1, 1), (-1, 0, 0, 2), (0, 0, 1, -3)), ("e L Hd", (0, 0, 0, 6), (0, 0, -1, -3), (0, 0, 1, -3))):
        n = C((s.nm[c], tuple(sorted(C((s.nm[a], s.nm[b]) for a in sel(x) for b in sel(y) if c in third(a, b)).items()))) for c in sel(g))
        print("  ", tag, "terms for one Higgs component:", [(k[0], dict(k[1]), n[k]) for k in sorted(n)])
    return {"label": lab, "forces": name, "V1_18": [v_.tolist() for v_ in V1], "V2_18": [v_.tolist() for v_ in s.V2], "phase": t, "hidden_part_of_Y": np.round(h, 6).tolist(), "k_Y": round(2 * float(Y @ Y), 4),
            "content": {str(a): int(b) for a, b in cont.items()}, "on": [[s.nm[a], (s.raw[a]).tolist(), round(float(x), 5)] for a, x in zip(on, v, strict=True)]}


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "vacuum":
        import json
        o = [vacuum(a[1], int(x)) for x in a[3:]]
        json.dump([x for x in o if x], open(a[2], "w"), indent=0, default=int)
    else:
        {"lock": lock, "scan": scan, "simple": simple, "control": control, "zeros": zeros}[a[0]](*a[1:])
