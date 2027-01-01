# ruff: noqa: B023, E501, E731, E741, I001, N803, N806, UP031
r"""build-nolock: strings of build-noexo (turn V of order six, step W of order two, hidden SU(8)) divided by s = (-1)^F exp 2 pi i d.p (report build-nolock.md)

Sector (a, b, c): p in I* + aV + bW + cd.  Phases, all whole (z, e1, e2 = 0, 1 are the relative signs; right phases g, h of build_ten.rights):
    t_V = p.V + g - a V^2/2 + b z/2 + c e1/2,   t_W = p.W - b W^2/2 - a V.W + a z/2 + c e2/2,   t_s = p.d + h - c d^2/2 - a V.d - b W.d + a e1/2 + b e2/2
Closes if d^2 is whole, 6 V.d whole, 2 W.d whole.
scan K SECONDS         : every d (up to the reflections that keep V and W; equal counts of root phases taken as equal) for representative K of the 20 contents, filters in order;  scans A B: several K
check K                : without s: the same chiral fields as the supersymmetric string; with s: anomalies
"""
import collections
import itertools
import pickle
import sys
import time

import build_noexo as N
import build_noexo_string as B
import build_ten as T10
import numpy as np
from build_noexo_pairs import short
from nosusy_z3_class import algebra

E, C, L, OFF = N.E, collections.Counter, B.L, B.L.off
D = "local/nolock/"
whole = lambda x: np.abs(x - np.round(x)) < 1e-4
TYPES = ("E8", "E8", "E6")
RT = T10.rights()


class Mother:
    def __init__(self, k):
        self.row = pickle.load(open(D + "reps.pkl", "rb"))[k]
        self.V, self.W = next((V, W) for _, r, V, W in B.rows(D + "l64.txt") if r == self.row)
        self.z, self.v = self.row[3], B.vec(L, self.V)
        self.vb, self.wb = ([x[OFF[i]:OFF[i + 1]] for i in range(3)] for x in (self.v, self.W))
        self.V2, self.W2, self.VW = self.v @ self.v, self.W @ self.W, self.v @ self.W
        self.memo = {}

    def steps(self):
        """d of each block: one per count of (root.V, root.W, root.d)"""
        out = []
        rng = np.random.default_rng(5)
        for t, v, w in zip(TYPES, self.vb, self.wb, strict=True):
            r, s = E.comp(t)[:2]
            k = len(s)
            X = np.stack(np.meshgrid(*[np.arange(2)] * k, indexing="ij"), -1).reshape(-1, k) @ s / 2
            h = rng.integers(1, 2**61, size=(6, 2, 2), dtype=np.int64)
            a, b = np.round(6 * (r @ v)).astype(int) % 6, np.round(2 * (r @ w)).astype(int) % 2
            f = h[a[None], b[None], np.round(2 * (X @ r.T)).astype(int) % 2].sum(1)
            _, i = np.unique(f, return_index=True)
            out.append(X[np.sort(i)])
        return out

    def vectors(self, i, g, a, b, c, d):
        """vectors of block i, class g, sector (a, b, c), norm up to 2: columns norm, p.V, p.W, p.d"""
        s = a * self.vb[i] + b * self.wb[i] + c * d
        k = i, g, tuple(np.round(72 * s).astype(int))
        if k not in self.memo:
            x = short(TYPES[i], g, s)
            self.memo[k] = x, (x * x).sum(1), x @ self.vb[i], x @ self.wb[i]
        x, n, v, w = self.memo[k]
        return x, np.c_[n, v, w, x @ d]


class NoSusy:
    def __init__(self, M, d, e1=0, e2=0):
        self.M, self.d, self.e = M, d, (e1, e2)
        self.D = np.concatenate(d)
        self.d2, self.Vd, self.Wd = self.D @ self.D, M.v @ self.D, M.W @ self.D
        self.closes = bool(whole(self.d2) and whole(6 * self.Vd) and whole(2 * self.Wd))

    def phases(self, a, b, c, q, g, h):
        M, (e1, e2) = self.M, self.e
        return np.c_[q[:, 1] + g - a * M.V2 / 2 + b * M.z / 2 + c * e1 / 2, q[:, 2] - b * M.W2 / 2 - a * M.VW + a * M.z / 2 + c * e2 / 2, q[:, 3] + h - c * self.d2 / 2 - a * self.Vd - b * self.Wd + a * e1 / 2 + b * e2 / 2]

    def join(self, a, b, c, cl, top, full=True):
        """left vectors of norm top in the sector, class cl: (vectors, sums)"""
        X, Q = [], []
        for w, j in L.star:
            if j != cl:
                continue
            bl = [self.M.vectors(i, g, a, b, c, self.d[i]) for i, g in enumerate(w)]
            n = [y[:, 0] for _, y in bl]
            if any(not len(m) for m in n) or sum(m.min() for m in n) > top + 1e-5:
                continue
            I, J = np.nonzero(n[0][:, None] + n[1][None] < top - n[2].min() + 1e-5)
            nn = n[0][I] + n[1][J]
            for k in range(len(n[2])):
                s = np.flatnonzero(np.abs(nn + n[2][k] - top) < 1e-5)
                if len(s):
                    Q.append(bl[0][1][I[s]] + bl[1][1][J[s]] + bl[2][1][k])
                    if full:
                        X.append(np.c_[bl[0][0][I[s]], bl[1][0][J[s]], np.repeat(bl[2][0][k][None], len(s), 0)])
        return (np.vstack(X) if X else np.zeros((0, OFF[-1]))), (np.vstack(Q) if Q else np.zeros((0, 4)))

    def tachyon(self):
        """number of tachyons, first sector only if any"""
        for a, b in ((1, 0), (1, 1), (0, 0), (0, 1)):
            R = {(z[0], round(z[1] % 1, 6), round(z[2] % 1, 6), z[3]) for z in RT[1][a, 1]}
            memo = {}
            for cl, g, h, top in R:
                if (cl, top) not in memo:
                    memo[cl, top] = self.join(a, b, 1, cl, top, False)[1]
                q = memo[cl, top]
                if len(q) and whole(self.phases(a, b, 1, q, g, h)).all(1).any():
                    return a, b
        return None

    def gravitino(self):
        """number of massless gravitini: empty left vector with a massless right fermion, in the sectors of s (those without s are always projected out)"""
        n = 0
        for (a, c), R in RT[0].items():
            for b in (0, 1):
                aa = a if a < 4 else a - 6
                q = self.join(aa, b, c, 0, 0., False)[1] if c else np.zeros((1, 4)) if (a, b) == (0, 0) else []
                if len(q):
                    n += sum(int(whole(self.phases(aa, b, c, q, x[2], x[3])).all(1).sum()) for x in R if x[0] == "f" and x[1] == 0)
        return n

    def spectrum(self, division=True):
        """fermions (left-handed), scalars, vectors: arrays p, right labels, sector"""
        out = {"f": [], "s": [], "v": []}
        for (a, c), R in RT[0].items():
            if c and not division:
                continue
            aa = a if a < 4 else a - 6
            for b in (0, 1):
                memo = {}
                for (kind, cl, g, h, lab), m in C((x[0], x[1], round(x[2], 6), round(x[3], 6), x[4]) for x in R).items():
                    if cl not in memo:
                        memo[cl] = self.join(aa, b, c, cl, 2.)
                    X, q = memo[cl]
                    if not len(X):
                        continue
                    t = self.phases(aa, b, c, q, g, h)
                    ok = whole(t[:, :2]).all(1) & (whole(t[:, 2]) if division else True)
                    out[kind] += [(x, lab, (a, b, c), m) for x in X[ok]]
        self.out = {}
        for k, v in out.items():
            assert all(x[3] == 1 for x in v)
            self.out[k] = np.array([x[0] for x in v]).reshape(-1, OFF[-1]), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 3)
        r = B.R
        g = whole(r @ self.M.v) & whole(r @ self.M.W) & (whole(r @ self.D) if division else True)
        self.G = [(n, x, B.where(x)) for n, x in algebra(r[g])]
        self.roots = r[g]
        v = self.out["v"]
        self.extra = len(v[0]) - len(r[g])                              # vectors from other sectors
        return self


def anomaly(s):
    """largest violation, relative to one single axion: cubic form minus its best trace part"""
    P = s.out["f"][0]
    U, S, Vt = np.linalg.svd(P, full_matrices=False)
    P = P @ Vt[S > 1e-6].T
    n = P.shape[1]
    Q, t, d = np.einsum("ai,aj,ak->ijk", P, P, P, optimize=True), P.sum(0), np.eye(n)
    A = np.einsum("i,jk->ijk", t, d) + np.einsum("j,ik->ijk", t, d) + np.einsum("k,ij->ijk", t, d)
    c = (Q * A).sum() / (A * A).sum() if np.abs(t).max() > 1e-6 else 0
    return float(np.abs(Q - c * A).max()), float(np.linalg.norm(t)), float(c)


FIVE = np.array([(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)])       # weights of the five of SU(5) in the labels (p.a, p.b, p.x, p.c)
KIND = {"Q": FIVE[0] + FIVE[3], "u": FIVE[1] + FIVE[2], "d": -FIVE[0], "L": -FIVE[4], "e": FIVE[3] + FIVE[4]}


def readings(s):
    """colour (roots a, b) and weak force (root c) in two whole factors of the first E8, joined by a root x that V keeps and W or s loses; net number of Q, u, d, L, e among the left-handed fermions"""
    P = -s.out["f"][0]
    r = B.R[whole(B.R @ s.M.v) & (np.abs(B.R[:, 12:]).max(1) < 1e-6)]
    lost = r[~(whole(r @ s.M.W) & whole(r @ s.D))]
    out = {}
    for (n1, r1, w1), (n2, r2, w2) in itertools.permutations(s.G, 2):
        if w1 != 1 or w2 != 1:
            continue
        pr = next(((a, b) for a in r1[:1] for b in r1 if abs(a @ b + 1) < 1e-6), None)
        if pr is None:
            continue
        (a, b), c = pr, r2[0]
        for x in lost[(np.abs(lost @ a) < 1e-6) & (np.abs(lost @ b + 1) < 1e-6) & (np.abs(lost @ c + 1) < 1e-6)]:
            l = np.round(2 * P @ np.array([a, b, x, c]).T).astype(int)
            net = tuple(int((l == 2 * k).all(1).sum() - (l == -2 * k).all(1).sum()) for k in KIND.values())
            out.setdefault((n1, n2, tuple(np.round(c, 3)), net), (a, b, x, c))
    return out


def lock(s, x):
    """hidden simple forces with a lost root y in their span such that x + y is kept by V, W and s"""
    out = []
    for nm, r, w in s.G:
        if w > 1:
            P = np.linalg.pinv(r) @ r
            y = B.R[(np.abs(B.R[:, :12]).max(1) < 1e-6) & (np.abs(B.R - B.R @ P).max(1) < 1e-6)]
            y = y[whole((y + x) @ s.M.v) & whole((y + x) @ s.M.W) & whole((y + x) @ s.D)]
            if len(y):
                out.append(f"{nm}@{w}")
    return out


def scan(k, seconds="100"):
    M, n, t0, good, fam = Mother(int(k)), C(), time.time(), [], C()
    for d in itertools.product(*M.steps()):
        s = NoSusy(M, d)
        if not s.closes:
            continue
        n["close"] += 1
        for e in itertools.product((0, 1), repeat=2):
            if time.time() - t0 > float(seconds):
                n["CLOCK"] += 1
                break
            s = NoSusy(M, d, *e)
            t = s.tachyon()
            n["strings"] += 1
            n["tachyon first in", t] += 1
            if t is not None:
                continue
            if s.gravitino():
                n["superpartners come back"] += 1
                continue
            R = readings(s.spectrum())
            for f in {tuple(np.sign(v[3][0]) * q for q in v[3]) for v in R}:
                fam[tuple(int(q) for q in f)] += 1
            three = [v for v in R if len(set(v[3])) == 1 and abs(v[3][0]) == 3]
            n["no tachyon"] += 1
            if not R:
                n["no tachyon, no place for our forces"] += 1
            if three:
                n["three families"] += 1
                lk = lock(s, R[three[0]][2])
                n["lock", tuple(lk)] += 1
                good.append((M.row, d, e, three, lk))
    pickle.dump(good, open(D + f"good{k}.pkl", "wb"))
    print("content", k, "row", M.row, "V", M.V, "|", dict(n), "| nets", fam.most_common(6), "|", round(time.time() - t0), "s", flush=True)


def scans(a, b, seconds="100"):
    for k in range(int(a), int(b)):
        scan(k, seconds)


def eights(s, P):
    """net and total numbers of 28 and 8 of the hidden SU(8) among the rows of P (None if SU(8) is not whole)"""
    r = next((r for n, r, w in s.G if n == "A7" and w == 2), None)
    if r is None:
        return None
    A = np.round(r @ r.T)
    o = [next(i for i in range(7) if (A[i] == -1).sum() == 1)]
    while len(o) < 7:
        o.append(next(i for i in range(7) if A[o[-1], i] == -1 and i not in o))
    q = np.round(P @ r[o].T).astype(int)
    n = lambda *v: int((q == np.array(v)).all(1).sum())
    return {"28": n(0, 1, 0, 0, 0, 0, 0), "28b": n(0, 0, 0, 0, 0, 1, 0), "8": n(1, 0, 0, 0, 0, 0, 0), "8b": n(0, 0, 0, 0, 0, 0, 1), "70": n(0, 0, 0, 1, 0, 0, 0)}


class Place:
    """a string with one place of our forces: fields by kind, first-order terms, flat directions"""
    def __init__(self, s, sel):
        self.s, self.S = s, np.array(sel)
        self.f, self.b = -s.out["f"][0], -s.out["s"][0]                       # hand and labels turned together
        self.fr, self.br = -s.out["f"][1], -s.out["s"][1]
        l = np.round(2 * self.f @ self.S.T).astype(int)
        g = 1 if (l == 2 * KIND["Q"]).all(1).sum() > (l == -2 * KIND["Q"]).all(1).sum() else -1
        self.g, self.lf, self.lb = g, g * l, g * np.round(2 * self.b @ self.S.T).astype(int)
        hid = np.vstack([r for _, r, w in s.G if w > 1] or [np.zeros((1, 33))])
        self.hf, self.hb = (np.abs(x @ hid.T).max(1) > 1e-6 for x in (self.f, self.b))
        K = dict(KIND) | {"H_u": np.array([0, 0, 0, -1]), "H_d": np.array([0, 0, 0, 1])}
        self.F = {k: np.flatnonzero((self.lf == 2 * v).all(1)) for k, v in KIND.items()} | {"~" + k: np.flatnonzero((self.lf == -2 * v).all(1)) for k, v in KIND.items()}
        self.B = {k: np.flatnonzero((self.lb == 2 * v).all(1)) for k, v in K.items()}
        self.n = {k: len(v) for k, v in self.F.items()}

    def terms(self, A, B_, H):
        """first-order couplings fermion.fermion.scalar: list (i, j, l) of indices"""
        key = lambda p, r: tuple(np.round(72 * p).astype(int).tolist()) + tuple(int(x) for x in r)
        at = collections.defaultdict(list)
        for l in H:
            at[key(-self.b[l], -self.br[l])].append(l)
        return [(i, j, l) for i in A for j in B_ for l in at.get(key(self.f[i] + self.f[j], self.fr[i] + self.fr[j]), ())]

    def tops(self):
        """Q u H_u at first order with all three on the right components"""
        c = (self.lf == 2 * np.array([-1, 0, 1, 0])).all(1)                    # u of the opposite colour (KIND["u"] is e1 + e2)
        t = self.terms(self.F["Q"], np.flatnonzero(c), self.B["H_u"])
        by = collections.defaultdict(list)
        for i, j, l in t:
            by[l].append((i, j))
        rank = []
        for v in by.values():
            m = np.zeros((len({i for i, _ in v}), len({j for _, j in v})))
            I, J = sorted({i for i, _ in v}), sorted({j for _, j in v})
            for q, (i, j) in enumerate(v):
                m[I.index(i), J.index(j)] = 1 + .37 * q
            rank.append(int(np.linalg.matrix_rank(m)))
        return len(t), sorted(rank), t

    def neutral(self):
        """scalars without colour, weak force and electric charge, one of each complex pair, hidden SU(8) kept whole"""
        r8 = next((r for n, r, w in self.s.G if n == "A7" and w == 2), np.zeros((1, 33)))
        ok = (self.lb == 0).all(1) & (np.abs(self.b @ r8.T).max(1) < 1e-6)
        h = self.br[:, 6:].sum(1)
        return np.flatnonzero(ok & (h > 0)), int((ok & (h == 0)).sum())

    def flat(self):
        """neutral scalars that can be on together with D = 0; U(1) and roots of SU(4) x SU(2)_R left"""
        from scipy.optimize import linprog
        on, odd = self.neutral()
        P, m = self.b[on], len(on)
        if not m:
            return on, 0, 0, odd
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        on = on[r.x[m:] > .5]
        P = self.b[on] if len(on) else np.zeros((1, 33))
        vis = self.s.roots[np.abs(self.s.roots[:, 12:]).max(1) < 1e-6]
        left = int((np.abs(vis @ P.T).max(1) < 1e-6).sum())
        keep = np.vstack([self.S, *[r for n, r, w in self.s.G if n == "A7" and w == 2]])
        return on, left, 22 - int(np.linalg.matrix_rank(np.vstack([P, keep]), tol=1e-6)), odd


def clean(a, b):
    """good*.pkl without the strings where a gravitino comes back"""
    for k in range(int(a), int(b)):
        M, G = Mother(k), pickle.load(open(D + f"good{k}.pkl", "rb"))
        H = [g for g in G if not NoSusy(M, g[1], *g[2]).gravitino()]
        pickle.dump(H, open(D + f"good{k}.pkl", "wb"))
        print("content", k, "three families", len(G), "without superpartners", len(H), "with the lock", sum(bool(g[4]) for g in H), flush=True)


def exam(a, b):
    """survivors with the lock, contents counted once: SU(8) matter, first-order tops, breaking by neutral scalars"""
    for k in range(int(a), int(b)):
        M, seen = Mother(k), {}
        for num, (_row, d, e, three, lk) in enumerate(pickle.load(open(D + f"good{k}.pkl", "rb"))):
            if not lk:
                continue
            s = NoSusy(M, d, *e).spectrum()
            R = readings(s)
            for v in three:
                p = Place(s, R[v])
                t = p.tops()
                on, left, u1, odd = p.flat()
                m = eights(s, p.g * p.f)
                key = ("+".join(sorted(f"{x}@{w}" for x, _, w in s.G)), lk[0], str(m), str(p.n), f"scalars { {q: len(z) for q, z in p.B.items()} }", f"Q u H {t[0]} ranks {t[1]}", f"on {len(on)} visible roots left {left} U(1) left {u1} other {odd}")
                seen.setdefault(key, []).append((num, v[:3]))
        print("content", k, M.V, "different", len(seen), flush=True)
        for q, v in sorted(seen.items()):
            print("  ", len(v), "first", v[0][0], "|", " | ".join(q), flush=True)


def changes():
    """right labels of the picture changes: (root of the right E6, one unit in one plane), neutral for the turn"""
    _, _, e6, c6, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x, v = np.linalg.solve(S, np.ones(6)) / 6, np.array([1, 1, -2]) / 6
    return np.array([[*np.round(6 * S @ b).astype(int), *(6 * g * (np.arange(3) == a)).tolist()] for b in r6 for a in range(3) for g in (1, -1) if abs((q := b @ x + g * v[a]) - round(q)) < 1e-6])


class Orders:
    """least number of scalars (each may enter as itself or conjugate) that joins two fermions: charges, and right labels with n - 1 picture changes"""
    def __init__(self, p, r, most=4):
        rng = np.random.default_rng(11)
        self.w, self.q, self.most = rng.integers(1, 2**61, 33, dtype=np.int64), rng.integers(1, 2**61, 9, dtype=np.int64), most
        with np.errstate(over="ignore"):
            U = np.unique(np.c_[self.left(p), r @ self.q], axis=0) if len(p) else np.zeros((0, 2), np.int64)
            U = np.unique(np.vstack([U, -U]), axis=0)
            self.S = {1: U}
            self.S[2] = np.unique((U[:, None] + U[None]).reshape(-1, 2), axis=0)
            c = changes() @ self.q
            self.P = [np.array([0], np.int64)]
            for _ in range(most - 1):
                self.P.append(np.unique((self.P[-1][:, None] + c[None]).ravel()))
        self.at = {n: collections.defaultdict(set) for n in (1, 2)}
        for n in (1, 2):
            for a, b in self.S[n].tolist():
                self.at[n][a].add(b)
        self.PP = [set(x.tolist()) for x in self.P[:3]]
        self.memo = {}

    def left(self, p):
        with np.errstate(over="ignore"):
            return np.round(72 * p).astype(np.int64) @ self.w

    def least(self, p, r):
        """order of fermion pair with total left p and right r"""
        with np.errstate(over="ignore"):
            a, b = int(-self.left(p[None])[0]), int(-(r @ self.q))
            if (a, b) not in self.memo:
                self.memo[a, b] = next((n for n in range(1, self.most + 1) if self.hit(n, np.int64(a), np.int64(b))), 9)
            return self.memo[a, b]

    def after(self, p, r, k):
        """the same when k scalars that break are already in the total: least number n = 0, 1, 2 of the others, with n + k - 1 picture changes (9 if none)"""
        with np.errstate(over="ignore"):
            a, b = -self.left(p[None])[0], np.int64(-(r @ self.q))
            key = int(a), int(b), k
            if key not in self.memo:
                self.memo[key] = 9
                for n in range(3):
                    t = np.array([0], np.int64) if n == 0 and a == 0 else np.array(list(self.at[n].get(int(a), ())) if n else [], np.int64)
                    if n + k - 1 < len(self.P) and len(t) and np.isin(t - b, self.P[n + k - 1]).any():
                        self.memo[key] = n
                        break
            return self.memo[key]

    def hit(self, n, a, b):
        """is there a set of n scalars with sum (a, b + picture changes)"""
        if n <= 2:
            t = self.at[n].get(int(a))
            return bool(t) and any(int(np.int64(x) - b) in self.PP[n - 1] or int(b - np.int64(x)) in self.PP[n - 1] for x in t)
        A, m = self.S[2], n - 2
        z = a - A[:, 0]
        for (_x, y), c in zip(A[(i := np.isin(z, self.S[m][:, 0]))].tolist(), z[i].tolist(), strict=True):
            for u in self.at[m][c]:
                d = np.int64(y) + np.int64(u) - b
                if n == 3 and int(d) in self.PP[2]:
                    return True
                if n == 4 and np.isin(d - self.P[1], self.P[2]).any():
                    return True
        return False


YS = np.linalg.lstsq(FIVE.astype(float), np.array([-1 / 3, -1 / 3, -1 / 3, 1 / 2, 1 / 2]), rcond=None)[0]     # hypercharge from the labels


class Gate:
    """one place with SU(4) x SU(2)_L x SU(2)_R x SU(8) whole: multiplets, their masses from scalars neutral under all of it, and the forces"""
    def __init__(self, p, most=4):
        self.p, s = p, p.s
        W = [r for n, r, w in s.G if w == 1]
        c = p.S[3]
        self.L = next(r for r in W if len(r) == 1 and abs(abs(r[0] @ c) - 2) < 1e-6)
        self.R = next(r for r in W if len(r) == 1 and abs(abs(YS @ (r[0] @ p.S.T)) - 1) < 1e-6)
        self.C = next(r for r in W if len(r) == 3 and np.abs(r @ p.S[0]).max() > 1e-6)
        self.H = next(r for n, r, w in s.G if n == "A7" and w == 2)
        self.all = np.vstack([self.C, self.L, self.R, self.H])
        hid = [r for n, r, w in s.G if not any(r is x for x in (self.L, self.R, self.C, self.H))]
        self.other = np.vstack(hid) if hid else np.zeros((0, 33))
        self.span = np.linalg.pinv(self.all) @ self.all
        # scalars neutral under all four, one of each pair, D = 0
        on, odd = p.neutral()
        on = on[np.abs(p.b[on] @ self.all.T).max(1) < 1e-6]
        self.on = self.zero(on)
        P = p.b[self.on]
        self.rank = np.linalg.matrix_rank(np.vstack([self.all, P]), tol=1e-6)
        self.O = Orders(P, p.br[self.on], most)
        self.multiplets()

    def zero(self, on, extra=None):
        from scipy.optimize import linprog
        P, m = self.p.b[on], len(on)
        if not m:
            return on
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        return on[r.x[m:] > .5]

    def multiplets(self):
        p = self.p
        f = p.f
        rest = np.round(72 * (f - f @ self.span)).astype(int)
        g = collections.defaultdict(list)
        for i in range(len(f)):
            g[(*rest[i].tolist(), *p.fr[i].tolist())].append(i)
        self.M = []
        for v in g.values():
            v = np.array(v)
            for i in v[(f[v] @ self.all.T > -1e-6).all(1)]:
                lab = np.round(self.all @ f[i]).astype(int)
                if not lab.any():
                    continue
                self.M.append((tuple(lab.tolist()), i, v))
        self.by = collections.defaultdict(list)
        for lab, i, v in self.M:
            self.by[lab].append((i, v))

    @staticmethod
    def bar(l):
        return (*((l[0], l[1], l[2])), l[3], l[4], *l[5:][::-1])

    def order(self):
        """put simple roots in chain order, so that the conjugate representation is the reversed label"""
        for nm in ("C", "H"):
            r = getattr(self, nm)
            A = np.round(r @ r.T)
            o = [next(i for i in range(len(r)) if (A[i] == -1).sum() == 1)]
            while len(o) < len(r):
                o.append(next(i for i in range(len(r)) if A[o[-1], i] == -1 and i not in o))
            setattr(self, nm, r[o])
        self.all = np.vstack([self.C, self.L, self.R, self.H])
        self.multiplets()
        return self

    def name(self, l):
        c = {(0, 0, 0): "1", (1, 0, 0): "4", (0, 0, 1): "4b", (0, 1, 0): "6"}.get(l[:3], str(l[:3]))
        h = l[5:]
        n = "1" if not any(h) else {(0, 1): "8", (6, 1): "8b", (1, 1): "28", (5, 1): "28b", (3, 1): "70"}.get((next(i for i, x in enumerate(h) if x), sum(h)), str(h))
        return f"({c},{l[3] + 1},{l[4] + 1};{n})"

    def slopes(self, lab):
        """push of one Weyl multiplet on 1/alpha of SU(4), SU(2)L, SU(2)R, SU(8), in units of b (2/3 index)"""
        from build_noexo_string import dim
        d = [dim(r, self.weight(lab)) for r in (self.C, self.L, self.R, self.H)]
        T = {1: 0, 4: .5, 6: 1, 2: .5, 8: .5, 28: 3, 70: 10}
        t = [T.get(d[0]), T.get(d[1]), T.get(d[2]), T.get(d[3])]
        return np.array([2 / 3 * t[i] * np.prod(d) / d[i] for i in range(4)])

    def weight(self, lab):
        return np.linalg.pinv(self.all) @ np.array(lab, float)

    def masses(self, O=None):
        """for each kind: orders of the masses of the pairs (9 = none up to the most looked at)"""
        from scipy.optimize import linear_sum_assignment
        O, p, out, done = O or self.O, self.p, {}, set()
        for l, A in self.by.items():
            cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
            if l in done:
                continue
            done |= {l, cb}
            Bm = self.by.get(cb, [])
            t = np.zeros((len(A), len(Bm)), int)
            for i, (a, _) in enumerate(A):
                want = -(p.f[a] @ self.span)
                for j, (_b, v) in enumerate(Bm):
                    q = v[np.abs(p.f[v] @ self.span - want).max(1) < 1e-6]
                    t[i, j] = O.least(p.f[a] + p.f[q[0]], p.fr[a] + p.fr[q[0]])
            if l == cb:
                pseudo = (l[3] + l[4] + l[0] + l[2]) % 2 == 1
                if pseudo:
                    np.fill_diagonal(t, 9)
            i, j = linear_sum_assignment(np.where(t < 9, t, 100)) if t.size else ([], [])
            o = sorted(int(x) for x in t[i, j])
            out[l, cb] = (len(A), len(Bm), o if l != cb else o, l == cb)
        return out


def gate(k, num, which="0", most="4", show="1"):
    M = Mother(int(k))
    _row, d, e, three, lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, int(most)).order()
    m = g.masses()
    if int(show):
        print("content", k, "V", M.V, "number", num, "place", which, "group", "+".join(f"{x}@{w}" for x, _, w in s.G), "| 2d", [np.round(2 * x, 3).tolist() for x in d], "signs", e)
        print("   scalars on that keep SU(4) x SU(2) x SU(2) x SU(8):", len(g.on), "rank left", 22 - g.rank, "| tops", p.tops()[:2], flush=True)
        for (l, _c), (a, b, o, real) in sorted(m.items()):
            print("   ", g.name(l), a, "and", "itself" if real else f"conjugate {b}", "| orders", dict(sorted(C(o).items())), flush=True)
    return p, g, m


def strong(r, push, MR, MS, b8=26.):
    """the chiral eights only count above the energy where SU(8) is strong, MS exp(-2 pi / (26 alpha)), and never below MR"""
    u = r.mean()
    for _ in range(60):
        z = r - push / (2 * np.pi) * min(2 * np.pi * max(u, 0) / b8, np.log(MS / MR))
        u = (u + z.mean()) / 2
    return z


def meet(g, m, x, coef=1.):
    """one loop: known particles below MR; above it SU(4) x SU(2) x SU(2) with three families, one Higgs and one (4,1,2) scalar, and every extra Weyl multiplet at M x^n (n = 9 or a chiral eight: at MR); 1/alpha of the string = the common value.
    Returns (half spread, MR, the three 1/alpha)"""
    from build_nolock_hand import MS, above, run
    X, E8 = [], np.zeros(3)
    for (l, c), (a, b, o, real) in m.items():
        dl, dc = g.slopes(l), g.slopes(c)
        for n in o:
            X.append((dl if real else dl + dc, n))
        if any(l[5:]):                                                     # chiral eights and 28 stay
            E8 = E8 + (dl if a > b else dc)[:3] * (0 if real else abs(a - b))
    best = (99,)
    for q in range(200, 880):
        MR = 10**(q / 50)
        r = np.array(run(MR, MS, above()))
        for d, n in X:
            mass = max(MR, min(coef * x**n, 1) * MS) if n < 9 else MR
            r = r - d[:3] / (2 * np.pi) * np.log(MS / mass)
        r = strong(r, E8, MR, MS)
        best = min(best, ((r.max() - r.min()) / 2, MR, r.round(1).tolist()))
    return best


def gates(*pairs):
    """gate and forces for a list K:NUM"""
    for z in pairs:
        k, num = map(int, z.split(":"))
        G = pickle.load(open(D + f"good{k}.pkl", "rb"))[num]
        for w in range(len(G[3])):
            try:
                p, g, m = gate(k, num, w)
            except StopIteration:
                print("content", k, "number", num, "place", w, "no whole SU(4) x SU(2) x SU(2) x SU(8) around this place", flush=True)
                continue
            for x in (.06, .17, .5):
                h = meet(g, m, x)
                print(f"   FORCES x {x}: miss {h[0]:.2f}, MR {h[1]:.1e}, 1/alpha of SU(4), SU(2)L, SU(2)R {h[2]}", flush=True)


def kernel(A, n, p):
    """basis of the x in F_p^n with A x = 0, and pivots"""
    A, piv, k = np.array(A, dtype=np.int64).reshape(-1, n) % p, [], 0
    for c in range(n):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * pow(int(A[k, c]), -1, p) % p
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] = (A[j] - A[j, c] * A[k]) % p
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in [c for c in range(n) if c not in piv]:
        z = np.zeros(n, dtype=np.int64)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % p
        out.append(z)
    return np.array(out, dtype=np.int64).reshape(-1, n)


class Top:
    """largest first-order Q u H_u left on the light families, before the breakers: masses given as matrices of the pairs neutral under SU(4) x SU(2) x SU(2) x SU(8)"""
    def __init__(self, p, g):
        self.p, self.t = p, p.tops()[2]
        H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
        at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
        uo = np.array([-1, 0, 1, 0])
        self.I = [(at(KIND["Q"]), at(-KIND["Q"])), (at(uo), at(-uo))]
        self.ok = [np.array([[np.abs((p.f[i] + p.f[j]) @ g.all.T).max() < 1e-6 for j in J] for i in A]).reshape(len(A), len(J)) for A, J in self.I]
        self.R = np.random.default_rng(5)
        self.rnd = [self.R.uniform(.5, 1.5, x.shape) * self.R.choice([-1, 1], x.shape) for x in self.ok]
        self.H = sorted({l for *_, l in self.t})

    def size(self, T):
        U = []
        for t, r, ok in zip(T, self.rnd, self.ok, strict=True):
            m = t * r * ok
            u, s, _ = np.linalg.svd(m)
            U.append(u[:, (s > 1e-9).sum():].T if len(s) else np.eye(len(m)))
        best = 0
        for l in self.H:
            Y = np.zeros((len(self.I[0][0]), len(self.I[1][0])))
            for i, j, z in self.t:
                if z == l:
                    Y[list(self.I[0][0]).index(i), list(self.I[1][0]).index(j)] = 1
            q = np.linalg.svd(U[0] @ Y @ U[1].T, compute_uv=False)
            best = max(best, q[0] if len(q) else 0)
        return float(best)


def keep(k, num, which="0", order="3", target="1.0", x="0.17"):
    """complete list of the charge rules of prime order that keep SU(4) x SU(2) x SU(2) x SU(8): which multiplets are left without mass at any order, optimistic forces (the rest heavy with one scalar), then D = 0 with the scalars without charge, exact orders and forces"""
    from sixth_susy_parity import coordinates
    P0, N_, x = int(order), int(num), float(x)
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[N_]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    A = np.vstack([p.f, p.b])
    E_, f = coordinates(A, g.all)
    X = f(A)
    K = kernel(f(g.all), len(E_), P0)
    Q = X @ K.T % P0
    Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    on0, _odd = p.neutral()
    on0 = on0[np.abs(p.b[on0] @ g.all.T).max(1) < 1e-6]
    kinds, done = [], set()
    for l in g.by:
        c = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
        if l not in done:
            done |= {l, c}
            kinds.append((l, c, [i for i, _ in g.by[l]], [i for i, _ in g.by.get(c, [])]))
    co = np.array(list(itertools.product(range(P0), repeat=len(K))))
    first = np.argmax(co != 0, 1)
    co = co[co[np.arange(len(co)), first] == 1]
    rest = []
    for l, c, a, b in kinds:                                                # multiplets that no product of neutral scalars can pair
        qa = co @ Qf[a].T % P0
        qb = co @ Qf[b].T % P0 if b else np.zeros((len(co), 0), int)
        na = np.stack([(qa == q).sum(1) for q in range(P0)], 1)
        nb = np.stack([(qb == q).sum(1) for q in range(P0)], 1)
        opp = nb[:, [-q % P0 for q in range(P0)]]
        pairs = np.minimum(na, opp).sum(1)
        rest.append((len(a) if l == c else min(len(a), len(b))) - pairs)
    R = np.array(rest).T
    U, inv = np.unique(R, axis=0, return_inverse=True)
    good = []
    for u, r in enumerate(U):
        m = {(l, c): (len(a), len(b), [1] * int((len(a) if l == c else min(len(a), len(b))) - z) + [9] * int(z), l == c) for (l, c, a, b), z in zip(kinds, r, strict=True)}
        h = meet(g, m, x)
        if h[0] < float(target):
            good.append((h[0], u))
    good.sort()
    print("content", k, "number", num, "place", which, "order", P0, "generators", len(K), "rules", len(co), "kinds of what is left light", len(U), "| with optimistic miss under", target, ":", len(good), "kinds,", int(np.isin(inv, [u for _, u in good]).sum()), "rules", flush=True)
    n, best, seen, t0 = C(), [], set(), time.time()
    tp = Top(p, g)
    for h, u in good:
        for c in co[inv.ravel() == u]:
            qf = Qf @ c % P0
            n["rules"] += 1
            if tp.size([((qf[A_][:, None] + qf[J][None]) % P0 == 0) * 1. for A_, J in tp.I]) < .2:
                n["top lost on the light families"] += 1
                continue
            if time.time() - t0 > 200:
                n["CLOCK"] += 1
                break
            on = on0[(Qb[on0] @ c % P0) == 0]
            if tuple(on) in seen:
                continue
            seen.add(tuple(on))
            on = g.zero(on)
            if len(on) and tuple(on) in seen:
                continue
            seen.add(tuple(on))
            left = 22 - np.linalg.matrix_rank(np.vstack([g.all, p.b[on]]), tol=1e-6)
            n["scalars on, U(1) left", len(on) > 0, int(left)] += 1
            if not len(on):
                continue
            O4 = Orders(p.b[on], p.br[on], 4)
            size = tp.size([np.array([[float((n_ := O4.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j])) < 9) * .5**n_ if a_ else 0. for j, a_ in zip(J, r_, strict=True)] for i, r_ in zip(A_, k_, strict=True)]).reshape(len(A_), len(J)) for (A_, J), k_ in zip(tp.I, tp.ok, strict=True)])
            if size < .2:
                n["top lost, exact orders"] += 1
                continue
            m = g.masses(O4)
            z = min((*meet(g, m, y), y) for y in (.06, .1, .17, .3, .5))
            push = [((g.slopes(l) if real else g.slopes(l) + g.slopes(c_))[:3].tolist(), o_) for (l, c_), (a, b, o, real) in m.items() for o_ in o] + [((g.slopes(l) if a > b else g.slopes(c_))[:3].tolist(), 9) for (l, c_), (a, b, o, real) in m.items() if any(l[5:]) and not real for _ in range(abs(a - b))]
            best.append((z, h, left, len(on), {g.name(l): (a, b, dict(sorted(C(o).items()))) for (l, _), (a, b, o, _r) in m.items()}, on.tolist(), push, size))
    best.sort(key=lambda y: y[0][0])
    pickle.dump(best, open(D + f"keep_{k}_{num}_{which}.pkl", "wb"))
    print("   ", dict(n))
    for y in best[:4]:
        print("    miss", round(y[0][0], 2), "MR %.1e" % y[0][1], "1/alpha", y[0][2], "x", y[0][3], "| optimistic", round(y[1], 2), "| U(1) left", y[2], "| on", y[3], "| top on the light families", round(y[7], 2), "|", y[4], flush=True)
    return p, g, best


def sizes(c):
    """minus logarithms of the singular values of a matrix with entries of size exp(-c) and generic numbers: differences of the largest minors of size 1, 2, 3 ..."""
    from scipy.optimize import linear_sum_assignment
    n, m = c.shape
    out = [0.]
    for k in range(1, min(n, m) + 1):
        z = np.full((n + m - k, n + m - k), 1e4)
        z[:n, :m] = c
        z[n:, :m] = z[:n, m:] = 0
        i, j = linear_sum_assignment(z)
        out.append(z[i, j].sum())
    return np.diff(out)


def every(k, num, which="0", order="3", part="0", parts="1", clock="1000"):
    """complete list of the charge rules of prime order that keep SU(4) x SU(2) x SU(2) x SU(8), filters without forces: top on the light families, D = 0 with something on, breakers with their mirror, no extra U(1) and exactly our own roots; the points left go to every_*.pkl"""
    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    P0, t0 = int(order), time.time()
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    A = np.vstack([p.f, p.b])
    E_, f = coordinates(A, g.all)
    K = kernel(f(g.all), len(E_), P0)
    Q = f(A) @ K.T % P0
    Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    al, _ = p.neutral()
    ch = al[np.abs(p.b[al] @ g.all.T).max(1) > 1e-6]
    on0 = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    co = np.array(list(itertools.product(range(P0), repeat=len(K))))
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] <= 1]
    tp, n, seen, out = Top(p, g), C(), set(), []
    base = np.vstack([p.S, g.H])
    kinds, done = {}, set()
    for l in g.by:
        c = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
        if l not in done:
            done |= {l, c}
            kinds[l, c] = np.array([i for i, _ in g.by[l]], int), np.array([i for i, _ in g.by.get(c, [])], int)
    for c in co[int(part)::int(parts)]:
        if time.time() - t0 > float(clock):
            n["CLOCK"] += 1
            break
        n["rules"] += 1
        qf = Qf @ c % P0
        if tp.size([((qf[A_][:, None] + qf[J][None]) % P0 == 0) * 1. for A_, J in tp.I]) < .2:
            continue
        n["top stays"] += 1
        on = on0[(Qb[on0] @ c % P0) == 0]
        if tuple(on) in seen:
            continue
        seen.add(tuple(on))
        n["different sets"] += 1
        on = g.zero(on)
        if not len(on) or (tuple(on), 1) in seen:
            continue
        seen.add((tuple(on), 1))
        n["different sets with D = 0"] += 1
        m = len(ch)
        if m == 0:
            continue
        _U, S_, Vt = np.linalg.svd(p.b[on])
        perp = Vt[(S_ > 1e-6).sum():]
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([perp @ p.b[ch].T, np.zeros((len(perp), m))]), b_eq=np.zeros(len(perp)), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        if r.x is None:
            n["solver failed, not counted"] += 1
            continue
        br = ch[r.x[m:] > .5]
        if not len(br):
            continue
        n["breakers with mirror"] += 1
        a = np.vstack([base, p.b[on], p.b[br]])
        if np.linalg.matrix_rank(a, tol=1e-6) < 22 or int((np.abs(s.roots @ p.b[np.r_[on, br]].T).max(1) < 1e-6).sum()) != 64:
            continue
        n["exactly our forces and SU(8)"] += 1
        left = []
        for (l, c_), (A_, J) in kinds.items():                             # pairs that no product of the scalars without charge can join
            a_, b_ = C((qf[A_] % P0).tolist()), C((-qf[J] % P0).tolist())
            left.append((len(A_) if l == c_ else min(len(A_), len(J))) - sum(min(a_[q], b_[q]) for q in a_))
        out.append((on.tolist(), br.tolist(), tuple(left)))
    pickle.dump(([(g.name(l), g.name(c), len(a), len(b)) for (l, c), (a, b) in kinds.items()], out), open(D + f"every_{k}_{num}_{which}_{order}_{part}.pkl", "wb"))
    print("content", k, "number", num, "place", which, "order", P0, "part", part, "of", parts, "| scalars", len(on0), "breakers", len(ch), "|", dict(n), "| sizes", C(len(a[0]) for a in out).most_common(8), "|", round(time.time() - t0), "s", flush=True)


def stage(k, num, which="0", first="0", last="6", x="0.5"):
    """points of keep with the breakers on: D = 0, forces left, tops, and the mass of every pair of our own charges, M x^n v^b with b breakers of size v = MR / M; then the forces with nothing at a mass put by hand"""
    from build_nolock_hand import MS, A, SM, above
    from scipy.optimize import linprog
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    allon, _ = p.neutral()
    charged = allon[np.abs(p.b[allon] @ g.all.T).max(1) > 1e-6]
    X = [float(y) for y in x.split(",")]
    # our own group: colour, weak, and the hypercharge; kinds of pairs with the highest weight of colour x weak x SU(8)
    G3 = np.vstack([p.S[:2], p.S[3:4], g.H])
    lab = np.round(p.f @ G3.T).astype(int)
    for y in pickle.load(open(D + f"keep_{k}_{num}_{which}.pkl", "rb"))[int(first):int(last)] if "," not in first else [z for i, z in enumerate(pickle.load(open(D + f"keep_{k}_{num}_{which}.pkl", "rb"))) if str(i) in first.split(",")]:
        on0 = np.array(y[5])
        P0, m = p.b[on0], len(charged)
        U, S_, Vt = np.linalg.svd(P0)
        perp = Vt[(S_ > 1e-6).sum():]                                      # directions not touched by the large values
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([perp @ p.b[charged].T, np.zeros((len(perp), m))]), b_eq=np.zeros(len(perp)), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        br = charged[r.x[m:] > .5]
        every = np.r_[on0, br]
        base = np.vstack([p.S, g.H])
        left = 22 - np.linalg.matrix_rank(np.vstack([base, p.b[every]]), tol=1e-6)
        roots = int((np.abs(s.roots @ p.b[every].T).max(1) < 1e-6).sum())
        O = Orders(P0, p.br[on0], 4)
        kinds = {tuple(np.round(72 * np.r_[p.b[i], ]).astype(int)) + tuple(p.br[i]): i for i in br}
        B1 = [(sg * p.b[i], sg * p.br[i]) for i in kinds.values() for sg in (1, -1)]
        B2 = {}
        for (a, b), (c, f) in itertools.combinations_with_replacement(B1, 2):
            B2[tuple(np.round(72 * (a + c)).astype(int)) + tuple(b + f)] = a + c, b + f
        B2 = list(B2.values())
        print("point", round(y[0][0], 2), "| large", len(on0), "breakers", len(br), "kinds", len(kinds), "| extra U(1) left", left, "| roots left", roots, "(ours 8, SU(8) 56)", flush=True)

        def mass(i, j):
            q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
            out = [(O.least(q, h), 0)]
            if np.abs(q @ g.all.T).max() > 1e-6 or out[0][0] == 9:
                for b, L_ in ((1, B1), (2, B2)):
                    n = min((O.after(q + a, h + c, b) for a, c in L_), default=9)
                    out.append((n, b))
            return [z for z in out if z[0] < 9]
        out = {}
        for nm, v in (("d", -KIND["d"]), ("L", -KIND["L"]), ("Q", KIND["Q"]), ("u", KIND["u"]), ("e", KIND["e"])):
            I, J = np.flatnonzero((p.lf == 2 * v).all(1) & (lab[:, 3:] == 0).all(1)), np.flatnonzero((p.lf == -2 * v).all(1) & (lab[:, 3:] == 0).all(1))
            out[nm] = [[mass(i, j) for j in J] for i in I]
            print("   ", nm, len(I), "x", len(J), "breakers needed (least):", dict(sorted(C(min((z[1] for z in m_), default=9) for r_ in out[nm] for m_ in r_).items())), flush=True)
        # forces
        PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}      # Weyl field, 2/3 index, for hypercharge (Y^2), weak, colour
        for xx in X:
            best, seen_ = (99,), (99,)
            for q in range(250, 880, 5):
                MR = 10**(q / 50)
                v, ms = MR / MS, {}
                for nm, t in out.items():
                    if not t or not t[0]:
                        ms[nm] = []
                        continue
                    c = np.array([[min((-n * np.log(xx) - b * np.log(v) for n, b in m_), default=99.) for m_ in r_] for r_ in t])
                    ms[nm] = sorted(MS * np.exp(-sizes(c)))
                a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
                for nm, z in ms.items():
                    for w_ in z:
                        if w_ < MR:
                            a -= 2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w_, 91.19))
                r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * np.log(MS / MR)
                a = r3
                eight = [abs(l[2] - 8 / 3) < 1e-6 and l[0] == 0 and c_ == 9 for l, c_ in y[6]]
                for (l, c_), z in zip(y[6], eight, strict=True):
                    if z:
                        continue
                    r3 = r3 - np.array(l) / (2 * np.pi) * min(np.log(MS / MR), -c_ * np.log(xx) if c_ < 9 else np.log(MS / MR))
                r3 = strong(r3, np.array([0, 0, 8 / 3 * sum(eight)]), MR, MS)
                now = (r3.max() - r3.min()) / 2, MR, r3.round(1).tolist(), {nm: [f"{w_:.0e}" for w_ in z] for nm, z in ms.items()}
                best = min(best, now, key=lambda z: z[0])
                if min(w_ for z in ms.values() for w_ in z) > 1e3:            # every pair above 1 TeV: not seen yet
                    seen_ = min(seen_, now, key=lambda z: z[0])
            for nm, z in (("any mass", best), ("all pairs above 1 TeV", seen_)):
                print(f"    x {xx} {nm}:", f"miss {z[0]:.2f}, MR {z[1]:.1e}, 1/alpha {z[2]}, masses {z[3]}" if len(z) > 1 else "no point", flush=True)


def light(k, num, which="0", point="point.pkl", x="0.5", MR="1e12", seeds="3"):
    """top and neutrinos at one point saved by close(): mass matrices with generic numbers times x^n v^b, light families, first-order Q u H_u on them, and the masses of the neutral fermions"""
    import mpmath as mp
    from build_nolock_hand import MS
    from scipy.optimize import linprog
    mp.mp.dps = 80
    M, x, v = Mother(int(k)), float(x), float(MR) / MS
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    on0, br, kind = pickle.load(open(D + point, "rb"))
    P0 = p.b[on0]
    r = linprog(np.r_[np.zeros(len(on0)), -1], A_ub=np.hstack([-np.eye(len(on0)), np.ones((len(on0), 1))]), b_ub=np.zeros(len(on0)), A_eq=np.hstack([P0.T, np.zeros((33, 1))]), b_eq=np.zeros(33), bounds=[(0, 1)] * len(on0) + [(0, 1)], method="highs")
    q = np.linalg.pinv(P0.T) @ -p.b[br].sum(0)                             # answer of the large values to the breakers
    print("    D = 0: smallest value squared over largest", round(float(r.x[-1]), 3), "| largest D left", float(np.abs(P0.T @ r.x[:-1]).max()), "| breakers alone, D not answered by the large ones", float(np.abs(P0.T @ q + p.b[br].sum(0)).max()), "| their labels in units of the roots", [np.round(p.b[i] @ g.all[:5].T).astype(int).tolist() for i in br])
    O = Orders(P0, p.br[on0], 4)
    B1 = {tuple(np.round(72 * sg * p.b[i]).astype(int)) + tuple(sg * p.br[i]): (sg * p.b[i], sg * p.br[i]) for i in br for sg in (1, -1)}
    B2 = {tuple(np.round(72 * (a + c)).astype(int)) + tuple(b + f): (a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(B1.values(), 2)}
    B1, B2 = list(B1.values()), list(B2.values())
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)

    def size(q, h, extra=0):
        """x^n v^b of the largest product that joins the total (q, h), extra scalars already in"""
        z = []
        n = O.after(q, h, extra) if extra else O.least(q, h)
        if n < 9:
            z.append(x**n)
        for b, L_ in ((1, B1), (2, B2)):
            n = min((O.after(q + a, h + c, b + extra) for a, c in L_), default=9)
            if n < 9:
                z.append(x**n * v**b)
        return max(z, default=0.)
    uo = np.array([-1, 0, 1, 0])
    I = {"Q": (at(KIND["Q"]), at(-KIND["Q"])), "u": (at(uo), at(-uo)), "L": (at(KIND["L"]), at(-KIND["L"]))}
    T = {q: np.array([[size(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) for j in J] for i in A]) for q, (A, J) in I.items()}
    n_t, _rank, terms = p.tops()
    for q in ("Q", "u"):
        print("   ", q, "fields", I[q][0].tolist(), "masses with the conjugates", [["%.0e" % z for z in r_] for r_ in T[q]], flush=True)
    print("    first-order Q, u, H_u:", terms, flush=True)
    if int(seeds) == 0:
        return
    N = at([0, 0, 0, 0])
    MN = np.zeros((len(N), len(N)))
    for a, b in itertools.combinations_with_replacement(range(len(N)), 2):
        MN[a, b] = MN[b, a] = size(p.f[N[a]] + p.f[N[b]], p.fr[N[a]] + p.fr[N[b]])
    isnu = np.abs(p.f[N] @ g.all.T).max(1) > 1e-6                        # charged under SU(4) x SU(2)_R: right-handed neutrinos
    H = sorted({l for *_, l in terms})
    print("content", k, "point", kind, "x", x, "MR", MR, "| breakers", len(br), "| first-order Q u H_u", n_t, "with", len(H), "scalars of", len(p.B["H_u"]), "| neutral fermions", len(N), "of them right-handed neutrinos", int(isnu.sum()), "not reached by any mass", int((MN.max(1) == 0).sum()), flush=True)
    DIR = {}
    for seed in range(int(seeds)):
        R = np.random.default_rng(seed)
        rnd = lambda A: A * R.uniform(.5, 1.5, A.shape) * R.choice([-1, 1], A.shape)
        U = {}
        for q, t in T.items():
            W = mp.matrix(rnd(t).tolist())
            if t.shape[1] == 0:
                U[q] = np.eye(t.shape[0])
                continue
            # rows orthogonal to the columns of W: the light fields
            Q_, _r = mp.qr(W, mode="full")
            U[q] = np.array([[float(Q_[a, b]) for a in range(t.shape[0])] for b in range(t.shape[1], t.shape[0])])
        for l in H:
            Yt = np.zeros((len(I["Q"][0]), len(I["u"][0])))
            for i, j, z in terms:
                if z == l:
                    Yt[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = R.uniform(.5, 1.5)
            sv = np.linalg.svd(U["Q"] @ Yt @ U["u"].T)[1]
            if l not in DIR and len(DIR) < 1 and sv[0] > .55:                  # neutrinos only for the first scalar that gives a heavy quark
                DIR[l] = np.array([[size(p.f[i] + p.f[j] + p.b[l], p.fr[i] + p.fr[j] + p.br[l], 1) for j in N] for i in I["L"][0]])
            if l not in DIR:
                print(f"  seed {seed} Higgs {l}: up sizes on the light families {sv.round(3).tolist()}", flush=True)
                continue
            K = rnd(MN)
            K = (np.triu(K) + np.triu(K, 1).T)
            m = U["L"] @ rnd(DIR[l]) * (174 / MS)
            A = mp.matrix(len(N) + 3)
            for a in range(len(N)):
                for b in range(len(N)):
                    A[a + 3, b + 3] = K[a, b]
                for b in range(3):
                    A[a + 3, b] = A[b, a + 3] = float(m[b, a])
            E_, V_ = mp.eigsy(A)
            z = sorted((abs(E_[a]) * MS, sum(V_[b, a]**2 for b in range(3))) for a in range(len(N) + 3))
            print(f"  seed {seed} Higgs {l}: up sizes on the light families {sv.round(3).tolist()} | neutral masses, GeV (share of left-handed neutrino):", [(mp.nstr(a, 2), round(float(b), 2)) for a, b in z[:6]], "| states that are right-handed neutrinos (more than 0.3), GeV:", [mp.nstr(abs(E_[a]) * MS, 2) for a in range(len(N) + 3) if sum(V_[b + 3, a]**2 for b in np.flatnonzero(isnu)) > .3], flush=True)


def close(k, num, which="0", order="3", first="0", last="10", x="0.3,0.6", each="2", target="1.0"):
    """points of every() with bound under TARGET: for each kind of what is left light the EACH largest sets of scalars; exact masses M x^n v^b of all pairs of our charges, top on the light families, forces"""
    import mpmath as mp
    from build_nolock_hand import MS, A, SM, above
    mp.mp.dps = 60
    PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    tag = f"{k}_{num}_{which}_{order}_0"
    _names, pts = pickle.load(open(D + f"every_{tag}.pkl", "rb"))
    bound = pickle.load(open(D + f"bound_{tag}.pkl", "rb"))
    by = collections.defaultdict(list)
    for on, br, l in pts:
        if bound[l][0] < float(target):
            by[l].append((on, br))
    todo = [(l, *z) for l in sorted(by, key=lambda l: bound[l][0]) for z in sorted(by[l], key=lambda z: -len(z[0]))[:int(each)]]
    print("content", k, "number", num, "place", which, "| kinds", len(by), "points to do", len(todo), "| this part", first, last, flush=True)
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
    uo = np.array([-1, 0, 1, 0])
    I = {"d": (at(KIND["d"]), at(-KIND["d"])), "L": (at(KIND["L"]), at(-KIND["L"])), "Q": (at(KIND["Q"]), at(-KIND["Q"])), "u": (at(uo), at(-uo)), "e": (at(KIND["e"]), at(-KIND["e"]))}
    _n, _r, terms = p.tops()
    for l, on, br in todo[int(first):int(last)]:
        O = Orders(p.b[on], p.br[on], 4)
        B1 = {tuple(np.round(72 * sg * p.b[i]).astype(int)) + tuple(sg * p.br[i]): (sg * p.b[i], sg * p.br[i]) for i in br for sg in (1, -1)}
        B2 = {tuple(np.round(72 * (a + c)).astype(int)) + tuple(b + f): (a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(B1.values(), 2)}
        B1, B2 = list(B1.values()), list(B2.values())

        def mass(i, j, O=O, B1=B1, B2=B2):
            q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
            out = [(O.least(q, h), 0)]
            if out[0][0] == 9:
                out += [(min((O.after(q + a, h + c, b) for a, c in L_), default=9), b) for b, L_ in ((1, B1), (2, B2))]
            return [z for z in out if z[0] < 9]
        T = {nm: [[mass(i, j) for j in J] for i in I_] for nm, (I_, J) in I.items()}
        m = g.masses(O)
        push = [((g.slopes(a) if real else g.slopes(a) + g.slopes(b))[:3], n) for (a, b), (_x, _y, o, real) in m.items() for n in o]
        E8 = sum(((g.slopes(a) if x_ > y_ else g.slopes(b))[:3] * abs(x_ - y_) for (a, b), (x_, y_, _o, real) in m.items() if any(a[5:]) and not real), np.zeros(3))
        for xx in map(float, x.split(",")):
            best = (99,)
            for q in range(400, 880, 5):
                MR = 10**(q / 50)
                v, ms = MR / MS, {}
                for nm, t in T.items():
                    if not t or not t[0]:
                        ms[nm] = []
                        continue
                    ms[nm] = sorted(MS * np.exp(-sizes(np.array([[min((-n * np.log(xx) - b * np.log(v) for n, b in m_), default=99.) for m_ in r_] for r_ in t]))))
                a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
                for nm, z in ms.items():
                    for w_ in z:
                        if w_ < MR:
                            a -= 2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w_, 91.19))
                lg = np.log(MS / MR)
                r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
                for z, n in push:
                    r3 = r3 - z / (2 * np.pi) * (min(lg, -n * np.log(xx)) if n < 9 else lg)
                r3 = strong(r3, E8, MR, MS)
                if min(w_ for z in ms.values() for w_ in z) > 1e3:
                    best = min(best, ((r3.max() - r3.min()) / 2, MR, r3.round(1).tolist(), {nm: [f"{w_:.0e}" for w_ in z] for nm, z in ms.items()}), key=lambda z: z[0])
            if len(best) == 1:
                print("  ", l, "on", len(on), "breakers", len(br), "x", xx, "a pair under 1 TeV everywhere", flush=True)
                break
            v, tops = best[1] / MS, []
            for seed in range(3):
                R, U = np.random.default_rng(seed), {}
                for nm in ("Q", "u"):
                    t = T[nm]
                    W = mp.matrix([[max((xx**n * v**b for n, b in m_), default=0.) * R.uniform(.5, 1.5) * R.choice([-1, 1]) for m_ in r_] for r_ in t])
                    n, c = len(t), len(t[0])
                    U[nm] = np.eye(n) if c == 0 else (lambda Q_: np.array([[float(Q_[a, b]) for a in range(n)] for b in range(c, n)]))(mp.qr(W, mode="full")[0])
                y = {}
                for i, j, h in terms:
                    y.setdefault(h, np.zeros((len(I["Q"][0]), len(I["u"][0]))))[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = 1
                tops.append(max((np.linalg.svd(U["Q"] @ z @ U["u"].T)[1][:2].round(2).tolist() for z in y.values()), default=[0]))
            print("  ", l, "on", len(on), "breakers", len(br), "x", xx, f"MISS {best[0]:.2f} MR {best[1]:.1e} 1/alpha {best[2]} top {tops} masses {best[3]}", flush=True)
            pickle.dump((on, br, l), open(D + f"point_{tag}_{len(on)}_{best[0]:.2f}.pkl", "wb")) if best[0] < 1 and min(z[0] for z in tops) > .2 else None


def check(k="8"):
    M = Mother(int(k))
    s = NoSusy(M, [np.zeros(12), np.zeros(12), np.zeros(9)]).spectrum(False)
    S = B.String(M.V, M.W, M.z)
    key = lambda P: C(tuple(x) for x in np.round(72 * P).astype(int).tolist())
    f = key(s.out["f"][0])
    vec_ = len(s.out["v"][0])
    f = key(-s.out["f"][0])                                            # this engine writes the other hand
    chi = f - key(S.p)
    print("row", M.row, "V", M.V, "| fermions without s", sum(f.values()), "= chiral fields", len(S.p), "+ gauginos", sum(chi.values()), "(roots", vec_, "); missing", sum((key(S.p) - f).values()), "; anomaly", anomaly(s))
    st, n = M.steps(), 0
    for d in itertools.product(*st):
        for e in itertools.product((0, 1), repeat=2):
            x = NoSusy(M, d, *e)
            if x.closes and n < 6 and np.random.default_rng(int(1e6 * abs(x.d2 + x.Vd)) + n).random() < .02:
                x.spectrum()
                n += 1
                print("  d^2", round(x.d2, 3), "signs", e, "fermions", len(x.out["f"][0]), "scalars", len(x.out["s"][0]), "vectors", len(x.out["v"][0]), "extra", x.extra, "tachyon", x.tachyon(), "anomaly (violation, trace, c)", [round(y, 6) for y in anomaly(x)], flush=True)


if __name__ == "__main__":
    dict(check=check, clean=clean, scan=scan, scans=scans, exam=exam, gate=gate, gates=gates, keep=keep, stage=stage, every=every, light=light, close=close)[sys.argv[1]](*sys.argv[2:])
