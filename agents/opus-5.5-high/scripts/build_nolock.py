# ruff: noqa: E501, E731, E741, N803, N806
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
    dict(check=check, scan=scan, scans=scans, exam=exam)[sys.argv[1]](*sys.argv[2:])
