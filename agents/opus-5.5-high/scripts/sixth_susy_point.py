# ruff: noqa: E501, E741
r"""One vacuum: masses of all extra pairs, one-loop forces and first Yukawas along its flat directions  (task sixth-susy, step 4)

Exact: which entries exist, three-field entries g |v| with their signs.  Assumed: an entry with m >= 2 values has size g |v1| ... |vm| in units where X = 4 pi^2 alpha' |v|^2 (coefficients of size one, fixed signs).  So sizes beyond three fields are estimates.
Units of the string scale M_s = 5.27e17 g GeV:  g |v| = 0.3677 g sqrt(X) M_s.
"""
import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import linprog
from sixth_susy_flat import mirrors
from sixth_susy_orders import REACH, Orders, exact

UNIT = .3677


def rays(M, on, tries=400, seed=0):
    """Extreme rays of {X >= 0, sum X p = 0}, by linear programmes; each with largest entry one."""
    Q = np.round(M.P[on] @ np.linalg.svd(M.P[on], full_matrices=False)[2].T, 9)
    rng, out = np.random.default_rng(seed), {}
    n = len(on)
    for _ in range(tries):
        r = linprog(rng.normal(size=n), A_eq=np.vstack([Q.T, np.ones(n)]), b_eq=np.r_[np.zeros(Q.shape[1]), 1], bounds=(0, None), method="highs-ds")
        if r.x is None:
            return np.zeros((0, n))
        x = r.x / r.x.max()
        out[tuple(np.round(x, 6))] = x
    return np.array(list(out.values()))


def corners(M, on, tries=400, seed=0):
    """Corners of {X >= 0, sum X p = - A / 12}: every D-flat point is a mean of them plus rays.  One corner X = 0 without an anomalous U(1)."""
    A = M.P.sum(0)
    if np.abs(A).max() < 1e-6:
        return np.zeros((1, len(on)))
    S = np.vstack([M.P[on], A])
    U = np.linalg.svd(S, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    rng, out = np.random.default_rng(seed), {}
    for _ in range(tries):
        r = linprog(rng.uniform(0, 1, len(on))**3, A_eq=U @ M.P[on].T, b_eq=-U @ A / 12, bounds=(0, None), method="highs-ds")
        assert r.x is not None
        out[tuple(np.round(r.x, 6))] = r.x
    return np.array(list(out.values()))


class Point:
    def __init__(self, M, odd, on, C=None, top=5, seed=0):
        self.M, self.odd, self.on = M, odd, list(on)
        self.O, self.C = Orders(M, on, top), C
        self.rng = np.random.default_rng(seed)
        self.R = rays(M, self.on)
        self.corner = corners(M, self.on)
        self.kept = {}
        self.blocks = []
        for nm, y, I, J in mirrors(M):
            for q in (True, False):
                a, b = I[odd[I] == q], J[odd[J] == q]
                if len(a) and len(b):
                    self.blocks.append((nm, y, q, self.fixed(a, b), len(a), len(b)))

    def entries(self, A, B_, extra=()):
        """(rows, columns, exponents, sign): one row for every allowed product; signs beyond three fields are fixed draws."""
        r, c, E, s = [], [], [], []
        n = self.O.n
        for i, a in enumerate(A):
            for j, b in enumerate(B_):
                v = self.O.X[[a, b, *extra]].sum(0)
                for m, t, w in self.O.sums.get(tuple((-v[:n]).tolist()), []):
                    if m + len(extra) < 1 or not REACH.ok((v + w)[n:n + 8], (v + w)[n + 8:]):
                        continue
                    r.append(i)
                    c.append(j)
                    E.append([t.count(o) for o in self.on])
                    if m + len(extra) == 1 and self.C:
                        s.append(float(self.C.cubic(a, b, (t or extra)[0])))
                    else:
                        s.append(float(self.rng.choice([-1, 1]) * self.rng.uniform(.7, 1.3)))
        return np.array(r, int), np.array(c, int), np.array(E, float).reshape(-1, len(self.on)), np.array(s)

    def fixed(self, A, B_, extra=()):
        """entries, computed once: the assumed coefficients are the same at every point of the vacuum."""
        k = tuple(map(int, A)), tuple(map(int, B_)), tuple(map(int, extra))
        if k not in self.kept:
            self.kept[k] = self.entries(A, B_, extra)
        return self.kept[k]

    def matrix(self, e, na, nb, X):
        r, c, E, s = e
        Z = np.zeros((na, nb))
        if len(s):
            np.add.at(Z, (r, c), s * np.exp(E @ np.log(np.maximum(X, 1e-300)) / 2))
        return Z

    def spectrum(self, X, g):
        """{(name, 6Y): masses in units of M_s, largest first, one Higgs pair left out}."""
        out = {}
        for nm, y, q, e, na, nb in self.blocks:
            s = np.linalg.svd(self.matrix(e, na, nb, X), compute_uv=False) * UNIT * g
            if (nm, y, q) == ("(1,2)", 3., False):
                s = np.sort(s)[::-1][:-1]
            out.setdefault((nm, y), []).extend(s.tolist())
        return out

    def forces(self, X, x, kY, susy=91.19):
        """(least error in 1/alpha, table) with masses above M_s put at M_s and masses below 1e-12 M_s free."""
        g = (4 * np.pi / x)**.5
        t = np.log(5.27e17 * g / 91.19) / 2 / np.pi
        s0 = np.log(susy / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - (t - s0) * np.array(B) - s0 * np.array([41 / 6, -19 / 6, -7.]) - x * np.array([kY, 1, 1])
        free = []
        for (nm, y), s in self.spectrum(X, g).items():
            b = shifts(f"{nm} {y}") * 2
            for m in s:
                if m < 1e-12:
                    free.append(b)
                else:
                    rhs = rhs - b * min(max(0., -np.log(m) / 2 / np.pi), t - s0)
        k = len(free)
        F = np.array(free).reshape(k, 3)
        r = linprog(np.r_[np.zeros(k), 1], A_ub=np.c_[np.vstack([F.T, -F.T]), -np.ones(6)], b_ub=np.r_[rhs, -rhs], bounds=[(0, t - s0)] * k + [(0, None)])
        return float(r.fun), rhs


def yukawas(P, X, g=1.):
    """First estimates of the light Yukawa matrices (units of g): project on the light Higgs pair and the light right-handed fields.  Returns {up, down, lepton: singular values}, |V|, mu and the light Higgs directions."""
    M, a, odd = P.M, P.M.at, P.odd
    pick = lambda k, o: a[k][odd[a[k]] == o]                            # noqa: E731
    Hu, Hd = pick("Hu+", False), pick("L-", False)
    H = P.matrix(P.fixed(Hu, Hd), len(Hu), len(Hd), X)
    U, s, Vt = np.linalg.svd(H)
    hu, hd, mu = U[:, -1], Vt[-1], s[-1]
    # the same directions on the other weak component
    root = np.r_[M.w[0], np.zeros(11)]
    find = lambda i, z: int(np.flatnonzero(np.abs(M.X - (M.X[i] + z * root)).max(1) < 1e-6)[0])   # noqa: E731
    Hum, Hdp = [find(i, -1) for i in Hu], [find(i, 1) for i in Hd]

    def light(x, xm):
        A, B_ = pick(x, True), pick(xm, True)
        if not len(B_):
            return A, np.eye(len(A))
        v = np.linalg.svd(P.matrix(P.fixed(B_, A), len(B_), len(A), X))[2]
        return A, v[len(B_):].T if len(A) - len(B_) == 3 else v[-3:].T
    out = {}
    Qp, Qm = pick("Q+", True), pick("Q-", True)
    u, Lu = light("u", "~u")
    d, Ld = light("d", "~d")
    e, Le = light("e", "~e")
    L = pick("L-", True)
    Lh = pick("Hu+", True)
    Ll = np.linalg.svd(P.matrix(P.fixed(Lh, L), len(Lh), len(L), X))[2][-3:].T
    mat = {}
    for n, A, B_, R, Lft, hs, w in (("up", Qp, u, Lu, np.eye(len(Qp)), Hum, hu), ("down", Qm, d, Ld, np.eye(len(Qm)), Hdp, hd), ("lepton", L, e, Le, Ll, Hdp, hd)):
        Y = sum(c * P.matrix(P.fixed(A, B_, (h,)), len(A), len(B_), X) for c, h in zip(w, hs, strict=True) if abs(c) > 1e-9)
        mat[n] = Lft.T @ Y @ R
        out[n] = np.linalg.svd(mat[n], compute_uv=False).tolist()
    if len(Qp) == 3:
        out["V"] = np.abs(np.linalg.svd(mat["up"])[0].T @ np.linalg.svd(mat["down"])[0]).tolist()
    return out | {"mu": float(mu), "next Higgs mass": float(s[-2]), "hu": dict(zip(map(int, Hu), hu.round(3).tolist(), strict=True)), "hd": dict(zip(map(int, Hd), hd.round(3).tolist(), strict=True))}, mat


class Full(Point):
    """Point with every mass and Yukawa entry present: entries without products up to `top` values get their cheapest products of any order (integer programme, `looks` different weightings), so no mass is left free."""

    def __init__(self, M, odd, on, C=None, top=4, looks=6, deepest=16, seed=0):
        self.looks, self.deepest, self.memo = looks, deepest, {}
        self.W = np.vstack([np.ones(len(on)), np.random.default_rng(1).uniform(.15, 1.5, (looks - 1, len(on)))])
        super().__init__(M, odd, on, C, top, seed)

    def entries(self, A, B_, extra=()):
        r, c, E, s = super().entries(A, B_, extra)
        have = set(zip(r.tolist(), c.tolist(), strict=True))
        r, c, E, s = r.tolist(), c.tolist(), E.tolist(), s.tolist()
        for i, a in enumerate(A):
            for j, b in enumerate(B_):
                if (i, j) in have:
                    continue
                k = tuple(np.round(72 * self.M.X[[a, b, *extra]].sum(0)).astype(int).tolist())
                if k not in self.memo:
                    z = set()
                    for w in self.W:
                        n = exact(self.O, (a, b, *extra), self.deepest, cost=w)
                        if n is None:
                            break
                        z.add(tuple(n.tolist()))
                    self.memo[k] = sorted(z)
                for n in self.memo[k]:
                    r.append(i)
                    c.append(j)
                    E.append(list(map(float, n)))
                    s.append(float(self.rng.choice([-1, 1]) * self.rng.uniform(.7, 1.3)))
        return np.array(r, int), np.array(c, int), np.array(E, float).reshape(-1, len(self.on)), np.array(s)
