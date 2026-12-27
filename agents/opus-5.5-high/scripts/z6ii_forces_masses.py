# ruff: noqa: E501
r"""Mass orders, light H_u, light up matrix and forces of one D-flat set of a Z2 x Z6-II content (task z6ii-forces).

Mass term of a pair: A B phi^k allowed by the 14 charges, the parity of x and the right momentum with its k - 1 picture changes (rule `right` of
z6ii_check_flat.Orders, which contains the H-momentum: complete up to k = 4, a necessary test from k = 5 on). Every monomial of the lowest order
is listed. Coefficients, two models: `free` (one random number for each entry) and `tied` (one random number for each pair of multiplets and set of vev
multiplets, antisymmetric when both fields are triplets of the same kind of the hidden SU(3)): the strongest correlation that hidden symmetry can impose.
Entries are c EPS^k, c of modulus 1/3 to 3. Up matrix: cubic terms with coefficient 1 on the light Q, u^c, H_u.

Forces: mass M_s eps^k for copy j (k: orders at which the rank grows), one eps in 0.05..0.5; a copy without mass is light: between LOW and m_S.
Fewest copies moved by hand for a miss <= 0.5 in 1/alpha (integer programme on a grid of 1/alpha_st).
"""

from fractions import Fraction as Fr
from math import log, pi, sqrt

import numpy as np
import sympy as sp
import z6ii_check_flat as fl
import z6ii_forces_loop as lo
import z6ii_forces_search as zs
from scipy.linalg import null_space
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


class Shift:
    """What `Orders` needs of a model."""

    def __init__(self, v):
        self.v = np.array(v)


class Masses:
    def __init__(self, f, vevs, kmax=6):
        self.f, self.vevs, self.kmax = f, list(vevs), kmax
        st = [{"q": f.q[i], "a": f.f[i]["a"], "P": np.array(f.f[i]["P12"]) / 12, "r": np.array(f.f[i]["r6"])} for i in range(len(f.f))]
        self.row = np.array([fl.Orders.row(s) for s in st])
        self.rule = fl.Orders(Shift(f.d["V"]), [st[i] for i in self.vevs[:1]], 1, exact=3).right
        v = self.row[self.vevs]
        self.level, self.word = [np.zeros((1, v.shape[1]), np.int64)], [np.zeros((1, 0), np.int16)]
        for _ in range((kmax + 1) // 2):
            z, w = self.level[-1], self.word[-1]
            last = w[:, -1] if w.shape[1] else np.zeros(len(w), int)
            i, j = np.nonzero(last[:, None] <= np.arange(len(v))[None])
            self.level.append(z[i] + v[j])
            self.word.append(np.hstack([w[i], j[:, None].astype(np.int16)]))
        self.mix = np.random.default_rng(0).integers(1, 2**40, 14)
        self.hash = []
        for i, x in enumerate(self.level):
            h = x[:, :14] @ self.mix
            o = np.argsort(h, kind="stable")
            self.level[i], self.word[i] = x[o], self.word[i][o]
            self.hash.append(h[o])
        self.memo = {}

    def terms(self, x, y):
        """(k, [sorted lists of vevs]) of the lowest order of the mass term of fields x, y; (99, []) if there is none up to kmax."""
        z = self.row[x] + self.row[y]
        key = (*z[:14].tolist(), int(z[14] % 2), *z[15:].tolist())
        if key not in self.memo:
            self.memo[key] = self._terms(z)
        return self.memo[key]

    def _terms(self, z):
        for k in range(1, self.kmax + 1):
            i = k // 2
            a, b = self.level[i], self.level[k - i]
            want = -(a[:, :14] + z[:14]) @ self.mix
            low, high = np.searchsorted(self.hash[k - i], want, "left"), np.searchsorted(self.hash[k - i], want, "right")
            n = high - low
            if not n.any():
                continue
            j = np.repeat(np.arange(len(a)), n)
            t = np.repeat(low - np.r_[0, np.cumsum(n)[:-1]], n) + np.arange(n.sum())
            w = z + a[j] + b[t]
            uniq, inv = np.unique(w, axis=0, return_inverse=True)
            good = np.array([not u[:14].any() and self.rule(k, u[14:]) for u in uniq])[inv.ravel()]
            if good.any():
                got = np.unique(np.sort(np.hstack([self.word[i][j[good]], self.word[k - i][t[good]]]), axis=1), axis=0)
                return k, got[:60].tolist()                    # 60 monomials are enough for a generic coefficient
        return 99, []

    def matrix(self, t, rng, eps, tied, coef):
        ra, rb = self.f.pairs(t)
        z, m, mu = np.full((len(ra), len(rb)), 99), np.zeros((len(ra), len(rb))), self.f.mult
        for i, x in enumerate(ra):
            for j, y in enumerate(rb):
                k, words = self.terms(x, y)
                z[i, j] = k
                if not words:
                    continue
                if not tied:
                    m[i, j] = random(rng) * eps**k
                    continue
                for w in words:
                    key = t, mu[x], mu[y], tuple(sorted(mu[self.vevs[v]] for v in w))
                    if key not in coef:
                        coef[key] = random(rng)
                    m[i, j] += coef[key] * self.sign(x, y) * eps**k
        return z, m

    def sign(self, x, y):
        """-1 for one of the two orderings when x and y have different weights of triplets of the same kind."""
        a, b = self.weight(x), self.weight(y)
        return -1 if a and b and a[0] == b[0] and a[1] > b[1] else 1

    def weight(self, x):
        g = self.f.g
        if not hasattr(self, "su3"):
            r = np.array(next(a["roots"] for a in self.f.d["algebra"] if a["hidden"] and a["rank"] == 2))
            lam = np.random.default_rng(2).random(14)
            p = [v for v in r if v @ lam > 0]
            self.su3 = [v for v in p if not any((v == a + b).all() for a in p for b in p)]
        w = tuple(int(round(2 * (v @ g @ self.f.q[x]) / (v @ g @ v))) for v in self.su3)
        three = [(1, 0), (-1, 1), (0, -1)]
        if w in three:
            return "3", three.index(w)
        bar = tuple(-t for t in w)
        return ("3b", three.index(bar)) if bar in three else None

    def run(self, seed=0, eps=.2, tied=False):
        f, rng, coef = self.f, np.random.default_rng(seed), {}
        mats = {t: self.matrix(t, rng, eps, tied, coef) for t in zs.TYPES}
        out = {"orders": {}}
        for t, (z, m) in mats.items():
            want = {"L": len(f.H) - 1}.get(t, min(z.shape))
            got, last = [], 0
            for k in sorted(set(z.ravel().tolist()) - {99}):
                r = rank(np.where(z <= k, m, 0))
                got += [k] * (r - last)
                last = max(r, last)
            out["orders"][t] = got + [None] * (want - len(got))
        q, u, h = null(mats["Q"][1].T), null(mats["u"][1].T), null(mats["L"][1])
        out["light Q, u, H_u"] = [q.shape[1], u.shape[1], h.shape[1]]
        y = up_tensor(f)
        out["up"] = [np.linalg.svd(q.T @ (y @ h[:, k]) @ u, compute_uv=False)[:3].round(8).tolist() for k in range(h.shape[1])]
        top = [f.H.index(c) for c in sorted({c[2] for c in f.d["cubic up (Q, u, H)"]})]
        out["top's H_u in the light one"] = (h[top]**2).sum(0).round(4).tolist()
        return out


def random(rng):
    return np.exp(rng.uniform(-log(3), log(3))) * rng.choice([-1, 1])


def scaled(m):
    """Rows and columns divided by their largest entry (removes the hierarchy of EPS^k before a rank)."""
    m = np.array(m, float)
    for _ in range(3):
        for ax in (0, 1):
            s = np.abs(m).max(axis=ax, keepdims=True)
            m = m / np.where(s > 0, s, 1)
    return m


def rank(m):
    return int(np.linalg.matrix_rank(scaled(m), tol=1e-9)) if np.size(m) else 0


def null(m):
    """Orthonormal null space of m (columns); its dimension is checked with `rank`."""
    n = null_space(m, rcond=1e-13)
    assert n.shape[1] == m.shape[1] - rank(m), (n.shape, rank(m))
    return n


def up_tensor(f):
    """Cubic coefficients on (Q components, u components of `pairs`, H_u components); colour partners identified by charges."""
    cr = [np.array(r) for a in f.d["algebra"] if not a["hidden"] for r in a["roots"]]
    qa, ua = f.pairs("Q")[0], f.pairs("u")[0]

    def partner(i, items):
        m = [j for j in items if all(f.f[j][k] == f.f[i][k] for k in ("b", "P12", "r6")) and (j == i or any((f.q[i] - f.q[j] == r).all() for r in cr))]
        assert len(m) == 1, (i, m)
        return items.index(m[0])
    y = np.zeros((len(qa), len(ua), len(f.H)))
    for a, b, c in f.d["cubic up (Q, u, H)"]:
        y[partner(a, qa), partner(b, ua), f.H.index(c)] = 1
    return y


def forces(orders, ms_, most=6, colour=2.5e3, low=1e3, limit=.5, xs=None, eps=(.05, .5)):
    """orders = {type: [k or None]}. ((fewest copies moved, miss, x, eps, masses) or None, (miss, x, eps) with none moved). m_S = ms_. most = 0: only the second.
    A pair lighter than m_S counts 2/3 below it (its scalars stay at m_S)."""
    cp = [(t, k) for t, ks in orders.items() for k in ks]
    n, best, zero = len(cp), (99, 99.), (99.,)
    for x in np.arange(5, 25.01, .5) if xs is None else xs:
        m = 5.27e17 * sqrt(4 * pi / x)
        r = (lo.INV - lo.K * x) * 2 * pi - lo.SM * log(m / 91.19) - lo.SUSY * log(m / ms_)
        a = np.array([lo.DB[t] for t, _ in cp]).T
        full = log(m / ms_)
        flo = np.array([max(colour if t in lo.COLOUR else 0, ms_) for t, _ in cp])
        top = np.log(m / flo) + np.where(flo == ms_, 2 / 3 * log(ms_ / low), 0)
        nv = 2 * n + 2                                         # L_j, moved_j, ln(1/eps), miss
        o = np.zeros((3, nv))
        o[:, :n], o[:, -1] = a, -1
        o2 = o.copy()
        o2[:, -1] = 1
        rows = []
        for j, (_, k) in enumerate(cp):
            for g in (1, -1) if k is not None else ():
                v = np.zeros(nv)
                v[j], v[-2], v[n + j] = g, -g * k, -60
                rows.append(v)
        lw, up = np.zeros(nv), np.r_[top, np.ones(n), log(1 / eps[0]), 9e9]
        lw[-2] = log(1 / eps[1])
        for j, (_, k) in enumerate(cp):
            if k is None:
                lw[j], up[n + j] = min(full, top[j]), 0
        cons = [LinearConstraint(o, -np.inf, r), LinearConstraint(o2, r, np.inf)]
        if rows:
            cons.append(LinearConstraint(np.array(rows), -np.inf, 0))
        for mode in (0, 1) if most else (0,):
            u, c = up.copy(), np.zeros(nv)
            c[-1] = 1e-3 if mode else 1
            if mode:
                c[n:2 * n], u[-1] = 1, limit * 2 * pi
            else:
                u[n:2 * n] = 0
            s = milp(c, constraints=cons, integrality=np.r_[np.zeros(n), np.ones(n), 0, 0], bounds=Bounds(lw, u), options={"time_limit": 20})
            if s.x is None:
                continue
            miss, e = float(s.x[-1] / 2 / pi), float(np.exp(-s.x[-2]))
            if not mode:
                zero = min(zero, (miss, float(x), e), key=lambda t: t[0])
                continue
            b = np.round(s.x[n:2 * n]).astype(int)
            mass = {f"{cp[j][0]} (k = {cp[j][1]}) #{j}": f"{m * np.exp(-s.x[j]) if s.x[j] <= full + 1e-9 else ms_ * np.exp(-1.5 * (s.x[j] - full)):.0e}"
                    for j in range(n) if b[j] or cp[j][1] is None}
            best = min(best, (int(b.sum()), miss, float(x), e, mass), key=lambda t: t[:2])
    return (best if best[0] <= most else None), zero


def exact(f, vevs, seed=0, tries=20):
    """Exact rational |v|^2 > 0 on all the vevs (sum x q = -T), or None."""
    a, n = f.q[vevs].T, len(vevs)
    s = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a / 36, np.zeros(14)], b_eq=-f.t / 36, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n),
                bounds=[*[(0, 200)] * n, (0, 1)], method="highs")
    if s.status or s.x[-1] < 1e-6:
        return None
    x, rng = s.x[:-1], np.random.default_rng(seed)
    for _ in range(tries):
        order = rng.permutation(n)
        base = [int(order[i]) for i in sp.Matrix(a[:, order].tolist()).rref()[1]]
        val = {i: Fr(float(x[i])).limit_denominator(24) for i in range(n) if i not in base}
        rhs = [-int(f.t[c]) - sum((v * int(a[c, i]) for i, v in val.items()), Fr(0)) for c in range(14)]
        sol, par = sp.Matrix(a[:, base].tolist()).gauss_jordan_solve(sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in map(Fr, rhs)]))
        assert not len(par)
        val |= {i: Fr(int(v.p), int(v.q)) for i, v in zip(base, sol, strict=True)}
        if all(v > 0 for v in val.values()):
            assert all(sum(val[i] * int(a[c, i]) for i in range(n)) == -int(f.t[c]) for c in range(14))
            return [val[i] for i in range(n)]
    return None
