# ruff: noqa: E501
"""Rules of content 5 as linear systems over the non-negative integers (a2cubed-5).

A term base * v_1 ... v_k obeys the necessary rules iff there are integers n_v >= 0 (vevs) and c >= 0 (nine right
roots, three for each plane) with: charges zero; H-momentum -sum(6 r_B) - 6 = 6 m, m_i = number of roots of plane i;
right momentum plus these roots zero; sectors zero mod (6, 3). `lp` drops integrality and sectors, so "no" is exact
once its certificate is checked in integers; `term` keeps everything and returns a real monomial.
"""

import json
from fractions import Fraction as Fr
from itertools import chain, combinations_with_replacement

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

NAME = {
    (0, 0, 0, 0): "1",
    (0, 1, 1, 1): "Q",
    (1, 0, 1, -1): "Qb",
    (1, 0, 0, -4): "u",
    (1, 0, 0, 2): "d",
    (0, 1, 0, -2): "db",
    (0, 0, 1, -3): "L",
    (0, 0, 1, 3): "H",
    (0, 0, 0, 6): "e",
    (0, 0, 0, -6): "eb",
}
UR = 72


def independent(rows):
    """Indices of independent columns of an integer matrix, exact."""
    a = [[Fr(int(v)) for v in r] for r in rows]
    piv, r = [], 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                k = a[i][c] / a[r][c]
                a[i] = [x - k * y for x, y in zip(a[i], a[r], strict=True)]
        piv.append(c)
        r += 1
    return piv


class Data:
    def __init__(self, path):
        with open(path, encoding="utf8") as fo:
            d = json.load(fo)
        c = d["comps"]
        self.id = [tuple(x["f"]) for x in c]
        self.at = {x: i for i, x in enumerate(self.id)}
        self.type = [NAME[tuple(x["t"])] for x in c]
        full = np.array([x["q"] for x in c], np.int64)
        self.full, self.full_trace = full, np.array(d["trace"], np.int64)
        self.cols = independent(np.vstack([full, self.full_trace]))
        self.q, self.t = full[:, self.cols], self.full_trace[self.cols]
        self.g = np.array([x["g"] for x in c])
        self.r = np.array([x["r"] for x in c])
        self.p = np.array([x["p"] for x in c])
        self.w = np.array([x["w"] for x in c])
        dim = {}
        for x in c:
            dim.setdefault(x["f"][0], []).append(x["w"])
        self.mid = [
            [not x["w"][f] and max(abs(v[f]) for v in dim[x["f"][0]]) == 2 for f in (0, 1)] for x in c
        ]  # middle component of a hidden triplet
        self.of = {n: [i for i, t in enumerate(self.type) if t == n] for n in NAME.values()}
        self.vev = self.of["1"]
        self.odd = [[[np.array(o) for o in z] for z in x["odd"]] for x in c]
        self.goals = [{tuple(v) for v in z} for z in d["odd goals"]]
        self.up = [tuple(self.at[tuple(x)] for x in u) for u in d["up"]]
        self.eaten = d["eaten"]
        self.roots = np.array(d["hidden roots"], np.int64)
        self.nc = len(self.cols)
        self.sc = np.abs(self.q).max()
        # one column for each component and for each root; rows: charges, three H, four P
        p = self.p
        self.col = np.hstack(
            [self.q, -self.r, p[:, :1] + p[:, 1:2], p[:, 2:3] + p[:, 3:4], p[:, 4:6]]
        )
        root = np.zeros((9, self.col.shape[1]), np.int64)
        for i in range(3):
            for e, (a, b) in enumerate(((1, 0), (0, 1), (-1, -1))):
                v = root[3 * i + e]
                v[self.nc + i] = -6
                if i < 2:
                    v[self.nc + 3 + i] = -UR * (a + b)
                else:
                    v[self.nc + 5 : self.nc + 7] = UR * a, UR * b
        self.root = root
        self.scale = np.r_[np.full(self.nc, self.sc), 6, 6, 6, UR, UR, UR, UR].astype(float)

    def charged(self, r):
        """Does this hidden root carry hypercharge? True if it is not a combination of neutral charges."""
        a = self.full[self.vev].astype(float) / self.sc
        z = np.linalg.lstsq(a.T, r / self.sc, rcond=None)[0]
        return bool(np.abs(a.T @ z - r / self.sc).max() > 1e-6)

    def rhs(self, base):
        b = -self.col[list(base)].sum(0)
        b[self.nc : self.nc + 3] += 6
        return b

    def lp(self, base, on, charges=False):
        """Is there a real solution? (yes, support or covector)."""
        on = list(on)
        a = self.col[on] if charges else np.vstack([self.col[on], self.root])
        b = self.rhs(base)
        m = self.nc if charges else len(b)
        r = linprog(
            np.ones(len(a)),
            A_eq=(a[:, :m] / self.scale[:m]).T,
            b_eq=b[:m] / self.scale[:m],
            method="highs",
        )
        return r.status == 0, (r.x if r.status == 0 else None)

    def term(self, base, on, top=None, cost=None, seconds=30, least=0):
        """Shortest monomial (tuple of component indices), None if there is none, 'time' if undecided."""
        on = list(on)
        n, b = len(on), self.rhs(base)
        a = np.vstack([self.col[on], self.root]).T / self.scale[:, None]
        m = np.zeros((len(b) + 3, n + 11))
        m[: len(b), : n + 9] = a
        lo = list(b / self.scale)
        hi = list(lo)
        for i, mod in ((0, 6), (1, 3)):
            m[len(b) + i, :n], m[len(b) + i, n + 9 + i] = self.g[on, i], -mod
            z = -int(self.g[list(base), i].sum())
            lo.append(z)
            hi.append(z)
        m[-1, :n] = 1
        lo.append(least)
        hi.append(top or np.inf)
        c = np.r_[np.ones(n) if cost is None else cost, np.zeros(11)]
        r = milp(
            c,
            constraints=LinearConstraint(m, lo, hi),
            integrality=np.ones(n + 11),
            bounds=Bounds(np.zeros(n + 11), np.full(n + 11, 6.0 * top if top else np.inf)),
            options={"time_limit": seconds, "mip_rel_gap": 0 if cost is None else 1.0},
        )
        if r.x is None:
            return None if r.status == 2 else "time"
        v = np.round(r.x).astype(int)
        out = tuple(i for i, k in zip(on, v, strict=False) for _ in range(k))
        self.check(base, out, v[n : n + 9])
        return out

    def check(self, base, mon, c):
        ids = [*base, *mon]
        s = self.col[ids].sum(0) + np.asarray(c) @ self.root
        s[self.nc : self.nc + 3] -= 6
        g = self.g[ids].sum(0)
        assert not s.any() and g[0] % 6 == 0 and g[1] % 3 == 0 and min(c) >= 0, "not a term"
        assert not self.full[ids].sum(0).any()

    def usable(self, on):
        """Components of `on` that are non-zero at some point of D = 0 with all vevs in `on`, or None (no point).

        One program: x >= s, 0 <= s <= 1, sum x q = -z Tr q with z >= 1; scaling makes every usable s equal to 1."""
        on, n = list(on), len(on)
        a = np.hstack([(self.q[on] / self.sc).T, np.zeros((self.nc, n)), self.t[:, None] / self.sc])
        ub = np.hstack([-np.eye(n), np.eye(n), np.zeros((n, 1))])
        r = linprog(
            np.r_[np.zeros(n), -np.ones(n), 0],
            A_ub=ub,
            b_ub=np.zeros(n),
            A_eq=a,
            b_eq=np.zeros(self.nc),
            bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)],
            method="highs",
        )
        return None if r.status else [v for v, k in zip(on, r.x[n:], strict=False) if k > 1e-6]

    def wall(self, on, v=None):
        """y with y.q >= 0 on `on`, y.Tr q >= 0 and y.q_v > 0 (or y.Tr q > 0 if v is None), else None: v is then zero."""
        q = -self.t if v is None else self.q[v]
        a = np.vstack([-self.q[list(on)], -self.t]) / self.sc
        r = linprog((self.t * -1.0 if v is None else -q) / self.sc, A_ub=a, b_ub=np.zeros(len(a)),
                    bounds=[(-1, 1)] * self.nc, method="highs")
        return r.x if r.status == 0 and r.fun < -1e-7 else None

    def real(self, base, mon):
        """Rule N (reversed momenta, only without fields of odd theta sectors) and a non-zero hidden SU(2)^2
        invariant for one component of each vev multiplet (see the report). `base`: at most one low weight."""
        ids = [*base, *mon]
        w = self.w[ids]
        for f in (0, 1):
            if not w[:, f].any() and sum(1 for i in ids if self.mid[i][f]) % 2:
                return False
        if any(self.g[i, 0] % 2 for i in ids):
            return True
        m = -(self.r[ids].sum(0) + 6) // 6
        goal = self.goals[m[0]], self.goals[m[1]]
        pos = {(0,) * 28}
        for n, i in enumerate(ids):
            z = self.odd[i][1 if n == 1 and len(base) == 2 else 0]
            pos = {tuple((np.array(p) + e * o).tolist()) for p in pos for o in z for e in (1, -1)}
        return any(
            not any(p[:22]) and p[22:24] in goal[0] and p[24:26] in goal[1] and not any(p[26:]) for p in pos
        )

    def rank(self, on):
        return int(np.linalg.matrix_rank(self.q[list(on)] / self.sc, tol=1e-8)) if len(on) else 0

    def nm(self, i):
        return f"{self.type[i]}{self.id[i][0]}.{self.id[i][1]}"


class Pool:
    """All terms base + k vevs, k <= 2 half, that obey the rules (exact, by meeting in the middle)."""

    def __init__(self, d, half=2, on=None):
        self.d = d
        v = np.array(sorted(on or d.vev))
        self.key = np.random.default_rng(7).integers(-(2**40), 2**40, d.nc)
        i, j = np.triu_indices(len(v))
        self.idx = [np.zeros((1, 0), int), v[:, None], np.stack([v[i], v[j]], 1)]
        for k in range(3, half + 1):
            t = combinations_with_replacement(range(len(v)), k)
            self.idx.append(v[np.fromiter(chain.from_iterable(t), np.int16).reshape(-1, k)])
        with np.errstate(over="ignore"):
            self.h = [(d.q[x] @ self.key).sum(1) if x.shape[1] else np.zeros(1, np.int64) for x in self.idx]
        self.o = [np.argsort(x, kind="stable") for x in self.h]

    def ok(self, base, x):
        d = self.d
        base = list(base)
        s = d.q[base].sum(0) + d.q[x].sum(1)
        g = d.g[base].sum(0) + d.g[x].sum(1)
        m6 = -(d.r[base].sum(0) + d.r[x].sum(1)) - 6
        p = d.p[base].sum(0) + d.p[x].sum(1)
        m = m6 // 6
        ok = ~s.any(1) & (g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & ~(m6 % 6).any(1) & (m6 >= 0).all(1)
        for i in (0, 1):
            t = p[:, 2 * i] + p[:, 2 * i + 1]
            c = m[:, i] - t // UR
            ok &= (t % UR == 0) & (c % 3 == 0) & (c >= 0) & (c <= 3 * m[:, i])
        a, b = -p[:, 4], -p[:, 5]
        c = m[:, 2] - a // UR - b // UR
        ok &= (a % UR == 0) & (b % UR == 0) & (c % 3 == 0) & (c >= 0)
        return ok & (c // 3 + a // UR >= 0) & (c // 3 + b // UR >= 0)

    def terms(self, base, kmax=4):
        """List of arrays, one for each k = 0 .. kmax, of sorted component indices."""
        d, out = self.d, []
        with np.errstate(over="ignore"):
            goal = -(d.q[list(base)] @ self.key).sum()
        for k in range(kmax + 1):
            a, b = k // 2, k - k // 2
            o, hb = self.o[b], self.h[b]
            with np.errstate(over="ignore"):
                want = goal - self.h[a]
            lo = np.searchsorted(hb[o], want)
            n = np.searchsorted(hb[o], want, "right") - lo
            i = np.repeat(np.arange(len(want)), n)
            j = o[np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
            x = np.unique(np.sort(np.hstack([self.idx[a][i], self.idx[b][j]]), 1), axis=0)
            out.append(x[self.ok(base, x)] if len(x) else x)
        return out
