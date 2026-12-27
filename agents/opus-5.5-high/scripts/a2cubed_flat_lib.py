# ruff: noqa: E501
"""Fields, exact D-flatness and selection rules for the lists of a2cubed_flat_fields.py (a2cubed-flat).

Rules on a term of the superpotential with fields f_1 ... f_n (all necessary conditions, none sufficient):
  G  the 15 charges add up to 0;            S  sectors add up to (0 mod 6, 0 mod 3);
  R  sum of R_i = 1 + m_i with integers m_i >= 0 (one picture change per m_i), sum of m_i = n - 3;
  P  sum of P_R + m_i roots of the current of plane i = 0. Without fields of odd theta sectors this holds for
     some choice P or N P for each field, and with the same choice the odd parts of P_L add up to 0; with them
     only the N-even part of P_R is conserved;
  NA the monomial occurs in an invariant of the hidden SU(2).
"""

import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache

import numpy as np
from scipy.optimize import linprog

KIND = {
    "Q": (0, 1, 1, 1),
    "u": (1, 0, 0, -4),
    "d": (1, 0, 0, 2),
    "L": (0, 0, 1, -3),
    "e": (0, 0, 0, 6),
}
KIND |= {"dc": (0, 1, 0, -2), "H": (0, 0, 1, 3), "ec": (0, 0, 0, -6)}
KIND |= {"S": (0, 2, 0, 2), "Sc": (2, 0, 0, -2), "T": (0, 0, 2, 0)}
MASK = np.random.default_rng(11).integers(-(2**61), 2**61, 15)


class Fields:
    def __init__(self, path):
        d = json.load(open(path, encoding="utf8"))
        self.d, f = d, d["fields"]
        self.x = np.array([a["x"] for a in f], np.int64)
        self.g = np.array([a["g"] for a in f])
        self.R = np.array([a["R"] for a in f])
        self.pr = np.array([a["36 P_R"] for a in f])
        self.odd = np.array([a["odd"] for a in f])
        self.lab = np.array([a["lab"] for a in f])
        self.y = np.array([a["6Y"] for a in f])
        self.roots = np.array(d["roots x"], np.int64)
        self.simple = np.array(d["simple x"], np.int64)
        self.nh = len(self.simple) - 3
        self.t = self.x.sum(0)
        self.n = len(f)
        self.osc = [a["osc"] for a in f]
        assert (self.R.sum(1) == 6).all() and self.R.min() >= 0
        assert d["family sign"] == 1
        swap = np.eye(6, dtype=int)
        for i, s in enumerate(d["right swap planes"]):
            if s:
                swap[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = [[0, 1], [1, 0]]
        self.sig = swap
        self.cur = [np.array(s) for s in d["currents 36 x roots"]]
        for s in self.cur:
            assert sorted((s @ swap).tolist()) == sorted(s.tolist())
        self.partners()
        self.types()

    def partners(self):
        """up[a][i] = j: component i raised by the simple root a is component j."""
        key = {}
        for i in range(self.n):
            tag = tuple(self.g[i]), tuple(self.R[i]), tuple(self.x[i])
            key.setdefault(tag, []).append(i)
        self.key = key
        self.up = []
        for s in self.simple:
            u = {}
            for i in range(self.n):
                src = key[tuple(self.g[i]), tuple(self.R[i]), tuple(self.x[i])]
                j = key.get((tuple(self.g[i]), tuple(self.R[i]), tuple(self.x[i] + s)), [])
                j = self.sort(j)
                src = self.sort(src)
                if i in src[: len(j)]:
                    u[i] = j[src.index(i)]
            self.up.append(u)

    def sort(self, idx):
        return sorted(idx, key=lambda i: (tuple(self.pr[i] + self.pr[i] @ self.sig), i))

    def types(self):
        self.of = {}
        for k, v in KIND.items():
            self.of[k] = [
                i
                for i in range(self.n)
                if tuple(self.lab[i, :3]) == v[:3]
                and self.y[i] == v[3]
                and not any(i in u for u in self.up[:3])
            ]
        # Standard Model singlets: neutral and not the middle of a weak triplet
        down = [set(u.values()) for u in self.up]
        sm = [
            i
            for i in range(self.n)
            if not self.lab[i, :3].any()
            and not self.y[i]
            and not any(i in self.up[a] or i in down[a] for a in range(3))
        ]
        self.of["1"] = [i for i in sm if self.x[i].any()]
        self.of["0"] = [i for i in sm if not self.x[i].any()]

    # ------------------------------------------------------------ rules
    @lru_cache(None)  # noqa: B019 (one object for each run)
    def reach(self, m, proj):
        """Sums of m_i currents of each plane (times 2 and N-even part if proj)."""
        if not any(m):
            return frozenset({(0,) * 6})
        i = next(k for k in range(3) if m[k])
        low = self.reach(tuple(a - (k == i) for k, a in enumerate(m)), proj)
        s = self.cur[i] + self.cur[i] @ self.sig if proj else self.cur[i]
        s = {tuple(v) for v in s.tolist()}
        return frozenset(tuple(a + b for a, b in zip(x, y, strict=True)) for x in low for y in s)

    def right(self, idx):
        """Rules S, R and P for a monomial whose charges add up to zero; '' if it passes."""
        idx = list(idx)
        g = self.g[idx].sum(0)
        if g[0] % 6 or g[1] % 3:
            return "S"
        m = self.R[idx].sum(0) - 6
        assert not (m % 6).any()
        if m.min() < 0:
            return "R"
        m = tuple((m // 6).tolist())
        assert sum(m) == len(idx) - 3
        pr = self.pr[idx]
        if (self.g[idx, 0] % 2).any():
            tot = -(pr + pr @ self.sig).sum(0)
            return "" if tuple(tot.tolist()) in self.reach(m, True) else "P"
        v = np.hstack([pr, self.odd[idx]])
        w = np.hstack([pr @ self.sig, -self.odd[idx]])
        ok = self.reach(m, False)
        sums = {tuple(v[0].tolist())}
        for a, b in zip(v[1:], w[1:], strict=True):
            sums = {
                tuple(p + q for p, q in zip(s, z, strict=True))
                for s in sums
                for z in {tuple(a.tolist()), tuple(b.tolist())}
            }
        good = any(not any(s[6:]) and tuple(-p for p in s[:6]) in ok for s in sums)
        return "" if good else "P"

    def names(self, idx):
        return [f"{i}{self.x[i].tolist()}" for i in idx]


# ---------------------------------------------------------------- monomials


def multisets(h, k):
    """(sums, index rows) of the multisets of size k."""
    n = len(h)
    idx, s = np.arange(n)[:, None], h.copy()
    for _ in range(k - 1):
        reps = n - idx[:, -1]
        base = np.repeat(np.arange(len(idx)), reps)
        off = np.arange(len(base)) - np.repeat(np.cumsum(reps) - reps, reps)
        new = np.repeat(idx[:, -1], reps) + off
        idx, s = np.column_stack([idx[base], new]).astype(np.int16), s[base] + h[new]
    return s, idx.astype(np.int16)


class Monomials:
    """All multisets of k vevs from `on` that complete a pair of fields to an allowed term."""

    def __init__(self, f, on, kmax):
        self.f, self.on = f, np.array(sorted(on))
        with np.errstate(over="ignore"):
            self.h = f.x @ MASK
        self.lev = {}
        for k in range(1, (kmax + 1) // 2 + 1):
            s, i = multisets(self.h[self.on], k)
            o = np.argsort(s, kind="stable")
            self.lev[k] = s[o], i[o]

    def neutral(self, fields, k):
        with np.errstate(over="ignore"):
            t = -self.h[list(fields)].sum()
        if k == 0:
            return np.zeros((int(t == 0), 0), int)
        a, b = k // 2, k - k // 2
        sb, ib = self.lev[b]
        if a == 0:
            return self.on[ib[np.searchsorted(sb, t) : np.searchsorted(sb, t, "right")]]
        sa, ia = self.lev[a]
        lo = np.searchsorted(sb, t - sa)
        c = np.searchsorted(sb, t - sa, "right") - lo
        if not c.any():
            return np.zeros((0, k), int)
        w = np.repeat(np.arange(len(sa)), c)
        off = np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)
        out = np.sort(np.column_stack([ia[w], ib[lo[w] + off]]), 1)
        return self.on[np.unique(out, axis=0)]

    def allowed(self, fields, k):
        rows = self.neutral(fields, k)
        if not len(rows):
            return []
        p, f = list(fields), self.f
        g = f.g[p].sum(0) + f.g[rows].sum(1)
        m = f.R[p].sum(0) + f.R[rows].sum(1) - 6
        ok = (g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & (m.min(1) >= 0)
        return [tuple(map(int, r)) for r in rows[ok] if f.right((*p, *map(int, r))) == ""]


# ---------------------------------------------------------------- D-terms


def lp(f, idx, cost, c=1.0, **kw):
    a = f.x[idx].T / 2592
    b = -c * f.t / 2592
    return linprog(cost, A_eq=a, b_eq=b, bounds=kw.get("bounds", (0, None)), method="highs-ds")


def exact(f, idx, approx):
    """Exact rational solution of sum v_i x_i = -t on the support of approx, or None."""
    sup = [i for i, v in zip(idx, approx, strict=True) if v > 1e-9]
    rows = [[Fr(int(v)) for v in f.x[i]] for i in sup]
    m = [[r[k] for r in rows] + [Fr(-int(f.t[k]))] for k in range(len(f.t))]
    piv, r = [], 0
    for c in range(len(sup)):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        m[r] = [v / m[r][c] for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                z = m[i][c]
                m[i] = [u - z * v for u, v in zip(m[i], m[r], strict=True)]
        piv.append(c)
        r += 1
    if any(row[-1] for row in m[r:]):
        return None
    free = [c for c in range(len(sup)) if c not in piv]
    val = {c: Fr(float(approx[idx.index(sup[c])])).limit_denominator(997) for c in free}
    for i, c in enumerate(piv):
        val[c] = m[i][-1] - sum(m[i][k] * val[k] for k in free)
    if any(v <= 0 for v in val.values()):
        return None
    sol = {sup[c]: v for c, v in val.items()}
    assert dflat(f, sol)
    return sol


def dflat(f, sol):
    return all(
        sum(v * int(f.x[i, k]) for i, v in sol.items()) == -int(f.t[k]) for k in range(len(f.t))
    )


def farkas(f, idx):
    """Integers y with y.x_i >= 0 on idx and y.t > 0, or None (then a solution exists)."""
    t = f.t / 2592
    r = linprog(
        -t, A_ub=-f.x[idx] / 2592, b_ub=np.zeros(len(idx)), bounds=(-1, 1), method="highs-ds"
    )
    for den in range(1, 5041):
        y = np.round(r.x * den).astype(int)
        if (f.x[idx] @ y >= 0).all() and f.t @ y > 0:
            return y.tolist()
    return None


def unbroken(f, idx):
    """(rank, roots) left by generic vevs of the components idx, by charges."""
    q = f.x[list(idx)]
    r = np.linalg.matrix_rank(q.astype(float)) if len(q) else 0
    g = np.array(f.d["I gram x 36"], float)
    ip = f.roots @ np.linalg.inv(g) @ q.T
    keep = int((np.abs(ip).max(1) < 1e-6).sum()) if len(q) else len(f.roots)
    return len(f.t) - int(r), keep


def summary(f):
    print("components", f.n, {k: len(v) for k, v in f.of.items()})
    c = Counter((tuple(f.g[i]), bool(f.lab[i, 3:].any())) for i in f.of["1"])
    print(
        "singlets by (sector, hidden doublet)",
        sorted((tuple(map(int, a[0])), a[1], b) for a, b in c.items()),
    )


def top(f):
    out = []
    for q, u, h in itertools.product(f.of["Q"], f.of["u"], f.of["H"]):
        # highest-weight labels: raise charges by colour and weak neutrality
        q2, u2, h2 = (project(f, i) for i in (q, u, h))
        if not (q2 + u2 + h2).any():
            out.append((q, u, h, f.right((q, u, h))))
    return out


def project(f, i):
    """Charge without its colour and weak part, times 6 (exact integers)."""
    s, lab = f.simple, f.lab[i]
    # q = c1 a + c2 b + c3 w + rest; Dynkin labels l = (2c1 - c2, 2c2 - c1, 2c3)
    return (
        6 * f.x[i]
        - 2 * (2 * lab[0] + lab[1]) * s[0]
        - 2 * (lab[0] + 2 * lab[1]) * s[1]
        - 3 * lab[2] * s[2]
    )
