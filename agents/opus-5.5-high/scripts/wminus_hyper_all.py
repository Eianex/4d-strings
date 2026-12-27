# ruff: noqa: E501, E741
r"""All hypercharges of the open models of wminus_hyper (task w-minus): families of solutions, least k_Y = 2 Y.Y, charges of the rest, cubic top, breaking of the extra charged gauge bosons with D = 0.
Run: python FILE MODELS.json OUT.json"""

import json
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np
import sympy as sp
import wminus_break as Bk
import wminus_charges as C
import wminus_flags as W
import wminus_hyper as H
import wminus_types as T

H.CAP = 10**9


class All(H.Search):
    """Every solution space (deduplicated by its reduced equations), up to `stop` steps."""

    def __init__(self, f, dim, stop=6000):
        super().__init__(f, dim)
        self.found, self.seen, self.stop = [], set(), stop

    def key(self, eqs):
        """Row-reduced equations modulo the prime."""
        M = [list(e) for e in eqs]
        out, r = [], 0
        for j in range(self.dim):
            p = next((i for i in range(r, len(M)) if M[i][j] % H.PR), None)
            if p is None:
                continue
            M[r], M[p] = M[p], M[r]
            iv = H.inv(M[r][j])
            M[r] = [x * iv % H.PR for x in M[r]]
            for i in range(len(M)):
                if i != r and M[i][j] % H.PR:
                    M[i] = [(x - M[i][j] * y) % H.PR for x, y in zip(M[i], M[r], strict=True)]
            r += 1
        out = tuple(tuple(x) for x in M[:r])
        return out

    def run(self, tot=None, eqs=()):
        if tot is None:
            tot = self.reduce(self.start)
        k = self.key(eqs)
        if k in self.seen:
            return None
        self.seen.add(k)
        self.nodes += 1
        if self.nodes > self.stop:
            return "cap"
        if not self.ok(tot):
            return None
        free = [(kk, c, n) for (kk, c), n in tot.items() if any(c[:-1])]
        if not free:
            self.found.append(k)
            return None
        order = {"32": 0, "3b": 1, "2": 2, "1": 3}
        kd = min((x for x, _, _ in free), key=order.get)
        two = kd in ("2", "1")
        c0, n0 = max([(c, n) for x, c, n in free if x == kd], key=lambda x: (abs(x[1]), x[0]))
        opts = {(*c0[:-1], (c0[-1] - v) % H.PR) for v in [*H.WANT[kd], *([-v for v in H.WANT[kd]] + [0] if two else [])]}
        for x, c in tot:
            if x == kd and c != c0:
                for s in (1, -1) if two else (1,):
                    eq = tuple((x1 - s * y) % H.PR for x1, y in zip(c0, c, strict=True))
                    if (two or tot[x, c] * n0 < 0) and any(eq[:-1]):
                        opts.add(eq)
        for eq in sorted(opts):
            if self.run(self.sub(tot, eq), (*eqs, eq)) == "cap":
                return "cap"
        return None


def rational(x):
    """Fraction with small numerator and denominator equal to x modulo the prime."""
    x %= H.PR
    a, b, u, v = H.PR, x, 0, 1
    while b * b * 2 > H.PR:
        q = a // b
        a, b, u, v = b, a - q * b, v, u - q * v
    f = F(b, v)
    assert (f.numerator - x * f.denominator) % H.PR == 0
    return f


def least(basis, key):
    """The solution of least k_Y: 6Y-coordinates c with  sum c_i basis_i = Y, equations key; exact."""
    E = sp.Matrix([[sp.Rational(rational(x).numerator, rational(x).denominator) for x in row] for row in key])
    Gm = sp.Matrix((basis @ basis.T).tolist())
    n = len(basis)
    A, b = E[:, :n], -E[:, n]
    K = sp.Matrix(sp.BlockMatrix([[Gm, A.T], [A, sp.zeros(A.rows, A.rows)]]))
    s = K.LUsolve(sp.Matrix([sp.zeros(n, 1), b]))
    c = s[:n, :]
    y = (sp.Matrix(basis.T.tolist()) * c)
    return [F(int(v.p), int(v.q)) for v in y], F(int((2 * (y.T * y)[0]).p), int((2 * (y.T * y)[0]).q))


def fields(e):
    w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]
    p, m, tw, f = C.raw(w)
    return w, p, np.where(tw > 0, m, 1), tw, f


def tops(p, tw, f, y):
    """Cubic Q u Hu: (origin, how many choices of highest-weight products).  Weights add to zero; untwisted three, or twisted three with points adding to zero, no oscillators."""
    sm = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])
    q = np.rint(np.c_[p @ sm.T, 6 * p @ y] * 1000).astype(int)
    out = Counter()
    keys = {(tuple(np.rint(6 * x).astype(int)), int(t), *g): 1 for x, t, g in zip(p, tw, f.tolist(), strict=True)}
    Q, U = [np.flatnonzero((q == [1000 * z for z in h]).all(1) & (tw < 2)) for h in ((1, 0, 1, 1), (-1, 0, 0, -4))]         # colour weight -(first weight of Q), weak weight up
    for i in Q:
        for j in U:
            if (tw[i] > 0) == (tw[j] > 0):
                g = (-f[i] - f[j]) % 3
                if (tuple(np.rint(-6 * (p[i] + p[j])).astype(int)), int(tw[i]), *g.tolist()) in keys:
                    out["U" if tw[i] == 0 else ("T", *f[i].tolist(), *f[j].tolist())] += 1
    return out


def reach(e, y):
    """D = 0 with fields neutral under Y too, and are all extra charged gauge bosons broken?"""
    w, p, n, tw, f = fields(e)
    from origin3_quarks import fam

    P = np.rint(3 * p @ Bk.S16.T).astype(int)
    sm = np.array([*[np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)], y])
    r = fam.e8_roots()
    r = r[(np.rint(r @ w.T).astype(int) % 3 == 0).all(1)]
    own = np.array([np.linalg.matrix_rank(np.r_[sm[:3], x[None]]) == 3 for x in r])
    ex = (np.abs(r @ sm.T).max(1) > 1e-9) & ~own
    t = (np.where(tw > 0, 3 * n, 3)[:, None] * P).sum(0)
    N = P[np.abs(p @ sm.T).max(1) < 1e-9]
    if not len(N):
        return "no neutral field"
    U, on, cert = Bk.solve(N, t)
    if cert is not None:
        return "no D = 0"
    if not on:
        return "all extra bosons stay" if ex.any() else "fine"
    pair = np.rint(np.rint(r[ex] @ Bk.S16.T) @ np.linalg.inv(Bk.S16 @ Bk.S16.T) @ U[on].T).astype(int)
    left = int((~pair.any(1)).sum())
    return "fine" if not left else f"{left} extra bosons stay"


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    tab, keep = Counter(), []
    for i, e in enumerate(json.load(open(sys.argv[1]))):
        e["m2"] = sec[tuple(e["second"])]
        basis, f, _ = H.forms(e, o)
        s = All(f, len(basis))
        cap = s.run() == "cap"
        w, p, n, tw, fx = fields(e)
        res = Counter()
        for k in s.found:
            yq, ky = least(basis, k)
            y = np.array([float(v) for v in yq])
            fr = sorted({F(round(float(v) * 6 * 60), 60) for v in 6 * p @ y / 6})
            em = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0]).astype(int)
            # electric charge + triality/3 must be whole
            z = p @ y + p[:, :8] @ C.B0 / 2 + (em[:, 0] - em[:, 1]) / 3
            whole = bool(np.abs(z - np.rint(z)).max() < 1e-9)
            tp = tops(p, tw, fx, y)
            rc = reach(e, y)
            res[ky, len(basis) - len(k), "whole charges" if whole else "fractional", "top" if tp else "no top", rc] += 1
            keep.append({"model": i, "v,a,b": e["v,a,b"], "r": e["r"], "second": e["second"], "Y": [str(v) for v in yq], "k_Y": str(ky), "free": len(basis) - len(k), "whole": whole, "top": {str(a): b for a, b in tp.items()}, "D": rc, "Q": e["Q"]})
            del fr
        print(i, " ".join(T.group(w)), "| steps", s.nodes, "(stopped)" if cap else "(complete)", "| solutions", len(s.found), flush=True)
        for k, c in sorted(res.items(), key=str)[:14]:
            print("     k_Y", k[0], "free", *k[1:], "x", c)
        tab["complete" if not cap else "stopped"] += 1
    print(dict(tab), len(keep))
    json.dump(keep, open(sys.argv[2], "w"))
