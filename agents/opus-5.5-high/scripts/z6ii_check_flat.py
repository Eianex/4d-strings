# ruff: noqa: E501
r"""D-flat points with the Fayet-Iliopoulos term, and masses of the extra pairs (task z6ii-check).

Condition: sum |phi_i|^2 q_i = -c T, c > 0, T = trace of the charges of all left-handed fields
(m^2 = +g^2 M_s^2/(48 pi^2) q Tr q). Only Standard Model singlets get a vev, and no two charges in a set differ
by a root, so every off-diagonal D-term vanishes. The points are exact rationals.
In content 3 the hidden SU(4) has only 4 + 4bar + 6 massless: every vev leaves at least an SU(2) of it.
Unbroken algebra: Cartan directions orthogonal to the vevs, and `broken_roots`, a proof by elimination
that no combination of root generators kills the vevs.

Mass of a pair A B at order k: A B phi^k allowed by the 14 charges, x parity, and right momentum: with
n = k + 2 fields the n - 3 picture changes add n - 3 vectors (alpha, +-e_i), alpha a root of the right E6
of eta-grade opposite to that of e_i (or 0 when the grade is 0). For n = 3 none is added.
With r the numbers of the left-handed fermions, sum r + (n/2 - 1)(1, 1, 1) + sum(+-e_i) = 0. Necessary conditions:
from n = 7 on only the grade, the parity and the size of the sum are tested. Coefficients are
random numbers, hidden non-abelian invariance is used only through its weights.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [CONTENT] [SEEDS] [KMAX]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
import z6ii_check_engine as ze
import z6ii_check_top as top
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / "data/z6ii_check_flat.json"


def singlets(m, st):
    """{charge: [states]} of Standard Model singlets, weight-0 parts of larger multiplets removed."""
    hid = {q for q in m.vec if any(q) and not np.any(m.weights([q]))}
    smr = [q for q in m.vec if any(q) and np.any(m.weights([q]))]
    have = Counter((tuple(s["q"].tolist())) for s in st)
    out = defaultdict(list)
    for s in st:
        if not any(s["w"]):
            out[tuple(s["q"].tolist())].append(s)
    for q in list(out):
        lost = max((have[tuple(np.add(q, r).tolist())] for r in smr), default=0)
        out[q] = out[q][:len(out[q]) - lost]
        if not out[q] or not any(q):
            del out[q]
    return out, hid


def label(s):
    """Fields with different labels lie in different multiplets of the gauge group."""
    return (s["a"], s["b"], tuple(np.round(s["P"], 5).tolist()), tuple(s["r"].tolist()), s["copy"])


def broken_roots(m, vevs, hid):
    """Number of hidden roots proved broken, by peeling: E_a v contains the weight q + a of the multiplet
    of v for sure when a.q < 0; the root is broken if no other remaining root reaches that weight."""
    sure, maybe = defaultdict(set), defaultdict(set)
    for s in vevs:
        for a in hid:
            z = label(s), tuple(np.add(s["q"], a).tolist())
            maybe[z].add(a)
            if np.array(a, float) @ m.gfi @ s["q"] < -ze.EPS:
                sure[z].add(a)
    left, go = set(hid), True
    while go:
        go = False
        for z, s in sure.items():
            r = maybe[z] & left
            if len(r) == 1 and r <= s:
                left -= r
                go = True
    return len(hid) - len(left)


def point(charges, t, seed=0):
    """Exact point with every possible field on: average of exact vertices. {index: |phi|^2} or None."""
    a = np.array(charges, dtype=np.int64)
    f, g, on, parts = a.T / 36, -t / 36, Counter(), 0
    rng = np.random.default_rng(seed)
    for i in range(len(a)):
        if i in on:
            continue
        c = np.zeros(len(a))
        c[i] = -1
        r = linprog(c, A_eq=f, b_eq=g, bounds=(0, 1e3), method="highs-ds")
        if r.status:
            return None
        if r.x[i] < 1e-7:
            continue
        low = Fr(min(1., r.x[i] / 2)).limit_denominator(64)
        if not low:
            continue
        t2 = [Fr(int(-u)) - low * int(v) for u, v in zip(t, a[i], strict=True)]
        r = linprog(rng.random(len(a)) + .1, A_eq=f, b_eq=np.array(t2, float) / 36, method="highs-ds")
        if r.status:
            continue
        sup = [int(j) for j in np.flatnonzero(r.x > 1e-9)]
        try:
            sol, par = sp.Matrix(a[sup].T.tolist()).gauss_jordan_solve(
                sp.Matrix([sp.Rational(u.numerator, u.denominator) for u in t2]))
        except ValueError:
            continue
        if len(par) or any(v <= 0 for v in sol):
            continue
        parts += 1
        on[i] += low
        for j, v in zip(sup, sol, strict=True):
            on[j] += Fr(int(v.p), int(v.q))
    if not parts:
        return None
    x = {j: v / parts for j, v in on.items()}
    for k in range(14):
        assert sum(v * int(a[j][k]) for j, v in x.items()) == -int(t[k])
    return x


class Orders:
    """Lowest order k <= kmax of A B phi^k for a set of vevs, meeting in the middle."""

    def __init__(self, m, vevs, kmax, exact=3):
        self.m, self.kmax = m, kmax
        r = ze.coset(np.zeros(6), 2.)
        r = np.vstack([r[np.abs(ze.norms(r, ze.E6) - 2) < ze.EPS], np.zeros((1, 6))])
        grade = r @ ze.E6 @ m.v
        steps = np.unique([np.r_[np.round(p), [s * (i == j) for j in range(3)]].astype(int)
                           for i in range(3) for s in (1, -1)
                           for p, g in zip(r, grade, strict=True)
                           if ze.is_int(g + s * ze.PHI[i + 1])], axis=0)
        self.sums = [{(0,) * 9}]                     # sums of the picture-changing vectors
        for _ in range(exact):
            z = (np.array(list(self.sums[-1]))[:, None] + steps[None]).reshape(-1, 9)
            self.sums.append(set(map(tuple, np.unique(z, axis=0).tolist())))
        v = np.unique([self.row(s) for s in vevs], axis=0)
        self.level = [np.zeros((1, v.shape[1]), dtype=np.int64)]
        for _ in range((kmax + 1) // 2):
            z = (self.level[-1][:, None] + v[None]).reshape(-1, v.shape[1])
            z[:, 14] %= 2
            self.level.append(np.unique(z, axis=0))
        self.mix = np.random.default_rng(0).integers(1, 2**40, 14)
        self.hash = []
        for i, x in enumerate(self.level):
            h = x[:, :14] @ self.mix
            o = np.argsort(h)
            self.level[i], h = x[o], h[o]
            self.hash.append(h)

    @staticmethod
    def row(s):
        """(charges, a, 12 P, 6 r) in integers."""
        return np.r_[s["q"], s["a"], ze.ints(12 * s["P"]), s["r"]].astype(np.int64)

    def right(self, k, z):
        """z = (a, 12 P, 6 r) summed over all n = k + 2 fields."""
        n = k - 1
        if n < 0 or z[0] % 2 or (z[1:7] % 12).any() or ((z[7:] + 3 * k) % 6).any():
            return False
        p, r = -(z[1:7] // 12), -((z[7:] + 3 * k) // 6)
        if n < len(self.sums):
            return tuple(np.r_[p, r].tolist()) in self.sums[n]
        g = p @ ze.E6 @ self.m.v + r @ ze.PHI[1:]
        t = np.abs(r).sum()
        return bool(t <= n and (n - t) % 2 == 0 and ze.is_int(g) and p @ ze.E6 @ p <= 2 * n * n)

    def order(self, x, y):
        z = self.row(x) + self.row(y)
        if not z[:14].any() and self.right(0, z[14:]):
            return 0
        for k in range(1, self.kmax + 1):
            i = k // 2
            a, b = self.level[i], self.level[k - i]
            want = -(a[:, :14] + z[:14]) @ self.mix
            lo = np.searchsorted(self.hash[k - i], want, "left")
            hi = np.searchsorted(self.hash[k - i], want, "right")
            for j in np.flatnonzero(hi > lo):
                for t in range(lo[j], hi[j]):
                    w = z + a[j] + b[t]
                    if not w[:14].any() and self.right(k, w[14:]):
                        return k
        return 99

    def matrix(self, rows, cols):
        done, z = {}, np.full((len(rows), len(cols)), 99)
        for i, x in enumerate(rows):
            for j, y in enumerate(cols):
                w = self.row(x) + self.row(y)
                w[14] %= 2
                w = tuple(w.tolist())
                if w not in done:
                    done[w] = self.order(x, y)
                z[i, j] = done[w]
        return z


PAIRS = {"Q": ((0, 1, 1, 1), (0, -1, -1, -1)), "u": ((1, 0, 0, -4), (-1, 0, 0, 4)),
         "d": ((1, 0, 0, 2), (-1, 0, 0, -2)), "L": ((0, 0, 1, -3), (0, 0, -1, 3)),
         "e": ((0, 0, 0, 6), (0, 0, 0, -6)), "X": ((1, 0, 1, 5), (-1, 0, -1, -5)),
         "triplet": ((0, 0, 2, 0), (0, 0, -2, 0))}


def ranks(z, rng):
    """[(k, rank with all entries of order <= k)] where the rank grows."""
    c, out, last = rng.normal(size=z.shape), [], 0
    for k in sorted(set(z.ravel().tolist()) - {99}):
        r = int(np.linalg.matrix_rank(c * (z <= k), tol=1e-9))
        if r > last:
            out.append((k, r))
            last = r
    return out


def survey(m, st, seeds, kmax, best=(5, 2)):
    by = defaultdict(list)
    for s in st:
        by[s["w"]].append(s)
    sing, hid = singlets(m, st)
    pool = [s for q in sorted(sing) for s in sing[q]]
    t = np.sum([s["q"] for s in st], axis=0)
    print("singlet components", len(pool), "different charges", len(sing), "hidden roots", len(hid))
    res, lab = [], [label(s) for s in pool]
    clash = np.array([[lab[i] == lab[j] and tuple((x["q"] - y["q"]).tolist()) in hid
                       for i, x in enumerate(pool)] for j, y in enumerate(pool)])
    print("clashing pairs", int(clash.sum()) // 2)
    for seed in range(seeds):
        rng, use = np.random.default_rng(seed), []
        for i in rng.permutation(len(pool)):
            if not clash[i, use].any():
                use.append(int(i))
        x = point([pool[i]["q"] for i in use], t, seed)
        if x is None:
            res.append({"seed": seed, "flat": False})
            continue
        vevs = [pool[use[i]] for i in x]
        rank = np.linalg.matrix_rank(np.array([s["q"] for s in vevs]) / 36, tol=1e-6)
        nb = broken_roots(m, vevs, hid)
        left = int(14 - rank), len(hid) - nb
        if left != best:
            res.append({"seed": seed, "flat": True, "left": left})
            continue
        order = Orders(m, vevs, kmax)
        rec = {"seed": seed, "flat": True, "vevs": len(vevs), "Cartan left": int(14 - rank),
               "hidden roots left": len(hid) - nb, "kmax": kmax, "orders": {},
               "point": [{"q": s["q"].tolist(), "a": s["a"], "b": s["b"], "r": s["r"].tolist(),
                          "|phi|^2": str(v)} for s, v in zip(vevs, x.values(), strict=True)]}
        for n, (wa, wb) in PAIRS.items():
            z = order.matrix(by[wa], by[wb])
            rec["orders"][n] = {"shape": list(z.shape), "rank by order": ranks(z, rng)}
            rec.setdefault("matrices", {})[n] = z.tolist()
        res.append(rec)
        print({a: b for a, b in rec.items() if a not in ("point", "matrices")}, flush=True)
    return res


def main(i=3, seeds=6, kmax=3):
    m = top.load(int(i))
    st = top.states(m)
    res = survey(m, st, int(seeds), int(kmax))
    print("flat", sum(r["flat"] for r in res), "of", len(res), "| algebra left (Cartan, roots)",
          Counter(str(r.get("left", "best")) for r in res if r["flat"]))
    OUT.write_text(json.dumps({"content": int(i), "sets": res}), encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])
