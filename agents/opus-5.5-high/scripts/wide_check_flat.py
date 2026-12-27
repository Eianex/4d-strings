# ruff: noqa: E501
r"""wide-check, D = 0 of one published point per content, with every generator and my own spectrum (wide_check.py).

Each vev is a weight vector q_i of a Standard Model singlet. Then:
 Cartan part: sum |v_i|^2 q_i = - Tr q (all left-handed fields), exact fractions.
 Root part: D^alpha needs two vevs with q_i - q_j = alpha inside ONE multiplet (same sector, r, right momentum, odd part up to sign).
 Group left: E_alpha v_i sits at weight q_i + alpha, different for every alpha, so no cancellation between generators is possible: what is left is
 the Cartan part orthogonal to all q_i and the roots with alpha.q_i = 0 and neither q_i + alpha nor q_i - alpha in the multiplet of v_i.
Run: python FILE POINTS.json ORDERS (key:order:torsion ...) [OUT.json]. POINTS: {key: {"vevs": [{"charge" over 432, "|v|^2", optional "sector" [theta, phi]}]}}
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import wide_check as wc
from scipy.optimize import linprog

D = wc.D


def tag(s):
    o = s["odd"]
    if o is not None:
        r = tuple(o[22:28])
        o = max(r, tuple(-x for x in r))
    return s["g"], s["r"], s["pr"], o


class Point:
    def __init__(self, c, vevs):
        self.c, self.vevs = c, vevs
        self.q = [tuple(2 * x for x in v["charge"]) for v in vevs]
        self.x = [Fr(str(v["|v|^2"])) for v in vevs]
        self.by = {}
        for s in c.st:
            self.by.setdefault(tag(s), set()).add(s["q"])
        self.cand = [self.fields(q, v.get("sector")) for q, v in zip(self.q, vevs, strict=True)]

    def fields(self, q, sector):
        """My fields with this charge, as (tag, copy); a zero weight of an octet or a weak triplet is not counted."""
        c, out = self.c, Counter()
        lab = c.labels(np.array(q)).tolist()
        assert lab == [0, 0, 0, 0], lab
        for s in c.st:
            if s["q"] != q:
                continue
            t = tag(s)
            if sector and (s["g"] != (sector[0] % 2, sector[0] % 3, sector[1])):
                continue
            if not any(tuple((np.array(q) + r).tolist()) in self.by[t] for r in (c.a, c.b, c.w)):
                out[t] += 1
        return [(t, k) for t, n in out.items() for k in range(n)]

    def study(self):
        c = self.c
        res = {"vevs": len(self.q), "every vev is a singlet of my spectrum": all(self.cand)}
        t = c.q.astype(object).sum(0)
        s = sum((x * np.array(q, dtype=object) for x, q in zip(self.x, self.q, strict=True)), np.zeros(22, dtype=object))
        res["Cartan: sum |v|^2 q + Tr q = 0, exact"] = not any(s + t)
        g = c.g.astype(object)
        res["sum |v|^2 (q.Tr q) / |Tr q|^2"] = str(Fr(s @ g @ t) / Fr(int(t @ g @ t)))
        res["all |v|^2 > 0"] = min(self.x) > 0
        a = np.array(self.q, float).T
        sc = np.abs(a).max()
        res["same fields, opposite sign of the term: solvable"] = linprog(np.zeros(len(self.q)), A_eq=a / sc, b_eq=np.array(t, float) / sc, bounds=(0, None), method="highs").status == 0
        roots = {tuple(r.tolist()) for r in c.roots}
        res["pairs of vevs joined by a root"] = join = [(i, j) for i, j in itertools.combinations(range(len(self.q)), 2) if tuple(x - y for x, y in zip(self.q[i], self.q[j], strict=True)) in roots]
        need = [(i, j) for i, j in join if set(self.cand[i]) & set(self.cand[j])]
        res["fields for these vevs (sector, copy)"] = {i: [(t[0], k) for t, k in self.cand[i]] for i in sorted({i for z in need for i in z})}
        res["of these, possibly in one multiplet"] = need
        pick = self.choose(need)
        res["a choice of fields with every root part of D zero exists"] = pick is not None
        if pick is None:
            pick = [z[0] for z in self.cand]
        rk = int(np.linalg.matrix_rank(np.array(self.q, float) / D))
        left = []
        for r in c.roots:
            ok = True
            for q, (tg, _) in zip(self.q, pick, strict=True):
                v = np.array(q)
                if int(c.ip(v, r)) or tuple((v + r).tolist()) in self.by[tg] or tuple((v - r).tolist()) in self.by[tg]:
                    ok = False
                    break
            if ok:
                left.append(r)
        res["Cartan left"], res["roots left"] = c.rank - rk, len(left)
        res["left is exactly SU(3) x SU(2) x U(1)_Y"] = c.rank - rk == 4 and len(left) == 8 and all(c.is_sm(r) for r in left)
        res["roots broken: hidden, with SM charge"] = [sum(1 for r in c.roots if not c.is_sm(r) and not c.labels(r).any()), sum(1 for r in c.roots if not c.is_sm(r) and c.labels(r).any())]
        return res

    def complete(self, tries=60):
        """Not a vacuum search: tests the published statement `D = 0 with every generator and only the Standard Model left` where no point was published.
        One component per multiplet at random (root parts of D vanish one by one), all fields that a linear program can switch on; the |v|^2 are then made exact."""
        c = self.c
        t = c.q.astype(object).sum(0)
        rng, fields = np.random.default_rng(0), {}
        for s in c.st:
            z = tag(s)
            if not c.labels(np.array(s["q"])).any() and any(s["q"]) and not any(tuple((np.array(s["q"]) + r).tolist()) in self.by[z] for r in (c.a, c.b, c.w)):
                fields.setdefault(z, set()).add(s["q"])
        mult = [sorted(m) for z in fields.values() for m in self.connected(z)]
        base = np.array(wc.le.hnf(c.q.tolist()), dtype=object)
        g = c.g.astype(object)
        for _ in range(tries):
            q = [m[rng.integers(len(m))] for m in mult]
            a = np.array(q, dtype=object) @ g @ base.T
            b = -(t @ g @ base.T)
            sc = float(np.abs(a.astype(float)).max())
            n = len(q)  # max sum of z_i with x_i >= z_i, z_i <= 1: the largest support; homogeneous in the scale s of Tr q
            r = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[a.T.astype(float) / sc, -b.astype(float) / sc, np.zeros((len(b), n))], b_eq=np.zeros(len(b)),
                        A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n, method="highs")
            if r.status:
                continue
            on = [i for i in range(n) if r.x[i] > 1e-7]
            if len(on) == 0 or c.rank - int(np.linalg.matrix_rank(np.array([q[i] for i in on], float) / D)) != 4:
                continue
            x = exact(a[on], b, r.x[on] / r.x[n])
            if x is None:
                continue
            p = Point(c, [{"charge": [v // 2 for v in q[i]], "|v|^2": str(z)} for i, z in zip(on, x, strict=True)])
            s = p.study()
            if s["left is exactly SU(3) x SU(2) x U(1)_Y"] and s["a choice of fields with every root part of D zero exists"]:
                return p.vevs, s
        return None

    def connected(self, qs):
        """Split the charges of one tag into gauge multiplets (joined by roots)."""
        qs, out, roots = set(qs), [], [np.array(r) for r in self.c.roots]
        while qs:
            m = [qs.pop()]
            for q in m:
                for r in roots:
                    z = tuple((np.array(q) + r).tolist())
                    if z in qs:
                        qs.remove(z)
                        m.append(z)
            out.append(m)
        return out

    def choose(self, need):
        """One field per vev so that no pair of `need` sits in one multiplet; exhaustive on the vevs involved."""
        idx = sorted({i for p in need for i in p})
        for z in itertools.product(*[self.cand[i] for i in idx]):
            d = dict(zip(idx, z, strict=True))
            if all(d[i] != d[j] for i, j in need):
                return [d.get(i, self.cand[i][0]) for i in range(len(self.q))]
        return None


def exact(a, b, x):
    """Positive fractions with sum x_i a_i = b, near x: round the free ones, solve the rest exactly."""
    n = len(x)
    piv, rows, m = [], [], [[Fr(int(a[j][i])) for j in np.argsort(-x)] + [Fr(int(b[i]))] for i in range(len(b))]
    order = np.argsort(-x)
    r = 0
    for c in range(n):
        k = next((i for i in range(r, len(m)) if m[i][c]), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        m[r] = [v / m[r][c] for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                m[i] = [u - m[i][c] * v for u, v in zip(m[i], m[r], strict=True)]
        piv.append(c)
        r += 1
    if any(z[-1] for z in m[r:]):
        return None
    del rows
    y = [Fr(0)] * n
    for c in range(n):
        if c not in piv:
            y[c] = Fr(float(x[order[c]])).limit_denominator(1000) or Fr(1, 10**6)
    for i, c in enumerate(piv):
        y[c] = m[i][-1] - sum(m[i][k] * y[k] for k in range(n) if k not in piv)
    if min(y) <= 0:
        return None
    out = [Fr(0)] * n
    for c in range(n):
        out[order[c]] = y[c]
    return out


def main(points, *args):
    pts = json.loads(Path(points).read_text(encoding="utf8"))
    out = {}
    for a in args:
        if a.endswith(".json"):
            continue
        key, o, t = a.split(":")
        c = wc.Content(key, int(o), int(t))
        p = Point(c, pts[key]["vevs"])
        out[key] = {"source": pts[key]["source"], **p.study()}
        if not (out[key]["left is exactly SU(3) x SU(2) x U(1)_Y"] and out[key]["a choice of fields with every root part of D zero exists"]):
            z = p.complete()
            out[key]["own point (published claim without a published point)"] = z and {**z[1], "point": z[0]}
        print(key, json.dumps(out[key], default=str, indent=1), round(wc.memory()), "MB", flush=True)
    if args[-1].endswith(".json"):
        Path(args[-1]).write_text(json.dumps(out, indent=1, default=str) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
