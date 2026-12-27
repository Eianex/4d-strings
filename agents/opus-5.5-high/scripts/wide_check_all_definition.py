# ruff: noqa: E501
r"""wide-check-all, step 5: the published definitions (blocks, code, nu, h, s, frame) tested by hand-derived conditions. Integers and fractions only.
Imports no engine and no other file of the repository.

Gamma = union over c in F3^3 of (L + sum c_i r_i ; A2^3 + sum c_i w_i), w = (2 a1 + a2)/3 in each right plane. theta = nu e(h.p) x right angles (1/6, 1/6, -1/3),
phi = e(s.p) x right angles (1/3, -1/3, 0). W = theta^4, T = theta^3. P.P' = left minus right. Conditions (derivation in the report):
 L1 L even, det 27, L*/L has classes r1, r2, r3 with r_i.r_j = (2/3) delta_ij mod 1 (r_i^2 = 2/3 mod 2)          -> Gamma even and self-dual
 L2 nu is an isometry of L with nu^2 = 1, nu r1 = -r1, nu r2 = -r2, nu r3 = r3 mod L                          -> theta and phi act on Gamma
 S1 nu h = h, nu s = s;  S2 12 h in L, 3 s in L (W^3 = phi^3 = 1);  S3 6 h.p + P.TP/2 integral on Gamma (T^2 = 1)
 M1 24 h^2, (3/2) s^2, 12 h.s integral (level matching in the eight sectors W^i phi^j);  M2 9 h^2 + n/8 integral (sector T, n = reversed left directions)
 C  F in L, nu F = F, F.h and F.s integral (integral electric charge at every mass level); levels 2/a^2, 2/w^2, 2 Y^2
 G  dimension of the gauge group from the roots of L alone.
Run: python FILE WIDE.json WIDE2.json OUT.json
"""

import itertools
import json
import random
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

N = 432
RANK = {"2": 2, "6": 6}
ONE = {"2": (2, 1), "6": (4, 3, 5, 6, 4, 2)}  # class 1, times 3
FLIP = {"2": [1, 0], "6": [5, 1, 4, 3, 2, 0]}  # diagram automorphism
BONDS = {"2": [(0, 1)], "6": [(0, 2), (1, 3), (2, 3), (3, 4), (4, 5)]}


def cartan(k):
    n = RANK[k]
    c = [[2 * (i == j) for j in range(n)] for i in range(n)]
    for i, j in BONDS[k]:
        c[i][j] = c[j][i] = -1
    return c


def weyl(k, v):
    """Weyl orbit of v (times 3, simple-root coordinates): the reflection x -> x - (x.a_i) a_i, x.a_i integral."""
    c, seen, todo = cartan(k), {tuple(v)}, [tuple(v)]
    for x in todo:
        for i in range(len(x)):
            m = sum(c[i][j] * x[j] for j in range(len(x)))  # 3 (x.a_i)
            assert m % 3 == 0
            y = tuple(x[j] - m * (i == j) for j in range(len(x)))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


class Def:
    def __init__(self, case):
        self.k = case["blocks"]
        self.at, i = [], 0
        for x in self.k:
            self.at.append(range(i, i + RANK[x]))
            i += RANK[x]
        assert i == 22
        self.g = [[0] * 22 for _ in range(22)]
        for r, x in zip(self.at, self.k, strict=True):
            c = cartan(x)
            for a, i in enumerate(r):
                for b, j in enumerate(r):
                    self.g[i][j] = c[a][b]
        self.nz = [[(j, v) for j, v in enumerate(row) if v] for row in self.g]
        self.to = [0] * 22  # nu: simple root i -> simple root to[i]
        for b, (p, s) in enumerate(zip(case["perm"], case["sign"], strict=True)):
            assert self.k[b] == self.k[p]
            r, t = list(self.at[b]), list(self.at[p])
            for i, j in zip(r, t if s == 1 else [t[i] for i in FLIP[self.k[b]]], strict=True):
                self.to[i] = j
        self.code = [tuple(c) for c in case["code"]]
        self.n = 22 - sum(self.to[i] == i for i in range(22)) - sum(self.to[i] != i for i in range(22)) // 2
        self.lattice()

    def ip(self, x, y):
        return sum(x[i] * v * y[j] for i in range(22) if x[i] for j, v in self.nz[i] if y[j])

    def nu(self, x):
        y = [0] * 22
        for i, v in enumerate(x):
            y[self.to[i]] = v
        return y

    def word(self, w):
        """Class vector, times 3."""
        return [c * v for c, k in zip(w, self.k, strict=True) for v in ONE[k]]

    def cls(self, x):
        """Classes of the blocks of a weight (times 3), or None if x is not a weight."""
        out = []
        for r, k in zip(self.at, self.k, strict=True):
            t = [c for c in range(3) if all((x[i] - c * o) % 3 == 0 for i, o in zip(r, ONE[k], strict=True))]
            if not t:
                return None
            out.append(t[0])
        return tuple(out)

    def lattice(self):
        nb = len(self.k)
        f = [{"2": 2, "6": 4}[k] for k in self.k]  # 3 x norm of class 1
        dot = lambda a, b: sum(x * y * z for x, y, z in zip(a, b, f, strict=True))  # noqa: E731   3 x (class product), mod 3
        span = {(0,) * nb}
        for c in self.code:
            span |= {tuple((x + m * y) % 3 for x, y in zip(w, c, strict=True)) for w in span for m in (1, 2)}
        self.span = span
        gens = [self.word(c) for c in self.code]
        t = {}
        t["L even"] = all(self.ip(x, x) % 18 == 0 for x in gens) and all(self.ip(x, y) % 9 == 0 for x in gens for y in gens)
        t["det 27"] = 3**nb == 27 * len(span) ** 2
        dual = [w for w in itertools.product(range(3), repeat=nb) if all(dot(w, c) % 3 == 0 for c in self.code)]
        assert len(dual) == 27 * len(span)
        seen, reps = set(), []
        for w in dual:
            if w not in seen:
                reps.append(w)
                seen |= {tuple((x + y) % 3 for x, y in zip(w, c, strict=True)) for c in span}
        same = lambda a, b: tuple((x - y) % 3 for x, y in zip(a, b, strict=True)) in span  # noqa: E731
        neg = lambda a: tuple(-x % 3 for x in a)  # noqa: E731
        act = lambda a: self.cls(self.nu(self.word(a)))  # noqa: E731
        two = [w for w in reps if w not in span and dot(w, w) % 6 == 2]
        minus = [w for w in two if same(act(w), neg(w))]
        plus = [w for w in two if same(act(w), w)]
        trip = [(a, b, c) for a in minus for b in minus for c in plus if dot(a, b) % 3 == dot(a, c) % 3 == dot(b, c) % 3 == 0]
        t["r1, r2 reversed and r3 fixed by nu, orthogonal, norm 2/3"] = bool(trip)
        self.r = [self.word(x) for x in trip[0]] if trip else None
        t["nu preserves L, nu^2 = 1"] = all(self.cls(self.nu(self.word(c))) in span for c in self.code) and all(self.to[self.to[i]] == i for i in range(22)) and all(self.g[self.to[i]][self.to[j]] == self.g[i][j] for i in range(22) for j in range(22))
        self.test = t
        # generators of Gamma: (left times 3, right classes); simple roots, code words, r_i with w in plane i, right roots
        e = [[3 * (i == j) for j in range(22)] for i in range(22)]
        w, z = (2, 1), (0, 0)
        self.gam = [(x, (z, z, z)) for x in e + gens] + [(x, tuple(w if i == j else z for j in range(3))) for i, x in enumerate(self.r)]
        self.gam += [([0] * 22, tuple(q if i == j else z for j in range(3))) for i in range(3) for q in ((3, 0), (0, 3))]
        # roots of L: block roots, and code words of norm 2 made of minimal weights
        small = {(k, c): sorted(weyl(k, ONE[k] if c == 1 else [-v for v in ONE[k]])) for k in RANK for c in (1, 2)}
        small |= {(k, 0): [tuple([0] * RANK[k])] for k in RANK}
        self.roots = [tuple(3 * v for v in [0] * r[0] + list(x) + [0] * (21 - r[-1])) for r, k in zip(self.at, self.k, strict=True) for x in {tuple(v // 3 for v in y) for y in weyl(k, [3] + [0] * (RANK[k] - 1))}]
        for c in span:
            if any(c) and sum(x for x, y in zip(f, c, strict=True) if y) == 6:
                self.roots += [tuple(v for p in z for v in p) for z in itertools.product(*[small[k, y] for k, y in zip(self.k, c, strict=True)])]
        assert all(self.ip(x, x) == 18 for x in self.roots) and len(set(self.roots)) == len(self.roots)

    def in_l(self, x, den):
        """x / den in L?"""
        if any(3 * v % den for v in x):
            return False
        c = self.cls([3 * v // den for v in x])
        return c is not None and c in self.span

    def shifts(self, h, s):
        """h, s over N."""
        t = {"nu h = h, nu s = s": self.nu(h) == list(h) and self.nu(s) == list(s), "12 h and 3 s in L": self.in_l([12 * v for v in h], N) and self.in_l([3 * v for v in s], N)}
        ok = True
        for p, r in self.gam:
            left = Fr(6 * self.ip(h, p), 3 * N)
            right = sum(sg * Fr(2 * (x * x + y * y - x * y), 9) for (x, y), sg in zip(r, (-1, -1, 1), strict=True))  # p_R . T p_R
            ok &= (left + (Fr(self.ip(p, self.nu(p)), 9) - right) / 2).denominator == 1
        t["theta^6 = 1"] = ok
        hh, ss, hs = (Fr(self.ip(x, y), N * N) for x, y in ((h, h), (s, s), (h, s)))
        t["level matching, order 3"] = all((3 * (16 * i * i * hh + 8 * i * j * hs + j * j * ss) / 2).denominator == 1 for i in range(3) for j in range(3))
        t["level matching, order 2"] = (9 * hh + Fr(self.n, 8)).denominator == 1
        return t

    def frame(self, h, s, fr):
        a, b, w, f = fr
        y = [Fr(z) - Fr(4 * u + 2 * v, 3) - x for u, v, x, z in zip(a, b, w, f, strict=True)]
        lev = [Fr(2 * N * N, self.ip(a, a)), Fr(2 * N * N, self.ip(b, b)), Fr(2 * N * N, self.ip(w, w)), 2 * self.ip(y, y) / N**2]
        return {"F in L, fixed by nu, F.h and F.s integral": self.in_l(f, N) and self.nu(f) == f and self.ip(f, h) % N**2 == 0 and self.ip(f, s) % N**2 == 0, "levels 2, 2, 10/3": lev == [2, 2, 2, Fr(10, 3)]}

    def group(self, h, s):
        """(dimension, neutral vectors) from the untwisted sector: pairs alpha, nu alpha give one vector, fixed roots need 3 h.alpha integral."""
        dim, neutral = 22 - self.n, 22 - self.n
        for x in self.roots:
            if 4 * self.ip(h, x) % (3 * N) or self.ip(s, x) % (3 * N):
                continue
            y = tuple(self.nu(x))
            if y == x:
                dim += 3 * self.ip(h, x) % (3 * N) == 0
            elif x > y:
                dim += 1
                neutral += all(u + v == 0 for u, v in zip(x, y, strict=True))
        return dim, neutral


def main(wide, wide2, out):
    d, e = (json.loads(Path(p).read_text(encoding="utf8")) for p in (wide, wide2))
    rows = [("wide", m) for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"])] + [("wide2", m) for m in e["models"]]
    lat = {k: Def(d["cases"][k]) for k in sorted({str(m["case"]) for _, m in rows}, key=int)}
    rng, res, ctl = random.Random(5), [], Counter()
    for name, m in rows:
        x = lat[str(m["case"])]
        h, s, fr = m["432 h"], m["432 s"], m["432 frame a, b, w, F"]
        t = {**x.test, **x.shifts(h, s), **x.frame(h, s, fr)}
        dim, neutral = x.group(h, s)
        g = m.get("gauge group [roots/level/short roots]") or m["gauge group"]
        want = sum(int(z.split("/")[0]) for z in g.split())
        rk = m.get("total rank")
        t["group: roots, rank as published"] = dim - neutral == want and rk in (None, neutral)
        res.append({"key": m["key"], "list": name, "case": str(m["case"]), "all pass": all(t.values()), "failed": [k for k, v in t.items() if not v], "reversed left directions n": x.n, "dimension of the group": dim, "neutral vectors": neutral})
        for _ in range(20):  # control: h moved by a random nu-fixed vector of L / 12
            v = [rng.randrange(3) for _ in range(22)]
            v = [(p + q) * N // 12 for p, q in zip(v, x.nu(v), strict=True)]
            u = x.shifts([p + q for p, q in zip(h, v, strict=True)], s)
            ctl["tried"] += 1
            ctl["rejected"] += not all(u.values())
            for k, ok in u.items():
                ctl["rejected by: " + k] += not ok
    doc = {"note": "hand-derived consistency conditions of the published definitions; exact", "cases (n, roots of L)": {k: [x.n, len(x.roots)] for k, x in lat.items()}, "control, wrong h": dict(ctl), "models": res}
    Path(out).write_text(json.dumps(doc, indent=0) + "\n", encoding="utf8", newline="\n")
    print(len(res), "models, pass", sum(r["all pass"] for r in res), [r for r in res if not r["all pass"]][:4], doc["cases (n, roots of L)"], dict(ctl))


if __name__ == "__main__":
    main(*sys.argv[1:])
