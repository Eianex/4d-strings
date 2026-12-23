"""Model 2532 at the rational point: proton decay contacts against masses of the extra pairs, and
the breaking of B-L.

Every operator is a point of a finitely generated abelian group: the labels of all fields (gauge
charges, right momenta modulo the picture-changing steps, twists, insertions) modulo the rows that
any correlator may add. `Quotient` finds it: Z^11 + Z12. An operator is allowed at some order with
a set of vevs exactly when its class lies in the subgroup spanned by the classes of the vevs.
`Quotient.light` gives the massless combinations after that: in each class modulo the subgroup the
mass matrix is generic, so only the net number of fields survives. `Quotient.contacts` asks whether
any four massless fields (families and unpaired extras) have one of the four contacts.
`anneal`: search over sets of vevs (not exhaustive). `vertices`: minimal D-flat sets.
`x_coupling`: normalisation of the massless combination of B-L and Y if B-L is not broken.
Selection rules only: no amplitude is computed.

Run (5 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_proton_masses_2532.py
"""

import argparse
import itertools
import json
import random
import time
from collections import Counter
from pathlib import Path

import e6_fi_2532 as fi
import e6_region_masses as em
import numpy as np
from scipy.optimize import linprog

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_proton_masses_2532.json"
NAMES = "QudLe"
CONTACTS = {"QQQL": ("Q", "Q", "Q", "L", 1), "uude": ("u", "u", "d", "e", 1),
            "QQu*e*": ("Q", "Q", "u", "e", -1), "QLu*d*": ("Q", "L", "u", "d", -1)}


def add(*vs):
    return tuple(sum(t) for t in zip(*vs, strict=True))


def neg(v):
    return tuple(-t for t in v)


def hnf(rows):
    h, _, r = fa._int_row_reduce([[int(t) for t in v] for v in rows])
    return [[int(t) for t in row] for row in h[:r]]


def smith(rows, n):
    """Diagonal d and unimodular V with rows V = diagonal, up to row operations."""
    A, k, ds = [list(r) for r in rows], 0, []
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    while True:
        nz = [(abs(A[i][j]), i, j) for i in range(k, len(A)) for j in range(k, n) if A[i][j]]
        if not nz:
            return ds, np.array(V, object)
        while True:
            _, i, j = min(nz)
            A[k], A[i] = A[i], A[k]
            for row in A + V:
                row[k], row[j] = row[j], row[k]
            for i in range(k + 1, len(A)):
                q = A[i][k] // A[k][k]
                A[i] = [a - q * b for a, b in zip(A[i], A[k], strict=True)]
            for j in range(k + 1, n):
                q = A[k][j] // A[k][k]
                for row in A + V:
                    row[j] -= q * row[k]
            nz = [(abs(A[i][k]), i, k) for i in range(k + 1, len(A)) if A[i][k]]
            nz += [(abs(A[k][j]), k, j) for j in range(k + 1, n) if A[k][j]]
            if not nz:
                break
        ds.append(abs(A[k][k]))
        k += 1


class Quotient:
    def __init__(self, m):
        self.m, D = m, em.D
        self.neutral = sorted(m.neutral)
        self.conj = {i: min(i, m.bar[i]) for i in self.neutral}
        self.half = sorted(set(self.conj.values()))
        x = fi.vc.model()
        colour = json.loads(fi.DATA.read_text())["colour"]
        free = [[0] * 14 + [int(t) for t in s[14:]] + [0, 0, 1] for s in em.ym.SHIFT]
        free += [[0] * 14 + [D * t for t in v] + [0] * 6 for v in em.P3]
        free += [[0] * 23 + v for v in ([6, 0, 0], [0, 2, 0], [0, 0, 2])]
        free += [[round(D * float(t)) for t in r] + [0] * 12 for r in (*colour, x["weak_root"])]
        kinds = [k + b for k in NAMES for b in ("", "b")]
        every = free + [self.label(m.S[i], 1) for i in self.neutral]
        every += [self.label(m.F[i], 0) for k in kinds for i in m.f[k]]
        self.H = hnf(every)
        self.pivots = [next(i for i, t in enumerate(row) if t) for row in self.H]
        n = len(self.H)
        ds, self.V = smith(hnf([self.coordinates(v) for v in free]), n)
        self.keep = [i for i in range(n) if i >= len(ds) or ds[i] != 1]
        self.mod = [ds[i] if i < len(ds) else 0 for i in self.keep]
        self.scalar = {i: self.cls(self.label(m.S[i], 1)) for i in self.half}
        self.matter = {k: [self.cls(self.label(m.F[i], 0)) for i in m.f[k]] for k in kinds}
        self.one = self.cls([0] * 25 + [1])
        self.fixed = [[q * (i == j) for j in range(len(self.mod))]
                      for i, q in enumerate(self.mod) if q] + [[2 * t for t in self.one]]
        self.memory = {}

    @staticmethod
    def label(f, n):
        return [int(t) for t in f["L"]] + [int(f["a"]), int(f["al"]), n]

    def coordinates(self, v):
        v, c = [int(t) for t in v], []
        for p, row in zip(self.pivots, self.H, strict=True):
            q, r = divmod(v[p], row[p])
            assert r == 0
            c.append(q)
            v = [a - q * b for a, b in zip(v, row, strict=True)]
        assert not any(v)
        return c

    def cls(self, v):
        c = np.array(self.coordinates(v), object) @ self.V
        return tuple(int(c[i]) % q if q else int(c[i])
                     for i, q in zip(self.keep, self.mod, strict=True))

    def span(self, vevs):
        """Reduced echelon basis of the subgroup spanned by the vevs."""
        rows = hnf(self.fixed + [list(self.scalar[self.conj[i]]) for i in vevs])
        piv = [next(i for i, t in enumerate(r) if t) for r in rows]
        for a, p in enumerate(piv):
            if rows[a][p] < 0:
                rows[a] = [-t for t in rows[a]]
            for b in range(a):
                q = rows[b][p] // rows[a][p]
                rows[b] = [x - q * y for x, y in zip(rows[b], rows[a], strict=True)]
        return tuple((p, tuple(r)) for p, r in zip(piv, rows, strict=True))

    @staticmethod
    def reduce(span, v):
        for p, r in span:
            q = v[p] // r[p]
            if q:
                v = tuple(a - q * b for a, b in zip(v, r, strict=True))
        return tuple(v)

    def light(self, span):
        out, pairs = {}, {}
        for k in NAMES:
            a = Counter(self.reduce(span, v) for v in self.matter[k])
            b = Counter(self.reduce(span, neg(add(v, self.one))) for v in self.matter[k + "b"])
            out[k], pairs[k] = a - b, (b - a).total()
        return out, pairs

    def contacts(self, span, light):
        out = []
        for name, (a, b, c, d, s) in CONTACTS.items():
            for x in itertools.product(light[a], light[b], light[c], light[d]):
                v = add(*x) if s > 0 else add(x[0], x[1], neg(x[2]), neg(x[3]))
                if not any(self.reduce(span, v)) or not any(self.reduce(span, add(v, self.one))):
                    out.append(name)
                    break
        return tuple(out)

    def state(self, vevs):
        """(massless extra pairs of Q, u, d, L, e; allowed contacts of the massless fields)."""
        span = self.span(vevs)
        if span not in self.memory:
            light, pairs = self.light(span)
            self.memory[span] = tuple(pairs[k] for k in NAMES), self.contacts(span, light)
        return self.memory[span]


def d_flat(m, f, vevs, anomalous):
    """Is there a positive combination of all the charges that cancels anomalous * T/24?"""
    side = {min(i, m.bar[i]): i for i in f["all"]}
    if any(i not in side for i in vevs):
        return False
    q = np.array([m.S[side[i]]["q"] for i in vevs])
    return linprog(np.ones(len(q)), A_eq=q.T, b_eq=-anomalous * m.trace / 24, bounds=(1e-3, 1e3),
                   method="highs").status == 0


def anneal(q, pool, seconds, seed=1):
    """Sets of vevs without contacts: {massless pairs: sets}."""
    rng, end, found = random.Random(seed), time.time() + seconds, {}

    def cost(s):
        p = s[0]
        return p[0] + p[1] + 1.5 * (p[2] + p[3]) + .7 * p[4] + 2.2 * len(s[1])
    while time.time() < end:
        S = set(rng.sample(pool, 4))
        s = q.state(S)
        for it in range(500):
            N, r = set(S), rng.random()
            if r > .45 and N:
                N.remove(rng.choice(sorted(N)))
            if r < .45 or r > .75:
                N.add(rng.choice(pool))
            n = q.state(N)
            if cost(n) <= cost(s) or rng.random() < np.exp(
                    (cost(s) - cost(n)) / (1.2 * (1 - it / 500) + .05)):
                S, s = N, n
            if not s[1]:
                found.setdefault(s[0], set()).add(frozenset(S))
            if time.time() > end:
                break
    return found


def vertices(m, f, anomalous, n=1500, seed=0):
    """Minimal D-flat sets: vertices of {w >= 0, sum w q = -anomalous T/24} met by random costs."""
    rng, out = np.random.default_rng(seed), set()
    A, b = np.array([m.S[i]["q"] for i in f["all"]]).T, -anomalous * m.trace / 24
    if not anomalous:
        A, b = np.vstack([A, np.ones(A.shape[1])]), np.r_[b, 1]
    for _ in range(n):
        c = rng.exponential(size=A.shape[1])**2 + 1e-3 if anomalous else rng.normal(size=A.shape[1])
        r = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
        if r.status == 0:
            out.add(frozenset(f["all"][i] for i in np.flatnonzero(r.x > 1e-7)))
    return out


def neutral_fermions(m, vevs, seed=0):
    """Rank of the mass matrix of the neutral fermions and massless combinations with nu^c."""
    rows = [i for i, x in enumerate(m.F) if x["col"] == (0, 0) and x["t3"] == 0 and x["Y"] == 0]
    nu, rng = [rows.index(i) for i in rows if m.F[i]["k"] == (1, 1)], np.random.default_rng(seed)
    M = np.zeros((len(rows),) * 2)
    for i, j in m.some_order(rows, rows, fi.closed(m, vevs)):
        M[rows.index(i), rows.index(j)] += rng.normal()
    ev, vec = np.linalg.eigh((M + M.T) @ (M + M.T))
    null = vec[:, ev < 1e-9]
    return len(rows), null.shape[1], int(np.linalg.matrix_rank(null[nu], 1e-8)) if null.size else 0


def x_coupling(m):
    """X = B-L - c Y, orthogonal to Y, with c and the level of X; g_X = g_a sqrt(2/k_X)."""
    G, y, b = np.linalg.inv(m.gi), fi.U1["6Y"] / 6, fi.U1["B-L"]
    c = b @ G @ y / (y @ G @ y)
    x = b - c * y
    return {"k_Y": 2 * y @ G @ y, "k_B-L": 2 * b @ G @ b, "c": c, "k_X": 2 * x @ G @ x}


def u_prime(m):
    """3U' of model S (reports/model-s.md) written with T, W, B-L and Y: 2 for Q, u, e, -1 for d,
    L, 5 for nu^c. W does not enter."""
    t = 5 / 24 * m.gi @ m.trace - fi.U1["6Y"] / 2 + 15 / 4 * fi.U1["B-L"]
    want = {"Q": 2, "u": 2, "d": -1, "L": -1, "e": 2}
    for k, v in want.items():
        got = [m.F[i]["q"] @ t for i in m.f[k] if m.F[i]["k"] == fi.FAMILY[k]]
        assert len(got) == 3 and np.abs(np.array(got) - v).max() < 1e-6
    return t


def describe(q, m, vevs):
    pairs, bad = q.state(vevs)
    U = np.array([m.S[i]["q"] for i in vevs]) @ np.array(
        [m.gi @ m.trace, fi.U1["W"], fi.U1["B-L"]]).T
    return {"vevs": sorted(map(int, vevs)), "sectors": [list(m.S[i]["k"]) for i in sorted(vevs)],
            "massless pairs QudLe": pairs, "contacts of massless fields": bad,
            "contacts of the family sectors": [k for k, v in fi.proton(m, vevs).items() if v],
            "ranks": fi.study(m, sorted(vevs), True),
            "breaks T, W, B-L": [bool(abs(u).max() > 1e-6) for u in U.T],
            "neutral fermions, massless, massless with nu^c": neutral_fermions(m, vevs)}


def report(seconds):
    m = fi.model()
    q, f = Quotient(m), fi.fields(m)
    out = {"group": {"free rank": q.mod.count(0), "torsion": [t for t in q.mod if t]}}
    assert out["group"] == {"free rank": 11, "torsion": [12]}
    one = [i for i in q.half if m.S[i]["k"] == (1, 0) or m.S[i]["k"] == (5, 0)]
    keep = [q.conj[i] for i in f["A"]]
    out["X"] = x_coupling(m)
    out["sets"] = {"A": describe(q, m, keep), "A + (1,0)": describe(q, m, keep + one),
                   "A + one (1,0)": describe(q, m, keep + one[:1]),
                   "all D-flat fields": describe(q, m, [q.conj[i] for i in f["B"]]),
                   "example 1": describe(q, m, [14, 48, 50, 136, 140, 146, 237, 241]),
                   "example 2": describe(q, m, [17, 46, 50, 142, 158, 162, 237, 294])}
    t = u_prime(m)
    out["3U' of the neutral scalars"] = [[list(k), u, c] for (k, u), c in sorted(Counter(
        (m.S[i]["k"], round(float(m.S[i]["q"] @ t), 3) + 0.) for i in (*f["all"], *one)).items())]
    sets = [(v, a) for a in (1, 0) for v in vertices(m, f, a)]
    five = [(v, a) for v, a in sets if any(m.S[i]["k"] == (5, 1) for i in v)]
    plain = [v for v, a in sets if a and (v, a) not in five]
    odd = {i for i in f["odd"]}
    out["D-flat vertices"] = {
        "with T": sum(a for _, a in sets), "without T": sum(1 - a for _, a in sets),
        "with (5,1)": len(five), "of them without W = 6": sum(not odd & v for v, _ in five),
        "with (5,1) and no contact": sum(not q.state(v)[1] for v, _ in five),
        "T cancelled without (5,1)": [[*k, c] for k, c in Counter(
            q.state(v) for v in plain).most_common(4)]}
    rng, best = random.Random(0), Counter()
    free = [v for v, a in sets if not a]
    for _ in range(3000):
        v = set().union(*rng.sample(free, rng.randint(1, 4)), rng.sample(one, rng.randint(1, 3)))
        best[q.state(v)[0][2:4]] += 1
    out["D-flat vertices without T, plus (1,0) vevs"] = [
        ["massless pairs d, L", *k, "sets", c] for k, c in best.items()]
    best = Counter()
    for _ in range(4000):
        v = set(rng.choice(plain)).union(*(x for x, _ in rng.sample(five, rng.randint(1, 3))))
        best[q.state(v)] += 1
    out["unions of D-flat vertices"] = {
        "tried": 4000, "without contacts": sum(c for s, c in best.items() if not s[1]),
        "best": min(best, key=lambda s: (sum(s[0]), len(s[1])))}
    out["search"] = {}
    for name, pool in (("flat", sorted({q.conj[i] for i in f["B"]})), ("all neutral", q.half)):
        found = anneal(q, pool, seconds)
        keys = sorted(found, key=lambda k: (sum(k), k))[:5]
        out["search"][name] = [{"massless pairs": k, "sets": len(found[k]), "D-flat": sum(
            d_flat(m, f, v, a) for v in found[k] for a in (0, 1)), "example": describe(
                q, m, min(found[k], key=lambda v: (len(v), sorted(v))))} for k in keys]
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--seconds", type=float, default=100, help="annealing time per pool")
    out = report(p.parse_args().seconds)
    DATA.write_text(json.dumps(out, default=float) + "\n")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
