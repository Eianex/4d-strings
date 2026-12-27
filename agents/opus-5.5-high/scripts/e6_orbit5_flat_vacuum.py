"""Two directions of orbit 5 with three chiral families and no F-term up to degree 6 (R6027).

Follows e6_orbit5_family_vacuum.py, now with all the known selection rules: 14 gauge charges,
twist sector, right-moving momentum p (A2 + D4) and H-momentum r, modulo picture changes. Every vev
is a component of a definite multiplet of data/e6_orbit5_labels.json. Everything is exact:
* D-terms: Cartan sums zero, and no two vevs of the same multiplet differ by a gauge root;
* F-terms: every product (field) x (vevs) up to degree 6 is listed and none satisfies the rules, for
  every field neutral under the Standard Model. At degree 7 some do;
* index: classes of the massless states in the group left unbroken by all the rules;
* `mass_degrees`: lowest degree of each entry of the mass matrices of the vector-like pairs, and
  the size of the largest set of pairs that gets a mass (generic coefficients) up to that degree.
A term of degree n is allowed if the labels add up to (r = -1,-1,-1) with n - 3 picture changes.
The rules are necessary conditions only: a term that they allow may still have a zero coefficient.
How the directions were found: MILP for the largest D-flat subset of a support of R6026, cutting
every F-term monomial that appears, until none is left.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_flat_vacuum.py [--masses]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from functools import cache
from math import comb

import e6_orbit5_family_vacuum as fv
import e6_orbit5_labels as lab
import e6_orbit_embeddings as em
import networkx as nx
import numpy as np

DEN = 36
# (multiplet, Dynkin labels of A, D, E and T8 of B, |vev|^2)
VACUA = {
    "I": [(7, "-1 -1 0 0 0 0 0", 1), (7, "1 1 0 0 0 0 0", 4), (10, "0 0 0 -1 -1 0 0", 1),
          (11, "-1 1 0 1 0 0 0", 2), (12, "0 -1 0 0 -1 0 0", 1), (12, "-1 1 0 -1 1 0 0", 1),
          (13, "0 -1 0 0 -1 0 0", 1), (13, "-1 1 0 -1 1 0 0", 1), (23, "0 -1 -2 0 0 0 0", 2),
          (24, "-1 1 -2 0 0 0 0", 1), (31, "1 -1 2 0 0 0 0", 3), (37, "-1 -1 0 0 0 0 0", 1),
          (40, "0 0 0 -1 -1 0 0", 1), (40, "0 0 0 1 1 0 0", 2)],
    "II": [(6, "0 0 0 0 2 -1 1", 1), (6, "0 0 0 2 -2 1 0", 3), (6, "0 0 0 -1 1 0 -1", 3),
           (6, "0 0 0 -2 0 -1 1", 2), (7, "-1 -1 0 0 0 0 0", 1), (7, "1 1 0 0 0 0 0", 2),
           (12, "0 -1 0 1 0 0 0", 1), (13, "0 -1 0 0 -1 0 0", 1), (14, "0 0 2 1 0 0 0", 2),
           (15, "0 0 2 -1 1 0 0", 1), (16, "0 0 2 -1 1 0 0", 1), (23, "0 -1 -2 0 0 0 0", 2),
           (24, "-1 1 -2 0 0 0 0", 3), (31, "1 -1 2 0 0 0 0", 1), (37, "-1 -1 0 0 0 0 0", 1),
           (37, "1 1 0 0 0 0 0", 2)]}
# one weight per Standard Model multiplet: (colour Dynkin, first Dynkin label of B, Y)
KIND = {"Q": ((1, 0), 1, Fr(1, 6)), "u": ((0, 1), 0, Fr(-2, 3)), "d": ((0, 1), 0, Fr(1, 3)),
        "L": ((0, 0), 1, Fr(-1, 2)), "e": ((0, 0), 0, Fr(1)), "Qc": ((0, 1), 1, Fr(-1, 6)),
        "uc": ((1, 0), 0, Fr(2, 3)), "dc": ((1, 0), 0, Fr(-1, 3)), "Hu": ((0, 0), 1, Fr(1, 2)),
        "ec": ((0, 0), 0, Fr(-1))}
PAIRS = (("Q", "Qc"), ("u", "uc"), ("d", "dc"), ("L", "Hu"), ("e", "ec"))


@cache
def states():
    """All the weights of all the multiplets. ``v``: 11 gauge numbers of R6025 (T8 of B instead of
    its two Dynkin labels, no colour), then p(6), r(3), sector; times 36."""
    out = []
    for mi, x in enumerate(json.loads(lab.OUT.read_text())["multiplets"]):
        rest = [Fr(t) for k in ("p_A2", "p_D4", "H") for t in x[k]] + [Fr(x["sector"])]
        parts = [em.su3_weights(*x["dynkin"][j:j + 2]).items() for j in range(0, 10, 2)]
        for ws in itertools.product(*parts):
            w = [t for a, _ in ws for t in a]
            n = x["mult"] * int(np.prod([c for _, c in ws]))
            small = [w[0], w[1], w[2] + 2 * w[3], *w[6:], *map(Fr, x["u1"])]
            y = Fr(small[2], 6) - Fr(4, 3) * small[7] - Fr(2, 3) * small[8]
            v = np.array([int(DEN * t) for t in small + rest], dtype=np.int64)
            out.append(dict(mi=mi, rep=x["rep"], sector=x["sector"], colour=tuple(w[4:6]),
                            t=w[2], y=y, n=n, small=tuple(small), v=v))
    return out


@cache
def neutral():
    """Standard Model singlets: one state per multiplet and label. The zero weights of the octet of
    colour are not singlets; of the two of the octet of B, one is a weak triplet."""
    every = states()
    triplet = {(s["mi"], s["small"]) for s in every if s["t"] == 2 and s["colour"] == (0, 0)}
    colour = {s["mi"] for s in every if s["colour"] != (0, 0)}
    return [s for s in every if s["mi"] not in colour and s["t"] == 0 and s["y"] == 0
            and s["n"] > ((s["mi"], s["small"]) in triplet)]


def labels():
    """The states of `neutral` with different labels: several octets and singlets share one."""
    return list({tuple(s["v"]): s for s in neutral()}.values())


@cache
def pick(kind):
    c, t, y = KIND[kind]
    return [s for s in states() if (s["colour"], s["t"], s["y"]) == (c, t, y)]


def vacuum(name):
    """[(state, |vev|^2)]"""
    out = []
    for mi, text, n in VACUA[name]:
        w = tuple(map(int, text.split()))
        hit = [s for s in neutral() if s["mi"] == mi and s["small"][:7] == w]
        assert len(hit) == 1
        out.append((hit[0], n))
    return out


def d_terms(vac):
    total = [sum(n * s["small"][i] for s, n in vac) for i in range(11)]
    bad = [p for mi in {s["mi"] for s, _ in vac} for p in fv.root_pairs(
        [fv.scaled(s["small"]) for s, _ in vac if s["mi"] == mi])]
    return total, bad


TARGET = np.array([0] * 17 + [-DEN] * 3 + [0], dtype=np.int64)


@cache
def pictures(n):
    """Set of (p, r) that n picture changes can add (times 36), as a dict for fast lookup."""
    if n == 0:
        return frozenset({(0,) * 9})
    steps = [tuple(DEN * x for x in r[:9]) for r in lab.picture_changes()[1:]]
    return frozenset(tuple(a + b for a, b in zip(x, y, strict=True))
                     for x in pictures(n - 1) for y in steps)


class Products:
    """Every product of k vevs, with k <= kmax, indexed by its gauge charges."""

    def __init__(self, vac, kmax):
        base = np.array([s["v"] for s, _ in vac])
        self.levels = []
        for k in range(kmax + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(vac)), k)),
                         dtype=np.int64).reshape(comb(len(vac) + k - 1, k), k)
            tot = np.unique(sum((base[c[:, i]] for i in range(k)),
                                np.zeros((len(c), 21), dtype=np.int64)), axis=0)
            table = {}
            for g, r in zip(map(bytes, tot[:, :11].copy()), tot[:, 11:], strict=True):
                table.setdefault(g, []).append(r)
            self.levels.append(table)

    def degree(self, *ext, start=0):
        """Lowest degree of an allowed term with the given fields times vevs, or None."""
        need = TARGET - sum(ext)
        key = need[:11].tobytes()
        for k, table in enumerate(self.levels):
            n = len(ext) + k
            if n < max(3, start):
                continue
            for r in table.get(key, ()):
                q = need[11:] - r
                if q[9] % (6 * DEN) == 0 and tuple(map(int, q[:9])) in pictures(n - 3):
                    return n
        return None


def f_degrees(vac, top):
    """{lowest degree of an F-term monomial: number of SM-neutral fields}."""
    prod = Products(vac, top - 1)
    return Counter(prod.degree(s["v"]) for s in labels())


def residue(vac):
    """Residual group of all the rules. The rows of the picture changes count as neutral."""
    pics = [[0] * 11 + [DEN * x for x in r] for r in lab.picture_changes()]
    span = [list(map(int, s["v"])) for s in states()] + pics + [list(map(int, TARGET))]
    lat = fv.Lattice([list(x) for x in dict.fromkeys(map(tuple, span))])
    return fv.Residue(lat, [list(map(int, s["v"])) for s, _ in vac] + pics)


def index(vac):
    """(orders, class of W, {kind: (pairs that can get a mass, chiral rest, conjugate rest)})"""
    res = residue(vac)
    w = res(list(map(int, TARGET)))
    out = {}
    for a, b in PAIRS:
        left, right = Counter(), Counter()
        for s in pick(a):
            left[res(list(map(int, s["v"])))] += s["n"]
        for s in pick(b):
            right[res.add(w, res.neg(res(list(map(int, s["v"])))))] += s["n"]
        both = sum((left & right).values())
        out[a] = (both, sum(left.values()) - both, sum(right.values()) - both)
    return res.orders, w, out


def mass_degrees(vac, top):
    """{pair: {degree: number of pairs with a mass from terms up to that degree}}"""
    prod, out = Products(vac, top - 2), {}
    for a, b in PAIRS:
        g, deg = nx.Graph(), set()
        for (i, x), (j, y) in itertools.product(enumerate(pick(a)), enumerate(pick(b))):
            n = prod.degree(x["v"], y["v"])
            if n:
                deg.add(n)
                for p, q in itertools.product(range(x["n"]), range(y["n"])):
                    g.add_edge(("a", i, p), ("b", j, q), n=n)
        out[a] = {}
        for n in sorted(deg):
            h = nx.Graph([e[:2] for e in g.edges(data=True) if e[2]["n"] <= n])
            out[a][n] = len(nx.max_weight_matching(h, maxcardinality=True))
    return out


TERMS = {"Q u Hu": "Q u Hu", "Q d Hd": "Q d L", "L e Hd": "L e L", "Q Qc": "Q Qc", "Hu Hd": "Hu L",
         "u d d": "u d d", "Q Q Q L": "Q Q Q L", "u u d e": "u u d e"}


def operator_degrees(vac, top):
    """{operator: {lowest degree: number of choices of states}}; Hd is any weak doublet of charge
    -1/2, so ``L e Hd`` includes L L e. Mass eigenstates are not separated here."""
    prod = Products(vac, top - 2)
    out = {}
    for name, word in TERMS.items():
        kinds = word.split()
        choice = [itertools.combinations_with_replacement(range(len(pick(k))), kinds.count(k))
                  for k in dict.fromkeys(kinds)]
        c = Counter()
        for t in itertools.product(*choice):
            ext = [pick(k)[i]["v"] for k, ix in zip(dict.fromkeys(kinds), t, strict=True)
                   for i in ix]
            c[prod.degree(*ext)] += 1
        out[name] = {n: x for n, x in sorted(c.items(), key=str) if n and n <= top}
    return out


def gauge_part(vac):
    """R6026 analysis of the same direction with the gauge charges only."""
    plus, minus, neu = fv.fields()
    on = [fv.scaled(s["small"]) for s, _ in vac]
    every = neu + [v for d in (plus, minus) for x in d.values() for v in x]
    res = fv.Residue(fv.Lattice(every), list(dict.fromkeys(on)))
    return res.orders, *fv.analyse(res, plus, minus)[1:]


def main(masses=False):
    for name in VACUA:
        vac = vacuum(name)
        print(f"--- direction {name}: {len(vac)} fields; D-terms", *d_terms(vac))
        print("F-term monomials, {lowest degree: fields} (None: none up to degree 7):",
              dict(f_degrees(vac, 7)))
        orders, ops, _ = gauge_part(vac)
        print("gauge charges only: unbroken", orders, "neutral operators", ops)
        orders, w, idx = index(vac)
        print("all rules: unbroken", orders, "class of W", w)
        for k, (m, left, right) in idx.items():
            print(f"   {k}: {m} vector-like pairs can get a mass; left {left}, conjugates {right}")
        if masses:
            print("   operators, {lowest degree: number of choices}:", operator_degrees(vac, 7))
            for k, x in mass_degrees(vac, 9).items():
                print(f"   {k}: heavy pairs up to degree", x)


if __name__ == "__main__":
    main("--masses" in sys.argv)
