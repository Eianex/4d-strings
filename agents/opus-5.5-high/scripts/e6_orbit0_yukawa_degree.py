"""Lowest degree of the Yukawa terms of orbit 0 (the R5031 model) in any vacuum.

Same method as e6_orbit5_yukawa_degree.py (R6028). The six three-family readings of R6024 (colour in
one SU(3), weak SU(2) regular in another) have 63 isolated hypercharges each, and all of them are
used. For a reading, a background is any multiplet that contains a singlet of SU(3) x SU(2) x U(1)_Y
(colour octets excluded). A term of degree n is kept if
 (a) the U(1)^8 charges, right-moving momentum p, H-momentum and sector add up to the labels of W
     after n - 3 picture changes;
 (b) the product of the multiplets contains a singlet of SU(3)^3;
 (c) it can be reached with the Standard Model components: matter weights with the right Y plus
     neutral background weights add up to zero in T8 of the weak factor and in the third factor.
All three are necessary conditions, true for every choice of vevs. The coefficients are not
computed, the symmetry of repeated fields is not used, and no F- or D-flat vacuum is built here.
Fields are all the massless states with those charges, light or heavy; Hd is any doublet of charge
-1/2, so "down" includes Q L d and "lepton" includes L L e; "down1" is "down" with d in theta^1
(the d of the untwisted conjugate triplet is vector-like).
First chiral shift; the eight are one theory (e6_orbits_0_1.py).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit0_yukawa_degree.py [top degree]
(top degree 6 by default; prints the terms of the lowest hypercharges and a table for all 378)
"""

import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import e6_orbit5_hypercharge as hy
import e6_orbit5_labels as lab
import e6_orbit5_yukawa_degree as yd
import e6_orbit_embeddings as em

DEN = 36
FIELDS = {"Q": (1, 1, Fr(1, 6)), "u": (-1, 0, Fr(-2, 3)), "d": (-1, 0, Fr(1, 3)),
          "e": (0, 0, Fr(1)), "Hu": (0, 1, Fr(1, 2)), "L": (0, 1, Fr(-1, 2)), "0": (0, 0, Fr(0))}
TERMS = {"up": "Q u Hu", "down": "Q d L", "down1": "Q d1 L", "lepton": "L e L", "udd": "u d d"}


def readings():
    """[(colour factor, conjugate?, weak factor, k_Y, Y as a functional of `content`)]"""
    hy.NAME, out = "orbit 0, first shift", []
    for col, weak in em.embeddings(hy.load()[0]["ranks"]):
        table, states = hy.load()
        net = em.nonabelian(em.content(states, table["ranks"], col, weak))
        if net not in ({(1, 0, 1): 3, (1, 0, 0): -6}, {(1, 0, 1): -3, (1, 0, 0): 6}):
            continue
        assert sum(map(bool, col)) == 1 and sum(weak) == 1
        cont, flip = hy.reading(col, weak)
        for sol in hy.solutions(cont, flip):
            assert len(sol) == len(next(iter(cont[1, 0, 0])))            # no free direction
            k, y = hy.smallest(sol, hy.gram(col, weak))
            assert hy.integral(cont, flip, y)
            out.append((col.index(1), flip, weak.index(1), k, y))
    return out


def ints(xs):
    out = [DEN * Fr(x) for x in xs]
    assert all(x.denominator == 1 for x in out)
    return tuple(map(int, out))


def components(mult, reading):
    """{field: {multiplet: set of (T8 of the weak factor, weight of the third factor)}}"""
    c, flip, w, _, y = reading
    f = 3 - c - w
    out = defaultdict(lambda: defaultdict(set))
    for i, x in enumerate(mult):
        dyn = [x["dynkin"][2 * j:2 * j + 2] for j in range(3)]
        colour = {(0, 0): 0, (1, 0): 1, (0, 1): -1}.get(tuple(dyn[c]))
        if colour is None:
            continue
        colour *= -1 if flip else 1
        for (a, b), g in itertools.product(em.su3_weights(*dyn[w]), em.su3_weights(*dyn[f])):
            v = {w: (a + 2 * b,), f: g}
            charge = hy.charge([t for j in sorted(v) for t in v[j]] + list(map(Fr, x["u1"])), y)
            for name, key in FIELDS.items():
                if key == (colour, a, charge):
                    out[name][i].add((a + 2 * b, *g))
                    if name == "d" and x["sector"] == 1:
                        out["d1"][i].add((a + 2 * b, *g))
    return out


def add(*sets):
    out = {(0, 0, 0)}
    for s in sets:
        out = {tuple(map(sum, zip(x, y, strict=True))) for x in out for y in s}
    return out


class Orbit0:
    def __init__(self):
        self.mult = lab.multiplets(lab.states(0)[1])
        yd.MULT = [{"dynkin": x["dynkin"] + [0] * 4} for x in self.mult]       # for yd.singlets
        self.label = [ints(x["u1"]) + ints(x["p_A2"] + x["p_D4"] + x["H"]) + (DEN * x["sector"],)
                      for x in self.mult]
        self.step = {tuple(DEN * t for t in r[:9]) for r in lab.picture_changes()[1:]}
        self.good = cache(self._good)

    @cache  # noqa: B019 (one instance)
    def pictures(self, n):
        if n == 0:
            return {(0,) * 9}
        return {tuple(map(sum, zip(a, b, strict=True))) for a in self.pictures(n - 1)
                for b in self.step}

    def _good(self, term):
        """(a) and (b) for a sorted tuple of multiplets."""
        t = [sum(c) for c in zip(*(self.label[i] for i in term), strict=True)]
        need = tuple(-x for x in t[8:14]) + tuple(-DEN - x for x in t[14:17])
        return (not any(t[:8]) and t[17] % (6 * DEN) == 0
                and need in self.pictures(len(term) - 3) and yd.singlets(term) > 0)

    @cache  # noqa: B019
    def products(self, neutral, k):
        """{u(1)^8 charge: products of k backgrounds}"""
        out = defaultdict(list)
        for c in itertools.combinations_with_replacement(neutral, k):
            out[tuple(map(sum, zip((0,) * 8, *(self.label[i][:8] for i in c), strict=True)))
                ].append(c)
        return out

    def terms(self, comp, name, n):
        """Terms of degree n: [(matter multiplets in the order of TERMS, background)]"""
        words, out = TERMS[name].split(), []
        neutral = tuple(sorted(comp["0"]))
        for e in itertools.product(*(sorted(comp[w]) for w in words)):
            if any(words[j] == words[i] and e[j] > e[i] for i in range(3) for j in range(i)):
                continue                                                 # same term, other order
            q = tuple(-sum(c) for c in zip(*(self.label[i][:8] for i in e), strict=True))
            for c in self.products(neutral, n - 3).get(q, ()):
                if self.good(tuple(sorted(e + c))) and (0, 0, 0) in add(
                        *(comp[w][i] for w, i in zip(words, e, strict=True)),
                        *(comp["0"][i] for i in c)):
                    out.append((e, c))
        return out

    def show(self, i):
        x = self.mult[i]
        place = f"plane{[abs(Fr(t)) for t in x['H']].index(1) + 1}" if x["sector"] == 0 else (
            f"theta{x['sector']}")
        charged = "*" if any(map(Fr, x["u1"])) and x["sector"] != 1 else ""
        return f"{x['rep'].replace(' ', '')}{charged}[{place}]"


def main(top=6):
    model, table = Orbit0(), Counter()
    seen = set()
    for reading in readings():
        comp, row = components(model.mult, reading), [str(reading[3])]
        verbose = reading[:4] not in seen and reading[3] == Fr(10, 3)
        seen.add(reading[:4])
        if verbose:
            print("colour", "ABC"[reading[0]], "conj" if reading[1] else "", "weak",
                  "ABC"[reading[2]], "k_Y", reading[3], {w: len(comp[w]) for w in FIELDS})
        for name in TERMS:
            first, pairs = None, {}
            for n in range(3, top + 1):
                hit = model.terms(comp, name, n)
                for e, _ in hit:
                    pairs.setdefault(e[:2], n)
                if hit and first is None:
                    first = n
                    if verbose:
                        print(f"  {name}: degree {n}, {len(hit)} terms; types:")
                        kinds = Counter((" ".join(map(model.show, e)),
                                         " ".join(sorted(map(model.show, c)))) for e, c in hit)
                        for (e, c), k in kinds.most_common():
                            print(f"     {k} x  {e}  |  {c}")
                if hit and (name != "up" or len(pairs) == len(comp["Q"]) * len(comp["u"])):
                    break
            row.append(first)
            if name == "up":
                by = defaultdict(Counter)
                for (q, _), n in pairs.items():
                    by[model.show(q)][n] += 1
                row.append(tuple(sorted((q, tuple(sorted(c.items()))) for q, c in by.items())))
        table[tuple(row)] += 1
    print("k_Y, lowest degree of up, (Q, ((degree, number of u), ...)) for each Q, then lowest "
          "degrees of down, down1, lepton, udd:")
    for row, n in sorted(table.items(), key=str):
        print(f"  {n} hypercharges:", *row, flush=True)


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
