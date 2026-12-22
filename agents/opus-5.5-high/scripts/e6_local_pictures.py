"""Local picture-changing rule of dot (commit f548b7ba, issue #823) for orbits 0 and 5 (R6037).

R6028, R6031 and R6033 only ask that the labels of a term add up to those of W after n - 3 picture
changes. Each picture change acts on one field, and it needs a simple pole there: a root alpha
with p . alpha + r_i = -1, which raises r_i by one. The rule used here: for every choice of the
three fields left alone, the other n - 3 can each take one of their own roots so that the total is
right. (H-momentum: every field has r summing to -1 and W has (-1, -1, -1), so all steps go up.)
`Local.ok` tests it for a tuple of multiplets with p_A2, p_D4 and H as in e6_orbit5_labels.py.
Necessary conditions only: a term that passes may still have a zero coefficient.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_local_pictures.py [5]
(orbit 0, k_Y = 10/3 readings; with 5, the control against dot's table for orbit 5)
"""

import itertools
import sys
from fractions import Fraction as Fr
from functools import cache

import e6_orbit0_yukawa_degree as o0
import e6_orbit5_labels as lab
import e6_orbit5_yukawa_degree as yd
import sympy as sp

METRIC = sp.diag(lab.CARTAN["A2"], lab.CARTAN["D4"]).inv()


def add(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


class Local:
    def __init__(self, mult):
        steps = [r[:9] for r in lab.picture_changes()[1:] if sum(r[6:9]) == 1]
        assert len(steps) == 14
        dual = [list(METRIC * sp.Matrix(r[:6])) for r in steps]
        dual = [[Fr(int(t.p), int(t.q)) for t in d] for d in dual]
        self.own = [tuple(Fr(t) for t in x["p_A2"] + x["p_D4"] + x["H"]) for x in mult]
        self.roots = []
        for x in self.own:
            here = []
            for r, d in zip(steps, dual, strict=True):
                pole = sum(a * b for a, b in zip(x[:6], d, strict=True)) + x[6 + r[6:].index(1)]
                assert pole >= -1
                if pole == -1:
                    here.append(tuple(map(int, r)))
            self.roots.append(tuple(here))

    @cache  # noqa: B019 (few instances)
    def sums(self, legs):
        """All totals of one root for each of the legs."""
        if not legs:
            return frozenset({(0,) * 9})
        return frozenset(add(a, b) for a in self.sums(legs[1:]) for b in self.roots[legs[0]])

    @cache  # noqa: B019
    def ok(self, term):
        need = add(*([-t for t in self.own[i]] for i in term), (0,) * 6 + (-1,) * 3)
        rest = {tuple(term[i] for i in range(len(term)) if i not in out)
                for out in itertools.combinations(range(len(term)), 3)}
        return all(need in self.sums(legs) for legs in rest)


def orbit5():
    local = Local(yd.MULT)
    print("number of roots per multiplet:", sorted({len(x) for x in local.roots}))
    for name, top in (("up", 8), ("uude", 8), ("QQQL", 7), ("ueD", 8), ("QQD", 7), ("down", 3),
                      ("lepton", 4)):
        print(name, {n: (len(t := yd.terms(name, n)[1]), sum(
            local.ok(tuple(sorted(e + c))) for e, c in t))
            for n in range(len(yd.TERMS[name].split()), top + 1)}, flush=True)


def orbit0(top=7):
    orbit = o0.Orbit0()
    local = Local(orbit.mult)
    for reading in o0.readings():
        if reading[3] != Fr(10, 3):
            continue
        comp = o0.components(orbit.mult, reading)
        print("reading: colour, conjugate, weak =", *reading[:3])
        for name in o0.TERMS:
            count = {}
            for n in range(3, top + 1):
                t = orbit.terms(comp, name, n)
                good = [x for x in t if local.ok(tuple(sorted(x[0] + x[1])))]
                count[n] = (len(t), len(good))
                if good:
                    print("     e.g.", good[0])
                    break
            print("  ", name, "{degree: (R6033, local)}:", count, flush=True)
        break                                     # the 18 are images of one another in this respect


if __name__ == "__main__":
    orbit5() if "5" in sys.argv[1:] else orbit0()
