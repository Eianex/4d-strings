"""27 of the 45 u d d terms of the E6 witness have a charged-lepton twin (R6020).

For the triples X0 X0 X0 = u d d' (colour epsilon) and X1 X1 X1 = L H e (weak epsilon) with zero
hypercharge: u(1)^12 charges, twist, H-momentum, A2 class sum mod 3 and D4 class sum in Z2 x Z2.
`pairing` finds one index map pi with X0_i X0_j X0_k and X1_pi(i) X1_pi(j) X1_pi(k) equal in all of
them for the 27 triples that take one d from each half {X0_3,4,5}, {X0_6,7,8}. No choice of vevs
and no abelian symmetry tells such twins apart; only the contraction of a weak adjoint does.
The other 18 u d d and 18 L H e triples have no twin.
`witnesses` repeats the count for the 18 hypercharge readings with k_Y = 10/3 of every shift.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_udd_lhe_pairing.py
"""

import itertools
from collections import Counter

import e6_flat_directions as fd
import exotics as ex

from strings4d import e6_three_three_one as m

V4 = {"0": 0, "v": 1, "s": 2, "c": 3}


def data(key):
    sym, tab = m.load_symmetry(), m.load()
    return fd.build(key), m.right_classes(sym, tab[key], sym["shifts"][key]["h"])


def label(mo, classes, names):
    fs = [mo.fs[mo.name[n]] for n in names]
    cl = [classes[int(n[1])][int(n.split("_")[1])] for n in names]
    d = 0
    for _, x in cl:
        d ^= V4[x]
    return (tuple(sum(f.qi[k] for f in fs) for k in range(12)), sum(f.tw for f in fs),
            tuple(sum(f.r[i] for f in fs) for i in range(3)), sum(c for c, _ in cl) % 3, d)


def triples(mo, d, u):
    k = mo.kinds()
    return [(a, b, c) for a, b in itertools.combinations(k[d], 2) for c in k[u]]


def pairing(key):
    """(map X0 -> X1, number of twin u d d triples, of twin L H e triples, of triples)."""
    mo, classes = data(key)
    k = mo.kinds()
    udd = {t: label(mo, classes, t) for t in triples(mo, "C_d", "C_u")}
    lhe = {frozenset(t): label(mo, classes, t) for t in triples(mo, "W_d", "W_u")}
    twin = {t: x for t, x in udd.items() if x in set(lhe.values())}
    back = sum(x in set(udd.values()) for x in lhe.values())
    for pd in itertools.permutations(k["W_d"]):
        d = dict(zip(k["C_d"], pd, strict=True))
        for pu in itertools.permutations(k["W_u"]):
            f = d | dict(zip(k["C_u"], pu, strict=True))
            if all(lhe[frozenset(map(f.get, t))] == x for t, x in twin.items()):
                return f, len(twin), back, len(udd)
    return None, len(twin), back, len(udd)


def witnesses(key):
    """{(triples, u d d twins, L H e twins): number of hypercharge readings}."""
    sym, tab, out = m.load_symmetry(), m.load()[key], Counter()
    classes = m.right_classes(sym, tab, sym["shifts"][key]["h"])
    for wit in tab["witnesses"]:
        mo = ex.Model(tab, wit, 3)
        u, w = ([label(mo, classes, t) for t in triples(mo, *x)]
                for x in (("C_d", "C_u"), ("W_d", "W_u")))
        out[len(u), sum(x in set(w) for x in u), sum(x in set(u) for x in w)] += 1
    return dict(out)


def main():
    for key in m.load():
        f, n, nl, tot = pairing(key)
        print(key, f"twins: {n} u d d and {nl} L H e of {tot}, map:", f)
        print("   (triples, u d d twins, L H e twins): readings", witnesses(key), flush=True)


if __name__ == "__main__":
    main()
