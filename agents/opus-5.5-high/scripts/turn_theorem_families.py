# ruff: noqa: E501, E741
r"""String with the right turn (1/6, 1/6, 1/3), no tachyon, no odd scalar and three complete families: contents recounted from the weights, without the solver  (task turn-theorem).

Run: python FILE SIX.json I J M
"""
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from nosusy_e6_scan import solve, species
from origin22_half import factors
from turn_theorem_all import rotated, splits
from turn_theorem_sixh import Six, spectrum
from turn_theorem_spectrum import LX, TOL

SM = {(3, 2, "1/6"): 3, (-3, 1, "-2/3"): 3, (-3, 1, "1/3"): 3, (1, 2, "-1/2"): 3, (1, 1, "1"): 3}


def solutions(fer, fac, c, w):
    p = np.array([x for _, x in fer])
    J = np.zeros((2, 24))
    J[:, 16:] = np.linalg.svd(LX["E6"].S)[2][6:]
    s = np.vstack([J, *[t for _, t in fac]])
    B = rotated(np.linalg.svd(s)[2][len(s):])
    sol, cut = solve(species(p, c, w, B), len(B), p.sum(0) @ B.T)
    return [(y @ B, F @ B) for y, F in sol], cut


def content(states, c, w, Y):
    """Net content {(colour, weak, Y): number of multiplets} and the split of each by power of the turn; highest weights only."""
    n = {}
    for a, p in states:
        x, z, y = np.round(c @ p).astype(int), int(round(w[0] @ p)), Fr(float(Y @ p)).limit_denominator(36)
        if min(*x, z) < 0:
            continue
        k = {(1, 0): 3, (0, 1): -3, (0, 0): 1}.get(tuple(int(t) for t in x)), z + 1, y
        n.setdefault(k, Counter())[a] += 1
    out = {}
    for k, v in n.items():
        bar = (k[0] if k[0] in (1, None) else -k[0], k[1], -k[2])
        d = sum(v.values()) - sum(n.get(bar, {}).values())
        if d > 0:
            out[k[0], k[1], str(k[2])] = d, dict(v), dict(n.get(bar, {}))
    return out


def fraction(states, c, w, Y):
    """States whose electric charge does not fit their colour."""
    k = 0
    for _, p in states:
        q = float(w[0] @ p) / 2 + float(Y @ p) - 2 * float((c[0] + 2 * c[1]) @ p) / 3
        k += abs(q - round(q)) > 1e-4
    return k


if __name__ == "__main__":
    i = [int(x) for x in sys.argv[2:5]]
    r = next(x for x in json.load(open(sys.argv[1]))["rows"] if x["i"] == i)
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    fer, vec, sca, neu = spectrum(M)
    fac = factors(np.unique(np.round(np.array(vec), 6), axis=0))
    print(r["group"], len(fer), sca, neu)
    sc = [(a, p) for a in range(6) for p, _k, x, b, e in M.states(a, 0) if b and abs(x[0]) < .4 and p.any() and abs(e) < TOL]
    for n, k, c, w in splits(M, fer, fac):
        if n != 3:
            continue
        p = np.array([x for _, x in fer])
        a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
        if ((a == (1, 0)).all(1) & (b == 1)).sum() < ((a == (0, 1)).all(1) & (b == 1)).sum():
            c = c[::-1]
        sol, cut = solutions(fer, fac, c, w)
        print("Q by power", k, "solutions", len(sol), "cut", cut)
        for Y, F in sol:
            C = content(fer, c, w, Y)
            print("  k_Y", round(float(2 * Y @ Y), 5), "free", len(F), "Y", np.round(Y, 4).tolist())
            print("  exactly three families:", {x: v[0] for x, v in C.items()} == SM)
            for x, v in C.items():
                print("    ", x, "net", v[0], "by power", v[1], "mirrors", v[2])
            print("  fractional fermions", fraction(fer, c, w, Y), "scalars", fraction(sc, c, w, Y), "| weak doublet scalars Y = 1/2:", sum(1 for a, q in sc if not np.round(c @ q).any() and round(w[0] @ q) == 1 and abs(abs(Y @ q) - .5) < 1e-4))
