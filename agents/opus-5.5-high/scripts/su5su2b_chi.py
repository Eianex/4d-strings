"""Can the fourth charge (U(1)_chi) be broken at the string scale while udd stays forbidden?

For every flat of su5su2b_filter.py that breaks the four charges: slopes of W with one single cubic
monomial must vanish term by term (small vevs).  Lists every way to switch fields off, and asks
whether D = 0 can still break the four charges.   Run: python su5su2b_chi.py SHIFT T1,T2 FLATS.json
"""

import itertools
import json
import sys

import numpy as np
import su5su2b_classes as cl
import su5su2b_potential as sp


def main(shift, torsion, path):
    s = cl.String(shift, torsion)
    free = 0
    flats = [r for r in json.load(open(path)) if r["rank"] == 4]
    for r in flats:
        on, pairs = r["on"], set()
        for g in s.gens:
            t = [m for m in sp.monomials(s, on, 2, (g,)) if sp.invariant((*m, g))]
            if len(t) == 1:
                pairs.add(frozenset(t[0]))
        best = 0
        for off in {frozenset(c) for c in itertools.product(*map(sorted, pairs))}:
            keep = sum(1 << i for i, g in enumerate(s.gens) if g in on and g not in off)
            d = s.dflat(keep)
            q = [s.g[i][11:] for i in range(len(s.gens)) if d >> i & 1]
            best = max(best, int(np.linalg.matrix_rank(np.array(q))) if q else 0)
        free += best == 4
        print(r["octets"], r["ten"], len(pairs), "forced products; charges still broken:", best)
    print(shift, len(flats), "flats;", free, "keep the four charges broken")


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), tuple(map(int, a[2].split(","))), a[3])
