# ruff: noqa: E501
"""Products of W among the neutral fields that the proton Z3 leaves invariant, by degree, and products of the masses of the pairs by number of vevs (task m13).
Run: python FILE LABELS.pkl TERMS.pkl MASSES.pkl DEGREE VEVS"""

import pickle
import sys
import time

import controlled_sets_classes as cc
from m13_support import model


def main(labels, terms, masses, degree, vevs):
    t0, ct = time.time(), model(labels)
    c = cc.every(ct.m.c, ct)
    nm, w = [c.name[j] for j in ct.neu], {}
    for k in range(3, int(degree) + 1):
        w[k] = [tuple(map(int, r)) for r in c.terms([], k)]
        print("degree", k, len(w[k]), f"{time.time() - t0:.0f} s", flush=True)
        if len(w[k]) < 8:
            print("   ", [" ".join(nm[i] for i in r) for r in w[k]])
        with open(terms, "wb") as h:
            pickle.dump((nm, {a: b for a, b in w.items() if b}), h)
    tb = cc.Tables(ct, int(vevs), 0)
    with open(masses, "wb") as h:
        pickle.dump(tb.mass, h)
    every = cc.bits(range(len(nm)))
    print("pairs without mass by vevs, every field on", {k: cc.ceiling(tb, every, k) for k in range(int(vevs) + 1)}, f"{time.time() - t0:.0f} s")
    for k, (n, m, _, t) in tb.mass.items():
        print(k, *[[min(z[0] for z in t[i, j]) if (i, j) in t else "." for j in range(m)] for i in range(n)], sep="\n   ")


if __name__ == "__main__":
    main(*sys.argv[1:])
