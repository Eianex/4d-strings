# ruff: noqa: E501, E731, UP031
"""Export of definitions only for the review (task review-nosusy): lattice of each component, code words and V of each string.

Nothing about slopes, masses or potentials is taken from here.  Run: python FILE OUT.pkl
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left, comp, lattice, vec

DATA = Path(__file__).resolve().parents[1] / "data"
NAMED = {"M22": (3, 23, 23, 3, 3), "M23": (23, 23, 23, 3, 18), "C": (9, 13, 105, 1, 22), "fall": (0, 17, 47, 9, 20), "13": (13, 24, 137, 0, 23)}


def main(out):
    comps = {}
    for t in ("E6", "E8", "A2"):
        glue = []
        for g in range(3 if t != "E8" else 1):
            x = lattice(t, g)
            glue.append(x[np.argmin((x * x).sum(1))])
        comps[t] = (comp(t)[1], np.array(glue))
    res = {"comps": comps, "lattices": {}}
    lists = {"E6E6E6A2A2": sorted({*NAMED.values(), *(tuple(r["V"]) for r in json.load(open(DATA / "nosusy_half_order3_vacua.json")))}), "E8E8E6": []}
    for n, vs in lists.items():
        L = Left(n)
        res["lattices"][n] = (L.types, L.star, {v: vec(L, v) for v in vs})
    pickle.dump(res, open(out, "wb"))


if __name__ == "__main__":
    main(sys.argv[1])
