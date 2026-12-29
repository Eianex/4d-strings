"""Dimension-5 decay (10 10 10 5b) in every protected flat: which light families may take part.

Relation, exact for any symmetry that commutes with SU(5): top 2a + h = w, bottom a + f + h' = w and
a mass term h + h' = w give 3a + f = w, so 10 10 10 5b of the same family classes is allowed.
Run: python su5su2b_five.py SHIFT T1,T2 FLATS.json
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import su5su2b_classes as cl


def main(shift, torsion, path):
    s = cl.String(shift, torsion)
    out = Counter()
    for r in json.load(open(path)):
        b = cl.START
        for x in r["on"]:
            b = cl.insert(b, s.row[x])
        z = s.look(b)
        ten = [a for a, n in z["ten"].items() if n > 0]
        five = [a for a, n in z["five"].items() if n > 0]

        def ok(*c, b=b):
            v = cl.W - np.sum(c, axis=0)
            return not cl.reduce(b, [v]).any()

        # SU(5) forbids three equal 10 in 10 10 10 5b, so only classes with room count
        four = [
            (sorted((i, j, k)), m)
            for (i, x), (j, y), (k, t) in itertools.combinations_with_replacement(enumerate(ten), 3)
            for m, f in enumerate(five)
            if ok(x, y, t, f) and (len({i, j, k}) > 1 or z["ten"][x] > 1)
        ]
        higgs = z["higgs"]
        pairs = [
            sorted((i, j))
            for h in higgs[:1]
            for i, x in enumerate(ten)
            for j, y in enumerate(ten)
            if i <= j and ok(h, x, y)
        ]
        out[r["rank"], r["octets"], tuple(r["ten"]), len(four), len(higgs), str(pairs)] += 1
    print(
        shift, "(charges broken, octets, light 10, allowed 10 10 10 5b, Higgs classes, top pairs)"
    )
    for k, n in sorted(out.items()):
        print("  ", k, n)


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), tuple(map(int, a[2].split(","))), a[3])
