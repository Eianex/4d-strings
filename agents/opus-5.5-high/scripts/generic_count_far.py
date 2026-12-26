# ruff: noqa: E501
"""What is allowed at any degree on a set, with positive powers of the vevs only: least number of vevs of every light Yukawa and of the couplings of dimension 5 (task generic-count).

The number is the lower bound of a linear programme on the gauge charges; None = never.  Fields are counted in light classes, so mixing with heavy copies is not resolved.
Run: python FILE LABELS.pkl SETS.json KEY H:L|-
"""

import itertools
import json
import sys

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_matter import rank
from generic_count_sets import Count


def main(labels, sets, key, pair="-"):
    ct = Count(Model(labels))
    m, c, rng = ct.m, ct.m.c, np.random.default_rng(0)
    names = json.load(open(sets))[key]
    on = [list(ct.neu).index(c.name.index(n)) for n in names]
    b = m.lattice(ct.neu[on])
    red = lambda v: reduce(b, v)  # noqa: E731
    _, light = ct.massless(b)
    t, memo = red(m.t), {}
    hc = list(light["H"])[0] if pair == "-" else red(m.x[c.name.index(pair.split(":")[0])])
    dc = red(m.t - np.array(hc))
    st = {k: [j for j, z in enumerate(m.type) if z == k] for k in "QudeLH"}

    def need(*f):
        if red(sum(m.x[j] for j in f)) != t:
            return None
        q = tuple(sum(m.gauge[j] for j in f).tolist())
        if q not in memo:
            memo[q] = ct.vevs(on, q)
        return memo[q]

    fl = {k: [j for j in st[k] if red(m.x[j]) in light[k]] for k in "Qude"} | {"H": [j for j in st["H"] if red(m.x[j]) == hc]}
    print(key, "H_u", [c.name[j] for j in fl["H"]], "| light classes", {k: list(light[k].values()) for k in "QudeL"})
    # with a tuned pair H_d is its partner; a light H_u without partner leaves four light L: each class of them can be H_d
    for d in [dc] if pair != "-" or dc in light["L"] else list(light["L"]):
        lep = [v for v in light["L"] if v != d or (light["L"][v] > 1 and pair == "-")]
        fl["D"], fl["L"] = [j for j in st["L"] if red(m.x[j]) == d], [j for j in st["L"] if red(m.x[j]) in lep]
        print("  H_d in the class of", [c.name[j] for j in fl["D"]], "" if d == dc else f"(light copies {light['L'][d]}; the mass term with H_u is forbidden)")
        for tag, (x, y, h) in {"up": "QuH", "down": "QdD", "leptons": "LeD"}.items():
            a = [[min((z for w in fl[h] if (z := need(i, j, w)) is not None), default=None) for j in fl[y]] for i in fl[x]]
            lv = sorted({z for r in a for z in r if z is not None})
            # upper bound of the rank: at most three light copies
            r = {z: min(3, rank(np.array([[rng.normal() if w is not None and w <= z else 0 for w in r] for r in a]))) for z in lv}
            print("    ", tag, "largest rank by least number of vevs", {z: k for i, (z, k) in enumerate(r.items()) if not i or k > list(r.values())[i - 1]})
        o = {}
        for tag, ty in {"QdL": "QdL", "LLe": "LLe", "udd": "udd", "L H_u": "LH", "QQQL": "QQQL", "uude": "uude", "L H_u L H_u": "LLHH"}.items():
            n = [z for f in {tuple(sorted(f)) for f in itertools.product(*[fl[k] for k in ty])} if (z := need(*f)) is not None]
            o[tag] = min(n) if n else "never"
        print("     from how many vevs:", o)


if __name__ == "__main__":
    main(*sys.argv[1:])
