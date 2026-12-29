# ruff: noqa: E501, E741
r"""Where the electric charges +-1/2 come from: z = Y + colour centre + weak centre against the lattice, the one-sixth shift h and the order-3 shift s  (task z4r-mothers, step 1)

A state of charge vector p has whole electric charge (colour and hidden confinement apart) if z.p is whole.  z.p is whole or half in every string of k_Y = 5/3; the half can only come from
the invariant lattice I (z.I) or from h, never from s: 3 s lies in I and 3 is odd, so z.s = 1/2 only repeats z.I = 1/2.
Run: python FILE FILTER.json OUT.json
"""
import json
import sys
from collections import Counter

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np
from z4r_build_index import algebra
from z4r_shift_index import roots
from z4r_shift_scan import turn


def main(src, path):
    turn("turn")
    lats, C, rows = list(al.cases().values()), Counter(), []
    for n, r in enumerate(json.load(open(src))["rows"]):
        x = r["sm"][0]
        if x["levels"] != [1, 1] or abs(x["sol"][0]["kY"] - 5 / 3) > 1e-3:
            continue
        lat, h, s, Y = lats[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432, np.array(x["sol"][0]["Y"])
        m = ai.Index(lat, h, s, r["kappa"])
        alg = algebra(lat.euclid(roots(m)))
        q, (a, b), w = lat.euclid(m.net()[0]), alg[x["c"]][2], alg[x["w"]][2][0]
        best = None
        for t in (a + 2 * b, 2 * a + b):                                       # which end is the quark, and the sign of Y
            for sg in (1, -1):
                z = sg * Y + w / 2 + 2 / 3 * t
                I, u = lat.euclid(lat.I.astype(float)) @ z, q @ z
                if np.abs(2 * I - np.round(2 * I)).max() < 1e-4 and np.abs(2 * u - np.round(2 * u)).max() < 1e-4:
                    best = z, I
        if best is None:
            C["charges not in halves"] += 1
            continue
        z, I = best
        half = lambda v: bool(abs(v - round(v)) > .25)                          # noqa: E731
        hh, ss, li = half(float(lat.euclid(h) @ z)), half(float(lat.euclid(s) @ z)), any(half(v) for v in I)
        assert li or not ss, "a half from the order-3 shift alone"
        assert abs(2 * (lat.euclid(3 * s) @ z) - round(2 * float(lat.euclid(3 * s) @ z))) < 1e-4
        k = "one-sixth shift only" if hh and not li else "lattice" if li else "neither"
        C[k, "balanced" if r["pass"] else "not"] += 1
        rows.append([n, r["parent"], k, r["pass"]])
    print(C)
    json.dump({"count": {str(k): v for k, v in C.items()}, "rows": rows}, open(path, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
