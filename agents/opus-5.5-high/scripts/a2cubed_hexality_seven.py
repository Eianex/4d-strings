# ruff: noqa: E501
"""Content 7: the U(1) that D = 0 leaves in its four hexality sets (task hexality). Is it B - L, and what could break it?

Charges X of the U(1), normalised to be the smallest integers, modulo hypercharge (T3R = (-u + d + e side) / ...: printed on the families).
Prints X against the phase of the parity and of the triality for every neutral field, the exact D = 0 point and the group left.
Run: python FILE DEFINITIONS.json CHECK.jsonl SCAN.jsonl
"""

import json
import sys
from collections import Counter

import a2cubed_hexality_scan as hs
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np

NAME = {ps.Q: "Q", ps.U: "u", ps.D: "d", ps.L: "L", ps.E: "e", ps.HU: "H_u", ps.ONE: "neutral"}


def main(defs, check, scan):
    found = next(json.loads(x) for x in open(scan, encoding="utf8") if json.loads(x)["row"] == 7)["hexality"]["found"]
    o, t, _ = ps.rows(check)[7]
    g = ps.Group(rf.load(defs, 7, o, t))
    fl, m = hs.Flat(g), len(g.div)
    for z in found:
        if z["D"] != "possible":
            continue
        c6 = np.array(z["chi6"], dtype=object)
        on = g.even([(c6 % 2, 2), (c6 * 2 % 3, 3)])
        on2 = [i for i in range(len(g.s)) if sum(int(a) * int(b) for a, b in zip(g.co[g.s[i]], c6, strict=True)) % 6 == 0]
        assert on == on2
        p = fl.look(on)[1]
        rel = [[int(v) for v in g.co[g.s[i]]] for i in p] + [[d * (i == j) for j in range(m)] for i, d in enumerate(g.div) if d]
        d, v = ps.smith(rel, m)
        v = np.array(v, dtype=object)
        free, tor = [k for k in range(m) if d[k] == 0], [k for k in range(m) if d[k] > 1]
        x = g.co @ v[:, free[0]]
        six = [int(sum(int(a) * int(b) for a, b in zip(r, c6, strict=True))) % 6 for r in g.co]
        print("chi6", z["chi6"], "invariant", len(on), "| finite part left", [d[k] for k in tor])
        for ty in (ps.Q, ps.U, ps.D, ps.E, ps.L, ps.HU, ps.ONE):
            print("  ", NAME[ty], "(X, phase / 6): number", dict(sorted(Counter((int(x[i]), six[i]) for i in g.set[ty]).items())))
        s = pv.point(g, on)
        print("   one component of each hidden multiplet: vevs", s and len(s), "roots left", s and pv.roots_left(g, s), "| roots annihilated by the Cartan support", pv.roots_left(g, p))


if __name__ == "__main__":
    main(*sys.argv[1:])
