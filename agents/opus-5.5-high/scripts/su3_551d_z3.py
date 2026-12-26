# ruff: noqa: E501
"""The order-3 R character of 551D40AD725A with one light Q pair (R7424, local-light-pairs @ 1ebf04cd): does the hidden SU(3) stay, and what is W_0? (task 551d-su3)

For every such character with a cubic top: is it trivial on the SU(3) roots, D = 0 with only invariant SU(3)-neutral vevs and rank 12, SU(3) triplet pairs left without a mass by the phases.
W carries phase 1/3, the vevs phase 0: W_0 = 0 and F = 0 on them hold at every degree, exactly.
Needs light_pairs_scan.py of that branch, and an (empty) module other_torsions, in PYTHONPATH. Run: python FILE OUT.json
"""

import json
import sys
from collections import Counter

import a2cubed_filters as fl
import a2cubed_filters_protect as pr
import a2cubed_rank_tests as rt
import light_pairs_scan as lp
import numpy as np
import su3_551d_classes as cl


def main(out):
    v = pr.Vac("551D40AD725A")
    c, r = v.c, v.ru
    s, _ = cl.su3(r)
    lab, flat, inv = cl.labels(r, s), cl.Flat(v, s), np.array([[2, 1], [1, 2]])
    y, g, n = fl.yukawas(rt.Study(c.m.f)), lp.Group(c), Counter()
    for z in g.scan(1):
        name = "+".join(f"{m if m > 1 else ''}{a}" for a, m in z["light"].items() if m)
        if name != "Q" or set(z["ops"]) - {"LLHuHu"} or not lp.top(c, y, z):
            continue
        x, tri, t = z["x"], {}, Counter()
        for a, i in r.neutral.items():
            ph = int(x[c.top[a]])
            if lab[i].any():
                tri.setdefault((a[0], tuple((3 * r.q[i] - lab[i] @ inv @ np.array(s)).tolist())), set()).add(ph)
            t[tuple(lab[i].tolist()), ph] += 1
        on = flat.point([a for a in flat.keys if int(x[c.top[a]]) == 0])
        left = sum(max(0, t[(1, 0), f] - t[(-1, 0), (z["w"] - f) % 3]) for f in range(3))
        n[f"trivial on the SU(3) roots: {all(len(q) == 1 for q in tri.values())}; D = 0 with SU(3) kept: {on is not None}; SU(3) pairs without mass: {left}"] += 1
    print(dict(n))
    with open(out, "w", encoding="utf8") as h:
        json.dump(n, h, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
