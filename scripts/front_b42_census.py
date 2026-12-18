#!/usr/bin/env python3
"""Front B-42 census (R2040, R2041): colour plus a second index-6 source in N(D4^6).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-42.md. About 6 min on one core.

1. The code group of N(D4^6): every (permutation, diagram automorphisms) preserving the hexacode
   glue, by cycle shape and monodromy orders.
2. The elements with a triality 2-cycle (the colour source of R1981): their 6A elements (all
   Weyl classes of the monodromies, front_b39.six_a_elements) and, for each, the rootless A2(2)
   planes by det I and the number with D_1 = 3 and H1.
3. For the canonical 1 2 3 element: every plane, H1, the chiral shift cosets and the surviving
   gauge roots (by c^2) in each.

Writes tests/data/front_b42_census.json.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import front_b25 as f25  # noqa: E402
from strings4d import front_b37 as f37  # noqa: E402
from strings4d import front_b39 as f39  # noqa: E402
from strings4d import front_b42 as f  # noqa: E402
from strings4d.niemeier_completion import GluedModelNiemeier  # noqa: E402


def main():
    autos = f39.code_automorphisms("D4^6")
    shapes = Counter(f"{f37.cycle_shape(list(s))} {f.monodromy_orders(s, d)}" for s, d in autos)
    tri = {}
    for sig, ds in autos:
        if not f.has_triality_two_cycle(sig, ds):
            continue
        key = str(f37.cycle_shape(list(sig)))
        row = tri.setdefault(key, {"automorphisms": 0, "six_a": 0, "planes": Counter(),
                                   "d1_three_h1": 0})
        row["automorphisms"] += 1
        for w, _ in f39.six_a_elements("D4^6", sig, ds):
            row["six_a"] += 1
            _, cnt, good = f39.d1_three_h1_planes("D4^6", w)
            row["planes"][str(tuple(sorted(cnt.items())))] += 1
            row["d1_three_h1"] += len(good)
        print(key, row, flush=True)
    w = f.b3_element()
    det_s, cnt, reps = f.b3_planes()
    planes = []
    for d, pl in sorted(reps.items()):
        for u, v in pl:
            h1 = f37.h1_holds("D4^6", u, v, w)
            row = {"det_I": d, "D1": str(f37.d1_from_det_i(d)), "H1": h1,
                   "u": [str(x) for x in u], "v": [str(x) for x in v]}
            if h1:
                m = GluedModelNiemeier("D4^6", u, v, w)
                sh = f25.chiral_shifts(m)
                gc = Counter(str(sorted((str(k), n) for k, n in
                                        f.gauge_content(f39.survival(m, a)).items()))
                             for a in sh.values())
                row.update({"chiral_cosets": len(sh), "gauge_roots": dict(gc)})
            planes.append(row)
            print(row, flush=True)
    data = {"code_group_order": len(autos), "shapes": dict(shapes),
            "triality_two_cycle": {k: {**v, "planes": dict(v["planes"])} for k, v in tri.items()},
            "b3_element": {"det_S": det_s, "planes": {str(k): n for k, n in cnt.items()},
                           "plane_rows": planes}}
    path = ROOT / "tests" / "data" / "front_b42_census.json"
    path.write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    main()
