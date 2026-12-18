#!/usr/bin/env python3
"""Front B-39 census (R1982): the three possible homes of an index-6 SU(3) (R1981).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-39.md. About 2 min on one core.

For N(E6^4) and N(A5^4 D4): every code automorphism (permutation of components times diagram
automorphisms, preserving the glue code) with a 3-cycle; for N(D4^6): every one with a 2-cycle whose
monodromy is an order-3 diagram automorphism (triality). For each, every choice of W-conjugacy
class of the cycle monodromies with total frame shape 1^2 2^2 3^2 6^2, and on each element the
rootless A2(2) planes of N^w, how many have det I = 1728 (D_1 = 3) and how many of those pass H1.

Writes tests/data/front_b39_colour_census.json.
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import front_b37 as f37  # noqa: E402
from strings4d import front_b39 as f  # noqa: E402


def _outer_order_three(sig, ds):
    for cyc in f37.cycles(list(sig)):
        mu = f.monodromy(sig, ds, cyc)
        if len(cyc) == 2 and not np.array_equal(mu, np.eye(4)) and \
                np.array_equal(np.linalg.matrix_power(mu, 3), np.eye(4)):
            return True
    return False


def run(name, shape_filter, extra=None):
    rows, seen = [], set()
    autos = f.code_automorphisms(name, shape_filter)
    for sig, ds in autos:
        if extra and not extra(sig, ds):
            continue
        for w, desc in f.six_a_elements(name, sig, ds):
            det_s, cnt, good = f.d1_three_h1_planes(name, w)
            outer = tuple(sorted((len(c), tuple(int(np.argmax(r)) for r in f.monodromy(sig, ds, c))
                                  != tuple(range(len(ds[c[0]])))) for c in f37.cycles(list(sig))))
            key = (f37.cycle_shape(list(sig)), desc, outer, det_s, tuple(sorted(cnt.items())),
                   len(good))
            if key in seen:
                continue
            seen.add(key)
            rows.append({"sigma": list(sig), "diagrams": [list(d) for d in ds],
                         "blocks": [[ln, list(e)] for ln, e in desc],
                         "cycle_outer": [list(x) for x in outer], "det_S": det_s,
                         "planes": {str(k): v for k, v in sorted(cnt.items())},
                         "d1_three": cnt.get(1728, 0), "d1_three_h1": len(good)})
            print(name, rows[-1], flush=True)
    return {"code_automorphisms": len(autos), "rows": rows}


if __name__ == "__main__":
    data = {
        "E6^4": run("E6^4", lambda s: 3 in s),
        "A5^4D4": run("A5^4D4", lambda s: 3 in s),
        "D4^6": run("D4^6", lambda s: s in ((1, 1, 2, 2), (1, 1, 1, 1, 2)), _outer_order_three),
    }
    data["summary"] = {k: Counter(r["d1_three_h1"] > 0 for r in v["rows"]).most_common()
                       for k, v in data.items()}
    path = ROOT / "tests" / "data" / "front_b39_colour_census.json"
    path.write_text(json.dumps(data, indent=1, default=str) + "\n")
    print(json.dumps(data["summary"]))
