"""Opus B (R5029): Z6-II D_1 = 3 planes of N(E6^4) for every 6A element whose block permutation is
not a 3-cycle (the 3-cycles are front-b-39, R1982: no D_1 = 3). Uses the front_b39 machinery
(code automorphisms x Weyl classes with the 6A frame shape, rootless A2(2) planes with H1).

Writes tests/data/opus_b_e6_scan.json. About 11 minutes on one CPU.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from strings4d import front_b37 as f37
from strings4d import front_b39 as f39
from strings4d import front_b43 as fb
from strings4d.niemeier_completion import GluedModelNiemeier

OUT = Path(__file__).resolve().parents[1] / "tests" / "data" / "opus_b_e6_scan.json"


def main() -> None:
    auts = f39.code_automorphisms("E6^4")
    shapes = Counter(tuple(f37.cycle_shape(list(s))) for s, _ in auts)
    elements = Counter()
    d1_three = Counter()
    for sig, diag in auts:
        shape = tuple(f37.cycle_shape(list(sig)))
        if shape == (1, 3):
            continue
        for w, _ in f39.six_a_elements("E6^4", sig, diag):
            det_s, _, good = f39.d1_three_h1_planes("E6^4", w)
            elements[str(shape)] += 1
            if not good:
                continue
            m = GluedModelNiemeier("E6^4", *good[0], w)
            _, gs = fb.fixed_lattice(m)
            key = (str(shape), int(gs.det()), len(fb._vecs_of_norm(gs, 2)),
                   fb.model_glue(m)["type"])
            d1_three["|".join(map(str, key))] += 1
    OUT.write_text(json.dumps({
        "code_automorphisms": {str(k): v for k, v in shapes.items()},
        "elements_without_3_cycle": dict(elements),
        "d1_three_h1": dict(d1_three),
    }, indent=1, sort_keys=True), encoding="utf-8")


if __name__ == "__main__":
    main()
