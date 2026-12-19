"""core-36 (R710-R715): geometric breaking of the su(6)_1 at the four k_Y = 5/3 points.

Writes tests/data/core36.json (about 30 minutes; the order-3 Wilson-line scan dominates).
Usage: python scripts/core36_geometric.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path

from strings4d import core_thirtysix as c36

RAW = {"D4+E7+E8": Path(__file__).resolve().parents[1] / "tests/data/core30_trinification.json"}
LOCAL = Path("/home/ubuntu/work/4d-strings/local/core32/points")


def main() -> None:
    out: dict = {"points": {}, "kac": {}}
    types = c36.kac_fixed_types()
    out["kac"]["y_clean_sm_classes_order_divides_6"] = [list(map(str, r))
                                                       for r in c36.y_clean_sm_kac(types)]
    out["kac"]["n_classes"] = len(types)
    scans = {}
    for name in c36.POINTS:
        t0 = time.time()
        pt: dict = {"blocks": c36.block_root_counts(name),
                    "fixed_space_pairing": c36.fixed_space_pairing(name), "e8": []}
        raw_path = RAW.get(name, LOCAL / f"bal-{name}.json")
        if raw_path.exists():
            raw = json.loads(raw_path.read_text())
            pt["su6_label_bound"] = c36.su6_label_bound(raw)
            pt["zero_weight_untwisted"] = c36.zero_weight_untwisted(raw)
        for roots in c36.e8_components(name):
            tr = c36.sigma_traces(roots)
            kac = c36.kac_match(tr)
            alg = c36.e8_algebra(roots)
            g0 = c36.algebra_type(alg, alg["fix"])
            e8: dict = {"traces": tr, "kac": kac, "g0": g0}
            key = tuple(kac[0][1:]) if len(kac) == 1 else None
            if key is not None and key not in scans and g0["comps"] and \
                    any(n == 30 for n, _ in g0["comps"]):
                scans[key] = c36.shift_scan(key)
            e8["shift_scan"] = scans.get(key)
            for p in (2, 3):
                if key != c36.KAC_SU6:
                    # the lattice of stable subspaces is too large: pruned exhaustive search
                    e8[f"wilson_search_p{p}"] = c36.wilson_search(alg, p)
                    continue
                ws = c36.wilson_scan(alg, p)
                e8[f"wilson_p{p}"] = {
                    "n": len(ws),
                    "types": sorted({(w["kept"], w["dim"], w["rank"], tuple(map(tuple, w["comps"])))
                                     for w in ws}),
                    "with_su3_su2": [w for w in ws if any(n == 6 for n, _ in w["comps"])
                                     and any(n == 2 for n, _ in w["comps"])],
                    "level1_su3_su2": sum(1 for w in ws if c36.has_level1_su3_su2(w))}
            e8["B3"] = c36.plane_deformations(name, roots, alg, "B3")
            e8["B6_sample"] = c36.plane_deformations(name, roots, alg, "B6", limit=60)
            pt["e8"].append(e8)
        pt["seconds"] = round(time.time() - t0)
        out["points"][name] = pt
        print(name, pt["seconds"], flush=True)
        c36.DATA.write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
