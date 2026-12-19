"""Front A-23 census (R2060, R2064, R2065): the exact Z6 x Z3 models of MODEL_A and of the first
12 sampled Wilson lines (front_a23.sample_lines, seed 1), one JSON row per model: Y-blind doublet
index, minimal k_Y with integral Q + t/3 (whole lattice; massless states; colourless massless
states; anomaly-free or not), SM content and U(1) breaking for the cheapest anomaly-free Y.

About one minute per model with one CPU (the exact engine). Usage:
    PYTHONPATH=src python scripts/front_a23_census.py [count] > census.jsonl
"""
import json
import sys

import numpy as np

from strings4d import front_a18 as G
from strings4d import front_a21 as W
from strings4d import front_a23 as H


def row(key, wm, e, s, fr, kb):
    out = {"key": key, "A2_x9": round(float(wm.av @ wm.av) * 9),
           "doublet_index": H.doublet_index(wm.net, fr), "n_u1": int(wm.grp.u1.shape[0]),
           "k_lattice": str(H.lattice_hypercharge(fr, kb, wm.av, s.v, wm.rts)["k_y"])}
    for af in (False, True):
        r = H.minimal_hypercharge(wm, fr, kb, "all", af)
        out[f"k_massless_af{int(af)}"] = str(r["k_y"])
        out[f"k_colourless_af{int(af)}"] = str(
            H.minimal_hypercharge(wm, fr, kb, "colourless", af)["k_y"])
    y = H.minimal_hypercharge(wm, fr, kb, "all", True)["ys"][0]
    out["three_families"] = H.sm_count(wm, fr, y) == G.FAMILIES
    out["fractional_colourless"] = H.fractional_colourless(wm, fr, y)
    br = H.u1_breaking(wm, fr, y)
    out["u1_breaking"] = {k: (bool(v) if isinstance(v, (bool, np.bool_)) else int(v))
                          for k, v in br.items()}
    yh = y - fr.y5
    out["y_h_norm_by_e8"] = [round(float(yh[lo:hi] @ yh[lo:hi]), 6) for lo, hi in e.blocks]
    return out


def main(count: int = 12):
    e, a, s, grp, fr = H.base()
    kb = W.left_lattice(e)
    lines = [("A", np.array([float(x) for x in W.MODEL_A]))]
    lines += [(f"L{i}", v) for i, v in enumerate(H.sample_lines(e, s, fr, kb, count, seed=1))]
    for key, av in lines:
        wm = H.build(e, a, av, key)
        print(json.dumps(row(key, wm, e, s, fr, kb)), flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
