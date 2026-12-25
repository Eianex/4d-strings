# ruff: noqa: E501
"""Coefficient of every cubic Q u H_u of B8CDD4279DA2 in units of g (task b8-hidden, point 4).

W = g_st C f1 f2 f3 with canonical fields and g_st = sqrt(2) g (level 2), as in a2cubed_51_check_cubic.py: with two fields in N-odd sectors and one N-even field
whose reversed momentum is o, C = sqrt(2) 2^(-o^2) (1 if o = 0); without N-odd sectors C = (closed images) / sqrt(2)^(moved fields).
Run: python FILE DEFS.json
"""

import json
import sys

import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_set as st
from b8_thresholds import guard

U = 432


def main(defs):
    guard(195)
    with open(defs, encoding="utf8") as fo:
        o, t = json.load(fo)["models"][0]["engine (order of planes, torsion)"]
    f = rf.load(defs, 0, o, t)
    g = ps.Group(f)
    m = st.model(f, g, "B8")
    for c in m.cubic_up():
        ms = [f.mult[g.comp[i][0]] for i in c]
        tw = [x["g"][0] % 2 for x in ms]
        # reversed parts: one representative per weight; the norm is the same for the whole multiplet
        odd = [np.array(next(iter(x["odd"].values()))[0]) for x in ms]
        nrm = [float(v[:22] @ f.lat.gram @ v[:22]) / U**2 + float(v[22:] @ f.mod.gr @ v[22:]) / rf.UR**2 for v in odd]
        if sum(tw) == 2:
            n = nrm[tw.index(0)]
            y = 2 ** (0.5 - n) if n > 1e-9 else 1.0
        else:
            y = None
        print([m.name(i) for i in c], "sectors", [x["g"] for x in ms], "copies", [x["hid"] for x in ms], "norms", np.round(nrm, 5).tolist(), "C", y, "y_t / g", y and y * 2**0.5, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
