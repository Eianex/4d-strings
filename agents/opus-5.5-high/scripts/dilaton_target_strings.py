# ruff: noqa: E501, E741
r"""Hidden matter of the stored 1/6 strings whose hidden group has two different simple factors  (task dilaton-target, step 4)

S2 and S4 of sixth-susy: SU(2) x SU(5) x SO(10).  Exact stored spectrum, stored matter parity.  For every set of hidden factors kept whole: is D = 0 solvable with even neutral singlets of that set,
and how much charged matter can never get a mass by the charges (most favourable case, as in hidden_scale_groups).
Run: python FILE OUT.json
"""
import json
import sys

import hidden_scale_groups as H

H.COX.update({"A3": 4, "A4": 5, "A5": 6, "D4": 6, "D5": 8})

if __name__ == "__main__":
    res = {"note": __doc__}
    for d in json.load(open("../data/sixth_susy.json"))["strings"]:
        if d["label"] in ("S2", "S4"):
            res[d["label"]] = o = H.string(d)
            for f in o["factors"]:
                print(d["label"], f)
    json.dump(res, open(sys.argv[1], "w"), indent=0)
