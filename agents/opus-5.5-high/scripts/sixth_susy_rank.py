# ruff: noqa: E501, E741
r"""First-order ranks inside every matter parity, with the exact signs, and the shorter list  (task sixth-susy, steps 2 and 3)

For every string of the parity list: over the parities with D = 0 and every extra pair massive to all orders, the ranks (up, down, lepton) of the three-field matrices between odd matter and even doublets, generic Higgs direction.
Run: python FILE TAG PARITY.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import parities
from sixth_susy_signs import Cocycle, invariance
from sixth_susy_yukawa import Model

if __name__ == "__main__":
    out, tot, worst = [], Counter(), 0
    for d in json.load(open(sys.argv[2])):
        good = [m for m in d["models"] if not m["never massive"]]
        if not good:
            continue
        M = Model(sys.argv[1], d["V"], d["c"], d["w"], d["Y"])
        C = Cocycle(M)
        worst = max(worst, invariance(M, C, 3)[0])
        _, X, _ = parities(M)
        for m in good:
            odd = (X @ np.array(m["z"]) % 2).astype(bool)
            m["cubic"] = cubic_ranks(M, odd, C)
        r = Counter(tuple(m["cubic"][k][0] for k in ("up", "down", "lepton")) for m in good)
        tot.update(r.keys())
        out.append({k: v for k, v in d.items() if k != "models"} | {"ranks": sorted((list(k), v) for k, v in r.items()), "models": good})
    json.dump(out, open(sys.argv[3], "w"))
    print(len(out), "largest violation of the gauge identities", worst, "strings by ranks (up, down, lepton):", sorted(tot.items()))
