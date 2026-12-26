# ruff: noqa: E501
"""551D40AD725A character 39 (task 551d-real): generic ranks of the pair-mass blocks on the supports of the real W, by number of vevs (no draw enters: the
matching bound of the allowed entries, and three control seeds that must agree), and the single-term F equations of each support by degree.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE X.pkl OUT.json
"""
import json
import sys

import chosen_551d_descent as cd
import numpy as np
import real_551d as rl
import structure_551d as st

d, m, p = rl.build(sys.argv[1], "Z0", "A0", 10, show=False)
keys = [str(a) for a in d["keys"]]
v0, _, at = rl.stored(d)
ms, x = st.Masses(d), np.asarray(m.x)
res = {}
for name, off in (("the 38 fields of the old point", []), ("(112,0) off: 37 fields", ["(112, 0)"]), ("(69,0), (76,2), (59,2), (27,2) off: 34 fields", rl.FORCED)):
    on = v0 != 0
    for f in off:
        on[at[f]] = False
    row = {"generic rank by block with at most 4, 5, 6, 8 vevs (full rank = every pair massive)": {b: [ms.rank(b, on, k) for k in (4, 5, 6, 8)] for b in ms.bl},
           "matching bound, the same": {b: [ms.bound(b, on, k) for k in (4, 5, 6, 8)] for b in ms.bl}, "shape of the block": {b: [len(ms.bl[b][1]), len(ms.bl[b][2])] for b in ms.bl}}
    for k in (7, 8, 9, 10):
        xs = x[x.sum(1) <= k]
        sg = cd.singles(xs, on)
        row[f"degree {k}: monomials with every field on, single-term equations"] = [int((xs[:, ~on].sum(1) == 0).sum()), [[keys[i], st.mono(keys, xs[t])] for i, t in sg]]
    res[name] = row
    print(name, json.dumps(row), flush=True)
json.dump(res, open(sys.argv[2], "w"), indent=1)
