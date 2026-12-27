# ruff: noqa: E501
"""All terms X prod(S) of the clean gammas up to K vevs, with the number of twist fields: {gamma: {"S", "X", "terms": [(x, vevs tuple, twist fields)]}} (task twist-phase).
Needs the sister thread programs z4r_e16b_count.py and z4r_e16b_gamma.py on the path. Run: python FILE PHASES.pkl GAMMAS.pkl K OUT.pkl 0,2
"""
import pickle
import sys

import z4r_e16b_count as zc
from z4r_e16b_gamma import load

phases, gam, K, out, which = sys.argv[1:6]
d, fl, act = load(phases)
T = zc.Terms(d, fl)
tw = [f.n[0] % 2 for f in fl.f]
res = {}
for gi, g in enumerate(x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"):
    if str(gi) not in which.split(","):
        continue
    S, X = g["S"], g["X"]
    eq = T.equations(S, X, int(K))
    rows = []
    for x in X:
        for _, ms in sorted(eq[x].items()):
            for m in ms:
                v = tuple(sorted(S[p] for p in m))
                rows.append((x, v, tw[x] + sum(tw[i] for i in v)))
    res[gi] = {"S": S, "X": X, "terms": rows}
    print("gamma", gi, len(rows), flush=True)
pickle.dump(res, open(out, "wb"))
