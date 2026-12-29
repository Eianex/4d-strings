# ruff: noqa: E501, UP031
"""How firm is "broken": the charge part alone, a convex problem, bounds from below the energy of every point neutral under colour (and electromagnetism).

If that bound lies above an energy actually reached, the symmetry is broken whatever other minima exist.  (task review-nosusy, part B)
Run: python FILE INPUT.pkl MASSES.pkl SCAN.json VERDICT.json OUT.json
"""
import json
import pickle
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left
from review_nosusy_slope import String
from review_nosusy_vacuum import Model
from review_nosusy_verdict import charges

inp, mass = pickle.load(open(sys.argv[1], "rb")), pickle.load(open(sys.argv[2], "rb"))
scan = {tuple(o["V"]): o for o in json.load(open(sys.argv[3]))}
rows, L, c = json.load(open(sys.argv[4])), Left("E6E6E6A2A2"), Counter()


class Part:
    def __init__(self, M, keep):
        self.w, self.mu = M.w[keep], M.mu[keep]


for r in rows:
    V = tuple(r["V"])
    if r["kind"] not in ("colour broken", "electromagnetism broken"):
        c[r["kind"], ""] += 1
        continue
    S = String(inp, "E6E6E6A2A2", V)
    M = Model(S, mass[V])
    lows, done = [], {}
    for _, cc, a, Y in charges(L, S, V, scan[V]["sm"]):
        col = np.abs(M.w @ cc.T).max(1) < 1e-3
        for z in ((0,) if r["kind"] == "colour broken" else (1, -1)):
            keep = col if z == 0 else col & (np.abs(M.w @ (Y + z * a / 2)) < 1e-3)
            k = keep.tobytes()
            if k not in done:
                done[k] = Model.bound(Part(M, keep))[0] if (M.mu[keep] < 0).any() else 0.
            lows.append(done[k])
    r["broken for certain"] = bool(min(lows) > r["V full"] + 1e-3)
    r["lower bound of the symmetric points minus energy reached"] = round(min(lows) - r["V full"], 3)
    c[r["kind"], "for certain" if r["broken for certain"] else "by search only"] += 1
print(sorted(c.items()))
print("by search only:", [(r["V"], r["kind"], r["gap"]) for r in rows if r.get("broken for certain") is False])
for r in rows:
    r["V full"], r["V charges"] = round(r["V full"], 6), round(r["V charges"], 6)
with open(sys.argv[5], "w") as f:
    f.write("[\n" + ",\n".join(json.dumps(r) for r in rows) + "\n]\n")
