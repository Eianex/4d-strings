# ruff: noqa: E501
r"""Content 10, sets that pass the count of F equations at all orders (task relations-2): which masses and which other F equations can exist at any order, by the smallest face of the cone of the vevs.

A term exists at some order only if its label is in the group AND in the cone of the vevs of that face.  This is necessary, not sufficient; the lowest real degree comes from relations2_z4r.lowest up to TOP vevs.
Run: python FILE PHASES.pkl GAMMAS.pkl SETS.pkl OUT.json [TOP]
"""

import json
import pickle
import sys

import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
import relations2_z4r as z4
import z4r_e16b_count as zc
from scipy.optimize import linprog
from z4r_e16b_gamma import load


def face(full, ids, S):
    """Vevs that can appear in a term with the fields IDS, or None if no term exists at any order."""
    t = np.array(pf.W) - sum(full.lab[i] for i in ids)
    c = full.cone(S)
    if not (pf.inside(full.group(S), t) and pf.lp(c, t)):
        return None
    out = []
    for i in range(len(S)):
        u = np.zeros(c.shape[1])
        u[i] = -1
        q = linprog(u, A_eq=c[:33].astype(float), b_eq=t[:33].astype(float), bounds=(0, None), method="highs-ds")
        if q.status == 3 or (q.status == 0 and -q.fun > 1e-7):
            out.append(S[i])
    return out if out and pf.inside(full.group(out), t) else None


def main(phases, gam, sets, out, top="3000"):
    z4.BOUND = float(top)
    d, fl, act = load(phases)
    st = pf.Study(act, pv.Labels(act))
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"][0]
    T, M, rec = zc.Terms(d, fl), zc.Mass(st, g["y"]), []
    for r in pickle.load(open(sets, "rb"))["good"]:
        S, memo = r["on"], {}

        def low(ids, S=S, memo=memo):
            k = tuple(sum(st.full.lab[i] for i in ids).tolist())
            if k not in memo:
                a = face(st.full, ids, S)
                m = z4.lowest(st, T.tensor, list(ids), S, float(top)) if a else None
                memo[k] = "never" if a is None else f"above {top}" if m is None else m[0]
            return memo[k]

        x = {"vevs": S, "equations": r["active"], "excess": r["excess"], "other equations": {int(i): low([i]) for i in g["X"] if i not in r["active"]},
             "masses": {n: sorted({str(low(e)) for row in ent for e in row}) for n, ent, _ in M.blocks}}
        print(x, flush=True)
        rec.append(x)
    json.dump(rec, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
