# ruff: noqa: E501, E741
r"""Matter parities under which NO extra d pair is even: then no d pair can carry Q Q Q L or u u d e, with no U(1) X at all  (task guarded-build, step 3)

Q Q ~d and Q L d need an even d pair (Q, L odd).  For every string: parities with a cubic top; least number of even d pairs; D = 0; U(1)s left; pairs without a mass; Majorana.
Run: python FILE OUT.json ROWS.json [indices | all] [largest number of even d pairs, 0]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from b_plus_l_search import left, load, lost
from forces_filter_parity import neutrinos
from sixth_susy_parity import Even, parities, species


def study(r, most=0, keep=60):
    M = load(r)
    a, c, out = M.at, Counter(), []
    _, X, Z = parities(M)
    c["parities"] = len(Z)
    if not len(Z):
        return c, out
    F = X % 2
    tc = [(a["Q+"][i], a["u"][j], a["Hu-"][h]) for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    S = [(nm, float(y), I, J) for nm, y, I, J in species(M)]
    I, J = next((I, J) for nm, y, I, J in S if (nm, y) == ("(3,1)", -2.))
    O = (Z @ F.T % 2).astype(bool)
    top = np.zeros(len(Z), bool)
    for i, j, h in tc:
        top |= O[:, i] & O[:, j] & ~O[:, h]
    n = (~O[:, I]).sum(1)                                              # even ~d-like; net families are odd, so even ones come in pairs
    n = np.maximum(n, (~O[:, J]).sum(1))
    c["cubic top"] = int(top.sum())
    if not top.any():
        return c, out
    c["least even d pairs"] = int(n[top].min())
    fam, seen, memo = np.concatenate([a["N"], *[a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]]), set(), {}
    for t in np.flatnonzero(top & (n <= most)):
        odd = O[t]
        if (k := odd[fam].tobytes()) in seen:
            continue
        seen.add(k)
        c["no even d pair, different"] += 1
        if (k := odd[a["N"]].tobytes()) not in memo:
            v = Even(M, odd, [])
            memo[k] = (v.prepare(), left(v)) if len(v.p) and v.solvable() else None
        if memo[k] is None:
            continue
        v, u = memo[k]
        c["D = 0"] += 1
        c["no U(1) left"] += not u
        if u:
            continue
        l = lost(v, odd)
        c["every pair massive"] += not l
        c["and Majorana"] += (not l) and neutrinos(v, odd) >= 2
        if len(out) < keep:
            out.append({"z": Z[t].tolist(), "never massive": [list(map(float, x[1:])) + [x[0]] for x in l], "Majorana": int(neutrinos(v, odd))})
    return c, out


if __name__ == "__main__":
    D, t0, res, tot = json.load(open(sys.argv[2]))["rows"], time.time(), [], Counter()
    for i in range(len(D)) if len(sys.argv) < 4 or sys.argv[3] == "all" else map(int, sys.argv[3].split(",")):
        c, o = study(D[i], int(sys.argv[4]) if len(sys.argv) > 4 else 0)
        res.append({"row": i, "V": D[i].get("V", D[i].get("l")), "kY": D[i]["kY"], "counts": dict(c), "parities": o})
        tot["strings"] += 1
        for k in ("parities", "cubic top", "no even d pair, different", "D = 0", "no U(1) left", "every pair massive", "and Majorana"):
            tot[k] += bool(c.get(k))
        if c.get("D = 0"):
            print(i, D[i]["list"], D[i].get("V", D[i].get("l")), round(D[i]["kY"], 3), D[i]["extra [Q, u, d, H, e]"], sum(D[i]["fractional pairs"].values()), "{:.0e}".format(D[i]["forces"]["largest m_S"]), dict(c), min((sum(x[1] for x in p["never massive"]) for p in o), default=None), round(time.time() - t0), flush=True)
        json.dump({"count": dict(tot), "rows": res}, open(sys.argv[1], "w"), separators=(",", ":"), default=int)
    print(dict(tot), round(time.time() - t0), "s")
