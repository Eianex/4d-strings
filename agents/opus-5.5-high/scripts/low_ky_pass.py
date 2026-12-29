# ruff: noqa: E501, E741
r"""First pass over every string with k_Y < 5/3 (isolated hypercharges and shortest points of the families): D = 0, pairs without a mass at any order, forces  (task low-ky, step 4)

No hidden group is asked to stay whole and no fractional charge is asked to be confined: every neutral field may be on.  So 'never massive' is a lower bound for any vacuum of the string.
Run: python low_ky_pass.py a2|d4|a5 SCAN OUT.json
"""
import json
import sys

import numpy as np
from low_ky_points import read
from sixth_lattices_forces import MS
from sixth_lattices_tests import NAMES, hidden, model
from sixth_susy_vacuum import Vac, forces


def fractional(M):
    q = M.P @ M.w[0] / 2 + M.P @ M.Y - 2 * M.P @ (M.c[0] + 2 * M.c[1]) / 3
    return np.abs(q - np.round(q)) > 1e-3


def left(v):
    """(U(1)s left besides Y, those that act on the known matter or its Higgs fields).  Unbroken non-abelian roots are taken out; a U(1) mixed with a broken hidden group counts."""
    M, on = v.M, v.p[v.i]
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    assert len(B) == 22
    free = [r for r in M.g if np.abs(on @ r).max() < 1e-6]
    K = np.vstack([M.c, M.w, M.Y[None], on, *([np.array(free)] if free else [])]) @ B.T
    s = np.linalg.svd(K)
    k = s[2][int((s[1] > 1e-6).sum()):] @ B
    a = M.at
    I = np.concatenate([a[x] for x in ("Q+", "u", "d", "e", "L-", "Hu-", "L+")])
    T = M.P[I] @ k.T - np.outer(M.P[I] @ M.Y, np.linalg.pinv((M.P[a["Q+"][:1]] @ M.Y)[None]) @ (M.P[a["Q+"][:1]] @ k.T)) if len(k) else np.zeros((1, 1))
    return len(k), int(np.linalg.matrix_rank(T, tol=1e-6))


if __name__ == "__main__":
    res, seen = [], set()
    for r in read(sys.argv[2]):
        k = (r["V"], r["c"], r["w"], tuple(np.round(r["y"], 5)))
        if k in seen:
            continue
        seen.add(k)
        M = model(sys.argv[1], r)
        o = {x: r[x] for x in ("V", "c", "w", "kY", *NAMES)} | {"y": r["y"].tolist(), "free": len(r["F"]), "hidden": hidden(M)}
        v = Vac(M, [])
        o["D = 0"] = bool(len(v.p) and v.solvable())
        if o["D = 0"]:
            v.prepare()
            p = v.pairs()
            o |= {"pairs": p, "never massive": float(sum(x[3] for x in p)), "quarks massive": v.quarks()}
            o["U(1) left"], o["on known matter"] = left(v)
            f = [forces(o["kY"], [(*x[:3], 0) for x in p], susy=s, err=.5, grid=np.arange(4, 40, 1.)) for s in MS]
            o["misses"], o["x"] = [round(x["least error"][0], 2) for x in f], [x["range"] for x in f]
        res.append(o)
        print(round(o["kY"], 4), o["free"], o["V"], o["w"], o["hidden"], [o[x] for x in ("Qb", "xu", "xd", "xe", "Hu", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose")], {x: o.get(x) for x in ("D = 0", "never massive", "quarks massive", "U(1) left", "on known matter", "x")}, [x for x in o.get("pairs", []) if x[3]][:5], flush=True)
        json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
