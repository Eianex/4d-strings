# ruff: noqa: E501, E741
r"""Every open model with a cubic top, closed one by one (task w-minus).  For each: which argument closes it, without using D = 0 at one chosen hypercharge.
  27:   the coloured matter that is not a (3,2) is three (3bar,1) and one (3,1) at the family point: H_u + H_d = class of W, for every hypercharge
  D:    the extra weak bosons cannot be broken with D = 0 by any field without colour and weak force, for every hypercharge
  rule: n = 1 in every solution;   class: the whole-number problem (families, all pairs from W, neutral mu) has no solution in any hypercharge of the complete list
Run: python FILE HALL.json OUT.json"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import wminus_break as Bk
import wminus_charges as C
import wminus_class as K
import wminus_flags as W
import wminus_rule as Ru

DATA = Path(__file__).parent.parent / "data" / "wminus_open.json"


def colour(e):
    """(3bar,1) and (3,1) by origin, and whether a (3,2) (3bar,1) (1,2) cubic of any kind exists."""
    w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]
    p, m, tw, f = C.raw(w)
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0]).astype(int)
    n = np.where(tw > 0, m, 1)

    def cnt(h):
        k = (q == h).all(1)
        return (int(n[k & (tw == 0)].sum()), int(n[k & (tw > 0) & (f == 0).all(1)].sum()), int(n[k & (tw > 0) & (f != 0).any(1)].sum()))

    keys = {(tuple(np.rint(6 * x).astype(int)), int(t), *g) for x, t, g in zip(p, tw, f.tolist(), strict=True)}
    top = False
    for i in np.flatnonzero((q == (1, 0, 1)).all(1) & (tw < 2)):
        for j in np.flatnonzero((q == (-1, 0, 0)).all(1) & (tw == tw[i])):
            top |= (tuple(np.rint(-6 * (p[i] + p[j])).astype(int)), int(tw[i]), *((-f[i] - f[j]) % 3).tolist()) in keys
    return w, p, m, tw, cnt((0, 1, 0)), cnt((1, 0, 0)), bool(top)


def stuck(w, p, m, tw):
    """Extra coloured or weak bosons that no field without colour and weak force can break with D = 0."""
    sm = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])
    P = np.rint(3 * p @ Bk.S16.T).astype(int)
    r = qk.fam.e8_roots()
    r = r[(np.rint(r @ w.T).astype(int) % 3 == 0).all(1)]
    ex = np.array([np.abs(sm @ x).max() > 1e-9 and np.linalg.matrix_rank(np.r_[sm, x[None]]) == 4 for x in r])
    U, on, cert = Bk.solve(P[np.abs(p @ sm.T).max(1) < 1e-9], (np.where(tw > 0, 3 * m, 3)[:, None] * P).sum(0))
    if cert is not None:
        return True
    return bool((~np.rint(np.rint(r[ex] @ Bk.S16.T) @ np.linalg.inv(Bk.S16 @ Bk.S16.T) @ U[on].T).astype(int).any(1)).any())


if __name__ == "__main__":
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    H = json.load(open(sys.argv[1]))
    out = []
    for i, e in enumerate(json.load(DATA.open())):
        w, p, m, tw, b, c, top = colour(e)
        rec = {"model": i, "3bar": b, "3": c, "top possible": top}
        if not top:
            rec["closed by"] = "no cubic top for any hypercharge"
        elif (b[0], sum(b[1:])) == (0, 3) and (c[0], sum(c[1:])) == (0, 1):
            rec["closed by"] = "27"
        elif stuck(w, p, m, tw):
            rec["closed by"] = "D"
        else:
            tab = Counter()
            for h in (x for x in H if x["model"] == i):
                d = K.setup(h, sec)
                if 1 in Ru.units(d).values():
                    tab["rule"] += 1
                    continue
                S, _, _ = K.build(d, {"families"})
                S.set("timeout", 90000)
                tab["class: " + str(S.check())] += 1
            rec["closed by"] = dict(tab)
        print(rec, flush=True)
        out.append(rec)
        json.dump(out, open(sys.argv[2], "w"))
