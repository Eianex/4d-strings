# ruff: noqa: E501
r"""The test of m13_nogo.py as one mixed integer programme, for every class of proton Z3 (B + L - 2Y with net N = 3, baryon triality) of a content (task m13).

Unknowns: y_i (field on), p_i = |x_i|^2 <= y_i in string units.  D = 0 in the Cartan charges; every F_j has no cubic monomial on, or two or more.  "No" excludes every zero of D and of the cubic F at general
nonzero coefficients with vevs up to 1; "yes" is only a support, not a vacuum (no quartics, no masses).
Run: python FILE OUT.json LABELS.pkl ...
"""

import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model
from generic_count_sets import Count
from m13_nogo import cubics, feeds
from scipy.optimize import Bounds, LinearConstraint, milp

FI = 1 / (48 * np.pi**2)


def support(q, d, pos, w, seconds=120):
    """(status, positions with p > 0).  q: charges of every neutral component, d: right side of D = 0, both in string units."""
    n, var, rows, prod = len(pos), 2 * len(pos), [], {}
    at = {i: k for k, i in enumerate(pos)}
    for v in feeds(w).values():
        v = [tuple(at[i] for i in s) for s in v if all(i in at for i in s)]
        for t in v:
            if t not in prod and len(v) > 1:
                prod[t] = var
                var += 1
        for s in v:
            rows.append(([*((i, 1) for i in s), *((prod[t], -1) for t in v if t != s)], -np.inf, len(s) - 1))
    for s, v in prod.items():
        rows += [([(v, 1), (i, -1)], -np.inf, 0) for i in s]
    rows += [([(n + i, 1), (i, -1)], -np.inf, 0) for i in range(n)]
    for c, r in zip(q[pos].T, d, strict=True):
        if np.abs(c).max() > 1e-12 or abs(r) > 1e-12:
            rows.append(([(n + i, c[i]) for i in range(n)], r, r))
    R, C, V = zip(*((k, v, x) for k, (it, _, _) in enumerate(rows) for v, x in it), strict=True)
    a = sp.csr_matrix((V, (R, C)), shape=(len(rows), var))
    integ = np.ones(var)
    integ[n : 2 * n] = 0
    s = milp(np.r_[np.zeros(n), np.ones(n), np.zeros(var - 2 * n)], constraints=LinearConstraint(a, [r[1] for r in rows], [r[2] for r in rows]), integrality=integ, bounds=Bounds(0, 1), options={"time_limit": seconds})
    return {0: "yes", 1: "time", 2: "no"}.get(s.status, "?") if s.x is None or s.status else "yes", None if s.x is None else [pos[i] for i in range(n) if s.x[n + i] > 1e-9]


def main(out, *labels):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    for f in labels:
        base = Count(Model(f, 0))
        ch, u = base.m.d["chars"], float(base.m.d["U"])
        q, d = base.m.c.q[base.neu].astype(float) / u, -np.array(base.m.d["trace"], float) / u * FI
        memo, rows = {}, []
        for z in base.m.d["classes"]:
            if z["order"] != 3 or (z["symmetry"] == "B+L-2Y" and z["net N"] != 3) or not z["flat"]:
                continue
            ph = ch[z["first"]]["field"]
            pos = tuple(i for i, j in enumerate(base.neu) if ph[j] == 0)
            if pos not in memo:
                w = cubics(base, list(pos))
                memo[pos] = (len(w), *support(q, d, list(pos), w))
            c, st, on = memo[pos]
            rows.append({"symmetry": z["symmetry"], "net N": z["net N"], "characters": z["characters"], "invariant": len(pos), "cubics": c, "D and cubic F": st, "support": on and [base.m.c.name[base.neu[i]] for i in on]})
        key = Path(f).stem
        res[key] = rows
        print(key, [(r["symmetry"][:3], r["characters"], r["invariant"], r["cubics"], r["D and cubic F"], r["support"] and len(r["support"])) for r in rows], flush=True)
        p.write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
