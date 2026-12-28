# ruff: noqa: E501, E741
r"""Estimated one-loop slope along flat directions for every tachyon-free string of nosusy_z3_class  (task nosusy-z3).

The D part of the mass, q.T with one T for all scalars, cancels on every D-flat direction, so the slope is the mean of the smooth parts, estimated as A S + B from the count S of
nosusy_z3_count.  For each different spectrum: S of every multiplet, and the smallest mean of S over sets of multiplets whose U(1) charges can cancel (linear program).  The condition is relaxed:
non-abelian D-terms and F-terms are ignored, so a positive minimum is safe and a negative one is only a warning.
Run: python FILE ALL.json OUT.json
"""
import json
import sys

import numpy as np
from nosusy_z3_count import K
from nosusy_z3_masses import lift
from nosusy_z3_model import Model
from scipy.optimize import linprog


def multiplets(st):
    """[(charges q, R)]: highest weights with sum r = 1, one for each different (sector, q)."""
    a, q, R = st["sc"]
    roots = st["roots"]
    pos = roots[roots @ np.random.default_rng(8).normal(size=25) > 0]
    k = (R[:, 1:4].sum(1) > 0) & ~(q @ pos.T < -1e-4).any(1)
    x = np.c_[a, np.round(q, 4)][k] + 0.
    _, i = np.unique(x, axis=0, return_index=True)
    return a[k][i], q[k][i], R[k][i]


def sums(st, q, R):
    """S of each scalar."""
    g = np.vstack([st["roots"]] * 2)
    r0 = np.zeros((len(g), 13))
    r0[:, 0] = np.repeat([1, -1], len(st["roots"]))
    P = np.vstack([st["sc"][1], st["fe"][1], g])
    Q = np.vstack([st["sc"][2], st["fe"][2], r0])
    s = np.repeat([1, -1, 1], [len(st["sc"][1]), len(st["fe"][1]), len(g)])
    out = []
    for x, y in zip(q, R, strict=True):
        a, b = np.round(P @ x, 4), np.round(Q @ lift(y).T, 4)
        a = a[:, None] + 0 * b
        out.append(-(s[:, None] * K(a, a - np.round(a - b))).sum() / 3)
    return np.array(out)


def slope(q, S, roots):
    """Smallest mean of S over t >= 0 with sum t q orthogonal to nothing but the roots."""
    if len(roots):
        u, d, vt = np.linalg.svd(roots, full_matrices=True)
        B = vt[(d > 1e-6).sum():]
        c = q @ B.T
    else:
        c = q
    r = linprog(S, A_eq=np.vstack([c.T, np.ones(len(q))]), b_eq=np.r_[np.zeros(c.shape[1]), 1.], method="highs")
    return (float(r.fun), r.x) if r.status == 0 else (None, None)


if __name__ == "__main__":
    out, seen = [], {}
    for i, m in enumerate(json.loads(open(sys.argv[1]).read())):
        if m["tachyons"] or not m["scalars"]:
            continue
        k = json.dumps([m["algebra"], m["n"], m["scalars"], m["fermions"], round(m["T2"], 2), sorted(sorted(map(abs, v.values())) for v in m["single"].values()),
                        sorted(sorted(abs(t) for r in v for t in r) for v in m["pair"].values())])
        if k in seen:                                                  # same algebra, numbers and net content: counted, not repeated
            out[seen[k]]["times"] += 1
            continue
        seen[k] = len(out)
        st = Model("E", m["v"], m["delta"]).massless()
        a, q, R = multiplets(st)
        S = sums(st, q, R)
        lo, x = slope(q, S, st["roots"])
        out.append({"i": i, "n": m["n"], "S min": round(float(S.min()), 1), "S max": round(float(S.max()), 1), "slope": lo and round(lo, 1), "multiplets": len(S), "algebra": m["algebra"], "times": 1})
        if len(out) % 25 == 0:
            print(i, out[-1], flush=True)
            with open(sys.argv[2], "w") as f:
                json.dump(out, f)
    with open(sys.argv[2], "w") as f:
        json.dump(out, f)
