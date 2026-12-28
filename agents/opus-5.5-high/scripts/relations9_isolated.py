# ruff: noqa: E501, E741
"""Limit points with every heavy mass: is one of them ISOLATED? (task relations-9)

Start: sets S of relations9_general.py that stand (no neutral product, D = 0 with every charge broken, F solvable, no heavy pair short).
Dimension inside S = neutral combinations - rank of the F.   Off fields t: only those with S + t still without neutral product can leave p inside the set of
limit points; they are held when the generic matrix  dF_X/dt  (X not felt by S) has full column rank on them.
Isolated: dimension 0 and every such t held.  Then J tends to a number and its corrections are neutral products.
Hidden steps (roots) whose motion of a generic point of S stays inside S and those off fields are gauge, not moduli: their rank is taken away.
free = dimension + off fields not held - hidden gauge directions;  isolated means free = 0.
Walk: take out, put in or change one or two fields, keep what stands and has a smaller (missing pairs, F not solvable, free).
Generic coefficients: only charges enter.   Run: python FILE DEFS CACHE LABELS START.jsonl KEY SECONDS [SEED]      (data/relations9_isolated.json)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from relations3_hidden import load
from relations9_general import case, check
from relations9_lib import Case, Content, contents
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching as matching

KEEP = ["F felt", "neutral combinations", "least |v|^2 at best", "dimension", "off fields that keep it pointed", "held", "hidden gauge directions"]


def pointed(C):
    r = C.shape[1]
    return linprog(np.zeros(r), A_ub=-C, b_ub=-np.ones(len(C)), bounds=[(None, None)] * r, method="highs").status == 0


def rest(q, S):
    """(off fields that keep the set pointed, how many of them the linear F hold)."""
    S = list(S)
    near = [t for t in range(len(q.zero)) if t not in S and pointed(q.C[[*S, t]].astype(float))]
    if not near:
        return near, 0
    felt = [X for X in q.tee if (a := q.product(-q.f[X], S)) is not None and a.sum() > 1]
    M = [[(a := q.product(-q.f[X] - q.C[t], S)) is not None and a.sum() > 0 for t in near] for X in q.tee if X not in felt]
    return near, int((matching(csr_matrix(np.array(M, int))) >= 0).sum()) if M else 0


def gauge(q, ct, S, near):
    """Hidden directions (complex) that move a generic point of S inside S and NEAR."""
    place = [q.c.neu.index(i) for i in q.zero]
    x = np.zeros(len(q.c.neu))
    x[[place[i] for i in S]] = np.random.default_rng(5).normal(size=len(S))
    out = np.setdiff1d(np.arange(len(x)), [place[i] for i in [*S, *near]])
    v = [e @ x for e in ct.steps]
    V = np.array([w for w in v if np.abs(w).max() > 1e-9])
    if not len(V):
        return 0
    return int(np.linalg.matrix_rank(V, 1e-8)) - int(np.linalg.matrix_rank(V[:, out], 1e-8))


def value(q, g, S, ct):
    v = check(q, g, S)
    if v["neutral products"] or v["least |v|^2 at best"] is None or v["least |v|^2 at best"] < 1e-9:
        return None, v
    miss = sum(m[3] - m[2] for m in v["masses short"])
    bad = v["F felt"] - v["rank of the F"] + len(v["alone"])
    if miss or bad:
        return (miss, bad, 99), v
    near, held = rest(q, S)
    v |= {"dimension": v["neutral combinations"] - v["rank of the F"], "off fields that keep it pointed": len(near), "held": held, "hidden gauge directions": gauge(q, ct, S, near)}
    return (0, 0, v["dimension"] + len(near) - held - v["hidden gauge directions"]), v


def main(defs, cache, labels, start, key, seconds, seed=0):
    rng, c = np.random.default_rng(int(seed)), Content(contents(cache)[key])
    o = [json.loads(l) for l in open(start) if json.loads(l)["key"] == key][-1]
    q = Case(c, o["x"])
    g, _ = case(q, 8, 8)
    ct = load(defs, key, labels)
    ct.steps = [e for _, e in ct.generators()]
    pool = [v["set"] for v in o["stand"] if v["F solvable"] and not v["masses short"]]
    seen, found, t0, tried, now = set(), [], time.time(), 0, []
    for S in pool:
        u, v = value(q, g, S, ct)
        print("start", len(S), u, {k: v.get(k) for k in KEEP}, round(time.time() - t0, 1), flush=True)
        now.append((u, tuple(S)))
    best = min(now)
    while time.time() - t0 < float(seconds):
        u0, S0 = best if rng.random() < 0.7 else now[rng.integers(len(now))]
        S = set(S0)
        for _ in range(rng.integers(1, 4)):
            off = [t for t in range(len(q.zero)) if t not in S]
            if rng.random() < 0.6:
                S.discard(sorted(S)[rng.integers(len(S))])
            else:
                S.add(off[rng.integers(len(off))])
        S = tuple(sorted(S))
        if S in seen:
            continue
        seen.add(S)
        if q.C[list(S)].shape[0] < 8 or any(m[2] < m[3] for m in q.ranks(list(S))):
            continue
        tried += 1
        u, v = value(q, g, list(S), ct)
        if u is None or u[0] or u[1] > 2:
            continue
        if u == (0, 0, 0):
            found.append({"set": [int(i) for i in S]} | {k: v[k] for k in KEEP})
            print("  isolated:", found[-1], round(time.time() - t0), flush=True)
            if len(found) >= 3:
                break
        if u <= best[0]:
            if u < best[0]:
                print("  better", u, len(S), round(time.time() - t0), flush=True)
            best = (u, S)
        now = sorted({*now, (u, S)})[:30]
    p = Path(__file__).parents[1] / "data/relations9_isolated.json"
    d = json.loads(p.read_text()) if p.exists() else {"note": __doc__}
    d[key] = {"x": o["x"], "light": o["light"], "starts": [[list(map(int, S)), list(u)] for u, S in now[:3]], "best (missing, F excess, free)": [int(a) for a in best[0]], "tested": tried, "isolated": found}
    p.write_text(json.dumps(d) + "\n")
    print(key, best[0], "tested", tried, "isolated:", len(found), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
