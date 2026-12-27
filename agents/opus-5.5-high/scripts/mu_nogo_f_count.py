# ruff: noqa: E501
"""F = 0 against the free directions, at every degree and without coefficients, on sets with H_u protected (mu-nogo, third part).

S: a set of vevs, all of them different from zero. E: neutral components whose F has some product of the vevs of S (whole numbers: charges, torsion, m_i >= 0; any degree).
The gauge identities remove at most r + R of these equations (r: broken Cartan charges, R: hidden roots). Free directions: |S| - r.
excess >= E - r - R - (|S| - r). If it is > 0, F = 0 on S needs that many relations between coefficients (or exact zeros of the string that take terms away).
Why a protected H_u pushes this way: the covector y of the certificate is an anomalous charge with y.Tr q < 0, so negative neutral fields (equations) outnumber positive ones
(directions). `split` gives sum of y over the neutral fields, and the numbers of components with y > 0, y > 0 and on, y < 0, y < 0 with an equation.
Run: python FILE CACHE.jsonl SETS.jsonl OUT.jsonl
"""

import json
import sys

import numpy as np
import zero_scan as zs


def look(c, s):
    at = {n: i for i, n in enumerate(c.name)}
    on = [at[n] for n in s["names"]]
    rank = lambda ids: int(np.linalg.matrix_rank(c.qi[ids].astype(float), tol=1e-7)) if ids else 0  # noqa: E731
    eq, und = [], 0
    for i in c.vev:
        p = c.product((i,), on, seconds=3)
        und += p is False
        if p is not None and p is not False:
            eq.append(i)
    r = rank(on)
    roots = sum(k * (k + 1) for k, _ in c.r["hidden"])
    inside = [i for i in eq if i in set(on)]
    same = {c.mult[i] for i in on}
    o = {"key": c.key, "vevs": len(on), "equations": len(eq), "of them on S": len(inside), "undecided": und, "r": r, "hidden roots": roots, "directions": len(on) - r}
    o["excess, no root identities"] = len(eq) - rank(inside) - (len(on) - r)
    o["excess at least"] = o["excess, no root identities"] - roots
    o["single component"] = len(same) == len(on)
    ys = {tuple(v) for v in s.get("covectors", {}).values()}
    o["split"] = []
    for y in ys:
        k = c.qi.shape[1]
        v = np.array([int(np.dot(c.qi[i], y[:k])) for i in c.vev])
        e = np.array([i in set(eq) for i in c.vev])
        w = np.array([i in set(on) for i in c.vev])
        g = int(np.gcd.reduce(np.abs(v))) or 1
        o["split"].append({"n = 0": not any(y[k:]), "y.Tr q": int(np.dot(c.ti, y[:k])) // g, "sum neutral": int(v.sum()) // g, "y>0": int((v > 0).sum()), "y>0 on": int(((v > 0) & w).sum()), "y<0": int((v < 0).sum()), "y<0 with F": int(((v < 0) & e).sum())})
    return o


def main(cache, sets, out):
    rows = {}
    for s in map(json.loads, open(sets, encoding="utf8")):
        rows.setdefault(s["key"], []).append(s)
    n = []
    with open(out, "w", encoding="utf8") as f:
        for c in zs.cache(cache, set(rows)):
            for s in rows.pop(c.key, []):
                if not set(s["names"]) <= set(c.name):
                    continue
                o = look(c, s)
                n.append(o)
                f.write(json.dumps(o) + "\n")
                f.flush()
    e = [o["excess at least"] for o in n]
    print(len(n), "sets; excess at least", sorted(e), "without root identities", sorted(o["excess, no root identities"] for o in n))


if __name__ == "__main__":
    main(*sys.argv[1:])
