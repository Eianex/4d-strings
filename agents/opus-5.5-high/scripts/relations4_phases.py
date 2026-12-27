# ruff: noqa: E501
r"""Which phases of W can be seen on a set of vevs (task relations-4, part 4).

W is linear in the fields X off the set: W = sum over X of X . F_X(vevs).  Every multiplet (hidden components together) can be turned by a phase of its own, the X included.  A list of couplings (one per set of multiplets)
has  (number of couplings) - (rank of the matrix of exponents)  phases that no such turn removes; a relation c with c . exponents = 0 gives the phase product that stays.
Run: M13_SIZES=KEY python FILE LABELS.pkl ZERO.json OUT.json
"""

import json
import sys
from collections import defaultdict

import m13_zero
import numpy as np
import sympy as sy


def couplings(p, top):
    """{sorted multiplets of the coupling: (degree, exponents by multiplet)}."""
    c, out = p.t.c, {}
    ids = sorted({c.comp[j][0] for j in [*p.t.on, *p.f]})
    for k, f, e in zip(p.k, p.f, p.e, strict=True):
        if k <= top:
            m = np.zeros(len(ids), int)
            m[ids.index(c.comp[f][0])] += 1
            for i in np.flatnonzero(e):
                m[ids.index(c.comp[p.t.on[i]][0])] += int(e[i])
            out[tuple(m)] = int(k)
    return ids, out


def main(labels, zero, out):
    z = json.load(open(zero))
    p = m13_zero.Zero(labels, z["on"], 8, 1, use=False)
    res = {"key": z["key"], "by degree": {}}
    for top in range(3, 9):
        ids, cs = couplings(p, top)
        a = np.array(list(cs), float)
        res["by degree"][top] = {"couplings": len(cs), "rank": int(np.linalg.matrix_rank(a)), "phases left": len(cs) - int(np.linalg.matrix_rank(a))}
        print(top, res["by degree"][top], flush=True)
    ids, cs = couplings(p, 3)
    rows = list(cs)
    names = [" ".join(str(i) for i, e in zip(ids, r, strict=True) for _ in range(e)) for r in rows]
    rel = [[int(x * sy.ilcm(*[y.q for y in v])) for x in v] for v in sy.Matrix(rows).T.nullspace()]
    res["relations among the cubic couplings"] = [{n: c for n, c in zip(names, r, strict=True) if c} for r in rel]
    print(res["relations among the cubic couplings"])
    by = defaultdict(list)
    for k, f, _e in zip(p.k, p.f, p.e, strict=True):
        by[p.t.c.name[f]].append(int(k))
    res["first degrees of every equation"] = {f: sorted(v)[:3] for f, v in by.items()}
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
