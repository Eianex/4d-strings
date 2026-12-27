# ruff: noqa: E501
r"""Equations against unknowns at EVERY degree, with the nonabelian hidden generators (task relations-4, parts 1 and 2).

On a set of class-0 vevs, F of a field X of class t is an equation as soon as some product of any degree goes with X (integer programme).  Taken off:
unknowns   the orbit of the hidden gauge group: rank of all its generators (charges and roots) on a generic vev, inside class 0
equations  a root E of class t gives the identity  sum_X F_X (E v)_X = 0  (W is gauge invariant): rank of those E v
A stored set is given by SET.json ({"on": [...]}), if not, every distinct class-0 set of the kept characters is counted.
Run: python FILE DEFS CACHE HIDDEN SCRATCH OUT.json KEYS [SET.json]
"""

import json
import sys

import numpy as np
from relations3_hidden import load
from relations3_order9 import Content
from relations4_light import judge, left
from relations4_minors import BIG, Degrees


def count(ct, on, X):
    m, g = ct.m, Degrees(ct.m, on)
    deg = {j: g(j) for j in X}
    deg = {j: int(v) + 1 for j, v in deg.items() if v < BIG}
    neu = [int(j) for j in ct.neu]
    at = {j: k for k, j in enumerate(neu)}
    rng = np.random.default_rng(0)
    v = np.zeros(len(neu), complex)
    v[[at[j] for j in on]] = rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))
    inside, inX = np.isin(neu, on), np.isin(neu, list(deg))
    if not hasattr(ct, "steps"):
        ct.steps = [e for _, e in ct.generators()]
    q = [m_ * v for m_ in ct.dq.T]
    zero, t, other = [w for w in q if np.abs(w).max() > 1e-9], [], 0
    for e in ct.steps:
        w = e @ v
        if np.abs(w).max() < 1e-9:
            continue
        a, b = np.abs(w[inside]).max(initial=0) > 1e-9, np.abs(w[~inside]).max(initial=0) > 1e-9
        assert not (a and b), "a root keeps or changes the class"
        if a:
            zero.append(w)
        elif np.abs(w[inX]).max(initial=0) > 1e-9:
            t.append(w * inX)
        else:
            other += 1
    r = lambda z: int(np.linalg.matrix_rank(np.array(z), 1e-8)) if z else 0  # noqa: E731
    free, eq = len(on) - r(zero), len(deg) - r(t)
    return {"vevs": len(on), "broken generators of class 0": r(zero), "unknowns": free, "F": len(deg), "identities": r(t), "equations": eq, "unknowns - equations": free - eq, "first degree of each F": {m.c.name[j]: d for j, d in sorted(deg.items(), key=lambda z: z[1])}, "g_undecided": g.late}


def main(defs, cache, hidden, tmp, out, keys, given=""):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res = []
    for h in map(json.loads, open(hidden)):
        if h["key"] not in keys.split(","):
            continue
        ct, c, seen = load(defs, h["key"], tmp), Content(cs[h["key"]]), []
        for z in h["kept"]:
            if z["D"] != "every charge broken" or z["zero"] in seen or judge(left(c, np.array(z["x"])), z["classes"])[0] != "kept":
                continue
            seen.append(z["zero"])
            sets = [("every class-0 field", z["zero"])]
            if given and json.load(open(given))["key"] == h["key"]:
                on = [ct.m.c.name.index(n) for n in json.load(open(given))["on"]]
                sets += [("stored set", on)] if set(on) <= set(z["zero"]) else []
            for name, on in sets:
                o = {"key": h["key"], "from K": z["from K"], "character": len(seen) - 1, "set": name} | count(ct, sorted(on), z["class t"])
                res.append(o)
                print({k: v for k, v in o.items() if k != "first degree of each F"}, list(o["first degree of each F"].values()), flush=True)
                json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
