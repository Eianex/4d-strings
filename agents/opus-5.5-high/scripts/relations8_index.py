# ruff: noqa: E501
r"""Content 56, vacuum of relations-7 with one hidden U(1) h unbroken: what is massless for EVERY choice of coefficients, by class of the order 3 symmetry AND charge h (task relations-8).

W joins two fields only if their classes add up to t = 3 (mod 9) and their charges h to 0; K only if classes and charges add up to 0.  A broken vector of class w and charge h eats a pair (w, h), (-w, -h).
  massless after W, type A in (w, h):   A(w, h) - eaten - what its partners in (t - w, -h) can take      (a bound for all coefficients; the matching of least degrees shows it is reached when all allowed products are on)
relations7_56.py asked for masses from W or K together and counted h over all classes together, so it did not see that the classes and h do not fit.
Run: python FILE DEFS CACHE SCRATCH      (reads data/relations7_56.json, writes data/relations8_index.json)
"""

import json
import sys
from collections import Counter

import numpy as np
from relations3_hidden import load
from relations3_order9 import Content
from relations4_minors import Degrees, matching, rank
from relations7 import DATA
from relations7_56 import rotate
from relations7_hidden import vev
from relations7_index import prepare

PAIR = {"Q": ((0, 1, 1, 1), (1, 0, 1, -1)), "u": ((1, 0, 0, -4), (0, 1, 0, 4)), "d": ((1, 0, 0, 2), (0, 1, 0, -2)), "L": ((0, 0, 1, -3), (0, 0, 1, 3)), "e": ((0, 0, 0, 6), (0, 0, 0, -6))}
T = 3


def setup(defs, cache, tmp):
    """Content, counting model, vevs (class 0, h = 0), equations (class t, h = 0), class and h of every field."""
    c = Content(next(r for r in map(json.loads, open(cache)) if r["key"] == "56"))
    ct = prepare(load(defs, "56", tmp))
    neu = [int(j) for j in ct.neu]
    x = np.array(json.loads((DATA / "relations7_56.json").read_text())["rows"][0]["x"])
    cl = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
    h = rotate(ct, vev(ct, [i for i in c.neu if cl[i] == 0]))
    y = np.linalg.lstsq(c.co[neu][:, c.free].astype(float), h, rcond=None)[0]
    g = (c.co[:, c.free] @ y).real
    g = np.round(g / g[c.type.index((1, 0, 0, -4))]).astype(int)                # charge of u = 1
    n0, nt = ([j for j in neu if cl[j] == w and g[j] == 0] for w in (0, T))
    return c, ct, n0, nt, cl.astype(int), g


def eaten(ct, c, n0, cl, g):
    """[(type of the field, class, h)] of the broken generators with Standard Model charge, and of the hidden ones."""
    q, out = ct.m.c.q, []
    for r in ct.m.roots:
        if any(r["sm"]):
            continue
        s = {(int(cl[j]), int(g[j])) for i in n0 for j in np.flatnonzero((q == q[i] + r["r"]).all(1)) if ct.m.c.comp[i][0] == ct.m.c.comp[j][0]}
        if s:
            assert len(s) == 1, s
            t = {0: "singlet", 1: "e", -1: "e partner"}[int(np.sign(r["y"]))]
            out.append((t, *next(iter(s))))
    return out


def main(defs, cache, tmp):
    c, ct, n0, nt, cl, g = setup(defs, cache, tmp)
    nm, deg, gone = ct.m.c.name, Degrees(ct.m, n0), eaten(ct, c, n0, cl, g)
    res = {"note": __doc__, "vevs": [nm[j] for j in n0], "equations": [nm[j] for j in nt], "class and h of the generators that a vev breaks": Counter(map(str, gone)), "spectrum": {}}
    print("broken generators", Counter(gone))
    for k, (a, b) in PAIR.items():
        A, B = ([i for i, t in enumerate(c.type) if t == z] for z in (a, b))
        na, nb = (Counter((int(cl[i]), int(g[i])) for i in z) for z in (A, B))
        na.subtract(Counter((w, h) for t, w, h in gone if t == k))
        nb.subtract(Counter((w, h) for t, w, h in gone if t == k + " partner"))
        light = {f"{w},{h}": n - min(n, nb[(T - w) % 9, -h]) for (w, h), n in sorted(na.items()) if n > nb[(T - w) % 9, -h]}
        anti = {f"{w},{h}": n - min(n, na[(T - w) % 9, -h]) for (w, h), n in sorted(nb.items()) if n > na[(T - w) % 9, -h]}
        m = np.array([[deg(i, j) for j in B] for i in A])
        r = rank(m)
        most = sum(min(n, nb[(T - w) % 9, -h]) for (w, h), n in na.items())
        res["spectrum"][k] = {"fields": len(A), "partners": len(B), "masses from W, most": most, "rank of the allowed products": r, "least degree": matching(m, r), "massless (class,h)": light, "massless partners (class,h)": anti}
        print(k, res["spectrum"][k])
    s = Counter((int(cl[j]), int(g[j])) for j in map(int, ct.neu))
    s.subtract(Counter((w, h) for t, w, h in gone if t == "singlet"))
    left = {f"{w},{h}": n - s[(T - w) % 9, -h] for (w, h), n in sorted(s.items()) if h and n > s[(T - w) % 9, -h] and (T - w) % 9 != w}
    n6 = s[6, 1] - s[6, -1]
    res["singlets with h: massless (class,h)"] = left | ({"6,1": n6} if n6 else {})
    print("singlets", res["singlets with h: massless (class,h)"])
    (DATA / "relations8_index.json").write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:])
