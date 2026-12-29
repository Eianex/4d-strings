# ruff: noqa: E501
"""Cubic u d d and Q d L of the light quarks of M14 at its 21-vev set (task top-recheck): the assumption left open in R8262.

A cubic counts if it passes the complete rule; top_recheck_cubic.py found all 221 cubics of M14 different from zero with their exact amplitude.
The light d are the kernel of the mass matrix with every term of at most 7 vevs allowed (random sizes, so what holds here is generic).
Run: python FILE OUT.json
"""

import itertools
import json
import sys

import numpy as np
import top_recheck_vacua as tv


def kernel(m):
    u, s, _ = np.linalg.svd(m)
    return u[:, int((s > 1e-9).sum()):]


def main(out):
    s = tv.Set("M14")
    s.memo, s.size, lab, g = {}, 0.2, s.c.c.lab.tolist(), s.c.c.sign
    at = lambda x: [i for i, v in enumerate(lab) if v == [g * z for z in x]]  # noqa: E731
    d3, _, m = s.matrix(*tv.PAIRS["d"], [], 7, 2)
    ker = kernel(m[-1])
    # u, d, d in the three colours: the weights of 3bar are (1,0), (-1,1), (0,-1); u in the first
    d1, d2, u = at((-1, 1, 0, 2)), at((0, -1, 0, 2)), at((1, 0, 0, -4))
    # name the other colours by the field with the same r and the same difference of charges (a colour root)
    def order(B):
        c = {}
        for i, b in itertools.product(d3, B):
            if s.c.st[i]["r"] == s.c.st[b]["r"]:
                c.setdefault(tuple((s.c.q[b] - s.c.q[i]).tolist()), {})[i] = b
        best = max(c.values(), key=len)
        assert len(best) == len(d3)
        return [best[i] for i in d3]
    o1, o2 = order(d1), order(d2)
    t = np.zeros((len(u), len(d3), len(d3)), int)
    for (a, x), (b, y), (c, z) in itertools.product(enumerate(u), enumerate(o1), enumerate(o2)):
        t[a, b, c] = bool(s.terms((x, y, z), 0)) and s.c.term((x, y, z))
    # epsilon of colour: the coupling is antisymmetric in the two d, so both colour orders appear or none, and never twice the same field
    assert (t == t.transpose(0, 2, 1)).all() and not np.einsum("abb->ab", t).any()
    anti = np.triu(np.ones((len(d3), len(d3))), 1)
    light = np.einsum("abc,bi,cj->aij", t * (anti - anti.T), ker, ker)
    q, dq, ll = at((0, 1, 1, 1)), at((0, -1, 0, 2)), at((0, 0, -1, -3))
    f = np.array([[[bool(s.terms((x, y, z), 0)) and s.c.term((x, y, z)) for z in ll] for y in order(dq)] for x in q], int)
    fl = np.einsum("abc,bi->aic", f.astype(float), ker)
    r = {"d fields": len(d3), "light d (terms to 7 vevs)": ker.shape[1], "udd cubics (ordered pairs of colours)": int(t.sum()), "udd with two light d, largest entry (coefficient 1)": float(np.abs(light).max()), "Q d L cubics": int(f.sum()), "with the light d, largest entry": float(np.abs(fl).max()), "light d by field": np.round((ker**2).sum(1), 3).tolist()}
    print(json.dumps(r))
    with open(out, "w") as h:
        h.write(json.dumps(r, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
