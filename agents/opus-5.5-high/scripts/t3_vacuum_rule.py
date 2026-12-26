# ruff: noqa: E501, E741, E731
"""Exact rule for the half-charged fields of T1, T2 and T3 (task t3-vacuum).  Integers only, no coefficients.

If every field of a kind X is massive for some choice of mass terms allowed by a symmetry, the determinant of its mass matrix is allowed, so
tau_X = (sum of the vectors of all X and conjugates) - (number of pairs) W is invariant.  tau_X does not depend on the pairing.
If a combination of the tau_X of several kinds is W or 2 W modulo the picture-changing roots, no symmetry can make all those kinds massive and forbid W.
Run: python FILE TABLE [TABLE ...]
"""

import sys
from fractions import Fraction as Fr

from t2_vacuum import Model, hnf, member

KINDS = {"singlets +-1/2": (0, 0, 0, "1/2"), "doublets (1,2)_0": (0, 0, 1, 0), "triplets (3,1)_1/6": (0, 1, 0, "-1/6")}


def sm_roots(m):
    return [[int(6 * Fr(x)) for x in w] + [0] * 10 for w in m.d["colour and weak"]]


def taus(m):
    """One component of each multiplet (a colour and weak rotation moves a vector by Standard Model roots, which are divided out)."""
    out, weak = {}, sm_roots(m)[2]
    for name, w in KINDS.items():
        w = tuple(map(Fr, w))
        up = m.by.get(w, [])
        if not up:
            continue
        if w[2]:  # the doublets pair among themselves: (weight up) + (weight up of the partner) - weak root
            assert len(up) % 2 == 0
            out[name] = [sum(m.v[i][k] for i in up) - len(up) // 2 * (m.W[k] + weak[k]) for k in range(32)]
        else:
            dn = m.by[tuple(-a for a in w)]
            assert len(up) == len(dn)
            out[name] = [sum(m.v[i][k] for i in up + dn) - len(up) * m.W[k] for k in range(32)]
    return out


def order_class(m, s):
    """c with s = c W modulo the picture-changing roots and the Standard Model roots, or None."""
    h = hnf(m.R + sm_roots(m))
    return next((c for c in range(3) if member(h, [a - c * w for a, w in zip(s, m.W, strict=True)])), None)


def rule(m):
    t = taus(m)
    res = {k: order_class(m, v) for k, v in t.items()}
    names = list(t)
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            for s in (1, 2):
                res[f"{names[a]} + {s} x {names[b]}"] = order_class(m, [x + s * y for x, y in zip(t[names[a]], t[names[b]], strict=True)])
    return res


if __name__ == "__main__":
    for p in sys.argv[1:]:
        m = Model(p)
        print(p, "k_Y", m.name)
        for k, v in rule(m).items():
            print("  ", k, "->", "not a multiple of W" if v is None else f"{v} W")
