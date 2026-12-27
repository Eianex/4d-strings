# ruff: noqa: E501
r"""Universal anomaly as an identity between the selection-rule charges of a whole A2^3 spectrum, and what it says about mu (task m2-exact).

A weight lambda of the Standard Model gives sum lambda(c)^2 for a coroot c; with one universal axion the mixed anomaly for c = (colour, weak) = one of each is A_2 and twice... in short
    [c_mixed] - 2 [c_colour] = 0   ->   sum_f c_f x_f = C t,   c = +1 for L, H, e, eb;  -1 for Q, Qb, d, db;  0 for u, ub;  -8 for an octet, +2 for a weak triplet, -6 for a colour sextet,
where x_f is the row of selection-rule charges of the field f (generic_count_lib.Model) and t that of W.  C = (sum c_f)/2 + 3 - (pairs of roots with the charges of e) - (pairs of root doublets with those of L): theta and gauginos.
If it holds as an identity of the group (mod the periods), then on any set of vevs S, in the quotient by S:
    mu = 4 t + delta_d - delta_e + sum over light extra pairs c_p (t - s_p)
with mu = H_u + H_d, delta_d and delta_e the charges missing in the determinants of the down and lepton matrices (0 if the determinant is allowed), s_p the class of a pair without mass in W.
Run: python FILE LABELS.pkl ...
"""

import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, hnf, inside

C = {"L": 1, "H": 1, "e": 1, "eb": 1, "Q": -1, "Qb": -1, "d": -1, "db": -1, "u": 0, "ub": 0, "T1,1,0,0": -8, "T0,0,2,0": 2, "T2,0,0,2": -6, "T0,2,0,-2": -6}
A = {"L": 1, "H": 1, "Q": 1, "Qb": 1, "u": -1, "ub": -1, "d": -1, "db": -1, "e": 0, "eb": 0, "T1,1,0,0": -6, "T0,0,2,0": 4, "T2,0,0,2": -5, "T0,2,0,-2": -5}   # weak minus colour


def test(m, c, gaugino):
    """Is sum c_f x_f - C t in the lattice of the periods?  Twice the identity is used when C is half-integer."""
    ty = Counter(m.type)
    if any(t != "1" and t not in c for t in ty):
        return None
    s = sum(c.get(t, 0) * m.x[j] for j, t in enumerate(m.type) if t != "1")
    twice = sum(c.get(t, 0) * n for t, n in ty.items() if t != "1") + gaugino
    v = 2 * s - twice * m.t
    b = hnf(m.mods)
    out = {"twice C": twice, "2 x identity": inside(b, v)}
    if twice % 2 == 0:
        out["identity"] = inside(b, v // 2)
    out["rest"] = [(i, int(z)) for i, z in enumerate(v) if (z % m.mod[i] if m.mod[i] else z)]
    return out


def order(m):
    """Least n > 0 with n t in the lattice of the neutral charges and in that of the periods alone, and the order of the phase of W seen by characters that leave every neutral field alone or not."""
    b = hnf(m.mods)
    return next(n for n in range(1, 200) if inside(b, n * m.t))


if __name__ == "__main__":
    for p in sys.argv[1:]:
        m = Model(p)
        roots = [r for r in m.roots if any(r["sm"]) or r["y"]]
        kinds = Counter((r["sm"], r["y"]) for r in roots)
        ne = sum(1 for r in roots if not any(r["sm"]) and r["y"]) // 2
        nl = sum(1 for r in roots if any(r["sm"]) and r["y"] and not any(r["sm"][:2])) // 4
        assert not any(any(r["sm"][:2]) and r["y"] for r in roots)
        print(m.d["key"], {k: v for k, v in kinds.items() if k[1]}, "order of t", order(m), "| mixed - 2 colour", test(m, C, 6 - 2 * ne - 2 * nl), "| weak - colour", test(m, A, 6 - 4 - 2 * nl), flush=True)
