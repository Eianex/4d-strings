# ruff: noqa: E501
r"""Sum rule for the neutral fields of an A2^3 content, for every U(1) that commutes with the Standard Model (task controlled-sets, part 4).

Green-Schwarz with levels (2, 2, 10/3): Tr_3 y = Tr_2 y = T / 12, Tr_Y y = 5 T / 36, T = trace of y over all chiral states.  Taking 16/3, 3 and 1 times them off T, the types d, L, e drop out:
    N(y) = T/6 + 4 s_Q + s_u + 3 s_W + 8 s_8 + (exotic types with their own weight),        N, s_X = sums of y over the neutral fields and over the multiplets of type X and its conjugate.
A massive pair X Xb v1 .. vk has y(X) + y(Xb) = - sum y(v).  For y >= 0 on the vevs: T < 0 (D = 0 with the Fayet-Iliopoulos term) and each massive Q, W, 8 or u pair makes N more negative.
Run: python FILE LABELS.pkl ...      checks the rule with exact whole numbers on all charges
"""

import sys
from fractions import Fraction as Fr

import a2cubed_rank_tests as rt
import numpy as np
from generic_count_lib import Model

DIM = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}


def weight(t):
    """dim - 16/3 Tr_3 - 3 Tr_2 - Tr_Y of one multiplet of type t = (colour labels, weak label, 6 Y)."""
    x = [Fr(float(v)).limit_denominator(3600) for v in (rt.db(t) if t == rt.bar(t) else np.array(rt.db(t)) / 2)]
    return DIM[t[:2]] * (t[2] + 1) - Fr(16, 3) * x[0] - 3 * x[1] - x[2]


def check(path):
    m = Model(path)
    c = m.c
    ty = [tuple(int(x) for x in t) for i in c.d["mult"] for t in i["types"]]
    g = m.gauge.astype(object)
    dim = [DIM[t[:2]] * (t[2] + 1) for t in ty]
    T = sum(d * v for d, v in zip(dim, g, strict=True))
    N = sum(v for t, v in zip(ty, g, strict=True) if t == (0, 0, 0, 0))
    R = T * Fr(1, 6) - sum(weight(t) * v for t, v in zip(ty, g, strict=True) if t != (0, 0, 0, 0))
    y = np.array([float(a) for a in m.c.d["y"]])
    del y
    bad = [i for i, (a, b) in enumerate(zip(N, R, strict=True)) if Fr(a) != Fr(b)]
    return {"key": c.d["key"], "charges that break the rule": bad, "N": [str(v) for v in N][:6], "weights": {str(t): str(-weight(t)) for t in sorted(set(ty)) if weight(t)}}


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(check(p))
