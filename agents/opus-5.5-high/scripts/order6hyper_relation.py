# ruff: noqa: E501, E731, E741
r"""What the hypercharge normalisation of whole charges forces on the Higgs and on the forces (task order6-hyper; relations, not models).

L = lambda.lambda even, k_Y = 2 L - 7/3, s = sin^2 theta at the string scale = 1 / (1 + k_Y) = 3 / (2 (3 L - 2)).
(A) Higgs and mixing angle:  (3 L - 5) mu = (3 L - 2) t  is  (1 - 2 s) mu = t  times 3 / (2 s)  (three families; modulo N after clearing).
(B) Forces at one loop.  For the pairs u, d, L, e   bY >= b2 + (2/3) b3;  Q, octet and weak triplet break it by 4, 2, 2.  With r = 1/alpha at the string scale without extra pairs and x = 1/alpha_string:
        4 l_Q + 2 l_8 + 2 l_W  >=  2 pi [ r2 + (2/3) r3 - rY + 2 (L - 2) x ],      l_p = sum over pairs of ln(M_s / m).
(C) No pair lowers bY, so   x <= rY / k_Y.
Run: python FILE  (writes data/order6hyper_relation.json)
"""

import json
from fractions import Fraction as Fr
from math import log, pi

import numpy as np
import order6hyper_forces as F
from triangle import B

W = {p: b[1] + Fr(2, 3) * b[0] - b[2] for p, b in B.items()}         # what each pair adds to the left side of (B)


def angle(L):
    return Fr(3, 2 * (3 * L - 2))


def rhs(L, x, ms):
    r, big = F.light(x, ms)
    return 2 * pi * float(r[1] + 2 / 3 * r[0] - r[2] + 2 * (L - 2) * x), log(big / ms)


def largest_x(L, nq, ms):
    """Largest 1/alpha_string allowed by (B) with nq pairs of Q (all at m_S), and by (C)."""
    g = np.arange(0.5, 30, 0.005)
    ok = [x for x in g if rhs(L, x, ms)[0] <= 4 * nq * rhs(L, x, ms)[1]]
    c = [x for x in g if x <= F.light(x, ms)[0][2] / (2 * L - 7 / 3)]
    return round(max(ok, default=0.0), 2), round(max(c), 2)


if __name__ == "__main__":
    assert all(W[p] <= 0 for p in "udLe") and [W[p] for p in "Q8W"] == [4, 2, 2]
    out = {"weights in (B)": {p: str(v) for p, v in W.items()}}
    for L in (2, 4, 6, 8):
        k, s = Fr(2 * L) - Fr(7, 3), angle(L)
        assert s == 1 / (1 + k) and Fr(3) / (2 * s) == 3 * L - 2 and (1 - 2 * s) * Fr(3) / (2 * s) == 3 * L - 5
        row = {"k_Y": str(k), "sin^2 theta": str(s)}
        for ms in (1e3, 3e3, 1e5):
            row[f"m_S {ms:g}"] = {"need on l_Q at x = 1, 3, 5": [round(rhs(L, x, ms)[0] / 4, 1) for x in (1, 3, 5)], "largest 1/alpha with 1, 2, 3 pairs of Q": [largest_x(L, n, ms)[0] for n in (1, 2, 3)], "largest 1/alpha for any content": largest_x(L, 1, ms)[1]}
        out[f"L = {L}"] = row
        print(L, row)
    with open(F.DATA / "order6hyper_relation.json", "w") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
