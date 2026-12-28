# ruff: noqa: E501, E741
r"""Which orders of the class of mu do the charges allow?  (task planes-fraction)

lambda = Y + weak weight - colour weight; L = lambda^2 = k_Y / 2 + 7/6.  D = least whole number that makes D lambda.p whole on every state; then D lambda is in M* and D^2 L is even.
An ordinary symmetry (W neutral), plane Q, p light Higgs pairs of one charge mu = h_u + h_d, all masses allowed:
    [3 L - 6 + p] D^2 mu = 0 modulo the order.                          (R9302 is D = 1)
order(L, D, p) = the part of |3 L - 6 + p| D^2 made of 2 and 3: the class of mu has an order that divides it.
confined(L, rank): hidden SU(n) sets that can hide the fractional charges: L + sum k (n - k) / n is an even number.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
from fractions import Fraction as F
from math import lcm

import numpy as np
import planes_charm_third as T3
import wminus_charges as C


def order(L, D, p=1):
    n = abs(F(D * D) * (3 * L - 6 + p))
    assert n.denominator == 1
    n, out = n.numerator, [1, 1]
    for i, q in enumerate((2, 3)):
        while n and n % q == 0:
            n //= q
            out[i] *= q
    return tuple(out)


def denominators(s):
    """(L, D, states) of a stored model."""
    w = np.array(s["w"]) / 2 if "w" in s else np.r_[T3.R.model(s), np.zeros((1, 16))]
    y = np.array([float(F(v)) for v in s["Y"]])
    p, m, _, _ = T3.raw(w)
    lab = np.rint(p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
    lam = p @ y + lab[:, 2] / 2 + (lab[:, 0] - lab[:, 1]) / 3
    D = lcm(*[F(x).limit_denominator(2000).denominator for x in np.unique(np.round(lam, 8))])
    return F(s["k_Y"]) / 2 + F(7, 6), D, (p, m, lam)


def confined(L, rank=12):
    """Smallest sets of hidden SU(n), with the class k of the charge vector, of total rank <= rank."""
    parts = [(n - 1, F(k * (n - k), n), (n, k)) for n in range(2, rank + 2) for k in range(1, n // 2 + 1)]
    out = []
    for size in range(1, 5):
        for c in itertools.combinations_with_replacement(parts, size):
            if sum(x[0] for x in c) <= rank and (L + sum(x[1] for x in c)) % 2 == 0:
                out.append((sum(x[0] for x in c), [x[2] for x in c], L + sum(x[1] for x in c)))
    return sorted(out, key=str)


if __name__ == "__main__":
    for s in json.load(open(T3.DATA / "origin16.json"))["models"]:
        L, D, _ = denominators(s)
        assert (L * D * D) % 2 == 0
        c = confined(L) if D > 1 else []
        print(s["class"], "k_Y", s["k_Y"], "L", L, "D", D, "| order of mu divides", order(L, D), "| hidden sets that could confine:", len(c), [(r, g, str(l)) for r, g, l in sorted(c, key=lambda x: x[0])[:2]])
