# ruff: noqa: E501, E731, E741
r"""Whole charges, the hypercharge normalisation and the light Higgs in one statement (task order6-hyper, point 1).

(a) lambda = Y + weak coweight - colour coweight measures electric charge plus triality.  Whole on every string state  <=>  lambda in E8 x E8 and lambda.P = 0 mod N for every shift.  L = lambda.lambda = (k_Y + 1)/2 + 2/3 is then even: k_Y = 2 L - 7/3.
(b) Flux of lambda and one colour instanton see the same axion:  S(lambda) = L S(colour), S(colour) = 3 t - 3 mu, S(lambda) = 2 t - 5 mu  (three families, masses Q u Hu, Q d Hd, L e Hd and every extra pair of class t, class of a pair = t), so
        (3 L - 5) mu = (3 L - 2) t  mod N        (L = 2, k_Y = 5/3: mu = 4 t;  L = 4, k_Y = 17/3: 7 mu = 10 t).
    For W -> -W (N = 4, t = 2) even L forces mu = 0: mu is not allowed in W.  Odd L would give odd mu or no solution.
index(L, N, t)  checks (b) by adding zero modes field by field over every choice of classes.
Run: python FILE
"""

import itertools
from fractions import Fraction as Fr


def k_y(L):
    return Fr(2 * L) - Fr(7, 3)


def electric():
    """[(name, colour charges, weak charges x 2, 6 Y, copies)] of the light fields."""
    c3 = [Fr(2, 3), Fr(-1, 3), Fr(-1, 3)]
    b3 = [-x for x in c3]
    return {"Q": (c3, (1, -1), 1), "u": (b3, (0,), -4), "d": (b3, (0,), 2), "L": ([Fr(0)], (1, -1), -3), "e": ([Fr(0)], (0,), 6), "Hu": ([Fr(0)], (1, -1), 3), "Hd": ([Fr(0)], (1, -1), -3)}


def charges():
    """lambda charges of the components: electric charge minus colour coweight."""
    out = {}
    for k, (c, w, y) in electric().items():
        q = [Fr(y, 6) + Fr(a, 2) - b for b in c for a in w]
        assert all(x.denominator == 1 for x in q), k
        out[k] = [int(x) for x in q]
    return out


CH = charges()


def sums(x, t):
    """(S(lambda), S(colour)) x 2 for classes x = {field: class}; gauginos have class t/2, fermions class - t/2."""
    n = {"Hu": 1, "Hd": 1}
    lam = sum(n.get(k, 3) * sum(q * q for q in CH[k]) * (2 * x[k] - t) for k in CH)
    lam += t * (2 * 1 + 2 * 2 * 1)                                    # W+-: charge 1;  colour roots: lambda = -+1 on four of the six
    col = 6 * t + 3 * (2 * (2 * x["Q"] - t) + (2 * x["u"] - t) + (2 * x["d"] - t))
    return lam, col


def index(L, N, t):
    """{class of mu} over every choice of classes modulo N with the masses allowed and S(lambda) = L S(colour) modulo N (both even)."""
    out = set()
    for q, hu, hd, l in itertools.product(range(N), repeat=4):
        x = {"Q": q, "Hu": hu, "Hd": hd, "u": t - q - hu, "d": t - q - hd, "L": l, "e": t - l - hd}
        a, b = sums(x, t)
        assert a % 2 == b % 2 == 0
        assert a == 2 * (2 * t - 5 * (hu + hd)) and b == 2 * (3 * t - 3 * (hu + hd))
        if (a // 2 - L * (b // 2)) % N == 0:
            out.add((hu + hd) % N)
    return out


if __name__ == "__main__":
    for L in range(1, 11):
        print("L", L, "k_Y", k_y(L), "whole charges possible" if L % 2 == 0 else "", "| W -> -W: mu in", index(L, 4, 2) or "none", "| order 3: mu in", index(L, 3, 1) or "none", "(W = 1)")
    print("orders 2^a 3^b of t with neutral mu:", {str(k_y(L)): [n for n in (1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24) if (3 * L - 2) % n == 0] for L in (2, 4, 6, 8)})
