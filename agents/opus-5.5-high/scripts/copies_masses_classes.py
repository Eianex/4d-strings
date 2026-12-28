# ruff: noqa: E501, E731, E741
r"""Classes of one symmetry for n families with ONE class for each kind (what a connected quark mixing with one Higgs pair asks)  (task copies-masses)

Charges in Z_N, W has class t.  Heavy pairs get their mass from W and drop out.  Colour and weak force at level 1, whole electric charges, L = k_Y/2 + 7/6 (2 for 5/3, 4 for 17/3).
Direct sums over the components (no formula used):
    2 A3 = n (2q + u + d - 2t) + 3t,   2 A2 = n (3q + l - 2t) + (hu + hd - t) + 2t,
    A_lambda = sum of (charge + colour part)^2 (class - t/2) + 3t   (W bosons and gluons).
Universal: A3 = A2 and A_lambda = 2 L A3.  Consequences proved in the report:  (1 + n (L - 2)) mu = (3L - 2) t  and  n ([QQQL] - 2t + mu) = 2t - mu.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from math import gcd

# (colour, weak) components with charge lambda = electric charge - colour weight (a whole number)
LAM = {"q": (0, 1, 1, -1, 0, 0), "u": (0, -1, -1), "d": (1, 0, 0), "l": (0, -1), "e": (1,)}


def anomalies(n, N, t, q, l, hu, hd):
    """(2 A3, 2 A2, A_lambda) as whole numbers; Yukawas fix u, d, e.  t/2 always appears an even number of times."""
    u, d, e = t - q - hu, t - q - hd, t - l - hd
    c = {"q": q, "u": u, "d": d, "l": l, "e": e}
    s = sum(sum(x * x for x in LAM[k]) * (2 * c[k] - t) for k in c) * n + (2 * hu - t) + (2 * hd - t) + 6 * t
    assert s % 2 == 0
    return n * (2 * q + u + d - 2 * t) + 3 * t, n * (3 * q + l - 2 * t) + hu + hd - t + 2 * t, s // 2


def solutions(n, N, L, majorana=True):
    """All class assignments with mu forbidden: list of (t, q, l, hu, hd)."""
    out = []
    for t, q, l, hu, hd in itertools.product(range(N), repeat=5):
        if t == 0 or (hu + hd - t) % N == 0 or (majorana and (2 * l + 2 * hu - t) % N):
            continue
        a3, a2, al = anomalies(n, N, t, q, l, hu, hd)
        if (a3 - a2) % N == 0 and (al - L * a3) % N == 0:
            out.append((t, q, l, hu, hd))
    return out


def operators(s, N):
    """Dangerous terms allowed in W."""
    t, q, l, hu, hd = s
    u, d, e = t - q - hu, t - q - hd, t - l - hd
    o = {"QLd": q + l + d, "LLe": 2 * l + e, "udd": u + 2 * d, "LHu": l + hu, "QQQL": 3 * q + l, "uude": 2 * u + d + e}
    return [k for k, v in o.items() if (v - t) % N == 0]


def right_turns(top=60, dims=28):
    """Orders M of a turn that is the same in the three right planes and is a symmetry of a lattice of rank 28 (each primitive root of order M comes three times, with its conjugate among the others), alone and multiplied by the 120 degree twist."""
    phi = lambda m: sum(gcd(i, m) == 1 for i in range(1, m + 1))
    ok = lambda m: (6 if phi(m) == 1 else 3 * phi(m)) <= dims
    out = []
    for m in range(1, top + 1):
        if any(m % p == 0 for p in range(5, m + 1) if all(p % r for r in range(2, p))):
            continue
        if ok(m) and all(ok(order(m, k)) for k in (1, 2)):
            out.append(m)
    return out


def order(m, k):
    """Order of exp(2 pi i (1/m + k/3))."""
    num, den = 3 + k * m, 3 * m
    return den // gcd(num, den)


if __name__ == "__main__":
    out = {"right turns": right_turns(), "table": []}
    print("orders of an equal right turn of three planes", out["right turns"])
    for L, N, n in itertools.product((2, 4, 6), (2, 3, 4, 6, 8, 9), range(1, 8)):
        for maj in (True, False):
            s = solutions(n, N, L, maj)
            safe = [x for x in s if not operators(x, N)]
            ts = sorted({N // gcd(N, x[0]) for x in s})
            r = {"L": L, "N": N, "n": n, "neutrino mass LLHuHu": maj, "solutions": len(s), "without any dangerous term": len(safe), "orders of W": ts}
            out["table"].append(r)
            for t, q, l, hu, hd in s:                                # the two identities
                mu, B = hu + hd, 3 * q + l
                assert ((1 + n * (L - 2)) * mu - (3 * L - 2) * t) % N == 0 and (n * (B - 2 * t + mu) - 2 * t + mu) % N == 0
        if n in (1, 2, 3, 4, 6) and N in (3, 4, 9):
            print(L, N, n, [(q["solutions"], q["without any dangerous term"], q["orders of W"]) for q in out["table"][-2:]], flush=True)
    s = solutions(3, 4, 2)
    out["Z4, three families"] = sorted({(x[1], x[2], x[3], x[4]) for x in s})
    print("Z4 (q, l, hu, hd), W = 2:", out["Z4, three families"], [operators(x, 4) for x in s])
    json.dump(out, open(sys.argv[1], "w"), indent=0)
