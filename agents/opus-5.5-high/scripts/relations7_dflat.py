# ruff: noqa: E501
r"""Vevs fixed by the charges alone (task relations-7): if the charges of the vevs are independent, |phi_i|^2 = M_i / (4 pi^2 k alpha').

M_i = power of phi_i in det(colour) = det Yu det Yd prod(coloured pairs from W), one copy per component of 2 T(R), minus n times its power in mu, plus the powers of the light pairs; k = level of colour.
Why: colour anomaly 2 A_3(q) = - sum_i M_i q_i for every U(1) charge q, and D = 0 reads sum_i |phi_i|^2 q_i = - Tr q / (48 pi^2 alpha') with Tr q = 12 (2 A_3) / k.
Check on the stored charges: Tr q = 6 (2 A_3) and 2 A_2 = 2 A_3 in the 205 contents (k = 2); the identity itself on random whole charges.
Run: python FILE CACHE
"""

import json
import sys
from collections import Counter

import numpy as np

COL = {(0, 0): 0, (1, 0): 1, (0, 1): 1, (1, 1): 6, (2, 0): 5, (0, 2): 5}
NUM = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}
WEAK = {0: 0, 1: 1, 2: 4}


def traces(r):
    q, ty = np.array(r["q"]), r["type"]
    a3 = sum(COL[t[0], t[1]] * (t[2] + 1) * v for t, v in zip(ty, q, strict=True))
    a2 = sum(NUM[t[0], t[1]] * WEAK[t[2]] * v for t, v in zip(ty, q, strict=True))
    tr = sum(NUM[t[0], t[1]] * (t[2] + 1) * v for t, v in zip(ty, q, strict=True))
    return a3, a2, tr


def main(cache):
    out = Counter()
    for r in map(json.loads, open(cache)):
        a3, a2, tr = traces(r)
        out[bool((a2 == a3).all()), bool((tr == 6 * a3).all()), bool((np.array(r["t"]) == tr).all())] += 1
    print("2 A_2 = 2 A_3, Tr q = 6 (2 A_3), stored t = Tr q:", dict(out))
    rng = np.random.default_rng(7)                                              # the identity itself, exact integers: independent vevs, random powers, families and pairs
    for _ in range(200):
        n, r = rng.integers(1, 6), 5
        vev = rng.integers(-4, 5, (r, r))
        pw = lambda r=r: rng.integers(0, 4, r)  # noqa: E731
        q, hu, hd, a3, big = rng.integers(-9, 9, (n, r)), rng.integers(-9, 9, r), None, np.zeros(r, int), np.zeros(r, int)
        mu = pw()
        hd = -hu - mu @ vev
        for i in range(n):
            pu, pd = pw(), pw()
            u, d = -q[i] - hu - pu @ vev, -q[i] - hd - pd @ vev
            a3 += 2 * q[i] + u + d
            big += pu + pd
        for w in (2, 1, 1, 6):
            p = pw()
            a3 -= w * (p @ vev)
            big += w * p
        assert (a3 == -(big - n * mu) @ vev).all()
    print("identity 2 A_3 = - sum M_i q_i: 200 random cases, exact")


if __name__ == "__main__":
    main(*sys.argv[1:])
