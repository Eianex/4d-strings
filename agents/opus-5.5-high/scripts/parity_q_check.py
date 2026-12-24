"""Checks on the output of parity_q_parts.py (task parity-of-q), readings outside SU(5), N = 1.

Index = A + 3 P: 3 P from U and theta^2, A from theta and theta^3; T = A - P, so index = T + 4 P.
A content without exotics is N (1,1,1,1,1) + k (0,-1,1,-2,1); k_P, k_T are the k of P and T.
Run: python FILE FILE.json [FILE.json ...]
"""
import json
import sys
from collections import Counter

import numpy as np

for path in sys.argv[1:]:
    c, odd, zero = Counter(), Counter(), Counter()
    for _, only, row, n, _ in json.load(open(path)):
        r = np.array(row) / 2
        a, p = r[2] + r[3], (r[0] + r[1]) / 3
        c["readings"] += n
        integer = all(float(x).is_integer() for x in (*a[:4], *p[:4]))
        c["A or P of Q, u, d, L not integer"] += n * (not integer)
        tot = a + 3 * p
        q, k = round(tot[0]), round(tot[2] - tot[0])
        c["net Q odd"] += n * (q % 2)
        if not only:
            continue
        c["no exotics"] += n
        fam = q * np.ones(5) + k * np.array([0, -1, 1, -2, 1])
        c["not of the form N, k"] += n * bool(np.abs(tot - fam).max() > 1e-6)
        c["k odd"] += n * (k % 2)
        c["net Q odd, no exotics"] += n * (q % 2)
        t = a - p
        kp, kt = round(p[2] - p[0]), round(t[2] - t[0])
        if k == 0:
            zero[abs(q), "k_P odd" if kp % 2 else "k_P even"] += n
        if kp % 2 == 0:
            c["k_P even"] += n
            c["k_P even, N = k/2 mod 2 fails"] += n * bool((q - k // 2) % 2)
        elif q % 2:
            odd[abs(k)] += n
    print(path, dict(c), "\n  k = 0, by N and k_P:", dict(sorted(zero.items())),
          "\n  k_P odd and N odd, by |k|:", dict(sorted(odd.items())))
