"""core-review13: terms of Q^2 that fix the constant of eta eta and Phi Phi, linear closure or not.

A term of Q with n+1 ghosts c, n antighosts b, matter of weight w and d derivatives has weight 1, so
  sum w(c) - sum w(b) = n + w + d.
Two terms m, n with every b contracted leave two ghosts c and no matter:
  sum of the weights of the two rules left = m + n + (w + d)_1 + (w + d)_2.
Exact numbers. Run: python agents/opus-5.5-high/scripts/core_review13.py
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations

import numpy as np

H = F(1, 2)
RULES = {"T": F(2), "G": F(3, 2), "Phi": F(1), "eta": H}


def sources(total, rules):
    """Pairs (m, x), (n, y), m <= n, x = w + d, leaving two ghosts; n = 0 is c^i phi_i."""
    out = []
    grid = [F(k, 2) for k in range(9)]
    for m in range(4):
        for n in range(m, 4):
            for x in grid if m else sorted(rules.values()):
                for y in grid if n else sorted(rules.values()):
                    if m + n + x + y == total:
                        out.append(((m, str(x)), (n, str(y))))
    return out


def so_n(size):
    """Index of the vector and of the adjoint of so(N), generators E_ij - E_ji."""
    gens = []
    for i, j in combinations(range(size), 2):
        g = np.zeros((size, size), int)
        g[i, j], g[j, i] = 1, -1
        gens.append(g)
    a = gens[0]
    adj = sum(int(np.trace((a @ g - g @ a) @ (a @ g - g @ a).T)) // 2 for g in gens)
    return int(np.trace(a @ a.T)), adj


def main():
    print("1. two eta ghosts left (total 1):", sources(F(1), RULES))
    print("   only the norm of eta itself: Q^2 = 0 asks for norm zero, so eta = 0")
    rest = {k: v for k, v in RULES.items() if k != "eta"}
    print("2. c_a d c_b of weight-1 rules left (total 2), with eta gone:")
    for s in sources(F(2), rest):
        print("   ", s)
    print("   (0,1)+(0,1) = level of Phi; (1,0)+(1,0) = turn of the rules among themselves;")
    print("   (0,1)+(1,0) leaves one Phi with no partner, value zero")
    print("3. control, so(N) with N supercurrents and products of rules: level = vector - adjoint")
    for size in range(2, 9):
        vec, adj = so_n(size)
        print(f"    N = {size}: {vec} - {adj} = {vec - adj}; published {-2 * (size - 3)}")
    print("4. polarisations of spin 2, (D-2)(D-1)/2 - 1:",
          {d: (d - 2) * (d - 1) // 2 - 1 for d in (3, 4, 5, 10)})


if __name__ == "__main__":
    main()
