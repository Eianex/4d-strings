"""core-final, Lemma 7: the table with S, U and a density T that is not the best one.

Exact Fock space, one side, D = 4: two transverse oscillators and two
interior currents j1, j2 of level 1.
    S = s j1 (own turn),  U = u1 j1 + u2 j2 (phase, allowed to overlap S),
    L_n -> L_n + i n (l1 j1_n + l2 j2_n)  (n != 0; hermitian).
    Q^i = sum_n (1/n)(a^i_-n L_n - L_-n a^i_n) + i sum_n (a^j_-n S^ij_n + S^ij_-n a^j_n)
          + i sum_n (a^i_-n U_n + U_-n a^i_n)
<a1_-n phi| [Q1, Q2] |a2_-n phi> / n must be the table of Lemma 7 with
L0 = L - i n l.j and U0 = U + l.j:
    -2nh - (c/12)(n^3 - n) + 2n^2(n - 1) - (k + kappa0) n^3,  c = 4, k = s^2, kappa0 = |u + l|^2.
Gaussian rationals only.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

ZERO = F(0)
X = (0, 1)  # transverse oscillators; 2 and 3 are the interior currents


def mode(state, b, n, charge):
    out = defaultdict(lambda: (ZERO, ZERO))
    for key, (re, im) in state.items():
        if n == 0:
            new, f = key, charge[b]
        elif n < 0:
            new, f = tuple(sorted((*key, (b, -n)))), F(1)
        else:
            count = key.count((b, n))
            rest = list(key)
            if count:
                rest.remove((b, n))
            new, f = tuple(rest), F(n * count)
        if f:
            old = out[new]
            out[new] = (old[0] + f * re, old[1] + f * im)
    return dict(out)


def add(total, state, re, im=ZERO):
    for key, (a, b) in state.items():
        old = total.get(key, (ZERO, ZERO))
        total[key] = (old[0] + a * re - b * im, old[1] + a * im + b * re)


def vir(state, n, charge, lam):
    total = {}
    top = max((sum(m for _, m in key) for key in state), default=0) + abs(n) + 1
    for b in range(4):
        for m in range(-top, top + 1):
            lo, hi = sorted((m, n - m))
            add(total, mode(mode(state, b, hi, charge), b, lo, charge), F(1, 2))
    for b in (2, 3):
        add(total, mode(state, b, n, charge), ZERO, n * lam[b - 2])
    return {k: v for k, v in total.items() if v != (ZERO, ZERO)}


def push(state, i, charge, lam, s, u):
    total = {}
    j, sign = 1 - i, (1 if i == 0 else -1)  # S^{12} = s j1 = -S^{21}
    for n in range(1, max((sum(m for _, m in key) for key in state), default=0) + 1):
        add(total, mode(vir(state, n, charge, lam), i, -n, charge), F(1, n))
        add(total, vir(mode(state, i, n, charge), -n, charge, lam), F(-1, n))
        for x, b, f in ((j, 2, sign * s), (i, 2, u[0]), (i, 3, u[1])):
            add(total, mode(mode(state, b, n, charge), x, -n, charge), ZERO, f)
            add(total, mode(mode(state, x, n, charge), b, -n, charge), ZERO, f)
    return total


def element(n, charge, lam, s, u):
    start = {((1, n),): (F(1), ZERO)}
    total = {}
    add(total, push(push(start, 1, charge, lam, s, u), 0, charge, lam, s, u), F(1))
    add(total, push(push(start, 0, charge, lam, s, u), 1, charge, lam, s, u), F(-1))
    return tuple(n * v for v in total.get(((0, n),), (ZERO, ZERO)))


if __name__ == "__main__":
    charge = (ZERO, ZERO, F(1, 3), F(-2, 5))
    h = (charge[2] ** 2 + charge[3] ** 2) / 2
    values = ((ZERO, ZERO), (F(1, 2), F(-1, 3)), (F(-1, 2), F(2, 7)))
    cases = 0
    for lam, s, u, n in product(values, (ZERO, F(1), F(1, 2)), values, (1, 2, 3, 4)):
        kappa0 = sum((x + y) ** 2 for x, y in zip(u, lam, strict=True))
        table = -2 * n * h - F(4, 12) * (n**3 - n) + 2 * n * n * (n - 1) - (s * s + kappa0) * n**3
        got = element(n, charge, lam, s, u)
        assert got == (table, 0), (lam, s, u, n, got, table)
        cases += 1
    print(f"{cases} cases: the table is exact with L0 and U0, S and U overlapping")
