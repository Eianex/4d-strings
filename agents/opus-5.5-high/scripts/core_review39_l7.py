"""core-review39: does Lemma 7 of core-final hold for every allowed choice of T?

Exact Fock space: two transverse oscillators a1, a2 and one interior current j of level 1.
The interior current T may be improved, L_n -> L_n + i lam n j_n (hermitian for real lam),
and the phase current is U = u j.  Lemma 6 gives
    Q^i = sum_n (1/n)(a^i_-n L_n - L_-n a^i_n) + i sum_n (a^i_-n U_n + U_-n a^i_n).
We compute <a1_-n phi| Q1 Q2 - Q2 Q1 |a2_-n phi> / n and compare with the table of Lemma 7,
where c = 3 + 12 lam^2 and kappa = u^2.  Gaussian rationals only.
"""

from collections import defaultdict
from fractions import Fraction as F

A1, A2, J = 0, 1, 2


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def mode(state, b, n, q):
    """Act with oscillator b_n; a state is {sorted tuple of (b, m), m > 0: coefficient}."""
    out = defaultdict(lambda: (F(0), F(0)))
    for key, c in state.items():
        if n == 0:
            new, f = key, (q if b == J else F(0))
        elif n < 0:
            new, f = tuple(sorted((*key, (b, -n)))), F(1)
        else:
            count = key.count((b, n))
            if not count:
                continue
            rest = list(key)
            rest.remove((b, n))
            new, f = tuple(rest), F(n * count)
        old = out[new]
        out[new] = (old[0] + f * c[0], old[1] + f * c[1])
    return {k: v for k, v in out.items() if v != (0, 0)}


def add(total, state, f):
    for k, v in state.items():
        w = cmul(v, f)
        old = total.get(k, (F(0), F(0)))
        total[k] = (old[0] + w[0], old[1] + w[1])


def level(state):
    return max((sum(m for _, m in k) for k in state), default=0)


def vir(state, n, q, lam):
    """Total L_n (n != 0) with the improvement i lam n j_n of the interior."""
    total = {}
    top = level(state) + abs(n) + 1
    for b in (A1, A2, J):
        for m in range(-top, top + 1):
            lo, hi = sorted((m, n - m))
            add(total, mode(mode(state, b, hi, q), b, lo, q), (F(1, 2), F(0)))
    add(total, mode(state, J, n, q), (F(0), lam * n))
    return {k: v for k, v in total.items() if v != (0, 0)}


def push(state, i, q, lam, u):
    total = {}
    for n in range(1, level(state) + 1):
        add(total, mode(vir(state, n, q, lam), i, -n, q), (F(1, n), F(0)))
        add(total, vir(mode(state, i, n, q), -n, q, lam), (F(-1, n), F(0)))
        add(total, mode(mode(state, J, n, q), i, -n, q), (F(0), u))
        add(total, mode(mode(state, i, n, q), J, -n, q), (F(0), u))
    return total


def bracket(n, q, lam, u):
    """Coefficient of a1_-n phi in [Q1, Q2] a2_-n phi, times n (the norm)."""
    start = {((A2, n),): (F(1), F(0))}
    total = {}
    add(total, push(push(start, A2, q, lam, u), A1, q, lam, u), (F(1), F(0)))
    add(total, push(push(start, A1, q, lam, u), A2, q, lam, u), (F(-1), F(0)))
    value = total.get(((A1, n),), (F(0), F(0)))
    return (value[0] * n, value[1] * n)


def table(n, h, c, kappa):
    """Lemma 7 as printed, with S = 0."""
    return -2 * n * h - c / 12 * (n**3 - n) + 2 * n * n * (n - 1) - kappa * n**3


if __name__ == "__main__":
    q = F(1, 3)
    half, third, zero = F(1, 2), F(1, 3), F(0)
    for lam, u in ((zero, zero), (zero, half), (half, zero), (half, -half), (half, third)):
        for n in (1, 2, 3, 4):
            got = bracket(n, q, lam, u)
            # L_0 is shifted by lam^2/2 so that the central term reads c'/12 (n^3 - n)
            printed = table(n, q * q / 2 + lam**2 / 2, 3 + 12 * lam**2, u * u)
            primary = table(n, q * q / 2, F(3), (u + lam) ** 2)
            assert got[1] == 0
            assert got[0] == primary, (lam, u, n, got, primary)
            assert got[0] == printed - 2 * lam * u * n**3
        missing = -2 * lam * u * 64
        print(f"lam = {lam}, u = {u}: exact = printed - 2 lam u n^3; at n = 4 missing {missing}")
    print("with L0 = L - i lam n j and U0 = U + lam j the printed table is exact in every case")
