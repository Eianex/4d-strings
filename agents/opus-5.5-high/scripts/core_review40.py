"""core-review40: exact control of Lemma 7 of core-final when T is replaced by T + lam dJ.

One side with two positions (1, 2) and one inner current J of level 1, all free: content 3.
Q^i = sum_m (1/m)(a^i_-m L_m - L_-m a^i_m) is built once. The same Q is then read in two ways:
  good T : c = 3,              U = 0,       kappa = 0
  T_lam  : c = 3 + 12 lam^2,   U = -lam J,  kappa = lam^2,  h -> h + lam^2/2
           (modes L'_n = L_n + i lam n J_n)
and <a^1_n [Q^1, Q^2] a^2_-n> is compared with the table of Lemma 7 (which has no L-U cross term).
Exact fractions; the state phi is the calm state. Also checks the n^2 term of [L'_n, J_-n].
"""
from collections import defaultdict
from fractions import Fraction as F

J = 3  # species: 1, 2 = positions, 3 = inner current


def act(sp, n, v):
    """Mode n of species sp on v, a dict {sorted tuple of (species, level): coefficient}."""
    out = defaultdict(F)
    for s, x in v.items():
        if n < 0:
            out[tuple(sorted(s + ((sp, -n),)))] += x
        elif n > 0 and (sp, n) in s:
            t = list(s)
            t.remove((sp, n))
            out[tuple(t)] += x * n * s.count((sp, n))
    return out


def add(*terms):
    out = defaultdict(F)
    for k, v in terms:
        for s, x in v.items():
            out[s] += k * x
    return {s: x for s, x in out.items() if x}


def vir(n, v, top):
    """Total L_n (n != 0), zero modes set to zero."""
    out = {}
    for sp in (1, 2, J):
        for m in range(-top, top + 1):
            if m and n - m:
                p, q = sorted((m, n - m))
                out = add((1, out), (F(1, 2), act(sp, p, act(sp, q, v))))
    return out


def push(i, v, top):
    out = {}
    for m in range(1, top + 1):
        out = add((1, out), (F(1, m), act(i, -m, vir(m, v, top))),
                  (F(-1, m), vir(-m, act(i, m, v), top)))
    return out


def element(n):
    top = 2 * n + 1
    v = {((2, n),): F(1)}
    w = add((1, push(1, push(2, v, top), top)), (-1, push(2, push(1, v, top), top)))
    return w.get(((1, n),), F(0)) * n  # norm of a^1_-n


def table(n, c, h, kappa):
    """Sum of the lines of the table of Lemma 7, k = 0."""
    return -2 * n * h - F(c) / 12 * (n**3 - n) + 2 * n**2 * (n - 1) - kappa * n**3


if __name__ == "__main__":
    lam = F(2, 5)
    kappa = lam**2
    calm = {(): F(1)}
    for n in range(1, 6):
        # [L'_n, J_-n] on the calm state: i lam n [J_n, J_-n] = i lam n^2
        cross = lam * n * act(J, n, act(J, -n, calm))[()]
        assert cross == lam * n**2 and not vir(n, act(J, -n, calm), 2 * n)
        true = element(n)
        good = table(n, 3, F(0), F(0))
        bad = table(n, 3 + 12 * kappa, kappa / 2, kappa)
        assert true == good and true - bad == 2 * kappa * n**3
        print(f"n={n}  exact {true}  good T {good}  T_lam as in the table {bad}"
              f"  missing {true - bad} = 2 kappa n^3")
