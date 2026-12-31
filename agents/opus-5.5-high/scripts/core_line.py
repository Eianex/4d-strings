"""core-line: closure of the two pushes on the circle, with the remainder left as unknown letters.

Q^i = Q_X^i + sum_{n != 0} (1/n) : a^j_{-n} B^{ij}_n :,   B^{ij} = delta^{ij} A' + i n eps^{ij} S.
A'_n, S_n are letters: no commutator between them is assumed (they only commute with the a's).
Prints (1) the coefficient of a^k_{-n} a^l_{-m} in [Q^1, Q^2] and
(2) the identity of norms on a lowest state.
Exact fractions; one second.
"""

from collections import defaultdict
from fractions import Fraction as F

# an operator is {(alphas, word): (re, im)};
# alphas = normal ordered tuple of (mode, dir), word = letters in order


def add(op, key, c):
    v = op[key]
    op[key] = (v[0] + c[0], v[1] + c[1])


def order(seq):
    """normal order a list of (mode, dir), creation first; yields (tuple, coefficient)."""
    for p in range(len(seq) - 1):
        a, b = seq[p], seq[p + 1]
        if a > b:
            yield from order(seq[:p] + [b, a] + seq[p + 2 :])
            if a[1] == b[1] and a[0] + b[0] == 0:
                for t, c in order(seq[:p] + seq[p + 2 :]):
                    yield t, c * a[0]
            return
    yield tuple(seq), 1


def mul(x, y):
    out = defaultdict(lambda: (F(0), F(0)))
    for (a, w), c in x.items():
        for (b, v), d in y.items():
            e = (c[0] * d[0] - c[1] * d[1], c[0] * d[1] + c[1] * d[0])
            for t, k in order(list(a) + list(b)):
                add(out, (t, w + v), (e[0] * k, e[1] * k))
    return out


def push(i, top):
    q = defaultdict(lambda: (F(0), F(0)))
    modes = [n for n in range(-top, top + 1) if n]
    for n in range(1, top + 1):
        for k in modes:  # L_n = 1/2 sum a_{n-k} a_k at zero momentum
            if n - k and abs(n - k) <= top:
                for j in (1, 2):
                    for t, c in order([(-n, i), (n - k, j), (k, j)]):
                        add(q, (t, ()), (F(c, 2 * n), F(0)))
                    for t, c in order([(-(n - k), j), (-k, j), (n, i)]):
                        add(q, (t, ()), (F(-c, 2 * n), F(0)))
    for n in modes:
        add(q, (((-n, i),), (("A", n),)), (F(1, n), F(0)))
        add(q, (((-n, 3 - i),), (("S", n),)), (F(0), F(1 if i == 1 else -1)))
    return q


def closure(top):
    q1, q2 = push(1, top), push(2, top)
    out = mul(q1, q2)
    for k, c in mul(q2, q1).items():
        add(out, k, (-c[0], -c[1]))
    return {k: c for k, c in out.items() if c != (0, 0)}


def show(com, alphas):
    key = tuple(sorted(alphas))
    return "  ".join(
        f"({c[0]}{'+' + str(c[1]) + 'i' if c[1] else ''}) "
        + (" ".join(x + str(n) for x, n in w) or "1")
        for (a, w), c in sorted(com.items())
        if a == key
    )


def norms(top, n):
    """<phi| a^1_n [Q^1,Q^2] a^2_{-n} |phi>, phi lowest: letters with mode > 0 kill it."""
    com = closure(top)
    tot = defaultdict(lambda: (F(0), F(0)))
    bra, ket = {(((n, 1),), ()): (F(1), F(0))}, {(((-n, 2),), ()): (F(1), F(0))}
    for (a, w), c in mul(mul(bra, com), ket).items():
        if a == () and c != (0, 0) and not (w and (w[-1][1] > 0 or w[0][1] < 0)):
            add(tot, w, c)
    return {
        " ".join(x + str(k) for x, k in w) or "1": f"{c[0]}+{c[1]}i"
        for w, c in tot.items()
        if c != (0, 0)
    }


if __name__ == "__main__":
    com = closure(4)
    for n, m in ((1, 2), (1, 3)):
        print(f"a1_-{n} a2_-{m}:", show(com, [(-n, 1), (-m, 2)]))
        print(f"a1_-{n} a1_-{m}:", show(com, [(-n, 1), (-m, 1)]))
    print("a1_-3 a2_+1:", show(com, [(-3, 1), (1, 2)]))
    for n in (1, 2, 3):
        print("norms, n =", n, norms(n + 1, n))
