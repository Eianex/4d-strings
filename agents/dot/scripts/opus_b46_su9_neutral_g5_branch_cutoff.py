"""Projective cutoff norms for the 64 marginal divisors of the W18 branch base."""

from itertools import combinations, product
from math import prod


def reflect(S):
    return tuple(sorted(11 - i for i in S))


def quartets(S, i, k):
    T = set(range(12)) - set(S)
    assert i in S and k in T
    return tuple((i, j, k, ell) for j in S if j != i for ell in sorted(T - {k}))


def blocks():
    cuts = tuple(product(range(4), range(4, 8), range(8, 12)))
    assert all(S != reflect(S) for S in cuts)
    for S in cuts:
        S1 = reflect(S)
        if S > S1:
            continue
        i = S[0]
        k = next(x for x in range(12) if x not in S)
        q = quartets(S, i, k)
        assert len(q) == 16
        yield S, q
        # The anchors are transported, not chosen independently in the pair.
        yield S1, tuple(tuple(11 - x for x in w) for w in q)


def symmetric_blocks():
    """Unanchored blocks, invariant also under equal-flavour permutations."""
    for S in product(range(4), range(4, 8), range(8, 12)):
        T = sorted(set(range(12)) - set(S))
        yield (
            S,
            tuple(
                r
                for i, j in combinations(S, 2)
                for k, ell in combinations(T, 2)
                for r in ((i, j, k, ell), (i, j, ell, k))
            ),
        )


def brackets(x, y):
    return x[0] * y[1] - x[1] * y[0]


def norms_sq(points, *, symmetric=False):
    """Return all H_D². Each point is given as a homogeneous pair (u,v)."""
    assert len(points) == 12
    pair = {(i, j): brackets(points[i], points[j]) for i, j in combinations(range(12), 2)}

    def power(i, j):
        w = pair[min(i, j), max(i, j)]
        return (w * w.conjugate()).real

    weights = {(i, j): power(i, j) for i, j in pair}

    def term(i, j, k, ell):
        n = weights[min(i, j), max(i, j)] * weights[min(k, ell), max(k, ell)]
        d = weights[min(i, k), max(i, k)] * weights[min(j, ell), max(j, ell)]
        return n / (n + d)

    return {
        S: sum(term(*q) for q in rows)
        for S, rows in (symmetric_blocks() if symmetric else blocks())
    }


def smooth_weight(points, epsilon, power=1, *, symmetric=False):
    """Projective rational threshold cutoff (square norms, no square roots)."""
    assert epsilon > 0 and power >= 1 and isinstance(power, int)
    delta = epsilon ** (2 * power)
    return prod(
        h**power / (h**power + delta) for h in norms_sq(points, symmetric=symmetric).values()
    )


def check():
    from fractions import Fraction as F

    B = [(F(2 * j - 11, 20), F(1)) for j in range(12)]
    assert len(norms_sq(B)) == 64
    U = [(2 * x + 1, x - y) for x, y in B]
    assert norms_sq(B) == norms_sq(U)
    J = [(-x, y) for x, y in B[::-1]]
    assert norms_sq(J) == {reflect(S): z for S, z in norms_sq(B).items()}
    assert 0 < smooth_weight(B, F(1, 100)) == smooth_weight(J, F(1, 100)) < 1

    C = [(complex(x, (i % 5 - 2) / 30), complex(y)) for i, (x, y) in enumerate(B)]
    C1 = [(-z.conjugate(), w.conjugate()) for z, w in C[::-1]]
    H = norms_sq(C)
    H1 = norms_sq(C1)
    assert all(abs(q - H1[reflect(S)]) < 1e-14 and isinstance(q, float) for S, q in H.items())

    # In a one-node degeneration the smoothing factors vanish linearly.
    # Three choices include 0,1 simultaneously separated, and shifted infinity.
    for S in ((2, 5, 8), (0, 5, 11), (1, 4, 10)):
        exponents = []
        for eps in (F(1, 1000), F(1, 2000), F(1, 4000)):
            T = [(F(i + 2), F(1)) for i in range(12)]
            for j, i in enumerate(S, 1):
                T[i] = (1 + j * eps, F(1))
            # Send the selected central point, not just a spectator, to infinity.
            T = [(x, x - (1 + eps) * y) for x, y in T]
            assert T[S[0]][1] == 0
            H = norms_sq(T)
            exponents.append(H[S] / eps**2)
            assert all(H[T] > F(1, 10**6) for T in H if T != S)
        assert max(exponents) / min(exponents) < F(101, 100)


if __name__ == "__main__":
    check()
    print("64 norms, 32 reflected pairs, 16 quartets per norm; exact fixture checks passed.")
