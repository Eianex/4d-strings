from itertools import product

from agents.astra.scripts.chiral_pairs import closure, pair_counts, rotations
from sympy import I, Matrix, diag, expand, symbols


def test_pairs():
    cycle = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    flip = Matrix([[0, -1, 0], [-1, 0, 0], [0, 0, -1]])
    assert pair_counts(closure([cycle, flip])) == (6, 0, 18, 0)
    assert pair_counts(closure([diag(1, -1, -1), diag(-1, 1, -1)])) == (4, 0, 16, 6)


def test_helicity():
    x, y, z = Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), diag(1, -1)
    # First two Clifford generators in the exterior plane, third along a fixed axis.
    from sympy import eye
    from sympy import kronecker_product as kron

    a, b, c, d = kron(x, eye(2)), kron(y, eye(2)), kron(z, x), kron(z, y)
    pair = a * c
    assert pair**2 == -eye(4)
    assert pair * a * b == -a * b * pair
    assert pair * a * b * c * d == a * b * c * d * pair


def test_diagonal_exception():
    # Finite cross-check of the kernel argument, not a bound on the order.
    for n in range(2, 13):
        turns = {(a, b, (-a - b) % n) for a, b in product(range(n), repeat=2)}
        axes = [g for g in turns if 0 in g]
        for g, h in product(axes, repeat=2):
            if any(not (a or b) for a, b in zip(g, h, strict=True)):
                continue
            if all(any((a + s * b) % n == 0 for a, b in zip(g, h, strict=True)) for s in (1, -1)):
                assert all(2 * x % n == 0 for x in g + h)


def test_anomaly():
    x, y, w = symbols("x y w")
    colors = (x, y, -x - y)
    doublet = sum((a + b) ** 5 for a, b in product(colors, (w, -w)))
    singlets = 2 * sum((-a) ** 5 for a in colors)
    assert expand((doublet + singlets) / 120 - sum(a**3 for a in colors) * 2 * w**2 / 12) == 0
    triplet = sum((a + b) ** 5 for a, b in product(colors, (2 * w, 0, -2 * w)))
    assert expand(4 * doublet - triplet - 5 * sum(a**5 for a in colors)) == 0


def test_orders():
    assert rotations() == {
        (6, (1, 1)),
        (6, (1, 1, 2)),
        (6, (1, 2, 3)),
        (12, (1, 4, 5)),
        (12, (1, 5, 6)),
    }


def test_candidates():
    from math import gcd

    from agents.astra.scripts.chiral_pairs import candidate_pairs

    for n, angles, count in ((6, (1, 1, 2), 32), (6, (1, 2, 3), 24), (12, (1, 4, 5), 128)):
        pairs = candidate_pairs(n, angles)
        assert len(pairs) == count
        assert pairs == {
            (a, b)
            for a, b in product(range(n), repeat=2)
            if gcd(n, a, b) in ((1,) if angles == (1, 2, 3) else (1, 2, 4))
        }
