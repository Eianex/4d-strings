from itertools import product

from sympy import Matrix, Rational, diag, eye

from strings4d.mixed_six_deck import deck_pair_support, origin_deck_labels


def test_order_six_and_two_deck_orbits_pair_only_on_the_diagonal():
    half = (0, Rational(1, 2))
    t = diag(Matrix([[0, -1], [1, 1]]), Matrix([[0, -1], [1, -1]]), -eye(2))
    positions = [Matrix([[0, 0, 0, 0, a, b]]) for a, b in product(half, repeat=2)]
    labels = origin_deck_labels(t, positions)
    assert len({c[0] for c in labels}) == len({c[2] for c in labels}) == 4
    assert len({c[1] for c in labels}) == 1
    assert deck_pair_support(t, labels) == tuple(tuple(i == j for j in range(4)) for i in range(4))
