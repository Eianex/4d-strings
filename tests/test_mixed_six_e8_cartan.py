from itertools import combinations, product

from sympy import Matrix, Rational, diag, eye

from strings4d.mixed_six_e8_cartan import (
    conserving_triples,
    shifted_norm_shell,
    standard_shift,
)


def test_standard_shift_from_d4_and_a2_coxeter_actions():
    g4 = Matrix([[0, -1, 0, 0], [0, 0, -1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    g2 = Matrix([[0, 1], [-1, -1]])
    g = diag(g4, g2)
    gram = diag(eye(4), Matrix([[2, -1], [-1, 2]]))
    roots = []
    for i, j in combinations(range(4), 2):
        for a, b in product((-1, 1), repeat=2):
            r = [0] * 6
            r[i], r[j] = a, b
            roots.append(tuple(r))
    roots += [(0, 0, 0, 0, a, b) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))]
    v = standard_shift(g, gram, roots)
    assert (v * gram * v.T)[0] == Rational(11, 18)
    assert all(t.is_integer for t in 6 * v)


def test_conservation_on_shifted_shells_exactly():
    gram = Matrix([[2]])
    v = Matrix([[Rational(1, 6)]])
    shells = [shifted_norm_shell(gram, k * v, 2 * (k * Rational(1, 6)) ** 2) for k in (1, 2, 3)]
    assert conserving_triples(*shells) == ((v, 2 * v, -3 * v),)
