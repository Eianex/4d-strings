"""Five/six-dimensional tilted Leech controls, with the same left 6A action."""

from fractions import Fraction
from functools import cache

from sympy import Matrix, Rational, diag, eye, ilcm, zeros

from strings4d.leech import ELEMENT_6A, _int_row_reduce, _perm_matrix, leech_basis
from strings4d.leech_plane import fixed_lattice as leech_fixed_lattice
from strings4d.mixed_six_modular import even_integral, oscillator_data

EXTERNAL_ROWS = {
    5: (
        (0, 1, 0, -1, 1, -1, 0, -1),
        (0, 0, 1, 0, 0, 0, 0, -1),
        (0, 0, 1, -1, 0, 0, 1, -1),
    ),
    6: (
        (0, 1, 0, -1, 1, -1, 0, -1),
        (1, 0, -1, 0, -1, 0, 0, 0),
        (1, -1, 0, 0, 0, 0, 0, 0),
        (0, 0, 0, 0, 0, 1, 0, 0),
    ),
}

LEFT_FULL = {1: {1: 2, 2: 2, 3: 2, 6: 2}, 2: {1: 6, 3: 6}, 3: {1: 8, 2: 8}}


def right_data(dim):
    if dim == 6:
        quaternion = Matrix([[2, -1, -1, -1], [1, 2, -1, 1], [1, 1, 2, -1], [1, -1, 1, 2]])
        return -4 * eye(4), eye(4), quaternion / 4
    if dim == 5:
        a2 = Matrix([[2, -1], [-1, 2]])
        c = Matrix([[0, 1], [-1, -1]])
        # Images of the three dual external-basis vectors, in right lattice coordinates.
        images = Matrix([[0, 0, 8, 4, 6], [8, 4, 8, 4, 9], [8, 4, 0, 0, 6]]) / 12
        return -diag(a2, a2, 4), diag(c, c.inv(), 1), images
    raise ValueError(dim)


@cache
def leech_dimension_control_basis(dim):
    """Narain Gram, integral action and ambient basis (24 left, then right)."""
    fixed, _ = leech_fixed_lattice()
    external = Matrix(EXTERNAL_ROWS[dim]) * Matrix(fixed.tolist())
    left = Matrix(leech_basis().tolist())
    lrot = Matrix(_perm_matrix(ELEMENT_6A).tolist())
    egram = external * external.T / 8
    assert external * lrot == external
    assert all(x.is_integer for x in external * left.inv())
    m, theta, images = right_data(dim)
    assert theta * m * theta.T == m
    assert even_integral(images * m * images.T - egram.inv())
    assert all(t.is_integer for t in images * m)
    assert all(t.is_integer for t in egram * images)
    assert all(t.is_integer for t in images * (theta - eye(m.rows)))

    pairs = left * external.T / 8
    compact = left - pairs * egram.inv() * external
    gens = Matrix.vstack(compact.row_join(pairs * images), zeros(m.rows, 24).row_join(eye(m.rows)))
    den = ilcm(*[t.q for t in gens])
    hnf, _, rank = _int_row_reduce((den * gens).tolist())
    basis = Matrix(hnf[:rank]) / den
    ambient = diag(eye(24) / 8, m)
    gram = basis * ambient * basis.T
    assert rank == 36 - 2 * dim and abs(gram.det()) == 1 and even_integral(gram)
    action = basis * diag(lrot, theta) * ambient * basis.T * gram.inv()
    assert action * gram * action.T == gram
    assert all(x.is_integer for x in action)
    assert basis * diag(lrot, theta) == action * basis
    return gram, action, basis


def leech_dimension_control(dim):
    """Return Narain Gram and order-six integral action, using row coordinates."""
    gram, action, _ = leech_dimension_control_basis(dim)
    return gram, action


def _right_frame(dim, seed):
    if dim == 5 and seed != 3:
        return {1: -1, 3: 2}
    return {1: 10 - dim}


def _right_shift(dim):
    return (0, 0, Rational(1, 3), Rational(-1, 3)) if dim == 5 else (0, 0, 0, 0)


def control_seed_period(dim, seed, gram, *, c=1, multiple=1, period=None):
    """Termwise T-period for the transformed seed; c=0 tests the untwisted seed.

    The primitive c=3 cusp has support 3 D on the finite Weil group.
    Right D4 vector/spinor momenta have unshifted norm / 2 equal to 1/2 mod 1.
    """
    if period is None:
        period = 1 if not c else 6 // seed
    left = LEFT_FULL[seed] | {1: LEFT_FULL[seed][1] - (dim - 2)}
    el, dl = oscillator_data(left, c)
    er, dr = oscillator_data(_right_frame(dim, seed), c)
    if any((period * step).denominator != 1 for step in (*dl, *dr)):
        return False
    twist = [c * seed * v for v in _right_shift(dim)]
    if not all(Rational(period * t).is_integer for t in twist) or period * sum(twist) % 2:
        return False
    if c and not even_integral(period * multiple**2 * gram.inv()):
        return False
    drift = sum(Fraction(t**2) for t in twist) / 2
    return (period * (el - er + Fraction(1, 6) - Fraction(1, 2) - drift)).denominator == 1


def leech_rank_four_discriminant_cases():
    """Determinants allowed by a 6D nonidentity right SU(2) rotation before evenness.

    Use the sharp Hermite bound det(F) >= 64 for a rootless positive rank four.
    """
    return {m: [p**k for k in range(5) if p**k >= 64] for m, p in ((2, 2), (3, 3), (6, 1))}
