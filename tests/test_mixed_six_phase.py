from itertools import product

from sympy import Matrix, Rational, diag, eye

from strings4d.mixed_six_phase import compatible_standard_lifts


def test_common_lift_matches_and_has_order_two():
    gram = diag(Matrix([[0, 1], [1, 0]]), 2 * eye(2))
    action = diag(eye(2), Matrix([[0, 1], [1, 0]]))
    cover = diag(Matrix([[0, 1], [1, 0]]), Matrix([[0, 1], [1, 0]]))
    common = diag(1, 2, 2, 2)
    b, c, lift, lift_c, compare = compatible_standard_lifts(gram, action, cover, common)
    c_action = cover * action * cover.inv()
    subaction = common * action * common.inv()
    for vec in product(range(2), repeat=4):
        x = Matrix([vec])
        p = x * common
        q = p * cover.inv()
        assert (compare(x) / 2 + lift_c(q) - lift(p) - compare(x * subaction) / 2) % 1 == 0
        assert (lift(p) + lift(p * action)) % 1 == 0
        assert (lift_c(q) + lift_c(q * c_action)) % 1 == 0
        assert (p * b * p.T)[0] % 2 == (q * c * q.T)[0] % 2
    invariant = Matrix([[0, 0, 1, 1]])
    assert lift(invariant) == lift_c(invariant) == 0


def test_trivial_fixed_lattice_is_supported():
    b, _, lift, _, _ = compatible_standard_lifts(
        Matrix([[2]]), Matrix([[-1]]), eye(1), Matrix([[2]])
    )
    assert b == Matrix([[1]])
    assert lift(Matrix([[1]])) in (0, Rational(1, 2))


def test_half_turn_vertex_oscillator_modular_factor():
    """Compare the mode sums themselves, not two copies of the eta quotient."""
    import mpmath as mp

    with mp.workdps(55):
        t = mp.mpf("1.37")
        norm = mp.mpf("4.25")
        q = mp.exp(-2 * mp.pi / t)
        qt = mp.exp(-2 * mp.pi * t)
        # Untwisted half-turn insertion: the unique moving momentum is x/2.
        u = q ** (norm / 8) * mp.exp(norm * mp.fsum(q**n / (n * (1 + q**n)) for n in range(1, 100)))
        # Reflected spatial sector: the vertex is normal-ordered in half-modes.
        rz = [mp.mpf(n) + mp.mpf("0.5") for n in range(100)]
        r = mp.exp(-norm * mp.fsum(qt**n / (n * (1 - qt**n)) for n in rz))
        assert abs(u / r - (mp.sqrt(t) / 2) ** norm) < mp.mpf("1e-49")


def test_quaternion_orientation_selects_negative_imaginary_line():
    from sympy import I, simplify, sqrt

    p = I * Matrix([[0, 1], [1, 0]])
    q = Matrix([[0, 1], [-1, 0]])
    r = p * q
    u = eye(2)
    assert p * q * r == -u
    rotate = (u + p + q + r) / 2
    assert (rotate * p * rotate.inv() - q).applyfunc(simplify) == 0 * u
    assert (rotate * q * rotate.inv() - r).applyfunc(simplify) == 0 * u
    lower = (u - (p + q + r) / (I * sqrt(3))) / 2
    upper = u - lower
    ratio = (rotate * upper).trace() / (rotate * lower).trace()
    assert simplify(ratio - (-1 + I * sqrt(3)) / 2) == 0
    assert simplify((lower * p).trace() + I / sqrt(3)) == 0
