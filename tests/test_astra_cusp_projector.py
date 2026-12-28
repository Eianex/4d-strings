from fractions import Fraction as F

from agents.astra.scripts.cusp_projector import letter, plane_heads, spin, strip_heads


def gap(pair):
    (a, b), (c, d) = pair
    return c - a, d - b


def test_period_and_common_factor():
    assert plane_heads(0) == [(0, 0), (F(1, 3), -F(2, 3))]
    assert plane_heads(1) == [(0, -F(1, 3)), (F(1, 3), 0)]
    p0, p1 = (letter((1, 1, -1), k) for k in (0, 1))
    assert p0[0] == (-F(1, 3), -F(4, 3))
    assert p1[0] == (-F(1, 3), -F(2, 3))
    assert (p1[0][1] - p0[0][1]) % 1 == plane_heads(1)[0][1] % 1
    assert gap(p0) == gap(p1) == (F(1, 6), -F(1, 3))


def test_spin_cancellation():
    for m, mu, r in [
        ((1, 1, 2), F(4, 3), -F(4, 3)),
        ((-2, 1, -1), F(2, 3), -F(7, 3)),
        ((1, -2, -1), F(2, 3), -F(7, 3)),
    ]:
        terms = letter(m, 0)
        assert terms[0] == (-F(5, 6), r)
        assert spin(mu) == ((0, 0), gap(terms))
        assert gap(terms)[0] == F(1, 6)
        assert terms[0][0] + F(1, 2) == -F(1, 3)
        assert r % 1 == F(2, 3)


def test_horizontal_character():
    # Reduce 1 + w^k + w^(2k) in Z[w]/(1+w+w²).
    units = ((1, 0), (0, 1), (-1, -1))
    for sign in (-1, 1):
        for k in (sign, 2 * sign, 0):
            coords = [units[(b * k) % 3] for b in (-1, 0, 1)]
            assert tuple(map(sum, zip(*coords, strict=True))) == ((0, 0) if k else (3, 0))


def test_moving_strip():
    for k, e, r in [(0, 0, 0), (1, F(1, 3), -F(2, 3))]:
        first, second, _ = strip_heads((1, 1, -1), k)
        assert first == (6 * e + r, e, r)
        assert second[0] - first[0] >= F(1, 3)
    for m in ((1, 1, 2), (-2, 1, -1), (1, -2, -1)):
        first, second, _ = strip_heads(m, 0, True)
        assert first == (0, 0, 0)
        assert second[0] >= F(1, 3)
