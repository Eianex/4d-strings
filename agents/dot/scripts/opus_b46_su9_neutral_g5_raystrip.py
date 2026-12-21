"""Exact width certificates for the W18 three-null-ray deformation."""

from fractions import Fraction as F


def edge(table, x, y, sign, *, strict_only=False):
    """Largest inverse distance to a strip edge, with a saturating cut."""
    return max(
        (sign * (x * a + y * b + c) / power, (a, b, c), S)
        for (a, b, c), (power, S) in table.items()
        if not strict_only or power > 0
    )


def optimize(rays, raw_rays):
    assert len(rays) == len(raw_rays) == 183
    # Inverse distance 4 is unavoidable for the symmetric certificate:
    # s K²/2 = 4s and the averaged exponent is 1, for any x,y.
    assert rays[0, 0, -4] == (F(1), (0, 2, 5, 11, 15))
    assert rays[4, 4, 4] == (F(5, 3), (0, 1, 2, 3, 4, 5, 7, 15))
    # Positive *absolute* width is at most 1/(24 + 12x + 12y).
    assert raw_rays[2, 2, 4] == (F(1, 6), (0, 2, 4, 5, 6, 11, 16, 17))

    for v in (F(0), F(1, 3)):
        for sign in (-1, 1):
            result = edge(rays, v, v, sign)
            assert result[0] == (4 if sign < 0 else F(12, 5) * (1 + 2 * v))
            print("Averaged symmetric endpoint", v, sign, result, flush=True)
        assert edge(raw_rays, v, v, 1, strict_only=True)[0] == 24 * (1 + v)
    # The endpoint tests certify the interior by linear interpolation.
    # A specific nonzero n keeps every external moment nonzero.
    v = F(1, 24)
    assert edge(raw_rays, v, v, 1, strict_only=True)[0] == 25
    print("Nonzero ray x=y=1/24: raw positive width 1/25.")
    assert edge(rays, v, v, -1)[0] == 4 and edge(rays, v, v, 1)[0] == F(13, 5)
    for sign in (-1, 1):
        print("Nonzero ray averaged inverse width", sign, edge(rays, v, v, sign), flush=True)

    # Among symmetric ray scales the endpoint 1/3 cannot be increased
    # without narrowing at least one side of the centered width 1/4.
    assert rays[0, -4, 0][0] == F(1, 3)
