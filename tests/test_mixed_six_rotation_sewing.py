from fractions import Fraction as Q

from strings4d.mixed_six_modular import H_TWIST


def test_covariant_right_spin_and_picture_in_the_crossed_channel():
    """Both Ramond legs have the positive light-cone label, not opposite GSO."""
    internal = (
        (Q(-1, 3), Q(-1, 6), Q(0)),
        (Q(-1, 6), Q(1, 6), Q(-1, 2)),
        (Q(1, 2), Q(0), Q(1, 2)),
    )
    spin = ((Q(1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2)), (Q(0), Q(0)))
    assert not any(sum(col) for col in zip(*internal, strict=True))
    assert not any(sum(col) for col in zip(*spin, strict=True))
    assert sum((Q(-1, 2), Q(-1, 2), -1)) == -2

    for a, (h, ext) in enumerate(zip(internal, spin, strict=True), 1):
        twisted = tuple(a * v for v in H_TWIST[1:])
        centered = tuple(x - v for x, v in zip(h, twisted, strict=True))
        eta = tuple(v % 1 for v in twisted)
        h_bos = sum(x * (1 - x) for x in eta) / 2
        if a < 3:
            assert all(x % 1 == Q(1, 2) for x in centered + ext)
            assert sum(centered + ext) % 2 == Q(1, 2)  # even number of minus signs
            assert sum(centered, Q(1, 2)) % 2 == 0  # transverse light-cone label +
            assert h_bos + sum(x * x for x in h + ext) / 2 == Q(5, 8)
        else:
            assert all(x.denominator == 1 for x in centered + ext)
            assert sum(centered + ext) % 2 == 1
            assert h_bos + sum(x * x for x in h + ext) / 2 == Q(1, 2)
