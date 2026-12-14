"""Exact neutral half-turn character in the 1728 Leech model.

Conventions: spatial label -3 and insertion +1, left times conjugate right
as in z6ii_g3. A phase is in turns, not radians.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

from sympy import Matrix

from strings4d.leech_orbifold import upper_decomp
from strings4d.mixed_six_modular import H_TWIST, LEFT, RIGHT, discriminant_factors

Q = Fraction
R = (1, 0, -3, 1)
H = (Q(0), Q(1, 2), Q(0), Q(1, 2))


def _sawtooth(q):
    return q % 1 - Q(1, 2) if q % 1 else Q(0)


def eta_leading_phase(scale):
    """(Phase, d) for eta(scale * R tau), using sqrt((3 tau - 1)/d)."""
    a, b, d = upper_decomp(scale, R)
    aa, _, cc, dd = map(int, Matrix([[-scale, 0], [3, -1]]) * Matrix([[a, b], [0, d]]).inv())
    dedekind = sum(_sawtooth(Q(j, cc)) * _sawtooth(Q(dd * j, cc)) for j in range(1, cc))
    return Q(aa + dd, 24 * cc) - Q(dedekind) / 2 - Q(1, 8) + Q(b, 24 * d), d


def _inverse_eta(frame):
    phase, amp2 = Q(0), Q(1)
    for ell, n in frame.items():
        p, d = eta_leading_phase(ell)
        phase -= n * p
        amp2 *= Q(d) ** n
    return phase % 1, amp2


def half_turn_gauss_data(gram):
    """Distribution of 3 x²/2 mod 1 on D[2], and image 3D in lattice coordinates."""
    if discriminant_factors(gram) != (2, 2, 2, 6, 6, 6):
        raise ValueError("expected the 1728 Gram discriminant")
    dual = gram.inv()
    two = {tuple(v % 1 for v in Matrix([row]) * (3 * dual)) for row in product(range(2), repeat=6)}
    hist = Counter(Q((3 * Matrix([x]) * gram * Matrix([x]).T)[0] / 2) % 1 for x in two)
    # D[3] is exactly 2D; check the Gauss exponent vanishes on that entire radical.
    three = {
        tuple(v % 1 for v in Matrix([row]) * (2 * dual)) for row in product(range(3), repeat=6)
    }
    assert len(three) == 27 and all(
        Q((3 * Matrix([x]) * gram * Matrix([x]).T)[0] / 2).denominator == 1 for x in three
    )
    return hist, two


def neutral_half_turn_character(gram, shifts):
    """Signed insertions 1 and 2, returned as unit-modulus exponents in turns.

    Each entry in shifts is a row of numerators for h in coordinates of I_1,
    with common denominator six.
    """
    hist, two = half_turn_gauss_data(gram)
    avg = Q(hist[Q(0)] - hist[Q(1, 2)], len(two))
    assert set(hist) <= {Q(0), Q(1, 2)} and avg
    for a in shifts:
        h = Matrix([a]) / 6
        assert tuple(v % 1 for v in 3 * h) in two
        # Completing the square at the zero momentum term uses j=3h and
        # changes the Gauss exponent by -3 j²/2. The characteristic adds 3 h²/2.
        assert (12 * h * gram * h.T)[0].is_integer

    lp, ln2 = _inverse_eta(LEFT[1])
    right = RIGHT[1] | {1: RIGHT[1][1] + 4}
    rp, rn2 = _inverse_eta(right)
    # Theta weights are 3 and 2. Passing from R to the eta square roots of
    # -R changes the left normalized theta by -1, but not the right one.
    lp += Q(1, 2) + (Q(1, 2) if avg < 0 else Q(0))
    # V-S has finite Weil S-eigenvalue 1 and T-eigenvalue -1.
    # H+3v is in the positive vector class.
    assert tuple(q + 3 * v for q, v in zip(H, H_TWIST, strict=True)) == (0, 1, 1, -1)
    rp += (
        Q(1, 2)
        + 3 * sum(v * v for v in H_TWIST) / 2
        + sum(q * v for q, v in zip(H, H_TWIST, strict=True))
    )
    assert avg**2 * ln2 * rn2 == 1
    t1 = (lp - rp) % 1
    # T gives insertion 4 and factor -1 at the half-integral exponent difference.
    return t1, (Q(1, 2) - t1) % 1
