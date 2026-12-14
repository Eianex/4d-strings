"""Half-root spectral-flow and selection data for the residual D4 currents."""

from fractions import Fraction as Q
from math import gcd


def a2_level_three_weight(weight):
    """Sugawara weight of Dynkin labels (p,q) at level three."""
    p, q = weight
    if not (p >= 0 and q >= 0 and p + q <= 3):
        raise ValueError("outside the level-three alcove")
    return Q(p * p + q * q + p * q + 3 * p + 3 * q, 18)


def half_root_bottom(weight):
    """Lowest flowed weight, multiplicity, and Y=diag(1,1,-2) charge."""
    p, q = weight
    return a2_level_three_weight(weight) - Q(p + q, 2) + Q(3, 4), 4 - p - q, p - q


def simple_current(weight):
    """Fusion with J=(3,0) rotates the affine Dynkin labels."""
    p, q = weight
    return 3 - p - q, p


def conjugate_fundamental_fusion(weight):
    """Level-three fusion by (0,1); wall p+q=4 is shifted-affine singular."""
    p, q = weight
    return tuple(
        (a, b) for a, b in ((p, q + 1), (p + 1, q - 1), (p - 1, q)) if min(a, b) >= 0 and a + b <= 3
    )


def projected_half_current(vacuum_c2_phases, oscillator_c2_phase):
    """Which simple-current power supplies the half-turn vacuum with C²=e(1/3)."""
    candidates = []
    for delta in (Q(0), Q(1, 3), Q(2, 3)):
        for chosen in (1, 2):
            phases = {(delta + a * oscillator_c2_phase) % 1 for a in (1, 2)}
            if phases == set(vacuum_c2_phases) and (delta + chosen * oscillator_c2_phase) % 1 == Q(
                1, 3
            ):
                candidates.append(chosen)
    if len(candidates) != 1:
        raise ValueError("ambiguous phase anchoring")
    return candidates[0]


def compact_twining_leading(c):
    """Leading chiral eta ratio exponent and full bosonic trace at cusp denominator c."""
    a, b = gcd(2, c), gcd(6, c)
    return (Q(a * a, 2) - Q(b * b, 6)) / 24, Q(a, 2) / Q(b, 6)
