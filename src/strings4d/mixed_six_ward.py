"""Orbit and oscillator factors in the neutral mixed order-six channel."""

from fractions import Fraction


def admissible_ground_multiplicities(massless_total, dimension=2):
    """(n1,n3,n5) for odd ground phases and oscillator counts (2,4,2)."""
    return tuple((n1,n3,dimension-n1-n3)
                 for n1 in range(dimension+1)
                 for n3 in range(dimension-n1+1)
                 if 2*dimension+2*n3 == massless_total)


def projected_ward_squared(coefficient_squared, ground_phase=3):
    """Squared projected factor divided by |one unexcited block|².

    The normalized oscillator contributes 2 to the squared norm. Averaging
    the two orthogonal momentum states coherently contributes another 2
    when g acts as -1 on the chosen ground and the oscillator.
    """
    if ground_phase%6 != 3:
        return Fraction(0)
    return 4*coefficient_squared


def ward_orbit_signs(ground_phase=3):
    """Relative signs of the ground, oscillator, and full projected terms."""
    if ground_phase%6 != 3:
        raise ValueError("the order-two-only oscillator needs a -1 ground")
    return (1,-1),(1,-1),(1,1)


def ground_character_from_first_trace(first_trace, dimension=2, tolerance=1e-8):
    """Read multiplicities in the odd phase sector from one complex trace."""
    from cmath import exp, pi

    zeta = exp(2j*pi/6)
    multiplicities = tuple((dimension+2*(zeta**(-r)*first_trace).real)/3 for r in (1,3,5))
    rounded = tuple(round(n) for n in multiplicities)
    if sum(rounded) != dimension or min(rounded) < 0:
        raise ValueError("the trace is incompatible with the dimension")
    if any(abs(x-y)>tolerance for x,y in zip(multiplicities,rounded,strict=True)):
        raise ValueError("the trace is not close to integral multiplicities")
    return rounded
