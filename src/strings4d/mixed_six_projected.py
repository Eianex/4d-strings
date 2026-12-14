"""Generator phases at the pure rotation origin of the heterotic cover."""

from fractions import Fraction


def origin_exponent(k, gauge_phase, right_phase, shift_norm, twist_norm, oscillator=0):
    """Additive phase, modulo one, for a pure order-six local twist.

    Gauge and right pairings use the shifted momenta. The last vacuum
    term is the standard heterotic torus normalization; oscillator is
    the (signed) number of turns of the excitation.
    """
    vacuum = Fraction(k, 2) * (shift_norm - twist_norm)
    return (gauge_phase - right_phase - vacuum + oscillator) % 1
