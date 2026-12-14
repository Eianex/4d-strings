"""Inverse vacuum-budget problem for rational order-six left oscillator actions."""

from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Spectrum:
    """Multiplicities of the real rational factors Phi_1, Phi_2, Phi_3, Phi_6."""

    one: int
    two: int
    three: int
    six: int

    @property
    def order_six(self):
        return bool(self.six or (self.two and self.three))

    @property
    def frame(self):
        """Exponents of (x^d-1) for d=1,2,3,6; may be negative."""
        a, b, c, d = self.one, self.two, self.three, self.six
        return (a - b - c + d, b - d, c - d, d)

    @property
    def deficits(self):
        """Energy needed to reach left mass zero in the sectors g, g^2, g^3."""
        b, c, d = self.two, self.three, self.six
        return (
            1 - Fraction(b, 16) - Fraction(c, 9) - 5 * Fraction(d, 72),
            1 - Fraction(c + d, 9),
            1 - Fraction(b + 2 * d, 16),
        )


def spectra():
    """Enumerate all rational faithful oscillator spectra on 24 real axes."""
    for d in range(13):
        for c in range(13 - d):
            for b in range(25 - 2 * (c + d)):
                s = Spectrum(24 - b - 2 * (c + d), b, c, d)
                if s.order_six:
                    yield s
