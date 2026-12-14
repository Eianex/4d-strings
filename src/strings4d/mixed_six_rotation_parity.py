"""Absolute parity trace in the mixed order-three sectors, from a cyclic cusp."""

from fractions import Fraction as Q
from itertools import product

from sympy import Matrix

from .leech_orbifold import upper_decomp
from .mixed_six_modular import H_TWIST

CUSP = (3, 2, 4, 3)


def _sawtooth(q):
    return q % 1 - Q(1, 2) if q % 1 else Q(0)


def inverse_eta_at_parity_cusp(frame):
    """Phase, squared modulus and leading q-exponent, after stripping modular weight."""
    phase, amp2, exponent = Q(0), Q(1), Q(0)
    for k, n in frame.items():
        a, b, d = upper_decomp(k, CUSP)
        aa, _, cc, dd = map(int, Matrix([[3 * k, 2 * k], [4, 3]]) * Matrix([[a, b], [0, d]]).inv())
        dedekind = sum(_sawtooth(Q(j, cc)) * _sawtooth(Q(dd * j, cc)) for j in range(1, cc))
        phase -= n * (Q(aa + dd, 24 * cc) - dedekind / 2 - Q(1, 8) + Q(b, 24 * d))
        amp2 *= Q(d) ** n
        exponent -= Q(n * a, 24 * d)
    return phase % 1, amp2, exponent


def theta_zero_mode_at_parity_cusp(gram, character):
    """Zero Fourier mode of the fixed-lattice theta function at 3/4."""
    coeff = tuple(4 * Q(x) for x in character)
    if any(c.denominator != 1 for c in coeff):
        raise ValueError("the characteristic must be periodic modulo four")
    n, j = gram.rows, gram.tolist()
    hist = [0] * 4
    for v in product(range(4), repeat=n):
        square = sum(v[i] * j[i][k] * v[k] for i in range(n) for k in range(n))
        linear = sum(int(a) * b for a, b in zip(coeff, v, strict=True))
        hist[(3 * (int(square) // 2) + linear) % 4] += 1
    re, im = hist[0] - hist[2], hist[1] - hist[3]
    if (re and im) or not (re or im):
        raise ValueError("Gauss phase does not lie on a nonzero coordinate axis")
    phase = Q(0) if re > 0 else Q(1, 2) if re < 0 else Q(1, 4) if im > 0 else Q(3, 4)
    return (phase - Q(n, 8)) % 1, Q(re * re + im * im, 4**n * int(gram.det())), tuple(hist)


def right_ramond_at_parity_cusp(power):
    """Right holomorphic exponents and minimal H weights, omitting fermion statistics sign."""
    if power not in (-1, 1):
        raise ValueError("expected a signed primitive sixth turn")
    v = tuple(power * x for x in H_TWIST)
    eta_phase, amp2, exponent = inverse_eta_at_parity_cusp({1: 2, 2: 1, 6: 1})
    right = {}
    for pol in (1, -1):
        # The nearest spinor component in each of the three internal coordinates,
        # including both ties in the third, exhausts the minimal shell.
        for z in product(range(-3, 4), repeat=3):
            y = (Q(pol, 2), *(q + Q(1, 2) for q in z))
            if sum(y) % 2:
                continue
            w = tuple(q + 4 * a for q, a in zip(y, v, strict=True))
            if sum(q * q for q in w) / 2 + exponent != Q(1, 12):
                continue
            phase = -6 * sum(a * a for a in v) + 3 * sum(q * a for q, a in zip(w, v, strict=True))
            if pol in right:
                raise ValueError("additional state in this polarization")
            right[pol] = (w, (phase + eta_phase) % 1, amp2)
    if set(right) != {-1, 1}:
        raise ValueError("missing right Ramond polarization")
    return right


def projected_helicity_counts(has_translation, parity):
    """Possible (positive, negative)-helicity counts across ordinary torsions."""
    if parity not in (-1, 1):
        raise ValueError("expected the parity sign of the positive helicity")
    if has_translation:
        return ((5, 4),) * 3 if parity == 1 else ((4, 5),) * 3
    return ((3, 0), (6, 6), (6, 6)) if parity == 1 else ((0, 3), (6, 6), (6, 6))
