"""Classical periods of the commuting primitive mirror four-point block."""

from typing import NamedTuple

import mpmath as mp

SYMMETRIC_ANGLES = (4, 2, 4, 2)
ANTISYMMETRIC_ANGLES = (1, 2, 1, 2)


def _segment_moments(x, angles: tuple[int, ...], moment: int):
    """Integrals over (0,x) and (x,1), continued from real 0 < x < 1."""
    first, middle, last = (mp.mpf(angle) / 6 for angle in angles[:3])
    first += moment
    left = (x ** (first + middle - 1) * mp.beta(first, middle)
            * mp.hyp2f1(first, 1 - last, first + middle, x))
    right = ((1 - x) ** (middle + last - 1) * mp.beta(last, middle)
             * mp.hyp2f1(last, 1 - first, last + middle, 1 - x))
    return (
        left * mp.expjpi(middle + last - 2),
        right * mp.expjpi(last - 1),
    )


class QuarticPeriods(NamedTuple):
    symmetric: mp.matrix
    antisymmetric: mp.matrix


def quartic_period_matrices(x) -> QuarticPeriods:
    """Matrices with rows for the two consecutive segment displacements.

    The symmetric columns are the z and conjugate-z derivatives.
    The two antisymmetric columns are the holomorphic basis with
    numerators 1 and z. The third plane uses the same matrix.
    """
    x = mp.mpmathify(x)
    if x == 0 or x == 1:
        raise ValueError("a four-point cross ratio must avoid collisions")
    symmetric_hol = _segment_moments(x, SYMMETRIC_ANGLES, 0)
    complement = tuple(6 - angle for angle in SYMMETRIC_ANGLES)
    symmetric_anti = tuple(mp.conj(p) for p in _segment_moments(x, complement, 0))
    antisymmetric = tuple(_segment_moments(x, ANTISYMMETRIC_ANGLES, n) for n in (0, 1))
    return QuarticPeriods(
        mp.matrix(tuple(zip(symmetric_hol, symmetric_anti, strict=True))),
        mp.matrix(tuple(zip(*antisymmetric, strict=True))),
    )


def holomorphic_twist_energy(angles: tuple[int, ...], periods):
    """Integral of |∂Z|² with d²z = d(Re z) d(Im z).

    Integrate the primitive across the upper and lower banks of
    the cuts. The differences of the two primitives are affine,
    with linear parts determined by the monodromies to the right.
    """
    left, right = periods
    first, middle, last = angles[:3]
    far_turn, left_turn, right_turn = (
        mp.expjpi(-mp.mpf(numerator) / 3)
        for numerator in (first + middle + last, middle + last, last)
    )
    far = -((left_turn - 1) * left + (right_turn - 1) * right) / (far_turn - 1)
    left_offset = (left_turn - right_turn) * right
    far_offset = left_offset + (far_turn - left_turn) * (left + right)
    return -mp.im(mp.conj(far_offset) * far_turn * far
                  + mp.conj(left_offset) * left_turn * left) / 2


class QuarticClassicalTerm(NamedTuple):
    oscillator_weight: mp.mpc
    symmetric_energy: mp.mpf
    antisymmetric_energy: mp.mpf
    third_energy: mp.mpf


def quartic_classical_term(periods: QuarticPeriods, symmetric, antisymmetric,
                           third) -> QuarticClassicalTerm:
    """Oscillator polynomial and kinetic energies for one set of displacements."""
    c, d = mp.lu_solve(periods.symmetric, mp.matrix(symmetric))
    a, b = mp.lu_solve(periods.antisymmetric, mp.matrix(antisymmetric))
    hol_periods = (c * periods.symmetric[0, 0], c * periods.symmetric[1, 0])
    anti_periods = (mp.conj(d * periods.symmetric[0, 1]), mp.conj(d * periods.symmetric[1, 1]))
    complement = tuple(6 - angle for angle in SYMMETRIC_ANGLES)
    return QuarticClassicalTerm(
        a * (a + b) * mp.conj(c),
        holomorphic_twist_energy(SYMMETRIC_ANGLES, hol_periods)
        + holomorphic_twist_energy(complement, anti_periods),
        holomorphic_twist_energy(ANTISYMMETRIC_ANGLES, antisymmetric),
        holomorphic_twist_energy(ANTISYMMETRIC_ANGLES, third),
    )
