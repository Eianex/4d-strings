# ruff: noqa: E501, E731, E741
r"""One-loop energy of the D = 8 strings with one plane turned by 120 degrees and no tachyon (task origin-11, step 2).

Trace with one turn inserted, F = f conj(g):
  right  g = 9 eta(3t)^3 / eta(t)^9,
  left   f = T(t) / (eta(3t) eta(t)^21),  T = theta series of the 16 gauge directions with phases.  For E8 x E8 with both E8 broken to SU(9), T = b^8, b = eta(t)^3 / eta(3t),
so f = eta(t)^3 / eta(3t)^9.  A second string of this kind differs from it by a constant times the tachyon count, so without tachyons f is this one.
I = int_F d^2t / t2^2  t2^-3 (2/3) Re[F(t) + sum_b F_S(t + b)],  V = -(1/2) M^8 I,  M = M_s / 2 pi.  The size of the plane is nowhere in these formulas.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss


def eta(t):
    q, r = np.exp(2j * np.pi * t), np.exp(2j * np.pi * t / 24)
    for n in range(1, 60):
        r = r * (1 - q**n)
    return r


def F(t):
    return eta(t) ** 3 / eta(3 * t) ** 9 * np.conj(9 * eta(3 * t) ** 3 / eta(t) ** 9)


def FS(t):
    """F(-1/t) |t|^-6 up to a phase that cancels between the two sides."""
    return 3**4.5 * eta(t) ** 3 / eta(t / 3) ** 9 * np.conj(9 * 3**-1.5 * eta(t / 3) ** 3 / eta(t) ** 9)


def Z(t):
    return 2 / 3 * np.real(F(t) + sum(FS(t + b) for b in range(3)))


def constant(t2, n=60):
    return Z((np.arange(n) + 0.5) / n - 0.5 + 1j * t2).mean()


def integral(n=40, top=5.0):
    gx, wx = leggauss(n)
    s = 0.0
    for u, w in zip(gx / 2, wx / 2, strict=True):
        lo = np.sqrt(1 - u * u)
        y = lo + (top - lo) * (gx + 1) / 2
        s += w * ((top - lo) / 2 * wx * Z(u + 1j * y) / y**5).sum()
    return s + constant(3.5) / (4 * top**4)


if __name__ == "__main__":
    print("N_b - N_f from Z at t2 = 4, 6, 9:", [round(float(constant(y)), 4) for y in (3, 3.5, 4)])
    t = 0.21 + 0.93j
    print("modular invariance:", Z(t) / t.imag**3, Z(-1 / t) / (-1 / t).imag ** 3, Z(t + 1) / t.imag**3)
    for n, top in ((24, 2.5), (40, 3.0), (56, 3.5)):
        i = integral(n, top)
        print("I =", i, " V_8 / M_s^8 =", -i / 2 / (2 * np.pi) ** 8)
