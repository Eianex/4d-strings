"""Independent theta-series check of the geometric spin lift and IIB GSO."""

from functools import cache
from itertools import product

from mpmath import mp


def phase(exponent):
    return mp.exp(2j * mp.pi * exponent)


@cache
def eta_abs_squared(tau):
    nome = phase(tau)
    return abs(phase(tau / 24) * mp.fprod(1 - nome**n for n in range(1, 150)))**2


@cache
def seed(tau, zl, zr, spatial, temporal, r, s):
    """Lattice trace with cubic holonomies and periodicity bits r,s."""
    roots = [phase(mp.mpf(j) / 3) for j in range(3)]
    momenta = range(-46 - r, 48, 2)
    left = {n: phase(tau * n**2 / 24 + zl * n / 6) for n in momenta}
    right = {n: phase(-(tau.conjugate() * n**2 / 24 + zr * n / 6)) for n in momenta}
    total = mp.mpc(0)
    for nl in momenta:
        for nr in momenta:
            difference = (nl - nr) // 2
            if (difference + spatial) % 3:
                continue
            parity = (-1)**(s * (((difference + 4 * spatial) // 3 + r) % 2))
            character = roots[(temporal * (nl + nr)) % 3]
            total += parity * character * left[nl] * right[nr]
    return total / eta_abs_squared(tau)


def pair_block(tau, zl, zr, a, b, r, s):
    """Two cubic factors with phase and exchange holonomies."""
    if a % 2 == 0 and b % 2 == 0:
        return seed(tau, zl, zr, a % 3, b % 3, r, s) ** 2
    if a % 2 == 0:
        return seed(2 * tau, 2 * zl, 2 * zr, a % 3, 2 * b % 3, r, 1)
    if b % 2 == 0:
        return seed(tau / 2, zl, zr, 2 * a % 3, b % 3, 1, s)
    return seed((tau + 1) / 2, zl, zr, 2 * a % 3, (a + b) % 3, 1, (r + s + 1) % 2)


def internal_block(tau, zl, zr, a, b, r=0, s=0):
    """One fixed pair of spatial and temporal g-holonomies."""
    singleton = seed(tau, zl, zr, a % 3, b % 3, r, s)
    return singleton * pair_block(tau, zl, zr, a, b, r, s) ** 4


@cache
def external(tau, zl, zr, r, s):
    half = mp.mpf("0.5")
    momenta = [n + r * half for n in range(-23, 24)]
    sign = [(-1)**(s * (int(n - r * half) % 2)) for n in momenta]
    left = mp.fsum(phase(tau * n**2 / 2 + zl * n) * parity
                   for n, parity in zip(momenta, sign, strict=True))
    right = mp.fsum(phase(-(tau.conjugate() * n**2 / 2 + zr * n)) * parity
                    for n, parity in zip(momenta, sign, strict=True))
    # The uncharged transverse bosons supply this common noncompact measure.
    return left * right / (tau.imag * eta_abs_squared(tau)**3)


@cache
def exchange_block(tau, zl, zr, p, q, r=0, s=0):
    """Average over cubic phases at fixed exchange holonomies."""
    total = mp.fsum(internal_block(tau, zl, zr, p + 2 * a, q + 2 * b, r, s)
                    for a, b in product(range(3), repeat=2))
    return external(tau, zl, zr, r, s) * total / 3


def chiral_spin_block(tau, p, q, rl, rr, sl, sr):
    zl = (tau * rl + sl) / 2
    zr = (tau.conjugate() * rr + sr) / 2
    shift = phase((tau * rl**2 - tau.conjugate() * rr**2) / 2)
    return shift * exchange_block(tau, zl, zr, p, q)


def test_diagonal_spin_blocks_are_modular_covariant():
    with mp.workdps(66):
        tau = mp.mpc("0.274", "0.91")
        for a, b, r, s in product(range(6), range(6), range(2), range(2)):
            base_t = internal_block(tau, 0, 0, a, b - a, r, (s + r + 1) % 2)
            base_s = internal_block(tau, 0, 0, -b, a, s, r)
            assert abs(internal_block(tau + 1, 0, 0, a, b, r, s) - base_t) < mp.mpf("1e-49")
            assert abs(internal_block(-1 / tau, 0, 0, a, b, r, s) - base_s) < mp.mpf("1e-49")


def test_flavored_exchange_blocks_and_independent_gso_are_modular_covariant():
    with mp.workdps(66):
        tau = mp.mpc("0.274", "0.91")
        zl, zr = mp.mpc("0.139", "0.027"), mp.mpc("-0.112", "0.036")
        tau_bar = tau.conjugate()
        tolerance = mp.mpf("1e-49")
        jacobi_phase = phase(2 * (zl**2 / tau - zr**2 / tau_bar))
        for p, q in product(range(2), repeat=2):
            s_left = exchange_block(-1 / tau, zl / tau, zr / tau_bar, p, q)
            s_right = jacobi_phase * exchange_block(tau, zl, zr, -q, p)
            assert abs(s_left - s_right) < tolerance
            t_right = exchange_block(tau, zl + mp.mpf("0.5"), zr + mp.mpf("0.5"), p, (q-p) % 2)
            assert abs(exchange_block(tau + 1, zl, zr, p, q) - t_right) < tolerance

            signed_sum = mp.mpc(0)
            for rl, rr, sl, sr in product(range(2), repeat=4):
                block = chiral_spin_block(tau, p, q, rl, rr, sl, sr)
                signed_sum += (-1)**(rl + rr + sl + sr) * block
                target_s = chiral_spin_block(tau, (-q) % 2, p, sl, sr, rl, rr)
                target_t = (-1)**(rl + rr) * chiral_spin_block(
                    tau, p, (q-p) % 2, rl, rr, (sl+rl+1) % 2, (sr+rr+1) % 2)
                assert abs(chiral_spin_block(-1 / tau, p, q, rl, rr, sl, sr) - target_s) < tolerance
                assert abs(chiral_spin_block(tau + 1, p, q, rl, rr, sl, sr) - target_t) < tolerance
            assert abs(signed_sum) < tolerance
            direct_rr = exchange_block(tau, 0, 0, p, q, 1, 0)
            assert abs(direct_rr - chiral_spin_block(tau, p, q, 1, 1, 0, 0)) < tolerance
