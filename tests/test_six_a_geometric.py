"""Exact covering-lattice and high-precision trace checks for geometric 6A."""

from functools import cache
from itertools import product

from mpmath import mp

from strings4d.six_a_geometric import SIX_A_INTERNAL_CYCLES, cyclic_cover


def belongs(cover, m, n):
    _, p, r, s = cover
    return n % s == 0 and (m - r * (n // s)) % p == 0


def generators(cover):
    _, p, r, s = cover
    return [(p, 0), (r, s)]


def test_all_covering_lattices():
    for length, a, b in product(set(SIX_A_INTERNAL_CYCLES), range(6), range(6)):
        base = cyclic_cover(length, a, b)
        sc = cyclic_cover(length, b, -a)
        tc = cyclic_cover(length, a, a + b)
        count, p, _, s = base
        assert count * p * s == length
        assert sc[0] == tc[0] == count
        assert all(belongs(base, -n, m) for m, n in generators(sc))
        assert all(belongs(sc, n, -m) for m, n in generators(base))
        assert all(belongs(base, m + n, n) for m, n in generators(tc))
        assert all(belongs(tc, m - n, n) for m, n in generators(base))
        for m, n in product(range(-length, length + 1), repeat=2):
            assert belongs(base, m, n) == ((a * m + b * n) % length == 0)


@cache
def eta_squared(tau, dps):
    nome = mp.exp(2j * mp.pi * tau)
    cutoff = int(mp.ceil(dps * mp.log(10) / (2 * mp.pi * tau.imag)))
    return mp.exp(-mp.pi * tau.imag / 6) * abs(
        mp.fprod(1 - nome**k for k in range(1, cutoff + 1))
    ) ** 2


@cache
def circle(tau, radius, dps):
    """Compact seed at alpha prime one, including momentum and winding."""
    x, y = tau.real, tau.imag
    scales = (1 / radius**2, radius**2)
    cutoffs = [int(mp.ceil(mp.sqrt(dps * mp.log(10) / (mp.pi * y * s)))) for s in scales]
    mom, wind = [
        [mp.exp(-mp.pi * y * s * n**2) for n in range(cutoff + 1)]
        for cutoff, s in zip(cutoffs, scales, strict=True)
    ]
    total = 1 + 2 * mp.fsum(mom[1:]) + 2 * mp.fsum(wind[1:])
    total += 4 * mp.fsum(
        dm * dw * mp.cos(2 * mp.pi * x * n * w)
        for n, dm in enumerate(mom[1:], 1) for w, dw in enumerate(wind[1:], 1)
    )
    return total / eta_squared(tau, dps)


def block(tau, spatial, temporal, radius, dps):
    connected = (cyclic_cover(length, spatial, temporal) for length in SIX_A_INTERNAL_CYCLES)
    internal = mp.fprod(
        circle((r + s * tau) / p, radius, dps) ** count for count, p, r, s in connected
    )
    return internal / (tau.imag * eta_squared(tau, dps) ** 2)


def test_torus_modularity():
    with mp.workdps(63):
        points = ((mp.mpc("0.191", "0.91"), mp.mpf("1.37")),
                  (mp.mpc("-0.237", "1.18"), mp.mpf("0.82")))
        tolerance = mp.mpf("1e-49")
        for tau, radius in points:
            for a, b in product(range(6), repeat=2):
                base = block(tau, a, b, radius, 58)
                sc = block(-1 / tau, b, -a, radius, 58)
                tc = block(tau + 1, a, a + b, radius, 58)
                assert abs(sc / base - 1) < tolerance
                assert abs(tc / base - 1) < tolerance
    circle.cache_clear()
    eta_squared.cache_clear()
