"""Classical cover sum in the symmetric plane of the asymmetric cubic."""

from itertools import product

from mpmath import mp


def test_enhanced_cover_theta_has_rank_two():
    with mp.workdps(80):
        rho = (-1 + 1j * mp.sqrt(3)) / 2
        q = mp.exp(2j * mp.pi * rho / 6)
        bound = 18
        pairs = tuple(product(range(-bound, bound + 1), repeat=2))

        def norm(m, n):
            return m * m + m * n + n * n

        def theta(scale):
            return mp.fsum(q ** (scale * norm(m, n)) for m, n in pairs)

        product_difference = theta(12) * theta(1) - theta(3) * theta(4)
        torus_cells = {
            (row, column): mp.fsum(
                q ** norm(m, n)
                for m, n in pairs
                if ((m - n) % 3 != 0) == row and (m % 2 != 0 or n % 2 != 0) == column
            )
            for row, column in product((False, True), repeat=2)
        }
        direct_difference = (
            torus_cells[False, False] * torus_cells[True, True]
            - torus_cells[False, True] * torus_cells[True, False]
        )
        r = abs(q)
        tail = (
            4
            * r ** (mp.mpf(bound + 1) ** 2 / 2)
            / (1 - r ** (mp.mpf(2 * bound + 3) / 2))
            * (1 + 2 * mp.sqrt(r) / (1 - mp.sqrt(r)))
        )
        assert r < mp.mpf("0.405")
        assert tail < mp.mpf("1e-68")
        assert abs(product_difference - direct_difference) < mp.mpf("1e-65")
        assert abs(abs(direct_difference) - mp.mpf("2.46472744029164044735")) < mp.mpf("1e-20")
