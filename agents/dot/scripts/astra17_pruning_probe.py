"""Audit the use of a fixed X3 in the Astra17 three-family pruning argument."""

from collections import defaultdict
from fractions import Fraction as F
from math import fsum, pi

from astra_line14_pairs import pair_counts
from astra_line16_plane3 import point_setup
from astra_line17_scan import plane2_open, plane_betas_k
from r248_absolute_weak import oscillator
from r248_plane2_probe import lattice_two, r255
from r248_threshold_tail import lattice_terms, tail_bound

# isort: split
from strings4d import three_family_point as tfp

# isort: split
from strings4d.hidden_neutral_scan import (
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)

# Published R354 controls, one open with the small positive b' and one discarded.
OPEN = ((0, 0, 0, 1, 0, 3), ((0, 1, 2, 2), (1, 0, 1, 0, 0, 3), (3, 0, 0, 0, 0, 0)), (2, 3), (0, 1))
CLOSED = (
    (0, 0, 0, 1, 0, 3),
    ((2, 2, 0, 0), (1, 0, 1, 0, 0, 0), (0, 0, 1, 0, 0, 2)),
    (5, 4),
    (-8, 6),
)

# Discarded A/E point from a separate seed-40907/40908 parity-even walk.
EXTRA = (
    (3, 0, 0, 1, 0, 0),
    ((2, 0, 2, 2), (0, 0, 0, 0, 0, 0), (0, 0, 3, 0, 0, 0)),
    (3, 1),
    (-24, 3),
)


def diff_integral(model, a, power, forms, target, cap=9):
    order = 6 // power
    lat = lattice_two(model, a, power=power, exact=True)
    coefficients = defaultdict(F)
    p = oscillator(cap)
    for (left_power, r), chars in lattice_terms(lat, forms, cap, order, moment_block=1).items():
        assert order == 2 or chars[1] == chars[2]
        coeff = chars[0] - chars[1]
        for n in range(int(cap - left_power - r) + 1):
            coefficients[left_power + n - 1, r] += coeff * p[n]
    # Right insertion and S/T relative sign fixed by the exact massless check.
    pref = F(4, 6) if order == 2 else F(1)
    assert pref * coefficients[0, 0] == target

    def integrate(n1, n2):
        fd = r255.FundamentalDomain(n1, n2)
        return fsum(
            float(pref * v) * fd(*k, 1) for k, v in coefficients.items() if k != (0, 0) and v
        ) / (4 * pi)

    value = integrate(80, 40)
    assert abs(value - integrate(120, 60)) < 1e-9
    # Kaplunovsky convention of R404, as opposed to the subtracted DKL value.
    # isort: split
    from strings4d.plane_threshold import C0

    return value + target * C0 / (4 * pi), float(tail_bound(lat, cap, order))


def main():
    report = []
    for s1, p, pair, expected in (OPEN, CLOSED, EXTRA):
        colour, weak = pair
        mo, a, facs, _ = point_setup(s1, p)
        assert plane2_open(p) == (expected[0] == 0)
        weights = chiral_weights_fast(
            net_spectrum_fast(mo, a, UntwistedData(mo)), weight_matrix(mo[2], mo[1])
        )
        counts = {(c, w): net for c, w, net, _ in pair_counts(weights, facs)}
        assert abs(counts[pair]) == 3
        forms = r255.np.zeros((2, 30))
        for i, j in enumerate((weak, colour)):
            forms[i, :24] = facs[j].pos[0].astype(float) / tfp.SCALE
        vals = []
        for power, target in zip((3, 2), expected, strict=True):
            check = plane_betas_k(mo[0], a, facs, power)
            assert abs(check[colour] - check[weak] - target) < 1e-8
            vals.append(diff_integral(mo[0], a, power, forms, target))
        report.append(vals)
        print(expected, vals, flush=True)
    (open2, open3), (closed2, closed3), (extra2, extra3) = report
    assert abs(open2[0]) + open2[1] < 0.02
    assert 4 * pi * (open3[0] - open3[1]) > 4.5  # X3 is not bounded by 2.53.
    assert closed2[0] + closed2[1] + closed3[0] + closed3[1] < -0.07
    assert extra2[0] + extra2[1] + extra3[0] + extra3[1] < -1


if __name__ == "__main__":
    main()
