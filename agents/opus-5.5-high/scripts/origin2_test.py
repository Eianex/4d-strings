# ruff: noqa: E501
"""Targeted test of the task origin-2 (about 10 s). Run: python -m pytest FILE"""

import numpy as np
import origin2_breaking as ob
import origin2_checks as oc
import origin2_weights as ow
import sympy as sp


def test_cusp_forms_select_the_degree():
    assert [w for w in range(30) if ow.cusp(w)] == [12, 16, 18, 20, 22, 24, 26, 28]
    five = [D for D in (2, 4, 6, 8, 10) if ow.cusp(ow.weight(D, 5))]
    assert five == [4]                       # quintic charge sum: a net 16 of SO(10)
    assert [D for D in (2, 4, 6, 8, 10) if ow.cusp(ow.weight(D, 3))] == [8]  # net cubic charge of a simple factor


def test_genus_is_modular():
    rng = np.random.default_rng(3)
    for D, e, a in ((8, (8, 8), (1,)), (6, (8, 8), (1, 0)), (4, (6, 0), (0, 0, 0)), (4, (6, 8), (1, 1, 0))):
        z = rng.normal(size=16 + 3 * len(a)) / 2
        for q in range(16, len(z), 3):
            z[q : q + 3] -= z[q : q + 3].mean()
        r, _, phi = ow.total(D, e, a, z)
        assert r < 1e-10
        if D == 4 and e == (6, 0):           # E6: the quintic sum is a multiple of Delta E4 = q + 216 q^2 + ...
            m = ow.residual(D, phi, (z**2).sum())[1][5][2]
            assert abs(m[2] / m[1] - 216) < 1e-5


def test_twelve_triplets_per_doublet_only_in_eight_dimensions():
    ratio = {D: {k[2] for k in oc.quarks(D, 15)} - {None} for D in (8, 6, 4)}
    assert ratio == {8: {12.0}, 6: set(), 4: {0.0}}
    assert set(oc.exotic()[0].values()) == {0}


def test_exotic_set_inside_the_su9_string():
    want = {(0, 1, 0): 5, (0, 1, 1): -4, (0, 1, 2): 1, (1, 0, 0): -5, (1, 0, 1): 4, (1, 0, 2): -1}
    found = [dict(c) for c in oc.d8_level_two()["SU(9)^2"]]
    assert want in found or {k: -v for k, v in want.items()} in found


def test_breaking_to_colour_and_weak_in_eight_dimensions():
    assert ob.stabiliser(1)[1] == 11 and ob.stabiliser(0)[1] == 18
    assert ob.net(1) == {(1, 0, 0): 5, (1, 0, 1): -4, (1, 0, 2): 1}


def test_factor_four_counts_colours():
    f = oc.factor()
    nc = sp.Symbol("N_c")
    assert sp.simplify(f["factor at r = r0"] - ((nc + 1) / 2) ** 2) == 0


def test_no_exchange_of_two_sets_of_five_planes_in_m1():
    p = oc.planes()
    assert p[("M1", 4, "1/3")] == 1 and sum(p.values()) == 400
    assert sum(v for k, v in p.items() if k[1] >= 5 and k[2] == "5/3") == 89
