# ruff: noqa: E501
"""Directed checks of task origin-11: pytest -o addopts= FILE"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import origin11_bulk as ob
import origin11_eight as oe
from origin9_frozen import shifts
from origin10_roads import commuting, four_cycles
from origin11_cubic import cubics
from origin11_ray_tachyon import run
from origin11_susy import Susy
from origin11_v8 import Z, constant


def test_triangle_is_the_torus():
    r = Susy("triangle", 2.0)
    for g in (0.2, 0.4, 0.6):
        e = r.levels(g, 7)
        assert abs(e[0]) < 1e-6
        assert np.allclose(e[1:3], (1 - g) ** 2, atol=1e-6)
        assert np.allclose(e[3:7], 1 - g + g * g, atol=1e-6)


def test_two_roads_of_a_end_in_the_torus_string():
    b, sig, nl = ob.load("D4_closed_a")
    P, R, cs = four_cycles("D4_closed_a")
    c, d = commuting(P, R, cs)[0]
    B, s, m, v = ob.bulk(b, sig, nl, P[list(c)], R[list(c)], np.hstack([P[list(d)], R[list(d)]]))
    x = ob.content(B, s, m)
    assert not x["tachyons"] and x["gravitini"] == 4 and 2 * x["roots"] + x["scalars"] == x["fermions"]
    x = ob.content(*ob.bulk(B, s, m, v[:, :m], v[:, m:])[:3])
    assert x["gravitini"] == 8 and x["fermions"] == 8 * x["roots"] == 576


def test_string_without_supersymmetry_meets_a_tachyon():
    b, sig, nl = ob.load("D4_nosusy_closed")
    P, R, cs = four_cycles("D4_nosusy_closed")
    x = ob.content(*ob.bulk(b, sig, nl, P[list(cs[0])], R[list(cs[0])])[:3])
    assert sum(x["tachyons"].values()) == 14 and x["gravitini"] == 0
    assert cubics("D4_nosusy_closed")["cubic"] == 498 and cubics("D4_closed_a")["cubic"] == 0
    v, _, h = run(1.4, [0.1, 0.4])
    assert np.allclose(v[0], 0.99, atol=1e-3) and (h[:, 0] < 0.31).all() and (h[:, 1] < 0.26).all()


def test_eight_dimensions_do_not_feel_the_size():
    sh, n = shifts("E8", 3), 0
    for i, a in enumerate(sh):
        for c in sh[i:]:
            g = oe.generic(a, c)
            if g and g["tach"] == 0:
                n += 1
                assert g["nb"] - g["nf"] == -1476 and {x["bf"] for x in oe.rational((a, c)).values()} == {-1476}
    assert n == 1


def test_eight_dimensions_closed_formula():
    t = 0.21 + 0.93j
    assert abs(Z(t) / t.imag**3 - Z(-1 / t) / (-1 / t).imag ** 3) < 1e-8
    assert abs(Z(t) - Z(t + 1)) < 1e-8 and abs(constant(3.5) + 1476) < 1e-3
