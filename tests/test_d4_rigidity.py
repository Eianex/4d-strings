"""D = 4 rigidity of Z6-II orbifolds: frozen radii iff the left action is a pure shift.

opus-5.5-high, 2026-12-14; notes/d4-rigidity.md.
"""

from collections import Counter

import sympy as sp

from strings4d.d4_rigidity import (
    Z6II_RIGHT,
    charpoly_orders,
    e6_rigid_lattice,
    eigen_orders,
    untwisted_moduli,
)
from strings4d.niemeier_e6 import weyl_class

R = sp.Rational


def test_z6ii_right_twist_uses_every_sixth_root():
    right = eigen_orders(Z6II_RIGHT)
    assert set(right) == {R(k, 6) for k in range(1, 6)}
    # symmetric Z6-II: 8 real untwisted moduli (three Kaehler + one complex structure, complex)
    assert untwisted_moduli(right, right) == 8
    # dot's A8^3 frame (MIXED-SIX-A8-CUSP): two order-6 planes, four order-3 planes, four signs
    a8_left = Counter({R(1, 6): 2, R(5, 6): 2, R(1, 3): 4, R(2, 3): 4, R(1, 2): 4})
    assert untwisted_moduli(a8_left, right) == 20
    # left eigenvalues all 1 (pure shift): no modulus, whatever the rank
    assert untwisted_moduli(Counter({0: 22}), right) == 0
    # any single left eigenvalue != 1 of order dividing 6 creates a modulus
    for k in range(1, 6):
        assert untwisted_moduli(Counter({0: 20, R(k, 6): 1, R(-k, 6) % 1: 1}), right) > 0


def test_a5xa1_is_the_z6ii_right_twist_on_e6():
    w = weyl_class("A5xA1")
    assert charpoly_orders(w) == eigen_orders(Z6II_RIGHT)
    data = e6_rigid_lattice()
    assert data["order"] == 6 and data["fixed"] == 0
    assert data["trivial_on_glue"] and data["level_matching"]
    assert data["fixed_point_degeneracy"] == 2
